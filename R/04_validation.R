# 外部验证、时间验证、留一中心交叉验证、决策曲线与亚组 ----------------------------
# 锁定模型来自 03（均匀收缩 + 截距重校准）；中心 D 仅用于评估，不参与任何拟合或选择

library(tidyverse)
source("R/utils_model.R")

data_analysis <- read_rds("results/data_neat.rds")$analysis
model_primary <- read_rds("results/model_primary.rds")
beta_locked <- read_rds("results/internal_validation.rds")$beta_shrunk
dev_imputed <- model_primary$dev_imputed
ext_imputed <- model_primary$ext_imputed

# 1. 中心 D 独立外部验证 ---------------------------------------------------------
external_main <- validate_locked(ext_imputed, beta_locked)
external_blind <- validate_locked(model_primary$ext_imputed_blind, beta_locked)

citl_external <- external_main |> filter(measure == "cal_intercept") |> pull(estimate)
beta_recalibrated <- replace(beta_locked, "(Intercept)", beta_locked[["(Intercept)"]] + citl_external)
external_recalibrated <- validate_locked(ext_imputed, beta_recalibrated)

brier_mean <- \(data_list) tibble(brier = mean(map_dbl(
  data_list, \(d) mean((plogis(linear_predictor(d, beta_locked)) - d$out_psci)^2)
)))
external_brier_ci <- bootstrap_patients(ext_imputed, brier_mean, seed = 11) |> percentile_ci()

# 完整病例外部验证（不插补）
ext_complete <- data_analysis |>
  filter(development == 0, if_all(all_of(predictors_primary), \(x) !is.na(x)))
external_complete <- bind_cols(
  tibble(n = nrow(ext_complete), events = sum(ext_complete$out_psci)),
  metrics_binary(ext_complete$out_psci, linear_predictor(ext_complete, beta_locked))
)

# 2. BFS 增量价值：基础模型（8 变量）vs 全模型（9 变量），系数均由开发集固定 --------------
compare_base_full <- function(data_list) {
  map(data_list, \(d) {
    p_base <- plogis(linear_predictor(d, model_primary$beta_base))
    p_full <- plogis(linear_predictor(d, model_primary$beta_primary))
    tibble(
      auc_base = unname(Hmisc::somers2(p_base, d$out_psci)["C"]),
      auc_full = unname(Hmisc::somers2(p_full, d$out_psci)["C"]),
      brier_base = mean((p_base - d$out_psci)^2),
      brier_full = mean((p_full - d$out_psci)^2)
    ) |>
      bind_cols(reclassification(d$out_psci, p_base, p_full))
  }) |>
    list_rbind() |>
    summarise(across(everything(), mean)) |>
    mutate(delta_auc = auc_full - auc_base, delta_brier = brier_full - brier_base)
}

delong_p_value <- \(data_list) median(map_dbl(data_list, \(d) {
  roc_base <- pROC::roc(d$out_psci, linear_predictor(d, model_primary$beta_base), quiet = TRUE, direction = "<")
  roc_full <- pROC::roc(d$out_psci, linear_predictor(d, model_primary$beta_primary), quiet = TRUE, direction = "<")
  pROC::roc.test(roc_base, roc_full, method = "delong")$p.value
}))

bfs_increment <- list(Development = dev_imputed, External = ext_imputed) |>
  imap(\(data_list, label) {
    point <- compare_base_full(data_list)
    ci <- bootstrap_patients(data_list, compare_base_full, seed = 21) |> percentile_ci()
    point |>
      pivot_longer(everything(), names_to = "measure", values_to = "estimate") |>
      left_join(ci, by = "measure") |>
      mutate(dataset = label, delong_p = delong_p_value(data_list))
  }) |>
  list_rbind()

# 3. 时间外部验证：2020–2023 开发，2024–2025 验证（四中心合计）----------------------
fit_and_validate <- function(data_train, data_test, m = 20, seed, with_center_test = TRUE) {
  imp_train <- impute_cohort(data_train, m = m, maxit = 10, seed = seed)
  train_list <- completed_list(imp_train, data_train)
  imp_test <- impute_cohort(data_test, m = m, maxit = 10, seed = seed + 1, use_center = with_center_test)
  test_list <- completed_list(imp_test, data_test)
  beta <- pooled_beta(train_list, formula_primary)
  list(
    n_train = nrow(data_train), events_train = sum(data_train$out_psci),
    n_test = nrow(data_test), events_test = sum(data_test$out_psci),
    pooled = pool_logistic(train_list, formula_primary),
    performance = validate_locked(test_list, beta),
    lp_test = linear_predictor(test_list[[1]], beta), y_test = test_list[[1]]$out_psci
  )
}

temporal <- fit_and_validate(
  filter(data_analysis, period == "2020-2023"),
  filter(data_analysis, period == "2024-2025"),
  seed = 3001
)

# 4. 留一中心交叉验证 --------------------------------------------------------------
loco <- levels(data_analysis$center) |>
  set_names() |>
  imap(\(held_out, idx) {
    res <- fit_and_validate(
      filter(data_analysis, center != held_out), filter(data_analysis, center == held_out),
      m = 10, seed = 4000 + match(held_out, levels(data_analysis$center)) * 10, with_center_test = FALSE
    )
    res$performance |> mutate(held_out_center = held_out, n = res$n_test, events = res$events_test)
  }) |>
  list_rbind()

# 5. 决策曲线分析 -------------------------------------------------------------------
thresholds_grid <- seq(0.05, 0.40, by = 0.01)
thresholds_report <- c(0.10, 0.20, 0.30)
beta_simple <- pooled_beta(dev_imputed, out_psci ~ age + nihss)

add_predictions <- \(data_list) map(data_list, \(d) mutate(
  d,
  model_a = plogis(linear_predictor(d, beta_locked)),
  age_nihss = plogis(linear_predictor(d, beta_simple))
))

net_benefit_boot <- \(data_list) {
  net_benefit_curves(data_list, c("model_a", "age_nihss"), thresholds_grid) |>
    unite("measure", variable, threshold, sep = "|") |>
    pivot_wider(names_from = measure, values_from = net_benefit)
}

decision_curves <- list(Development = dev_imputed, External = ext_imputed) |>
  imap(\(data_list, label) {
    with_pred <- add_predictions(data_list)
    curve <- net_benefit_curves(with_pred, c("model_a", "age_nihss"), thresholds_grid) |> mutate(dataset = label)
    ci <- bootstrap_patients(with_pred, net_benefit_boot, n_boot = 300, seed = 31) |> percentile_ci() |>
      separate(measure, c("variable", "threshold"), sep = "\\|", convert = TRUE) |>
      mutate(dataset = label)
    classification <- map(with_pred, \(d) {
      map(thresholds_report, \(pt) {
        tibble(threshold = pt,
               sensitivity = mean(d$model_a[d$out_psci == 1] >= pt),
               specificity = mean(d$model_a[d$out_psci == 0] < pt),
               ppv = mean(d$out_psci[d$model_a >= pt]),
               npv = 1 - mean(d$out_psci[d$model_a < pt]))
      }) |> list_rbind()
    }) |>
      list_rbind() |>
      summarise(across(everything(), mean), .by = threshold) |>
      mutate(dataset = label)
    list(curve = curve, ci = ci, classification = classification)
  })

# 6. 亚组：AUC / 校准 / Brier（开发集表观 vs 外部 D）与交互检验 ---------------------------
subgroup_defs <- list(
  Sex = \(d) if_else(d$sex_female == 1, "Female", "Male"),
  Age = \(d) if_else(d$age < 65, "<65 years", "≥65 years"),
  Education = \(d) if_else(d$edu <= 12, "≤12 years", ">12 years"),
  `Admission NIHSS` = \(d) case_when(d$nihss < 5 ~ "0–4", d$nihss < 15 ~ "5–14", .default = "≥15")
)

subgroup_performance <- function(data_list, label) {
  imap(subgroup_defs, \(define, domain) {
    map(data_list, \(d) {
      mutate(d, level = define(d), lp = linear_predictor(d, beta_locked)) |>
        group_split(level) |>
        map(\(g) bind_cols(
          tibble(level = g$level[[1]], n = nrow(g), events = sum(g$out_psci)),
          auc_with_se(g$out_psci, g$lp),
          metrics_binary(g$out_psci, g$lp) |> select(brier, cal_slope, cal_intercept)
        )) |>
        list_rbind()
    }) |>
      list_rbind() |>
      summarise(n = round(mean(n)), events = round(mean(events)),
                pool_estimate(auc, auc_se, first(n)) |> rename_with(\(x) str_c("auc_", x)),
                across(c(brier, cal_slope, cal_intercept), mean), .by = level) |>
      mutate(domain = domain, dataset = label)
  }) |>
    list_rbind()
}

subgroups <- bind_rows(
  subgroup_performance(dev_imputed, "Development"),
  subgroup_performance(ext_imputed, "External")
)

# 预测因子 x 亚组交互：多参数 Wald 检验（mice::D1），开发集合并
subgroup_flags <- list(
  Sex = \(d) d$sex_female,
  Age = \(d) as.numeric(d$age >= 65),
  Education = \(d) as.numeric(d$edu <= 12)
)
formula_interaction <- reformulate(str_c("(", str_c(predictors_primary, collapse = " + "), ") * group"), response = "out_psci")
formula_main_effects <- reformulate(c(predictors_primary, "group"), response = "out_psci")

interaction_tests <- imap(subgroup_flags, \(flag, domain) {
  data_flagged <- map(dev_imputed, \(d) mutate(d, group = flag(d)))
  fit_full <- as.mira(map(data_flagged, \(d) glm(formula_interaction, family = binomial, data = d)))
  fit_reduced <- as.mira(map(data_flagged, \(d) glm(formula_main_effects, family = binomial, data = d)))
  as_tibble(D1(fit_full, fit_reduced)$result) |> mutate(domain = domain)
}) |>
  list_rbind()

write_rds(
  list(external_main = external_main, external_blind = external_blind,
       external_recalibrated = external_recalibrated, external_brier_ci = external_brier_ci,
       external_complete = external_complete, bfs_increment = bfs_increment,
       temporal = temporal, loco = loco, decision_curves = decision_curves,
       beta_simple = beta_simple, subgroups = subgroups, interaction_tests = interaction_tests),
  "results/validation.rds"
)
