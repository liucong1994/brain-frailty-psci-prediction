# BFS 成分 head-to-head、非线性检验与 CT-BFS 模型 ---------------------------------
# MRI-BFS 可评分的开发子集内，在基础模型上分别加入 BFS 总分或单一成分

library(tidyverse)
source("R/utils_model.R")

data_analysis <- read_rds("results/data_neat.rds")$analysis
model_primary <- read_rds("results/model_primary.rds")

# 1. 成分比较（MRI 可评分开发子集）-------------------------------------------------------
data_mri_dev <- data_analysis |> filter(development == 1, modality == 1)
imp_mri <- impute_cohort(data_mri_dev, vars_extra = c("mta", "fazekas", "lacunes", "ventricle"),
                         m = 20, maxit = 10, seed = 5001)
mri_imputed <- completed_list(imp_mri, data_mri_dev)

specs_components <- tibble(
  model = c("Base model (8 predictors)", "Base + BFS total", "Base + MTA", "Base + Fazekas (DWMH)",
            "Base + lacunes", "Base + ventricular enlargement"),
  added_term = c(NA, "bfs", "mta", "fazekas", "lacunes", "ventricle")
) |>
  mutate(formula = map(added_term, \(t) reformulate(c(predictors_base, na.omit(t)), response = "out_psci")))

# 各模型在同一数据上拟合；以基础模型为参照计算 ΔAUC、IDI、连续 NRI
compare_components <- function(data_list) {
  fitted <- specs_components |>
    mutate(risk = map(formula, \(f) map(data_list, \(d) predict(glm(f, family = binomial, data = d), type = "response"))))
  risk_base <- fitted$risk[[1]]
  fitted |>
    mutate(metrics = map(risk, \(risk_model) {
      map2(risk_model, seq_along(risk_model), \(p, i) {
        y <- data_list[[i]]$out_psci
        tibble(auc = unname(Hmisc::somers2(p, y)["C"]), brier = mean((p - y)^2)) |>
          bind_cols(reclassification(y, risk_base[[i]], p))
      }) |>
        list_rbind() |>
        summarise(across(everything(), mean))
    })) |>
    select(model, metrics) |>
    unnest(metrics) |>
    mutate(delta_auc = auc - first(auc))
}

components_point <- compare_components(mri_imputed)
components_boot <- bootstrap_patients(mri_imputed, \(l) compare_components(l) |>
  select(model, delta_auc, idi, nri) |>
  pivot_wider(names_from = model, values_from = c(delta_auc, idi, nri), names_sep = "|"),
  n_boot = 300, seed = 51)
components_ci <- percentile_ci(components_boot) |>
  separate(measure, c("measure", "model"), sep = "\\|")
components_effects <- specs_components |>
  filter(!is.na(added_term)) |>
  mutate(effect = map2(formula, added_term, \(f, t) pool_logistic(mri_imputed, f) |> filter(term == t))) |>
  select(model, effect) |>
  unnest(effect)

# 2. BFS 线性假设：自然样条（2 个自由度）vs 线性项，D1 Wald 检验 -------------------------
fit_linear <- map(model_primary$dev_imputed, \(d) glm(formula_primary, family = binomial, data = d))
fit_spline <- map(model_primary$dev_imputed, \(d) {
  glm(update(formula_primary, . ~ . - bfs + splines::ns(bfs, df = 3)), family = binomial, data = d)
})
# 似然比检验（样条 3 个基函数替换线性 1 项，k = 2），Rubin D2 合并
lrt_statistics <- map2_dbl(fit_linear, fit_spline, \(f0, f1) 2 * (logLik(f1) - logLik(f0)))
bfs_nonlinearity <- pool_test_d2(lrt_statistics, k = 2)

# 3. 全分析集上的 CT-BFS 模型：开发集拟合，中心 D 评估 ---------------------------------------
formula_ct <- reformulate(c(predictors_base, "ctbfs"), response = "out_psci")
data_dev <- filter(data_analysis, development == 1)
data_ext <- filter(data_analysis, development == 0)
ct_dev <- completed_list(impute_cohort(data_dev, m = 20, maxit = 10, seed = 5101), data_dev)
ct_ext <- completed_list(impute_cohort(data_ext, m = 20, maxit = 10, seed = 5102, use_center = FALSE), data_ext)
ct_model <- list(
  pooled = pool_logistic(ct_dev, formula_ct),
  external = validate_locked(ct_ext, pooled_beta(ct_dev, formula_ct)),
  n_ct_scored = sum(!is.na(data_analysis$ctbfs))
)

# 4. 两种评分的一致性（同时有 MRI-BFS 与 CT-BFS 者）---------------------------------------------
both_scores <- data_analysis |> filter(!is.na(bfs), !is.na(ctbfs))
score_agreement <- tibble(
  n = nrow(both_scores),
  spearman = cor(both_scores$bfs, both_scores$ctbfs, method = "spearman")
)

write_rds(
  list(components_point = components_point, components_ci = components_ci,
       components_effects = components_effects, bfs_nonlinearity = bfs_nonlinearity,
       ct_model = ct_model, score_agreement = score_agreement,
       n_mri_dev = nrow(data_mri_dev), events_mri_dev = sum(data_mri_dev$out_psci)),
  "results/bfs_components.rds"
)
