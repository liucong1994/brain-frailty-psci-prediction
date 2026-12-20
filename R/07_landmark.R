# 2 周 landmark 更新（探索性）：模型 A-L vs 模型 B -------------------------------------------
# 队列：发病后 7–17 天内有 T1 评估记录者（含出院评定替代）；两模型预测起点均为 T1
# G3 闸门：2 周记录完整率介于 50–70%，按方案模型 B 降为探索性分析

library(tidyverse)
source("R/utils_model.R")

data_all <- read_rds("results/data_neat.rds")$analysis
data_lm <- filter(data_all, lm_cohort)

updates <- c("lm_nihss", "lm_dysph", "lm_rehab", "lm_comp")
formula_a_l <- formula_primary
formula_b <- reformulate(c(predictors_primary, updates), response = "out_psci")

imp_lm <- impute_cohort(data_lm, vars_extra = c(updates, "lm_mrs", "lm_day"), m = 20, maxit = 10, seed = 7001)
lm_imputed <- completed_list(imp_lm, data_lm)

# 1. 合并系数 ----------------------------------------------------------------------------
pooled_b <- pool_logistic(lm_imputed, formula_b)
pooled_a_l <- pool_logistic(lm_imputed, formula_a_l)

# 2. 5 折交叉验证预测（两模型同一折）；判别、校准、重分类均基于 out-of-fold 风险 ----------------
set.seed(7002)
fold_id <- sample(rep(1:5, length.out = nrow(data_lm)))
risk_a_l <- map(lm_imputed, \(d) out_of_fold_risk(d, formula_a_l, fold_id))
risk_b <- map(lm_imputed, \(d) out_of_fold_risk(d, formula_b, fold_id))

compare_landmark <- function(y, p_old_list, p_new_list) {
  map2(p_old_list, p_new_list, \(p_old, p_new) {
    tibble(
      auc_a_l = unname(Hmisc::somers2(p_old, y)["C"]), auc_b = unname(Hmisc::somers2(p_new, y)["C"]),
      brier_a_l = mean((p_old - y)^2), brier_b = mean((p_new - y)^2),
      slope_a_l = coef(glm(y ~ qlogis(p_old), family = binomial))[[2]],
      slope_b = coef(glm(y ~ qlogis(p_new), family = binomial))[[2]]
    ) |>
      bind_cols(reclassification(y, p_old, p_new))
  }) |>
    list_rbind() |>
    summarise(across(everything(), mean)) |>
    mutate(delta_auc = auc_b - auc_a_l, delta_brier = brier_b - brier_a_l)
}

landmark_point <- compare_landmark(data_lm$out_psci, risk_a_l, risk_b)

set.seed(7003)
landmark_boot <- map(seq_len(500), \(b) {
  idx <- sample.int(nrow(data_lm), replace = TRUE)
  compare_landmark(data_lm$out_psci[idx], map(risk_a_l[1:5], \(p) p[idx]), map(risk_b[1:5], \(p) p[idx]))
}) |>
  list_rbind()
landmark_ci <- percentile_ci(landmark_boot)

# 3. 每个更新变量的单独增量（加入 A-L）---------------------------------------------------------
single_update <- map(updates, \(u) {
  formula_u <- reformulate(c(predictors_primary, u), response = "out_psci")
  risk_u <- map(lm_imputed, \(d) out_of_fold_risk(d, formula_u, fold_id))
  compare_landmark(data_lm$out_psci, risk_a_l, risk_u) |>
    transmute(variable = u, delta_auc, idi, nri) |>
    bind_cols(pool_logistic(lm_imputed, formula_u) |> filter(term == u) |>
                select(odds_ratio, or_low, or_high, p_value))
}) |>
  list_rbind()

# 4. 风险重分类（<20%、20–40%、≥40%）----------------------------------------------------------
mean_risk <- \(risk_list) reduce(risk_list, `+`) / length(risk_list)
p_a_l <- mean_risk(risk_a_l)
p_b <- mean_risk(risk_b)
cut_risk <- \(p) cut(p, c(-Inf, 0.20, 0.40, Inf), labels = c("<20%", "20-40%", ">=40%"), right = FALSE)
reclassification_table <- tibble(
  outcome = data_lm$out_psci, category_a_l = cut_risk(p_a_l), category_b = cut_risk(p_b)
) |>
  count(outcome, category_a_l, category_b)

reclass_summary <- reclassification_table |>
  mutate(direction = case_when(
    as.integer(category_b) > as.integer(category_a_l) ~ "up",
    as.integer(category_b) < as.integer(category_a_l) ~ "down",
    .default = "same"
  )) |>
  summarise(n = sum(n), .by = c(outcome, direction)) |>
  pivot_wider(names_from = direction, values_from = n, values_fill = 0)

# 5. 决策曲线（out-of-fold 风险，A-L vs B）--------------------------------------------------------
dca_data <- map(seq_along(lm_imputed), \(i) mutate(lm_imputed[[i]], model_a_l = risk_a_l[[i]], model_b = risk_b[[i]]))
landmark_dca <- net_benefit_curves(dca_data, c("model_a_l", "model_b"), seq(0.05, 0.40, by = 0.01))

# 6. 2 周认知评估记录（探索性）：记录率与 3 个月 MoCA 的相关 -----------------------------------------
cognitive_record <- tibble(
  n_cohort = nrow(data_lm),
  n_recorded = sum(!is.na(data_lm$lm_cog_total)),
  pct_recorded = 100 * n_recorded / n_cohort,
  spearman_with_moca = cor(data_lm$lm_cog_total, data_lm$moca_adj, method = "spearman", use = "complete.obs")
)

# 7. G3 闸门所需完整率（分析集内 landmark 记录）----------------------------------------------------
gate_g3 <- tibble(
  n_analysis = nrow(data_all), n_landmark = nrow(data_lm), pct_landmark = 100 * n_landmark / n_analysis,
  pct_nihss = 100 * mean(!is.na(data_lm$lm_nihss)), pct_swallow = 100 * mean(!is.na(data_lm$lm_dysph)),
  pct_rehab = 100 * mean(!is.na(data_lm$lm_rehab)), pct_complication = 100 * mean(!is.na(data_lm$lm_comp))
)

write_rds(
  list(n = nrow(data_lm), events = sum(data_lm$out_psci), pooled_a_l = pooled_a_l, pooled_b = pooled_b,
       landmark_point = landmark_point, landmark_ci = landmark_ci, single_update = single_update,
       reclassification_table = reclassification_table, reclass_summary = reclass_summary,
       landmark_dca = landmark_dca, cognitive_record = cognitive_record, gate_g3 = gate_g3),
  "results/landmark.rds"
)
