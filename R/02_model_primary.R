# 模型 A：开发集多重插补与主模型拟合 ------------------------------------------
# 开发集 = 中心 A/B/C；外部验证集 = 中心 D（锁定模型后仅评估一次）

library(tidyverse)
source("R/utils_model.R")

data_analysis <- read_rds("results/data_neat.rds")$analysis
data_dev <- filter(data_analysis, development == 1)
data_ext <- filter(data_analysis, development == 0)

# 多重插补（m = 20）；外部验证集独立插补，主分析沿用方案：插补模型含结局
imp_dev <- impute_cohort(data_dev, m = 20, maxit = 10, seed = 2026)
imp_ext <- impute_cohort(data_ext, m = 20, maxit = 10, seed = 2027, use_center = FALSE)
imp_ext_blind <- impute_cohort(data_ext, m = 20, maxit = 10, seed = 2028,
                               use_center = FALSE, use_outcome = FALSE)

dev_imputed <- completed_list(imp_dev, data_dev)
ext_imputed <- completed_list(imp_ext, data_ext)
ext_imputed_blind <- completed_list(imp_ext_blind, data_ext)

# 插补收敛诊断：链均值轨迹存入补充材料
pdf("results/supp_imputation_convergence.pdf", width = 9, height = 11)
plot(imp_dev, c("bfs", "pre_cfs", "dysph", "pni", "log2_sii", "edu"))
invisible(dev.off())

# 主模型与基础模型（不含 BFS）
pooled_primary <- pool_logistic(dev_imputed, formula_primary)
pooled_base <- pool_logistic(dev_imputed, formula_base)

# 完整病例分析（敏感性）：给出实际分析的患者数与事件数
data_dev_complete <- data_dev |>
  filter(if_all(all_of(c("out_psci", predictors_primary)), \(x) !is.na(x)))
complete_case <- glm(formula_primary, family = binomial, data = data_dev_complete) |>
  broom::tidy(conf.int = TRUE, exponentiate = TRUE) |>
  mutate(n = nrow(data_dev_complete), events = sum(data_dev_complete$out_psci))

# 表观性能（20 个插补平均；未收缩的合并系数）
beta_primary <- pooled_beta(dev_imputed, formula_primary)
beta_base <- pooled_beta(dev_imputed, formula_base)
apparent <- map(dev_imputed, \(d) metrics_binary(d$out_psci, linear_predictor(d, beta_primary), with_se = TRUE)) |>
  list_rbind() |>
  summarise(across(everything(), mean))

# 缺失情况（分析集，按 9 个预测因子）
missingness <- data_analysis |>
  summarise(across(all_of(predictors_primary), \(x) sum(is.na(x)))) |>
  pivot_longer(everything(), names_to = "variable", values_to = "n_missing") |>
  mutate(pct_missing = 100 * n_missing / nrow(data_analysis))

write_rds(
  list(dev_imputed = dev_imputed, ext_imputed = ext_imputed, ext_imputed_blind = ext_imputed_blind,
       pooled_primary = pooled_primary, pooled_base = pooled_base, complete_case = complete_case,
       beta_primary = beta_primary, beta_base = beta_base, apparent = apparent,
       missingness = missingness),
  "results/model_primary.rds"
)
