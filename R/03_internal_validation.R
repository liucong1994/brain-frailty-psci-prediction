# 内部验证：bootstrap 乐观校正与均匀收缩 -----------------------------------------
# 每次重抽样在 bootstrap 样本内重新插补 -> 拟合 -> 评估（Harrell 乐观校正，插补置于流程内部）

library(tidyverse)
library(parallel)
source("R/utils_model.R")

n_boot <- as.integer(Sys.getenv("N_BOOT", "500"))
cores <- as.integer(Sys.getenv("N_CORES", "7"))

data_dev <- read_rds("results/data_neat.rds")$analysis |> filter(development == 1)
model_primary <- read_rds("results/model_primary.rds")
dev_imputed <- model_primary$dev_imputed

mean_metrics <- \(data_list, beta) {
  map(data_list, \(d) metrics_binary(d$out_psci, linear_predictor(d, beta))) |>
    list_rbind() |>
    summarise(across(everything(), mean))
}

one_replicate <- function(b) {
  set.seed(10000 + b)
  data_boot <- slice_sample(data_dev, prop = 1, replace = TRUE)
  imp_boot <- impute_cohort(data_boot, m = 5, maxit = 5, seed = 10000 + b)
  boot_list <- completed_list(imp_boot, data_boot)
  beta_boot <- pooled_beta(boot_list, formula_primary)
  bind_cols(
    rename_with(mean_metrics(boot_list, beta_boot), \(x) str_c("apparent_", x)),
    rename_with(mean_metrics(dev_imputed, beta_boot), \(x) str_c("test_", x))
  ) |>
    mutate(replicate = b)
}

replicates <- mclapply(seq_len(n_boot), possibly(one_replicate, otherwise = NULL), mc.cores = cores) |>
  compact() |>
  list_rbind()

# 乐观度 = 平均（bootstrap 样本表观 - 原始样本检验）
optimism <- replicates |>
  summarise(across(starts_with("apparent_"), mean), across(starts_with("test_"), mean)) |>
  pivot_longer(everything(), names_to = c(".value", "measure"), names_pattern = "(apparent|test)_(.*)") |>
  mutate(optimism = apparent - test)

apparent_model <- model_primary$apparent
corrected <- optimism |>
  filter(measure %in% c("auc", "brier")) |>
  mutate(apparent_full = c(apparent_model$auc, apparent_model$brier),
         corrected = apparent_full - optimism)

# 均匀收缩因子 = bootstrap 校准斜率均值；收缩系数 + 截距重校准（开发集平均预测 = 观测发生率）
shrinkage <- mean(replicates$test_cal_slope)
beta_primary <- model_primary$beta_primary
beta_shrunk <- beta_primary
beta_shrunk[names(beta_shrunk) != "(Intercept)"] <- shrinkage * beta_primary[names(beta_primary) != "(Intercept)"]

intercepts <- map_dbl(dev_imputed, \(d) {
  lp_no_intercept <- linear_predictor(d, replace(beta_shrunk, "(Intercept)", 0))
  coef(glm(out_psci ~ offset(lp_no_intercept), family = binomial, data = d))[["(Intercept)"]]
})
beta_shrunk[["(Intercept)"]] <- mean(intercepts)

final_apparent <- map(dev_imputed, \(d) metrics_binary(d$out_psci, linear_predictor(d, beta_shrunk), with_se = TRUE)) |>
  list_rbind() |>
  summarise(across(everything(), mean))

write_rds(
  list(replicates = replicates, n_success = nrow(replicates), optimism = optimism, corrected = corrected,
       shrinkage = shrinkage, shrinkage_quantiles = quantile(replicates$test_cal_slope, c(0.025, 0.5, 0.975)),
       beta_shrunk = beta_shrunk, final_apparent = final_apparent),
  "results/internal_validation.rds"
)
