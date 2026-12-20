# 共用工具：预测因子、插补、合并、性能指标 -------------------------------------
# 各分析脚本通过 source("R/utils_model.R") 加载；此处只放跨脚本稳定、重复使用的工具

library(tidyverse)
library(mice)

# 预测因子与公式 --------------------------------------------------------------
predictors_primary <- c("age", "edu", "nihss", "cortical", "bfs", "log2_sii", "pni", "pre_cfs", "dysph")
predictors_base <- setdiff(predictors_primary, "bfs")
formula_primary <- reformulate(predictors_primary, response = "out_psci")
formula_base <- reformulate(predictors_base, response = "out_psci")

labels_predictors <- c(
  age = "Age, per year",
  edu = "Education, per year",
  nihss = "Admission NIHSS, per point",
  cortical = "Cortical involvement",
  bfs = "Brain frailty score, per point",
  log2_sii = "SII, per doubling",
  pni = "PNI, per point",
  pre_cfs = "Pre-stroke CFS, per point",
  dysph = "Dysphagia (Kubota grade ≥3)"
)

# 插补模型：统一的精简规格（预测因子 + 结局 + 中心 + 与缺失相关的辅助变量）
# 不含任何 T0 之后产生的变量（住院并发症、住院天数、出院 mRS）
vars_binary <- c("out_psci", "sex_female", "cortical", "dysph", "htn", "dm", "af",
                 "lm_dysph", "lm_rehab", "lm_comp", "imp_exec", "imp_lang", "imp_attn", "imp_mem")
vars_imputation <- c(
  "out_psci", "center", "sex_female", "age", "edu", "nihss", "nihss24", "cortical",
  "bfs", "ctbfs", "log2_sii", "pni", "alb", "pre_cfs", "pre_mrs", "dysph", "kubota",
  "htn", "dm", "af"
)

# 多重插补 --------------------------------------------------------------------
impute_cohort <- function(data, vars_extra = character(), m = 20, maxit = 10, seed,
                          use_outcome = TRUE, use_center = TRUE) {
  vars <- c(vars_imputation, vars_extra)
  if (!use_center) vars <- setdiff(vars, "center")

  data_in <- data |>
    select(all_of(vars)) |>
    mutate(
      across(any_of(vars_binary), \(x) factor(x, levels = 0:1)),
      across(any_of("center"), droplevels)
    )

  predictor_matrix <- make.predictorMatrix(data_in)
  if (!use_outcome) predictor_matrix[, "out_psci"] <- 0

  mice(data_in, m = m, maxit = maxit, predictorMatrix = predictor_matrix,
       seed = seed, printFlag = FALSE)
}

# 取出 m 个完整数据集；未参与插补的原始列原样保留
completed_list <- function(imp, data) {
  map(seq_len(imp$m), \(i) {
    imputed <- complete(imp, i) |>
      mutate(across(any_of(vars_binary), \(x) as.numeric(as.character(x))))
    bind_cols(select(data, -any_of(names(imputed))), imputed)
  })
}

# 在各插补数据集上拟合 logistic 模型，并按 Rubin 规则合并
pool_logistic <- function(data_list, formula) {
  fits <- map(data_list, \(d) glm(formula, family = binomial, data = d))
  pooled <- summary(pool(as.mira(fits)), conf.int = TRUE)
  as_tibble(pooled) |>
    transmute(
      term, estimate, std_error = std.error, p_value = p.value,
      odds_ratio = exp(estimate), or_low = exp(`2.5 %`), or_high = exp(`97.5 %`)
    )
}

# 合并 m 个估计值（Rubin 规则，Barnard-Rubin 自由度）
pool_estimate <- function(estimate, std_error, n) {
  pooled <- pool.scalar(Q = estimate, U = std_error^2, n = n)
  half <- qt(0.975, df = pooled$df) * sqrt(pooled$t)
  tibble(estimate = pooled$qbar, std_error = sqrt(pooled$t),
         conf_low = pooled$qbar - half, conf_high = pooled$qbar + half)
}

# 线性预测值：beta 为含 "(Intercept)" 的命名系数向量
linear_predictor <- function(data, beta) {
  terms <- setdiff(names(beta), "(Intercept)")
  drop(beta[["(Intercept)"]] + as.matrix(data[terms]) %*% beta[terms])
}

pooled_beta <- function(data_list, formula) {
  coefs <- map(data_list, \(d) coef(glm(formula, family = binomial, data = d)))
  reduce(coefs, `+`) / length(coefs)
}

# 性能指标 --------------------------------------------------------------------
# 判别（C 统计量）、Brier、校准斜率与截距（calibration-in-the-large）
metrics_binary <- function(y, lp, with_se = FALSE) {
  fit_slope <- glm(y ~ lp, family = binomial)
  fit_citl <- glm(y ~ offset(lp), family = binomial)
  out <- tibble(
    auc = unname(Hmisc::somers2(lp, y)["C"]),
    brier = mean((plogis(lp) - y)^2),
    cal_slope = coef(fit_slope)[["lp"]],
    cal_intercept = coef(fit_citl)[["(Intercept)"]]
  )
  if (!with_se) return(out)
  out |>
    mutate(
      cal_slope_se = sqrt(diag(vcov(fit_slope)))[["lp"]],
      cal_intercept_se = sqrt(diag(vcov(fit_citl)))[["(Intercept)"]],
      ici = unname(rms::val.prob(plogis(lp), y, pl = FALSE)["Eavg"])
    )
}

# DeLong 方差的 AUC 标准误
auc_with_se <- function(y, lp) {
  roc_fit <- pROC::roc(y, lp, levels = c(0, 1), direction = "<", quiet = TRUE)
  if (as.numeric(roc_fit$auc) >= 1) return(tibble(auc = 1, auc_se = 0))
  ci <- pROC::ci.auc(roc_fit, method = "delong")
  bounds <- pmin(pmax(as.numeric(ci[c(1, 3)]), 0), 1)
  tibble(auc = as.numeric(ci[2]), auc_se = (bounds[2] - bounds[1]) / (2 * qnorm(0.975)))
}

# 锁定模型在 m 个插补验证集上的合并性能
validate_locked <- function(data_list, beta) {
  per_imputation <- map(data_list, \(d) {
    lp <- linear_predictor(d, beta)
    bind_cols(metrics_binary(d$out_psci, lp, with_se = TRUE), select(auc_with_se(d$out_psci, lp), auc_se))
  }) |>
    list_rbind()
  n <- nrow(data_list[[1]])
  tibble(
    measure = c("auc", "cal_slope", "cal_intercept"),
    se_col = c("auc_se", "cal_slope_se", "cal_intercept_se")
  ) |>
    mutate(pooled = map2(measure, se_col, \(m, s) pool_estimate(per_imputation[[m]], per_imputation[[s]], n))) |>
    select(-se_col) |>
    unnest(pooled) |>
    bind_rows(tibble(measure = c("brier", "ici"),
                     estimate = c(mean(per_imputation$brier), mean(per_imputation$ici))))
}

# 两模型比较：IDI 与连续 NRI（Hmisc::improveProb，x1 为旧模型、x2 为新模型）
reclassification <- function(y, p_old, p_new) {
  fit <- Hmisc::improveProb(p_old, p_new, y)
  tibble(idi = fit$idi, nri = fit$nri)
}

# 决策曲线净获益（dcurves），在 m 个插补上平均
net_benefit_curves <- function(data_list, prediction_cols, thresholds) {
  map(data_list, \(d) {
    dcurves::dca(reformulate(prediction_cols, response = "out_psci"), data = d,
                 thresholds = thresholds) |>
      as_tibble() |>
      select(variable, threshold, net_benefit)
  }) |>
    list_rbind() |>
    summarise(net_benefit = mean(net_benefit), .by = c(variable, threshold))
}

# 患者水平 bootstrap：同一重抽样索引用于全部插补数据集 ---------------------------------
bootstrap_patients <- function(data_list, statistic, n_boot = 500, n_imputations = 5, seed = 1) {
  set.seed(seed)
  data_list <- data_list[seq_len(n_imputations)]
  n <- nrow(data_list[[1]])
  map(seq_len(n_boot), \(b) {
    idx <- sample.int(n, replace = TRUE)
    statistic(map(data_list, \(d) d[idx, ]))
  }) |>
    list_rbind()
}

# 百分位法 95% CI（长格式）
percentile_ci <- function(boot) {
  boot |>
    pivot_longer(everything(), names_to = "measure", values_to = "value") |>
    summarise(conf_low = quantile(value, 0.025, na.rm = TRUE),
              conf_high = quantile(value, 0.975, na.rm = TRUE), .by = measure)
}

# K 折交叉验证的 out-of-fold 预测风险（fold_id 在各插补数据集间共用）------------------------------
out_of_fold_risk <- function(d, formula, fold_id) {
  risk <- numeric(nrow(d))
  for (k in sort(unique(fold_id))) {
    fit <- glm(formula, family = binomial, data = d[fold_id != k, ])
    risk[fold_id == k] <- predict(fit, newdata = d[fold_id == k, ], type = "response")
  }
  risk
}

# 多参数检验统计量（Wald χ² 或似然比 LRT）的 Rubin D2 合并 --------------------------------
pool_test_d2 <- function(statistic, k) {
  m <- length(statistic)
  r <- (1 + 1 / m) * var(sqrt(statistic))
  d2 <- (mean(statistic) / k - (m + 1) / (m - 1) * r) / (1 + r)
  df2 <- k^(-3 / m) * (m - 1) * (1 + 1 / r)^2
  tibble(statistic_mean = mean(statistic), d2 = d2, df_denominator = df2,
         p_value = pf(d2, k, df2, lower.tail = FALSE))
}
