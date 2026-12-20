# 认知域受损（探索性）：分域模型、严格多域受损、域间预测谱比较 -------------------------
# 分析集：30 项 MoCA 条目齐全者；域界值沿用方案暂定值（执行/视空间 ≤2、语言 ≤3、注意 ≤3、记忆 ≤1）

library(tidyverse)
source("R/utils_model.R")

data_domain <- read_rds("results/data_neat.rds")$analysis |> filter(!is.na(imp_exec))

outcomes_domain <- c(
  imp_exec = "Executive/visuospatial", imp_lang = "Language", imp_attn = "Attention",
  imp_mem = "Memory", out_strict = "Strict multi-domain impairment"
)
domain_cols <- names(outcomes_domain)[1:4]

imp_domain <- impute_cohort(data_domain, vars_extra = domain_cols, m = 20, maxit = 10, seed = 6001)
domain_imputed <- completed_list(imp_domain, data_domain) |>
  map(\(d) mutate(d, out_strict = as.numeric(out_strict)))

# 1. 各结局的 9 因子 logistic 模型：合并 OR 与 5 折交叉验证 AUC --------------------------------
set.seed(6002)
fold_id <- sample(rep(1:5, length.out = nrow(data_domain)))

domain_effects <- imap(outcomes_domain, \(label, outcome) {
  pool_logistic(domain_imputed, reformulate(predictors_primary, response = outcome)) |>
    mutate(outcome = outcome, outcome_label = label)
}) |>
  list_rbind()

risk_oof <- map(names(outcomes_domain) |> set_names(), \(outcome) map(domain_imputed, \(d) out_of_fold_risk(d, reformulate(predictors_primary, response = outcome), fold_id)))

domain_performance <- imap(outcomes_domain, \(label, outcome) {
  y <- data_domain[[outcome]]
  tibble(
    outcome = outcome, outcome_label = label, n = length(y), events = sum(y), prevalence = mean(y),
    auc_oof = mean(map_dbl(risk_oof[[outcome]], \(p) unname(Hmisc::somers2(p, y)["C"]))),
    brier_oof = mean(map_dbl(risk_oof[[outcome]], \(p) mean((p - y)^2)))
  )
}) |>
  list_rbind()

# 2. 域间 AUC 差值：同一患者重抽样的配对 bootstrap（out-of-fold 风险）-----------------------------
set.seed(6003)
auc_cols <- c(domain_cols, "out_strict")
auc_boot <- map(seq_len(500), \(b) {
  idx <- sample.int(nrow(data_domain), replace = TRUE)
  map_dbl(auc_cols, \(outcome) {
    mean(map_dbl(risk_oof[[outcome]][1:5], \(p) unname(Hmisc::somers2(p[idx], data_domain[[outcome]][idx])["C"])))
  }) |>
    set_names(auc_cols) |>
    as_tibble_row()
}) |>
  list_rbind()

auc_ci <- percentile_ci(auc_boot) |>
  left_join(select(domain_performance, measure = outcome, auc_oof), by = "measure")

auc_pairwise <- combn(domain_cols, 2, simplify = FALSE) |>
  map(\(pair) {
    diff <- auc_boot[[pair[1]]] - auc_boot[[pair[2]]]
    tibble(domain_a = pair[1], domain_b = pair[2],
           difference = domain_performance$auc_oof[match(pair[1], domain_performance$outcome)] -
             domain_performance$auc_oof[match(pair[2], domain_performance$outcome)],
           conf_low = quantile(diff, 0.025), conf_high = quantile(diff, 0.975),
           p_value = 2 * min(mean(diff <= 0), mean(diff >= 0)))
  }) |>
  list_rbind() |>
  mutate(p_fdr = p.adjust(p_value, method = "BH"))

# 3. 预测因子 x 认知域交互：堆叠数据 + 聚类稳健方差，Wald 检验（3 df），Rubin D2 合并 -------------
stack_domains <- function(d) {
  map(domain_cols, \(outcome) mutate(d, domain = outcome, y = .data[[outcome]])) |>
    list_rbind() |>
    mutate(domain = factor(domain, levels = domain_cols), patient = rep(seq_len(nrow(d)), times = length(domain_cols)))
}

interaction_wald <- function(stacked, predictor) {
  fit <- glm(reformulate(c("domain", predictors_primary, str_c(predictor, ":domain")), response = "y"),
             family = binomial, data = stacked)
  terms <- str_subset(names(coef(fit)), str_c("^domain\\w+:", predictor, "$"))
  vcov_robust <- sandwich::vcovCL(fit, cluster = stacked$patient, type = "HC1")
  drop(t(coef(fit)[terms]) %*% solve(vcov_robust[terms, terms]) %*% coef(fit)[terms])
}

stacked_list <- map(domain_imputed, stack_domains)
domain_interaction <- tibble(predictor = predictors_primary) |>
  mutate(wald = map(predictor, \(p) pool_test_d2(map_dbl(stacked_list, \(s) interaction_wald(s, p)), k = 3))) |>
  unnest(wald) |>
  mutate(p_fdr = p.adjust(p_value, method = "BH"))

# 4. 描述：各域受损率、受损域数分布、与 PSCI 的重叠 -------------------------------------------
domain_description <- list(
  n = nrow(data_domain), n_psci = sum(data_domain$out_psci),
  n_domains_distribution = count(data_domain, n_domains_impaired),
  strict_by_psci = count(data_domain, out_psci, out_strict),
  any_domain_in_psci = mean(data_domain$n_domains_impaired[data_domain$out_psci == 1] >= 1),
  any_domain_in_non_psci = mean(data_domain$n_domains_impaired[data_domain$out_psci == 0] >= 1)
)

write_rds(
  list(domain_effects = domain_effects, domain_performance = domain_performance, auc_ci = auc_ci,
       auc_pairwise = auc_pairwise, domain_interaction = domain_interaction,
       domain_description = domain_description),
  "results/domains.rds"
)
