# 敏感性与稳健性分析（开发集；报告 BFS 效应与表观判别）-------------------------------------------
# 每个情景独立插补（m = 10），模型均为 9 因子 logistic（结局按情景替换）

library(tidyverse)
source("R/utils_model.R")

neat <- read_rds("results/data_neat.rds")
data_eligible <- neat$eligible
data_dev <- neat$analysis |> filter(development == 1)

# IPW：以全部 1569 例入组前患者为目标人群，建模“进入分析集”的概率（不含任何结局信息）------------
data_selection <- data_eligible |>
  mutate(
    mri_scored = as.numeric(modality == 1),
    across(c(edu, nihss, pre_cfs, los, disch_mrs), \(x) is.na(x), .names = "{.col}_missing"),
    across(c(edu, nihss, pre_cfs, los, disch_mrs), \(x) replace_na(x, median(x, na.rm = TRUE))),
    in_analysis = as.numeric(included == 1 & !is.na(out_psci))
  )
selection_model <- glm(
  in_analysis ~ age + sex_female + edu + nihss + pre_cfs + los + disch_mrs + mri_scored + center +
    edu_missing + nihss_missing + pre_cfs_missing,
  family = binomial, data = data_selection
)
weights_ipw <- data_selection |>
  mutate(weight = 1 / predict(selection_model, type = "response")) |>
  filter(in_analysis == 1) |>
  mutate(weight = pmin(weight, quantile(weight, 0.99))) |>
  select(id, weight)

# 死亡者（3 个月内死亡、无 MoCA）按最差结局并入开发集
data_death <- data_eligible |>
  filter(included == 0, out_death == 1, development == 1) |>
  mutate(out_psci = 1)

# 情景定义 --------------------------------------------------------------------------------------
formula_center <- reformulate(c(predictors_primary, "center"), response = "out_psci")
data_bfs_72h <- data_dev |> mutate(bfs = if_else(mri_within72 == 1, bfs, NA_real_))

scenarios <- tribble(
  ~label, ~data, ~outcome, ~formula,
  "Primary analysis", data_dev, "out_psci", formula_primary,
  "Outcome: Lu education-stratified cut-offs", data_dev, "out_psci_lu", formula_primary,
  "Outcome: unadjusted MoCA <26", data_dev, "out_psci_unedu", formula_primary,
  "Excluding possible pre-stroke cognitive decline", filter(data_dev, pre_cog_decline == 0 | is.na(pre_cog_decline)), "out_psci", formula_primary,
  "Excluding new cognition-affecting disease", filter(data_dev, out_new_disease == 0), "out_psci", formula_primary,
  "Excluding in-hospital complications", filter(data_dev, comp_any == 0), "out_psci", formula_primary,
  "Excluding assessments with valid-code 2", filter(data_dev, out_valid == 1), "out_psci", formula_primary,
  "Restricted to 76-104 day window", filter(data_dev, out_window == 1), "out_psci", formula_primary,
  "Excluding BFS raters not blinded to outcome", filter(data_dev, img_blind == 1), "out_psci", formula_primary,
  "BFS from MRI within 72 h only", data_bfs_72h, "out_psci", formula_primary,
  "Centre as fixed effect", data_dev, "out_psci", formula_center,
  "Death within 3 months as unfavourable outcome", bind_rows(data_dev, data_death), "out_psci", formula_primary
)

run_scenario <- function(data, outcome, formula, seed) {
  data <- mutate(data, out_psci = .data[[outcome]]) |> filter(!is.na(out_psci))
  data_list <- completed_list(impute_cohort(data, m = 10, maxit = 10, seed = seed), data)
  bfs_effect <- pool_logistic(data_list, formula) |> filter(term == "bfs")
  auc <- mean(map_dbl(data_list, \(d) {
    unname(Hmisc::somers2(predict(glm(formula, family = binomial, data = d), type = "response"), d$out_psci)["C"])
  }))
  tibble(n = nrow(data), events = sum(data$out_psci), auc = auc) |> bind_cols(select(bfs_effect, -term))
}

sensitivity <- scenarios |>
  mutate(seed = 8000 + row_number(),
         result = pmap(list(data, outcome, formula, seed), run_scenario)) |>
  select(label, result) |>
  unnest(result)

# 完整病例（不插补）-----------------------------------------------------------------------------
data_complete <- data_dev |> filter(if_all(all_of(c("out_psci", predictors_primary)), \(x) !is.na(x)))
fit_complete <- glm(formula_primary, family = binomial, data = data_complete)
complete_case_row <- broom::tidy(fit_complete, conf.int = TRUE, exponentiate = TRUE) |>
  filter(term == "bfs") |>
  transmute(label = "Complete-case analysis", n = nrow(data_complete), events = sum(data_complete$out_psci),
            auc = unname(Hmisc::somers2(fitted(fit_complete), data_complete$out_psci)["C"]),
            estimate = log(estimate), std_error = std.error, p_value = p.value,
            odds_ratio = exp(estimate), or_low = conf.low, or_high = conf.high)

# IPW：开发集内带权拟合（quasibinomial，模型 SE；权重估计的不确定性未计入）-------------------------
data_ipw <- data_dev |> left_join(weights_ipw, by = join_by(id), relationship = "one-to-one")
ipw_list <- completed_list(impute_cohort(data_ipw, m = 10, maxit = 10, seed = 8100), data_ipw)
ipw_fits <- map(ipw_list, \(d) glm(formula_primary, family = quasibinomial, weights = weight, data = d))
ipw_row <- summary(pool(as.mira(ipw_fits)), conf.int = TRUE) |>
  as_tibble() |>
  filter(term == "bfs") |>
  transmute(label = "Inverse-probability weighting for follow-up", n = nrow(data_ipw), events = sum(data_ipw$out_psci),
            auc = mean(map2_dbl(ipw_fits, ipw_list, \(f, d) unname(Hmisc::somers2(fitted(f), d$out_psci)["C"]))),
            estimate, std_error = std.error, p_value = p.value,
            odds_ratio = exp(estimate), or_low = exp(`2.5 %`), or_high = exp(`97.5 %`))

sensitivity_all <- bind_rows(sensitivity, complete_case_row, ipw_row)

# 随访者 vs 失访者的标准化差异（入组前患者，方案 6.4）------------------------------------------------------
std_diff <- function(x, g) {
  m1 <- mean(x[g == 1], na.rm = TRUE); m0 <- mean(x[g == 0], na.rm = TRUE)
  (m1 - m0) / sqrt((var(x[g == 1], na.rm = TRUE) + var(x[g == 0], na.rm = TRUE)) / 2)
}
follow_up_balance <- data_eligible |>
  mutate(followed = as.numeric(included == 1 & !is.na(out_psci))) |>
  summarise(across(c(age, sex_female, edu, nihss, pre_cfs, los, disch_mrs), \(x) std_diff(x, followed))) |>
  pivot_longer(everything(), names_to = "variable", values_to = "standardized_difference")

write_rds(
  list(sensitivity = sensitivity_all, follow_up_balance = follow_up_balance,
       selection_weights = summary(weights_ipw$weight), n_death_added = nrow(data_death)),
  "results/sensitivity.rds"
)
