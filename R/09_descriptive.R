# 描述性统计：Table 1、受试者流程、可行性闸门、缺失情况 -----------------------------------------
# 表格以结构化数据框保存，Word/Excel 由 11_tables.R 从同一来源生成

library(tidyverse)
library(readxl)
library(tableone)
source("R/utils_model.R")

neat <- read_rds("results/data_neat.rds")
data_eligible <- neat$eligible
data_analysis <- neat$analysis

# 1. 受试者流程：筛查日志主排除原因 ------------------------------------------------------------
screening_log <- read_excel("input/PSCI_数据_.xlsx", sheet = "筛选日志", guess_max = 5000)
exclusion_reason_labels <- c(
  `2` = "Ischaemic stroke not confirmed by imaging", `3` = "Onset-to-admission interval >7 days",
  `4` = "No baseline assessment within 72 h", `5` = "No valid 3-month MoCA (lost or refused)",
  `6` = "Pre-stroke dementia", `7` = "Pre-stroke mRS ≥2",
  `8` = "Severe psychiatric disorder, substance dependence or cognition-affecting drugs",
  `10` = "MoCA could not be validly administered", `11` = "Death before 3-month assessment"
)
# 受试者流程：筛选日志中未进入宽表者为筛查排除；进入宽表但未纳入者为随访期排除
screening_log_ids <- screening_log |> filter(SCR_INCL == 0) |> pull(SCR_ID)
excluded_screening <- screening_log |>
  filter(SCR_INCL == 0, !SCR_ID %in% data_eligible$id) |>
  count(reason_code = as.character(SCR_EXREASON), name = "n") |>
  mutate(reason = exclusion_reason_labels[reason_code])

flow_exclusions <- screening_log |>
  filter(SCR_INCL == 0) |>
  count(reason_code = as.character(SCR_EXREASON), name = "n") |>
  mutate(reason = exclusion_reason_labels[reason_code])

follow_up_detail <- read_excel("input/PSCI_数据_.xlsx", sheet = "主分析宽表", guess_max = 5000) |>
  filter(SCR_INCL == 0) |>
  count(FU_STATUS, SCR_EXNOTE)

flow_counts <- tibble(
  screened = nrow(screening_log),
  eligible_after_screening = nrow(data_eligible),
  included = sum(data_eligible$included == 1),
  analysis = nrow(data_analysis),
  development = sum(data_analysis$development == 1),
  external = sum(data_analysis$development == 0)
)

# 2. Table 1：按 3 个月 PSCI 分组（全分析集）与按开发/外部验证分组 ---------------------------------
table1_variables <- tribble(
  ~variable, ~label, ~type,
  "age", "Age, years", "mean",
  "sex_female", "Female sex", "binary",
  "edu", "Education, years", "median",
  "htn", "Hypertension", "binary",
  "dm", "Diabetes mellitus", "binary",
  "af", "Atrial fibrillation", "binary",
  "dlp", "Dyslipidaemia", "binary",
  "prior_stroke", "Previous stroke", "binary",
  "pre_cfs", "Pre-stroke CFS, score", "median",
  "nihss", "Admission NIHSS, score", "median",
  "ivt", "Intravenous thrombolysis", "binary",
  "evt", "Endovascular thrombectomy", "binary",
  "cortical", "Cortical involvement", "binary",
  "dysph", "Dysphagia (Kubota grade ≥3)", "binary",
  "sii", "SII, ×10⁹/L", "median",
  "pni", "PNI", "mean",
  "bfs", "MRI brain frailty score, 0–10", "median",
  "ctbfs", "CT brain frailty score, 0–4", "median",
  "los", "Length of stay, days", "median",
  "disch_mrs", "Discharge mRS, score", "median"
)

build_table1 <- function(data, strata, strata_labels, exclude = character()) {
  table1_variables <- filter(table1_variables, !variable %in% exclude)
  vars <- table1_variables$variable
  data_labelled <- data |>
    mutate(stratum = factor(.data[[strata]], levels = names(strata_labels), labels = strata_labels),
           across(all_of(filter(table1_variables, type == "binary")$variable),
                  \(x) factor(x, levels = 0:1, labels = c("No", "Yes")))) |>
    select(stratum, all_of(vars)) |>
    rename(!!!set_names(vars, table1_variables$label))

  labels <- table1_variables$label
  tab <- CreateTableOne(vars = labels, strata = "stratum", data = data_labelled,
                        factorVars = filter(table1_variables, type == "binary")$label, addOverall = TRUE)
  printed <- print(tab, nonnormal = filter(table1_variables, type == "median")$label, smd = TRUE,
                   missing = TRUE, printToggle = FALSE, noSpaces = TRUE, test = TRUE)
  as_tibble(printed, rownames = "Characteristic") |>
    mutate(Characteristic = str_remove(Characteristic, " = Yes"))
}

data_table1 <- data_analysis |>
  mutate(outcome_group = out_psci, cohort_group = development)

table1_psci <- build_table1(data_table1, "outcome_group", c(`0` = "No PSCI", `1` = "PSCI"))
table1_cohort <- build_table1(data_table1, "cohort_group", c(`1` = "Development (centres A–C)", `0` = "External (centre D)"))

# 3. 可行性闸门（方案 8.3）——按数据实际计算 -----------------------------------------------------------
# 未做 MRI 者在 MRI 时间变量中为缺失，分母取全部纳入者
data_included <- filter(data_eligible, included == 1)

gates <- tribble(
  ~gate, ~metric, ~value, ~threshold,
  "G1", "3-month MoCA completion among eligible survivors, %",
  100 * flow_counts$included / (flow_counts$eligible_after_screening - sum(data_eligible$out_death == 1, na.rm = TRUE)), "≥70% or ≥180 development events",
  "G1", "Development-set PSCI events, n", sum(data_analysis$out_psci[data_analysis$development == 1]), "≥180",
  "G1", "Item-level MoCA completeness, %", 100 * mean(!is.na(data_analysis$imp_exec)), "≥90%",
  "G2", "MRI within 72 h, % of included", 100 * mean(coalesce(data_included$mri_within72, 0) == 1), "≥70% (40–70%: T0 moved to day 7)",
  "G2", "MRI within 7 days, % of included", 100 * mean(coalesce(data_included$mri_within7d, 0) == 1), "≥70%",
  "G2", "MRI-BFS scored, % of included", 100 * mean(data_included$modality == 1), "—",
  "G2", "CT-only, % of included", 100 * mean(data_included$modality == 2), "—",
  "G3", "Landmark record (day 7–17), % of analysis set", 100 * mean(data_analysis$lm_cohort), "≥70% (50–70%: exploratory)",
  "G4", "Pre-stroke CFS available, %", 100 * mean(!is.na(data_analysis$pre_cfs)), "≥70%",
  "G4", "Swallowing test available, %", 100 * mean(!is.na(data_analysis$dysph)), "≥80%",
  "G4", "SII available, %", 100 * mean(!is.na(data_analysis$log2_sii)), "≥80%",
  "G4", "PNI available, %", 100 * mean(!is.na(data_analysis$pni)), "≥80%",
  "G4", "Education available, %", 100 * mean(!is.na(data_analysis$edu)), "≥80%"
)

# 4. 影像可评分与否的基线差异（选择偏倚评估）-------------------------------------------------------------
table_imaging <- build_table1(
  data_analysis |> filter(modality %in% c(1, 2)) |> mutate(imaging_group = as.numeric(modality == 1)),
  "imaging_group", c(`1` = "MRI-BFS scored", `0` = "CT only"), exclude = c("bfs", "ctbfs")
)

# 5. 结局基本描述 ----------------------------------------------------------------------------------------
outcome_description <- data_analysis |>
  summarise(
    n = n(), psci = sum(out_psci), psci_pct = 100 * mean(out_psci),
    moca_median = median(moca_adj, na.rm = TRUE),
    moca_q1 = quantile(moca_adj, 0.25, na.rm = TRUE), moca_q3 = quantile(moca_adj, 0.75, na.rm = TRUE),
    out_day_median = median(out_day), out_day_q1 = quantile(out_day, 0.25), out_day_q3 = quantile(out_day, 0.75),
    outside_window = sum(out_window == 0), .by = development
  )

outcome_by_center <- data_analysis |>
  summarise(n = n(), psci = sum(out_psci), psci_pct = 100 * mean(out_psci), .by = center) |>
  arrange(center)

write_rds(
  list(flow_counts = flow_counts, flow_exclusions = flow_exclusions,
       excluded_screening = excluded_screening,
       follow_up_detail = follow_up_detail,
       table1_psci = table1_psci, table1_cohort = table1_cohort, table_imaging = table_imaging,
       gates = gates, outcome_description = outcome_description, outcome_by_center = outcome_by_center),
  "results/descriptive.rds"
)
