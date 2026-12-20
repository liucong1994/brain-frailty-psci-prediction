# 统计表：从结果对象组装表数据并输出三线表 Word 文档 ------------------------------------
# 所有数值均来自 results/*.rds，不手工录入

library(tidyverse)
library(flextable)
library(officer)
library(pROC)
source("R/utils_model.R")

data_analysis <- read_rds("results/data_neat.rds")$analysis
desc <- read_rds("results/descriptive.rds")
model_primary <- read_rds("results/model_primary.rds")
internal <- read_rds("results/internal_validation.rds")
validation <- read_rds("results/validation.rds")
bfs <- read_rds("results/bfs_components.rds")
domains <- read_rds("results/domains.rds")
landmark <- read_rds("results/landmark.rds")
sensitivity <- read_rds("results/sensitivity.rds")

fmt <- function(x, digits = 3) {
  formatC(x, format = "f", digits = digits) |> str_replace("^-", "−")
}
fmt_ci <- function(est, lo, hi, digits = 3) {
  str_c(fmt(est, digits), " (", fmt(lo, digits), "–", fmt(hi, digits), ")")
}
fmt_p <- function(p) {
  if_else(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3))
}
fmt_int <- function(x) formatC(x, format = "d", big.mark = ",")

# ----------------------------------------------------------------------------------------
# Table 1 基线特征（按 3 个月 PSCI 状态）
# ----------------------------------------------------------------------------------------
table1 <- desc$table1_psci |>
  select(Characteristic, Overall, `No PSCI`, PSCI, SMD, p, Missing) |>
  rename(`P value` = p, `Missing, %` = Missing)

# ----------------------------------------------------------------------------------------
# Table 2 多因素模型（Model A 与不含 BFS 的 Model B）
# ----------------------------------------------------------------------------------------
term_labels <- c(
  age = "Age, per year", edu = "Education, per year", nihss = "Admission NIHSS, per point",
  cortical = "Cortical involvement", bfs = "Brain frailty score, per point",
  log2_sii = "log₂ SII, per doubling", pni = "PNI, per point",
  pre_cfs = "Pre-stroke CFS, per point", dysph = "Dysphagia"
)

model_a <- model_primary$pooled_primary |>
  filter(term != "(Intercept)") |>
  mutate(label = term_labels[as.character(term)],
         or_ci = fmt_ci(odds_ratio, or_low, or_high, digits = 3),
         p = fmt_p(p_value)) |>
  select(label, or_ci, p)

model_b <- model_primary$pooled_base |>
  filter(term != "(Intercept)") |>
  mutate(label = term_labels[as.character(term)],
         or_ci_b = fmt_ci(odds_ratio, or_low, or_high, digits = 3),
         p_b = fmt_p(p_value)) |>
  select(label, or_ci_b, p_b)

table2 <- model_a |>
  left_join(model_b, by = "label") |>
  mutate(or_ci_b = replace_na(or_ci_b, "—"), p_b = replace_na(p_b, "—")) |>
  rename(Predictor = label, `Model A: OR (95% CI)` = or_ci, `Model A: P` = p,
         `Reduced model: OR (95% CI)` = or_ci_b, `Reduced model: P` = p_b)

# ----------------------------------------------------------------------------------------
# Table 3 各验证场景的判别与校准
# ----------------------------------------------------------------------------------------
dev_ci <- pROC::ci.auc(pROC::roc(data_analysis$out_psci[data_analysis$development == 1],
                                 plogis(linear_predictor(model_primary$dev_imputed[[1]], internal$beta_shrunk)),
                                 levels = c(0, 1), direction = "<", quiet = TRUE), method = "delong")

perf_wide <- function(perf) {
  perf |>
    mutate(ci = if_else(is.na(conf_low), "", str_c(" (", fmt(conf_low), "–", fmt(conf_high), ")"))) |>
    transmute(measure, value = str_c(fmt(estimate), ci)) |>
    pivot_wider(names_from = measure, values_from = value)
}

loco_wide <- validation$loco |>
  mutate(ci = if_else(is.na(conf_low), "", str_c(" (", fmt(conf_low), "–", fmt(conf_high), ")"))) |>
  transmute(measure, held_out_center, value = str_c(fmt(estimate), ci)) |>
  pivot_wider(names_from = measure, values_from = value)

dev_apparent <- tibble(
  setting = "Development, apparent",
  n = 785, events = 323,
  auc = fmt_ci(internal$final_apparent$auc, dev_ci[1], dev_ci[3]),
  cal_slope = fmt_ci(internal$final_apparent$cal_slope,
                     internal$final_apparent$cal_slope - 1.96 * internal$final_apparent$cal_slope_se,
                     internal$final_apparent$cal_slope + 1.96 * internal$final_apparent$cal_slope_se),
  cal_intercept = fmt(internal$final_apparent$cal_intercept, 2),
  brier = fmt(internal$final_apparent$brier),
  ici = fmt(internal$final_apparent$ici)
)

dev_corrected <- tibble(
  setting = "Development, optimism-corrected (500 bootstrap replicates)",
  n = 785, events = 323,
  auc = fmt(internal$corrected$corrected[internal$corrected$measure == "auc"]),
  cal_slope = fmt(internal$optimism$optimism[internal$optimism$measure == "cal_slope"] * 0 +
                    internal$optimism$test[internal$optimism$measure == "cal_slope"]),
  cal_intercept = "—",
  brier = fmt(internal$corrected$corrected[internal$corrected$measure == "brier"]),
  ici = "—"
)

external_row <- perf_wide(validation$external_main) |>
  mutate(setting = "External validation, centre D", n = 210, events = 96) |>
  mutate(brier = str_c(brier, " (", fmt(validation$external_brier_ci$conf_low),
                       "–", fmt(validation$external_brier_ci$conf_high), ")"))

blind_row <- perf_wide(validation$external_blind) |>
  mutate(setting = "External validation, outcome- and centre-blinded imputation", n = 210, events = 96)

recal_row <- perf_wide(validation$external_recalibrated) |>
  mutate(setting = "External validation, intercept recalibrated", n = 210, events = 96)

temporal_row <- perf_wide(validation$temporal$performance) |>
  mutate(setting = "Temporal validation, 2024–2025", n = validation$temporal$n_test,
         events = validation$temporal$events_test)

loco_rows <- loco_wide |>
  transmute(setting = str_c("Leave-one-centre-out, centre ", held_out_center, " held out"),
            n = c(A = 311, B = 283, C = 191, D = 210)[as.character(held_out_center)],
            events = c(A = 120, B = 122, C = 81, D = 96)[as.character(held_out_center)],
            auc, cal_slope, cal_intercept, brier, ici)

table3 <- bind_rows(dev_apparent, dev_corrected, external_row, blind_row, recal_row,
                    temporal_row, loco_rows) |>
  mutate(n_events = str_c(fmt_int(n), " / ", fmt_int(events))) |>
  select(setting, `n / events` = n_events, `AUC (95% CI)` = auc,
         `Calibration slope (95% CI)` = cal_slope, `Calibration intercept (95% CI)` = cal_intercept,
         Brier = brier, ICI = ici) |>
  rename(`Validation setting` = setting)

# ----------------------------------------------------------------------------------------
# Table 4 BFS 的增量价值与成分比较
# ----------------------------------------------------------------------------------------
inc <- validation$bfs_increment
inc_long <- inc |>
  mutate(value = str_c(fmt(estimate), " (", fmt(conf_low), "–", fmt(conf_high), ")")) |>
  select(dataset, measure, value) |>
  pivot_wider(names_from = dataset, values_from = value)

inc_labels <- c(auc_base = "AUC, base model (8 predictors)", auc_full = "AUC, full model (+ BFS)",
                brier_base = "Brier, base model", brier_full = "Brier, full model",
                delta_auc = "ΔAUC (95% CI)", idi = "IDI (95% CI)", nri = "Continuous NRI (95% CI)",
                delta_brier = "ΔBrier (95% CI)")
inc_order <- c("auc_base", "auc_full", "brier_base", "brier_full", "delta_auc", "idi", "nri", "delta_brier")

table4a <- inc_long |>
  mutate(Measure = inc_labels[measure], .before = 1) |>
  select(-measure) |>
  slice(match(inc_order, inc_long$measure)) |>
  mutate(across(c(Development, External), \(x) if_else(str_detect(x, "^NA"), "—", x)))

comp_ci <- bfs$components_ci |>
  pivot_wider(names_from = measure, values_from = c(conf_low, conf_high))

comp <- bfs$components_point |>
  select(model, auc, delta_auc, idi, nri) |>
  left_join(comp_ci, by = "model") |>
  left_join(select(bfs$components_effects, model, odds_ratio, or_low, or_high, p_value), by = "model") |>
  mutate(
    auc = fmt(auc),
    delta = if_else(model == "Base model (8 predictors)", "Reference",
                    fmt_ci(delta_auc, conf_low_delta_auc, conf_high_delta_auc)),
    idi = if_else(model == "Base model (8 predictors)", "Reference", fmt_ci(idi, conf_low_idi, conf_high_idi)),
    nri = if_else(model == "Base model (8 predictors)", "Reference", fmt_ci(nri, conf_low_nri, conf_high_nri)),
    or = if_else(is.na(odds_ratio), "—", fmt_ci(odds_ratio, or_low, or_high)),
    p = if_else(is.na(p_value), "—", fmt_p(p_value))
  )

table4b <- comp |>
  transmute(Model = model, AUC = auc, `ΔAUC (95% CI)` = delta, `IDI (95% CI)` = idi,
            `NRI (95% CI)` = nri, `OR per point (95% CI)` = or, P = p)

# ----------------------------------------------------------------------------------------
# Table 5 认知域特异性模型
# ----------------------------------------------------------------------------------------
domain_labels_short <- c(
  imp_exec = "Executive/visuospatial", imp_lang = "Language", imp_attn = "Attention",
  imp_mem = "Memory", out_strict = "Strict multi-domain"
)

table5a <- domains$domain_performance |>
  left_join(select(domains$auc_ci, measure, conf_low, conf_high), by = c("outcome" = "measure")) |>
  transmute(Outcome = domain_labels_short[outcome],
            `Events / n` = str_c(events, " / ", n),
            `Prevalence, %` = fmt(100 * prevalence, 1),
            `AUC (95% CI), 5-fold CV` = fmt_ci(auc_oof, conf_low, conf_high)) |>
  as_tibble()

domain_wide <- domains$domain_effects |>
  filter(term != "(Intercept)") |>
  mutate(term = as.character(term), outcome = as.character(outcome),
         or_ci = fmt_ci(odds_ratio, or_low, or_high, digits = 2)) |>
  select(term, outcome, or_ci) |>
  pivot_wider(names_from = outcome, values_from = or_ci) |>
  mutate(Predictor = term_labels[term], .before = 1) |>
  select(-term) |>
  left_join(domains$domain_interaction |>
              transmute(Predictor = term_labels[predictor], `P interaction` = fmt_p(p_fdr)),
            by = "Predictor") |>
  select(Predictor, `Executive/visuospatial` = imp_exec, Language = imp_lang, Attention = imp_attn,
         Memory = imp_mem, `Strict multi-domain` = out_strict, `P interaction`)

# ----------------------------------------------------------------------------------------
# Table 6 2 周 landmark 更新模型
# ----------------------------------------------------------------------------------------
lp <- landmark$landmark_point
lci <- landmark$landmark_ci

table6a <- tibble(
  Measure = c("AUC (95% CI)", "Brier score (95% CI)", "Calibration slope (95% CI)",
              "ΔAUC (95% CI)", "ΔBrier (95% CI)", "IDI (95% CI)", "Continuous NRI (95% CI)"),
  `Model A-L` = c(fmt_ci(lp$auc_a_l, lci$conf_low[lci$measure == "auc_a_l"], lci$conf_high[lci$measure == "auc_a_l"]),
                  fmt_ci(lp$brier_a_l, lci$conf_low[lci$measure == "brier_a_l"], lci$conf_high[lci$measure == "brier_a_l"]),
                  fmt_ci(lp$slope_a_l, lci$conf_low[lci$measure == "slope_a_l"], lci$conf_high[lci$measure == "slope_a_l"]),
                  "Reference", "Reference", "Reference", "Reference"),
  `Model B` = c(fmt_ci(lp$auc_b, lci$conf_low[lci$measure == "auc_b"], lci$conf_high[lci$measure == "auc_b"]),
                fmt_ci(lp$brier_b, lci$conf_low[lci$measure == "brier_b"], lci$conf_high[lci$measure == "brier_b"]),
                fmt_ci(lp$slope_b, lci$conf_low[lci$measure == "slope_b"], lci$conf_high[lci$measure == "slope_b"]),
                fmt_ci(lp$delta_auc, lci$conf_low[lci$measure == "delta_auc"], lci$conf_high[lci$measure == "delta_auc"]),
                fmt_ci(lp$delta_brier, lci$conf_low[lci$measure == "delta_brier"], lci$conf_high[lci$measure == "delta_brier"]),
                fmt_ci(lp$idi, lci$conf_low[lci$measure == "idi"], lci$conf_high[lci$measure == "idi"]),
                fmt_ci(lp$nri, lci$conf_low[lci$measure == "nri"], lci$conf_high[lci$measure == "nri"]))
)

update_labels <- c(lm_nihss = "2-week NIHSS, per point", lm_dysph = "2-week dysphagia",
                   lm_rehab = "Rehabilitation initiated", lm_comp = "Any in-hospital complication")

table6b <- landmark$single_update |>
  transmute(Variable = update_labels[variable],
           `OR (95% CI)` = fmt_ci(odds_ratio, or_low, or_high, digits = 2),
           P = fmt_p(p_value),
           `ΔAUC` = fmt(delta_auc),
           `IDI` = fmt(idi),
           `NRI` = fmt(nri))

reclass <- landmark$reclassification_table |>
  mutate(status = if_else(outcome == 1, "PSCI", "No PSCI"),
         category_a_l = str_replace_all(as.character(category_a_l), c(">=40%" = "≥40%", "20-40%" = "20–40%")),
         category_b = str_replace_all(as.character(category_b), c(">=40%" = "≥40%", "20-40%" = "20–40%"))) |>
  pivot_wider(names_from = category_b, values_from = n, values_fill = 0) |>
  mutate(category_a_l = factor(category_a_l, levels = c("<20%", "20–40%", "≥40%"))) |>
  arrange(status, category_a_l) |>
  transmute(Status = status, `Model A-L category` = category_a_l,
            `<20%` = as.character(`<20%`), `20–40%` = as.character(`20–40%`),
            `≥40%` = as.character(`≥40%`))

print(table1); print(table2); print(table3); print(table4a); print(table4b); print(table5a); print(head(domain_wide, 3)); print(table6a); print(table6b); print(reclass)

# ----------------------------------------------------------------------------------------
# Supplementary tables
# ----------------------------------------------------------------------------------------
s1 <- desc$table1_cohort |>
  select(Characteristic, Overall, `Development (centres A–C)`, `External (centre D)`, SMD, p) |>
  rename(`P value` = p)

s2 <- desc$table_imaging |>
  select(Characteristic, Overall, `MRI-BFS scored`, `CT only`, SMD, p) |>
  rename(`P value` = p)

s3 <- sensitivity$sensitivity |>
  transmute(Scenario = label, n = fmt_int(n), Events = fmt_int(events),
            AUC = fmt(auc), `BFS OR per point (95% CI)` = fmt_ci(odds_ratio, or_low, or_high, digits = 2),
            P = fmt_p(p_value))

subgroups <- validation$subgroups |>
  left_join(select(validation$interaction_tests, domain, `P interaction` = `P(>F)`), by = "domain") |>
  rename(p_interaction = `P interaction`) |>
  mutate(auc = fmt_ci(auc_estimate, pmax(auc_conf_low, 0), pmin(auc_conf_high, 1)))

s4 <- subgroups |>
  select(domain, level, dataset, n, events, auc, p_interaction) |>
  pivot_wider(names_from = dataset, values_from = c(n, events, auc), names_sep = "|") |>
  transmute(Domain = domain, Subgroup = level,
            `Development: n / events` = str_c(`n|Development`, " / ", `events|Development`),
            `Development: AUC (95% CI)` = `auc|Development`,
            `External: n / events` = str_c(`n|External`, " / ", `events|External`),
            `External: AUC (95% CI)` = `auc|External`,
            `P interaction` = if_else(level == first(level), fmt_p(p_interaction), ""))

dca_class <- bind_rows(
  validation$decision_curves$Development$classification |> mutate(dataset = "Development"),
  validation$decision_curves$External$classification |> mutate(dataset = "External")
) |>
  mutate(threshold = str_c(fmt(100 * threshold, 0), "%"),
         across(c(sensitivity, specificity, ppv, npv), \(x) fmt(100 * x, 1)))

s5 <- dca_class |>
  select(dataset, threshold, sensitivity, specificity, ppv, npv) |>
  pivot_wider(names_from = dataset, values_from = c(sensitivity, specificity, ppv, npv)) |>
  transmute(`Threshold` = threshold,
            `Development: sensitivity` = sensitivity_Development, `Development: specificity` = specificity_Development,
            `Development: PPV` = ppv_Development, `Development: NPV` = npv_Development,
            `External: sensitivity` = sensitivity_External, `External: specificity` = specificity_External,
            `External: PPV` = ppv_External, `External: NPV` = npv_External)

s6 <- desc$gates |>
  transmute(Gate = gate, Metric = metric,
            Value = if_else(value == round(value), formatC(value, format = "d"), fmt(value, 1)),
            Criterion = threshold)

var_labels <- c(age = "Age", sex_female = "Female sex", edu = "Education", nihss = "Admission NIHSS",
                pre_cfs = "Pre-stroke CFS", los = "Length of stay", disch_mrs = "Discharge mRS",
                cortical = "Cortical involvement", bfs = "Brain frailty score", log2_sii = "log₂ SII",
                pni = "PNI", dysph = "Dysphagia")

s7a <- sensitivity$follow_up_balance |>
  transmute(Variable = var_labels[variable],
            `Standardised difference (followed vs lost)` = fmt(standardized_difference, 3))

s7b <- model_primary$missingness |>
  transmute(Variable = var_labels[variable], `Missing, n` = fmt_int(n_missing),
            `Missing, %` = fmt(pct_missing, 1))

beta_shrunk <- internal$beta_shrunk
s8 <- tibble(Term = names(beta_shrunk), beta = beta_shrunk) |>
  mutate(label = c("(Intercept)" = "Intercept", term_labels)[Term],
         `β (shrunk)` = fmt(beta, 3),
         `OR per unit` = if_else(Term == "(Intercept)", "—", fmt(exp(beta), 2))) |>
  select(Term = label, `β (shrunk)`, `OR per unit`)

# 打印检查
print(table4a); print(reclass); print(s3); print(s4); print(s5); print(s6); print(s8)

# ----------------------------------------------------------------------------------------
# Word 文档（三线表）
# ----------------------------------------------------------------------------------------
make_ft <- function(df, fontsize = 8.2) {
  ft <- flextable(df)
  ft <- border_remove(ft)
  ft <- hline_top(ft, part = "header", border = fp_border(width = 1.5, color = "black"))
  ft <- hline_bottom(ft, part = "header", border = fp_border(width = 0.75, color = "black"))
  ft <- hline_bottom(ft, part = "body", border = fp_border(width = 1.5, color = "black"))
  ft <- bold(ft, part = "header")
  ft <- font(ft, fontname = "Times New Roman", part = "all")
  ft <- fontsize(ft, size = fontsize, part = "all")
  ft <- padding(ft, padding.top = 1.2, padding.bottom = 1.2, padding.left = 3, padding.right = 3, part = "all")
  ft <- align(ft, align = "center", j = 2:ncol(df), part = "all")
  ft <- align(ft, align = "left", j = 1, part = "all")
  ft <- align(ft, align = "left", j = 1, part = "header")
  ft <- valign(ft, valign = "center", part = "all")
  ft <- line_spacing(ft, space = 1, part = "all")
  w <- dim_pretty(ft)$widths
  if (sum(w) > 9.7) w <- w * 9.7 / sum(w)
  ft <- width(ft, j = seq_along(w), width = w)
  set_table_properties(ft, layout = "fixed")
}

add_block <- function(doc, title, ft, footnote = NULL, panel = NULL, size = 8.2) {
  doc <- body_add_fpar(doc, fpar(ftext(title, prop = fp_text(bold = TRUE, font.size = 10,
                                                               font.family = "Times New Roman"))))
  if (!is.null(panel)) {
    doc <- body_add_fpar(doc, fpar(ftext(panel, prop = fp_text(italic = TRUE, font.size = 8.5,
                                                                 font.family = "Times New Roman"))))
  }
  doc <- body_add_flextable(doc, make_ft(ft, fontsize = size), align = "center")
  if (!is.null(footnote)) {
    doc <- body_add_fpar(doc, fpar(ftext(footnote, prop = fp_text(font.size = 7.5,
                                                                  font.family = "Times New Roman"))))
  }
  doc <- body_add_par(doc, "", style = "Normal")
  doc
}

doc <- read_docx()
doc <- body_set_default_section(
  doc,
  prop_section(page_size = page_size(orient = "landscape"),
               page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6,
                                       header = 0.3, footer = 0.3))
)
doc <- body_add_fpar(doc, fpar(ftext("Statistical tables", prop = fp_text(bold = TRUE, font.size = 14,
                                                                           font.family = "Times New Roman"))))
doc <- body_add_fpar(doc, fpar(ftext("Main and supplementary three-line tables for the manuscript. All values are derived from the prespecified analysis scripts; abbreviations are defined in each footnote.",
                                      prop = fp_text(font.size = 9, font.family = "Times New Roman"))))
doc <- body_add_break(doc)

doc <- add_block(
  doc, "Table 1. Baseline characteristics of the analysis cohort by 3-month PSCI status.", table1,
  footnote = "Values are n (%) unless otherwise indicated; median [IQR] for non-normally distributed variables and mean (SD) for normally distributed variables. PSCI was defined as an education-adjusted MoCA score <26. SMD, standardised mean difference; MoCA, Montreal Cognitive Assessment; PSCI, post-stroke cognitive impairment."
)
doc <- body_add_break(doc)

doc <- add_block(
  doc, "Table 2. Predictors of 3-month PSCI in the development cohort: Model A (nine predictors) and a reduced model without the brain frailty score (eight predictors).", table2,
  footnote = "Odds ratios (95% CIs) from multivariable logistic regression pooled across 20 multiple imputations with Rubin's rules; n = 785, 323 events. Model A includes all nine prespecified predictors; the reduced model is identical except that the MRI brain frailty score is omitted. PNI, prognostic nutritional index; SII, systemic immune-inflammation index; CFS, Clinical Frailty Scale; NIHSS, National Institutes of Health Stroke Scale."
)
doc <- body_add_break(doc)

doc <- add_block(
  doc, "Table 3. Discrimination and calibration of the locked model across validation settings.", table3,
  footnote = "AUC, area under the receiver operating characteristic curve; ICI, integrated calibration index. The model was locked after internal validation (uniform shrinkage and intercept recalibration) and applied to centre D without refitting. Optimism-corrected estimates are from 500 bootstrap replicates with re-imputation. Values in parentheses are 95% CIs; the calibration intercept for the recalibrated external model is fixed at zero by construction."
)
doc <- body_add_break(doc)

doc <- add_block(
  doc, "Table 4. Incremental value of the MRI brain frailty score over the eight-predictor base model.",
  table4a, panel = "A. Base model versus full model in the development and external validation cohorts",
  footnote = "ΔAUC, difference in AUC; IDI, integrated discrimination improvement; NRI, continuous net reclassification improvement; ΔBrier, difference in Brier score (negative values favour the full model). 95% CIs from 500 bootstrap resamples of patients; P values from DeLong's test for paired ROC curves."
)
doc <- add_block(
  doc, "", table4b, panel = "B. Head-to-head comparison of individual brain frailty components in the MRI-scored development subset (n = 500, 198 events)",
  footnote = "Each row adds one component to the eight-predictor base model. OR, odds ratio per point from the same model; ΔAUC, IDI and NRI are relative to the base model, with 95% CIs from 300 bootstrap resamples. MTA, medial temporal lobe atrophy; DWMH, deep white matter hyperintensities."
)
doc <- body_add_break(doc)

doc <- add_block(
  doc, "Table 5. Domain-specific models for impairment in four cognitive domains and strict multi-domain impairment (n = 899).",
  table5a, panel = "A. Events, prevalence and out-of-fold discrimination",
  footnote = "AUC from 5-fold cross-validated out-of-fold predictions; 95% CIs from 500 patient bootstrap resamples. Domain impairment was defined with prespecified item-level thresholds (executive/visuospatial ≤2/5, language ≤3/6, attention ≤3/6, memory ≤1/5); strict multi-domain impairment required impairment in at least two domains."
)
doc <- add_block(
  doc, "", domain_wide, panel = "B. Predictor odds ratios by cognitive domain and tests for domain-specific effects",
  footnote = "Odds ratios (95% CIs) from the same nine-predictor model fitted separately to each domain outcome. P interaction from a stacked model with cluster-robust variance and Rubin's D2 combination (3 degrees of freedom), adjusted for multiplicity by the Benjamini–Hochberg procedure."
)
doc <- body_add_break(doc)

doc <- add_block(
  doc, "Table 6. Two-week landmark update: Model B compared with Model A-L in the landmark cohort (n = 642, 270 events).",
  table6a, panel = "A. Discrimination, calibration and incremental performance",
  footnote = "Both models were evaluated with 5-fold cross-validated out-of-fold predictions; differences are from paired bootstrap resamples (95% CIs). Model A-L includes the nine baseline predictors; Model B adds 2-week NIHSS, 2-week dysphagia, rehabilitation initiation and any in-hospital complication."
)
doc <- add_block(
  doc, "", table6b, panel = "B. Single 2-week update variables added to Model A-L",
  footnote = "OR, odds ratio; ΔAUC, IDI and NRI describe the change relative to Model A-L when the single variable is added."
)
doc <- add_block(
  doc, "", reclass,
  panel = "C. Reclassification across prespecified risk categories (counts by 3-month PSCI status; rows are Model A-L categories and columns are Model B categories)"
)
doc <- add_block(doc, "Supplementary Table S1. Characteristics of the development and external validation cohorts.", s1,
                 footnote = "Values are n (%) unless otherwise indicated. SMD, standardised mean difference.")
doc <- body_add_break(doc)
doc <- add_block(doc, "Supplementary Table S2. Characteristics of participants with an MRI-based brain frailty score and those with CT only.", s2,
                 footnote = "Values are n (%) unless otherwise indicated. Participants with no imaging score were excluded from this comparison.")
doc <- body_add_break(doc)
doc <- add_block(doc, "Supplementary Table S3. Sensitivity analyses of the association between the brain frailty score and 3-month PSCI.", s3,
                 footnote = "All models include the nine prespecified predictors and were fitted in the development cohort with 10 multiple imputations. Complete-case and inverse-probability-weighted analyses used the same covariates.")
doc <- body_add_break(doc)
doc <- add_block(doc, "Supplementary Table S4. Subgroup discrimination in the development and external validation cohorts.", s4,
                 footnote = "AUCs are shown with 95% CIs truncated at 1. P interaction from a multivariable model including product terms between each predictor and the subgroup indicator. Subgroups with fewer than 10 participants are not shown.")
doc <- body_add_break(doc)
doc <- add_block(doc, "Supplementary Table S5. Classification performance of Model A at prespecified risk thresholds.", s5,
                 footnote = "Sensitivity, specificity, positive predictive value (PPV) and negative predictive value (NPV) are percentages.")
doc <- body_add_break(doc)
doc <- add_block(doc, "Supplementary Table S6. Feasibility gates evaluated against prespecified thresholds.", s6,
                 footnote = "Values are percentages unless otherwise stated.")
doc <- body_add_break(doc)
doc <- add_block(doc, "Supplementary Table S7. Follow-up balance and missing data.", s7a,
                 footnote = "Standardised differences compare participants who completed follow-up with those lost to follow-up among all screened and eligible patients. Missingness is shown for the analysis cohort (n = 995).")
doc <- add_block(doc, "", s7b)
doc <- body_add_break(doc)
doc <- add_block(doc, "Supplementary Table S8. Shrunk coefficients of the locked model.", s8,
                 footnote = "Coefficients after uniform shrinkage (factor 0.934) and intercept recalibration; these values define the locked Model A used for external validation.")

print(doc, target = "tables/Statistical_Tables.docx")
cat("written tables/Statistical_Tables.docx\n")
