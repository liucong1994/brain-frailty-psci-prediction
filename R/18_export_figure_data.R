# 导出重绘图形所需数据 ---------------------------------------------------------------
# 仅从既有结果对象取值（不改分析口径），写至 figures/redraw_data/

suppressMessages({
  library(tidyverse)
  library(pROC)
})

source("R/utils_model.R")
outdir <- "figures/redraw_data"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
wr <- function(x, name) write_csv(x, file.path(outdir, name))

wilson <- function(x, n) {
  z <- qnorm(0.975); p <- x / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  tibble(conf_low = centre - half, conf_high = centre + half)
}

# ---- Figure 1 ---------------------------------------------------------------------
d <- read_rds("results/descriptive.rds")
wr(d$flow_counts, "fig1_flow_counts.csv")
wr(d$excluded_screening, "fig1_excluded_screening.csv")
wr(d$follow_up_detail, "fig1_follow_up_detail.csv")

# ---- Figure 2 ---------------------------------------------------------------------
data_analysis <- read_rds("results/data_neat.rds")$analysis
desc <- read_rds("results/descriptive.rds")

wr(data_analysis |>
     mutate(cohort = if_else(development == 1, "Development", "External")) |>
     count(cohort, score = moca_adj) |>
     group_by(cohort) |>
     mutate(percent = 100 * n / sum(n)) |>
     ungroup(), "fig2_moca_dist.csv")

wr(desc$outcome_by_center |>
     bind_cols(wilson(desc$outcome_by_center$psci, desc$outcome_by_center$n)) |>
     mutate(percent = 100 * psci / n), "fig2_center_psci.csv")

domain_keys <- c("imp_exec", "imp_lang", "imp_attn", "imp_mem", "out_strict")
domain_counts <- data_analysis |>
  filter(!is.na(imp_exec)) |>
  summarise(across(all_of(domain_keys), \(x) sum(x == 1)), n = n()) |>
  pivot_longer(-n, names_to = "domain", values_to = "events")
domain_counts <- bind_cols(domain_counts, wilson(domain_counts$events, domain_counts$n)) |>
  mutate(percent = 100 * events / n)
wr(domain_counts, "fig2_domain_impair.csv")

wr(data_analysis |>
     filter(!is.na(n_domains_impaired)) |>
     count(out_psci, n_domains_impaired) |>
     group_by(out_psci) |>
     mutate(percent = 100 * n / sum(n)) |>
     ungroup() |>
     mutate(status = if_else(out_psci == 1, "PSCI", "No PSCI")), "fig2_ndomains.csv")

# ---- Figure 3 ---------------------------------------------------------------------
model_primary <- read_rds("results/model_primary.rds")
bfs <- read_rds("results/bfs_components.rds")
wr(model_primary$pooled_primary |>
     filter(term != "(Intercept)") |>
     select(term, odds_ratio, or_low, or_high, p_value), "fig3_or_table.csv")

bfs_gradient <- data_analysis |>
  filter(!is.na(bfs)) |>
  mutate(bfs_group = if_else(bfs >= 9, "9-10", as.character(as.integer(bfs)))) |>
  count(bfs_group, out_psci) |>
  group_by(bfs_group) |>
  summarise(events = sum(n * out_psci), n = sum(n), .groups = "drop") |>
  mutate(score = as.numeric(if_else(bfs_group == "9-10", "9.5", bfs_group)))
bfs_gradient <- bind_cols(bfs_gradient, wilson(bfs_gradient$events, bfs_gradient$n)) |>
  mutate(prevalence = 100 * events / n, conf_low = 100 * conf_low, conf_high = 100 * conf_high)
wr(bfs_gradient, "fig3_bfs_gradient.csv")

wr(bfs$components_point |>
     filter(model != "Base model (8 predictors)") |>
     select(model, delta_auc) |>
     left_join(filter(bfs$components_ci, measure == "delta_auc"), by = "model") |>
     select(model, delta_auc, conf_low, conf_high), "fig3_delta_auc.csv")

wr(bfs$components_effects |>
     select(model, term, odds_ratio, or_low, or_high, p_value), "fig3_component_or.csv")

# ---- Figure 4 ---------------------------------------------------------------------
internal <- read_rds("results/internal_validation.rds")
validation <- read_rds("results/validation.rds")
beta_locked <- internal$beta_shrunk

dev_set <- model_primary$dev_imputed[[1]] |>
  mutate(p = plogis(linear_predictor(model_primary$dev_imputed[[1]], beta_locked)))
ext_set <- model_primary$ext_imputed[[1]] |>
  mutate(p = plogis(linear_predictor(model_primary$ext_imputed[[1]], beta_locked)))
temporal_set <- tibble(y = validation$temporal$y_test, p = plogis(validation$temporal$lp_test))

roc_frame <- function(d, label) {
  r <- roc(d$y, d$p, levels = c(0, 1), direction = "<", quiet = TRUE)
  tibble(fpr = 1 - r$specificities, tpr = r$sensitivities, set = label) |> arrange(fpr, tpr)
}
wr(roc_frame(rename(dev_set, y = out_psci), "Development"), "fig4_roc_dev.csv")
wr(roc_frame(rename(ext_set, y = out_psci), "External"), "fig4_roc_ext.csv")
wr(roc_frame(temporal_set, "Temporal"), "fig4_roc_temporal.csv")

calibration_bins <- function(d, label) {
  bc <- d |> mutate(bin = ntile(p, 10)) |>
    group_by(bin) |>
    summarise(pred = mean(p), events = sum(y), n = n(), .groups = "drop")
  bc <- bind_cols(bc, wilson(bc$events, bc$n)) |>
    mutate(observed = events / n, set = label)
  sm <- loess(y ~ p, data = d, span = 0.9, degree = 1)
  grid <- tibble(p = seq(quantile(d$p, 0.01), quantile(d$p, 0.99), length.out = 120))
  grid$smooth <- pmin(pmax(predict(sm, newdata = grid), 0), 1)
  list(bins = mutate(bc, set = label), smooth = mutate(grid, set = label))
}
cal_ext <- calibration_bins(rename(ext_set, y = out_psci), "External")
cal_temp <- calibration_bins(temporal_set, "Temporal")
wr(bind_rows(cal_ext$bins, cal_temp$bins), "fig4_cal_bins.csv")
wr(bind_rows(cal_ext$smooth, cal_temp$smooth), "fig4_cal_smooth.csv")

wr(validation$decision_curves$External$curve |> filter(!is.na(net_benefit)) |>
     select(variable, threshold, net_benefit), "fig4_dca_curve.csv")
wr(validation$decision_curves$External$ci |>
     select(variable, threshold, conf_low, conf_high), "fig4_dca_ci.csv")

auc_dev_ci <- ci.auc(roc(rename(dev_set, y = out_psci)$y, dev_set$p, levels = c(0, 1),
                         direction = "<", quiet = TRUE), method = "delong")
auc_summary <- bind_rows(
  tibble(label = "Development, apparent", setting = "development",
         auc = internal$final_apparent$auc, low = as.numeric(auc_dev_ci[1]), high = as.numeric(auc_dev_ci[3])),
  tibble(label = "Development, optimism-corrected", setting = "development",
         auc = internal$corrected$corrected[internal$corrected$measure == "auc"], low = NA, high = NA),
  tibble(label = "External, centre D", setting = "external",
         auc = filter(validation$external_main, measure == "auc")$estimate,
         low = filter(validation$external_main, measure == "auc")$conf_low,
         high = filter(validation$external_main, measure == "auc")$conf_high),
  tibble(label = "Temporal, 2024-2025", setting = "temporal",
         auc = filter(validation$temporal$performance, measure == "auc")$estimate,
         low = filter(validation$temporal$performance, measure == "auc")$conf_low,
         high = filter(validation$temporal$performance, measure == "auc")$conf_high),
  validation$loco |> filter(measure == "auc") |>
    transmute(label = str_c("Leave-one-centre-out, ", held_out_center), setting = "loco",
              auc = estimate, low = conf_low, high = conf_high)
)
wr(auc_summary, "fig4_auc_summary.csv")

# ---- Figure 5 ---------------------------------------------------------------------
dm <- read_rds("results/domains.rds")
wr(dm$domain_effects |> filter(term != "(Intercept)") |>
     mutate(term = as.character(term), outcome = as.character(outcome)) |>
     group_by(outcome) |>
     mutate(p_cell_fdr = p.adjust(p_value, method = "BH")) |>
     ungroup() |>
     select(term, outcome, odds_ratio, or_low, or_high, p_value, p_cell_fdr), "fig5_domain_effects.csv")
wr(dm$domain_interaction |> select(predictor, p_value, p_fdr), "fig5_domain_interaction.csv")
wr(dm$auc_ci |>
     left_join(select(dm$domain_performance, outcome, outcome_label), by = c("measure" = "outcome")) |>
     select(outcome = measure, outcome_label, auc_oof, conf_low, conf_high), "fig5_auc_ci.csv")

# ---- Figure 6 ---------------------------------------------------------------------
lm_res <- read_rds("results/landmark.rds")
wr(bind_rows(
  tibble(measure = "auc_a_l", auc = lm_res$landmark_point$auc_a_l),
  tibble(measure = "auc_b", auc = lm_res$landmark_point$auc_b)) |>
     left_join(lm_res$landmark_ci, by = "measure") |>
     filter(measure %in% c("auc_a_l", "auc_b")) |>
     select(measure, auc, conf_low, conf_high), "fig6_auc.csv")
wr(lm_res$landmark_point |> select(delta_auc), "fig6_delta_auc.csv")
wr(lm_res$landmark_ci |> filter(measure == "delta_auc") |> select(measure, conf_low, conf_high), "fig6_delta_auc_ci.csv")
wr(lm_res$reclass_summary, "fig6_reclass.csv")
wr(lm_res$single_update |>
     select(variable, odds_ratio, or_low, or_high, p_value), "fig6_single_update.csv")
wr(lm_res$landmark_dca |> select(variable, threshold, net_benefit), "fig6_dca.csv")

# ---- Figure S1 / S2 ---------------------------------------------------------------
sens <- read_rds("results/sensitivity.rds")$sensitivity
wr(sens |> select(label, n, events, auc, odds_ratio, or_low, or_high, p_value), "figS1_sensitivity.csv")
wr(validation$subgroups |>
     filter(n >= 10) |>
     mutate(auc_conf_low = pmax(auc_conf_low, 0), auc_conf_high = pmin(auc_conf_high, 1)) |>
     select(domain, level, dataset, n, events, auc_estimate, auc_conf_low, auc_conf_high), "figS2_subgroups.csv")

cat("exported to", outdir, "\n")
