# Figure 4：模型验证——ROC、校准、决策曲线与各验证场景 AUC --------------------------------

library(tidyverse)
library(pROC)
source("R/utils_model.R")
source("R/utils_fig.R")

model_primary <- read_rds("results/model_primary.rds")
internal <- read_rds("results/internal_validation.rds")
validation <- read_rds("results/validation.rds")
beta_locked <- internal$beta_shrunk

wilson <- function(x, n) {
  z <- qnorm(0.975); p <- x / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  tibble(conf_low = centre - half, conf_high = centre + half)
}

# 预测概率：开发（表观，首个插补）、外部 D、时间验证 ---------------------------------------
dev_set <- model_primary$dev_imputed[[1]] |>
  mutate(p = plogis(linear_predictor(model_primary$dev_imputed[[1]], beta_locked)))
ext_set <- model_primary$ext_imputed[[1]] |>
  mutate(p = plogis(linear_predictor(model_primary$ext_imputed[[1]], beta_locked)))
temporal_set <- tibble(y = validation$temporal$y_test, p = plogis(validation$temporal$lp_test))

roc_frame <- function(d, label, colour_key) {
  r <- roc(d$y, d$p, levels = c(0, 1), direction = "<", quiet = TRUE)
  tibble(fpr = 1 - r$specificities, tpr = r$sensitivities, set = label, key = colour_key) |>
    arrange(fpr, tpr)
}

roc_data <- bind_rows(
  roc_frame(rename(dev_set, y = out_psci), "Development", "development"),
  roc_frame(rename(ext_set, y = out_psci), "External, centre D", "external"),
  roc_frame(temporal_set, "Temporal, 2024–2025", "temporal")
)
ext_auc <- filter(validation$external_main, measure == "auc")
temp_auc <- filter(validation$temporal$performance, measure == "auc")
auc_dev_ci <- ci.auc(roc(rename(dev_set, y = out_psci)$y, dev_set$p, levels = c(0, 1),
                         direction = "<", quiet = TRUE), method = "delong")

roc_labels <- c(
  development = sprintf("Development (AUC %.3f, 95%% CI %.3f–%.3f)",
                        internal$final_apparent$auc, as.numeric(auc_dev_ci[1]), as.numeric(auc_dev_ci[3])),
  external = sprintf("External, centre D (AUC %.3f, 95%% CI %.3f–%.3f)",
                     ext_auc$estimate, ext_auc$conf_low, ext_auc$conf_high),
  temporal = sprintf("Temporal, 2024–2025 (AUC %.3f, 95%% CI %.3f–%.3f)",
                     temp_auc$estimate, temp_auc$conf_low, temp_auc$conf_high)
)
roc_data <- mutate(roc_data, set = factor(roc_labels[key], levels = roc_labels))

panel_a <- roc_data |>
  ggplot(aes(fpr, tpr, colour = set)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", colour = pal[["ref"]], linewidth = 0.4) +
  geom_path(linewidth = 0.55) +
  scale_colour_manual(values = unname(pal[c("development", "external", "temporal")])) +
  scale_x_continuous(limits = c(0, 1), expand = c(0.005, 0.005), breaks = seq(0, 1, 0.2),
                     labels = c("0", "0.2", "0.4", "0.6", "0.8", "1.0")) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.005, 0.005), breaks = seq(0, 1, 0.2),
                     labels = c("0", "0.2", "0.4", "0.6", "0.8", "1.0")) +
  coord_equal() +
  labs(x = "1 − specificity", y = "Sensitivity") +
  theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
        legend.text = element_text(size = 6.4),
        legend.background = element_rect(fill = "white", colour = NA))

# B：校准曲线（十分位观察值 + loess 平滑）--------------------------------------------------
calibration_bins <- function(d, label, key) {
  bins_counts <- d |> mutate(bin = ntile(p, 10)) |>
    group_by(bin) |>
    summarise(pred = mean(p), events = sum(y), n = n(), .groups = "drop")
  bins <- bind_cols(bins_counts, wilson(bins_counts$events, bins_counts$n)) |>
    mutate(observed = events / n, set = label, key = key)

  smooth <- loess(y ~ p, data = d, span = 0.9, degree = 1)
  grid <- tibble(p = seq(quantile(d$p, 0.01), quantile(d$p, 0.99), length.out = 120))
  grid$smooth <- pmin(pmax(predict(smooth, newdata = grid), 0), 1)

  list(bins = bins, smooth = mutate(grid, set = label, key = key))
}

cal_ext <- calibration_bins(rename(ext_set, y = out_psci), "External, centre D", "external")
cal_temp <- calibration_bins(temporal_set, "Temporal, 2024–2025", "temporal")
cal_bins <- bind_rows(cal_ext$bins, cal_temp$bins)
cal_smooth <- bind_rows(cal_ext$smooth, cal_temp$smooth)

cal_ext_row <- validation$external_main
cal_temp_row <- validation$temporal$performance
cal_labels <- c(
  external = sprintf("External D (slope %.2f, intercept %.2f)",
                     filter(cal_ext_row, measure == "cal_slope")$estimate,
                     filter(cal_ext_row, measure == "cal_intercept")$estimate),
  temporal = sprintf("Temporal (slope %.2f, intercept %.2f)",
                     filter(cal_temp_row, measure == "cal_slope")$estimate,
                     filter(cal_temp_row, measure == "cal_intercept")$estimate)
)
cal_bins <- mutate(cal_bins, set = factor(cal_labels[key], levels = cal_labels))
cal_smooth <- mutate(cal_smooth, set = factor(cal_labels[key], levels = cal_labels))

panel_b <- ggplot() +
  geom_abline(slope = 1, intercept = 0, linetype = "22", colour = pal[["ref"]], linewidth = 0.4) +
  geom_line(data = cal_smooth, aes(p, smooth, colour = set, group = set), linewidth = 0.6) +
  geom_errorbar(data = cal_bins, aes(pred, ymin = conf_low, ymax = conf_high, colour = set),
                width = 0, linewidth = 0.35) +
  geom_point(data = cal_bins, aes(pred, observed, colour = set), size = 1.3) +
  scale_colour_manual(values = unname(pal[c("external", "temporal")])) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = c(0.005, 0.005)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = c(0.005, 0.005)) +
  coord_equal() +
  labs(x = "Predicted risk of PSCI", y = "Observed PSCI") +
  theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
        legend.text = element_text(size = 6.4),
        legend.background = element_rect(fill = "white", colour = NA))

# C：决策曲线（外部 D）-------------------------------------------------------------------
dca_curve <- validation$decision_curves$External$curve |>
  filter(!is.na(net_benefit))
dca_ci <- validation$decision_curves$External$ci

dca_labels <- c(model_a = "Model A", age_nihss = "Age + NIHSS", all = "Treat all", none = "Treat none")
dca_curve <- dca_curve |> mutate(variable = factor(dca_labels[variable], levels = dca_labels))
dca_ci <- dca_ci |> mutate(variable = factor(dca_labels[variable], levels = dca_labels))

panel_c <- ggplot() +
  geom_ribbon(data = filter(dca_ci, variable == "Model A"),
              aes(threshold, ymin = conf_low, ymax = conf_high), fill = pal[["development"]], alpha = 0.14) +
  geom_line(data = dca_curve, aes(threshold, net_benefit, colour = variable, linetype = variable),
            linewidth = 0.5) +
  scale_colour_manual(values = c("Model A" = pal[["development"]], "Age + NIHSS" = pal[["comparator"]],
                                 "Treat all" = pal[["treat_all"]], "Treat none" = "black")) +
  scale_linetype_manual(values = c("Model A" = "solid", "Age + NIHSS" = "solid",
                                   "Treat all" = "dashed", "Treat none" = "dotted")) +
  scale_x_continuous(limits = c(0.05, 0.40), breaks = seq(0.05, 0.40, 0.05),
                     labels = c("0.05", "0.10", "0.15", "0.20", "0.25", "0.30", "0.35", "0.40")) +
  scale_y_continuous(limits = c(-0.05, 0.5), breaks = seq(0, 0.4, 0.1)) +
  labs(x = "Threshold probability", y = "Net benefit") +
  theme(legend.position = "right", legend.direction = "vertical",
        legend.text = element_text(size = 6.4))

# D：各验证场景 AUC ---------------------------------------------------------------------

auc_summary <- bind_rows(
  tibble(label = "Development, apparent", setting = "development",
         auc = internal$final_apparent$auc, low = as.numeric(auc_dev_ci[1]), high = as.numeric(auc_dev_ci[3])),
  tibble(label = "Development, optimism-corrected", setting = "development",
         auc = internal$corrected$corrected[internal$corrected$measure == "auc"], low = NA, high = NA),
  tibble(label = "External, centre D", setting = "external",
         auc = filter(validation$external_main, measure == "auc")$estimate,
         low = filter(validation$external_main, measure == "auc")$conf_low,
         high = filter(validation$external_main, measure == "auc")$conf_high),
  tibble(label = "Temporal, 2024–2025", setting = "temporal",
         auc = filter(validation$temporal$performance, measure == "auc")$estimate,
         low = filter(validation$temporal$performance, measure == "auc")$conf_low,
         high = filter(validation$temporal$performance, measure == "auc")$conf_high),
  validation$loco |>
    filter(measure == "auc") |>
    transmute(label = str_c("Leave-one-centre-out, ", held_out_center), setting = "loco",
              auc = estimate, low = conf_low, high = conf_high)
) |>
  mutate(label = factor(label, levels = rev(label)))

panel_d <- auc_summary |>
  ggplot(aes(auc, label, colour = setting)) +
  geom_errorbar(aes(xmin = low, xmax = high), width = 0.28, orientation = "y",
                linewidth = 0.4, na.rm = TRUE) +
  geom_point(size = 1.7, na.rm = TRUE) +
  geom_point(data = filter(auc_summary, is.na(low)), shape = 23, size = 2.3, stroke = 0.6,
             fill = "white", na.rm = TRUE) +
  scale_colour_manual(values = pal[c("development", "external", "temporal", "loco")], guide = "none") +
  scale_x_continuous(limits = c(0.66, 0.88), breaks = seq(0.70, 0.85, 0.05)) +
  labs(x = "AUC (95% CI)", y = NULL) +
  theme(axis.text.y = element_text(size = 6.8))

fig4 <- (panel_a | panel_b) / (panel_c | panel_d) +
  plot_annotation(tag_levels = "A")

save_figure(fig4, "figure4_validation", width_mm = 180, height_mm = 160)
