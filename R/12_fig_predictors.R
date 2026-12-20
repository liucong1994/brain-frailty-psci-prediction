# Figure 3：预测因子效应、影像负荷梯度与 BFS 成分比较 -----------------------------------

library(tidyverse)
source("R/utils_fig.R")

data_analysis <- read_rds("results/data_neat.rds")$analysis
model_primary <- read_rds("results/model_primary.rds")
bfs <- read_rds("results/bfs_components.rds")

wilson <- function(x, n) {
  z <- qnorm(0.975); p <- x / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  tibble(conf_low = centre - half, conf_high = centre + half)
}

# A：模型 A 多因素 OR 森林图（含右侧数值列）-------------------------------------------------
term_labels <- c(
  age = "Age (per year)", edu = "Education (per year)", nihss = "Admission NIHSS (per point)",
  cortical = "Cortical involvement", bfs = "Brain frailty score (per point)",
  log2_sii = "log₂ SII (per doubling)", pni = "PNI (per point)",
  pre_cfs = "Pre-stroke CFS (per point)", dysph = "Dysphagia"
)

or_table <- model_primary$pooled_primary |>
  filter(term != "(Intercept)") |>
  mutate(label = factor(term_labels[as.character(term)], levels = rev(term_labels)))

or_text <- or_table |>
  mutate(text_value = sprintf("%.3f (%.3f–%.3f)", odds_ratio, or_low, or_high))

forest_a_left <- or_table |>
  ggplot(aes(odds_ratio, label)) +
  geom_vline(xintercept = 1, linetype = "22", colour = pal[["ref"]], linewidth = 0.4) +
  geom_errorbar(aes(xmin = or_low, xmax = or_high), width = 0.28, orientation = "y",
                linewidth = 0.4, colour = "grey25") +
  geom_point(aes(colour = term == "bfs"), size = 1.7, shape = 15) +
  scale_colour_manual(values = c(`TRUE` = pal[["development"]], `FALSE` = "grey25"), guide = "none") +
  scale_x_log10(limits = c(0.8, 2.3), breaks = c(1, 1.5, 2),
                labels = c("1.0", "1.5", "2.0")) +
  labs(x = "Odds ratio (95% CI), log scale", y = NULL) +
  theme(axis.text.y = element_text(size = 7))

forest_a_right <- or_text |>
  ggplot(aes(x = 1, y = label)) +
  geom_text(aes(label = text_value), hjust = 0, size = 6.8 / .pt) +
  scale_x_continuous(limits = c(1, 3.6)) +
  theme_void(base_family = "Liberation Sans") +
  theme(plot.margin = margin(0, 0, 0, 0))

panel_a <- wrap_elements(full = forest_a_left + forest_a_right + plot_layout(widths = c(1, 0.36)))

# B：BFS 分值对应的 PSCI 患病率（观察值，Wilson 95% CI）---------------------------------------
bfs_counts <- data_analysis |>
  filter(!is.na(bfs)) |>
  mutate(bfs_group = if_else(bfs >= 9, "9–10", as.character(as.integer(bfs)))) |>
  count(bfs_group, out_psci) |>
  group_by(bfs_group) |>
  summarise(events = sum(n * out_psci), n = sum(n), .groups = "drop")

bfs_gradient <- bfs_counts |>
  mutate(score = as.numeric(if_else(bfs_group == "9–10", "9.5", bfs_group))) |>
  bind_cols(wilson(bfs_counts$events, bfs_counts$n)) |>
  mutate(prevalence = events / n)

panel_b_data <- bfs_gradient

panel_b <- panel_b_data |>
  ggplot(aes(score, 100 * prevalence)) +
  geom_ribbon(aes(ymin = 100 * conf_low, ymax = 100 * conf_high), fill = pal[["development"]], alpha = 0.14) +
  geom_line(colour = pal[["development"]], linewidth = 0.55) +
  geom_point(colour = pal[["development"]], size = 1.6) +
  annotate("text", x = 9.5, y = 100 * panel_b_data$prevalence[panel_b_data$bfs_group == "9–10"],
           label = "9–10", size = 6.2 / .pt, hjust = 0.5, vjust = -1.1) +
  scale_x_continuous(breaks = seq(0, 10, 2), limits = c(-0.3, 10.3)) +
  scale_y_continuous(limits = c(0, 112), breaks = seq(0, 100, 25)) +
  labs(x = "MRI brain frailty score", y = "PSCI (%)") +
  theme(axis.text.x = element_text(size = 6.8))

# C：加入 BFS 成分后的 ΔAUC（相对 8 变量基础模型，bootstrap 95% CI）------------------------------
component_order <- c("Base + BFS total", "Base + Fazekas (DWMH)", "Base + lacunes",
                     "Base + MTA", "Base + ventricular enlargement")
component_short <- c(
  "Base + BFS total" = "BFS total", "Base + Fazekas (DWMH)" = "Fazekas DWMH",
  "Base + lacunes" = "Lacunes", "Base + MTA" = "MTA", "Base + ventricular enlargement" = "Ventricular"
)

delta_auc <- bfs$components_point |>
  filter(model != "Base model (8 predictors)") |>
  select(model, delta_auc) |>
  left_join(filter(bfs$components_ci, measure == "delta_auc"), by = "model") |>
  mutate(model = factor(component_short[model], levels = rev(component_short[component_order])))

panel_c <- delta_auc |>
  ggplot(aes(delta_auc, model, colour = model)) +
  geom_vline(xintercept = 0, linetype = "22", colour = pal[["ref"]], linewidth = 0.4) +
  geom_errorbar(aes(xmin = conf_low, xmax = conf_high), width = 0.26, orientation = "y",
                linewidth = 0.45) +
  geom_point(size = 1.9) +
  scale_colour_manual(values = rev(c("#1F5A92", "#5C8FB8", "#3F77A5", "#7FA8C9", "#A9B8C7")), guide = "none") +
  scale_x_continuous(limits = c(-0.004, 0.042), breaks = seq(0, 0.04, 0.01)) +
  labs(x = "ΔAUC versus base model", y = NULL) +
  theme(axis.text.y = element_text(size = 7))

# D：BFS 成分每分 OR（同一 MRI 子集，调整其余 8 个预测因子）------------------------------------
effect_labels <- c(bfs = "BFS total", mta = "MTA", fazekas = "Fazekas DWMH",
                   lacunes = "Lacunes", ventricle = "Ventricular")

component_or <- bfs$components_effects |>
  mutate(label = factor(effect_labels[as.character(term)], levels = rev(effect_labels))) |>
  mutate(sig = if_else(p_value < 0.05, "Yes", "No"))

panel_d <- component_or |>
  ggplot(aes(odds_ratio, label, colour = sig)) +
  geom_vline(xintercept = 1, linetype = "22", colour = pal[["ref"]], linewidth = 0.4) +
  geom_errorbar(aes(xmin = or_low, xmax = or_high), width = 0.26, orientation = "y", linewidth = 0.45) +
  geom_point(size = 1.9) +
  scale_colour_manual(values = c(Yes = pal[["development"]], No = pal[["comparator"]]), guide = "none") +
  scale_x_log10(limits = c(0.75, 4.5), breaks = c(0.8, 1, 1.5, 2, 3),
                labels = c("0.8", "1", "1.5", "2", "3")) +
  labs(x = "Odds ratio per point (95% CI)", y = NULL) +
  theme(axis.text.y = element_text(size = 7))

fig3 <- panel_a / (panel_b | panel_c | panel_d) +
  plot_layout(heights = c(1.25, 1)) +
  plot_annotation(tag_levels = "A")

save_figure(fig3, "figure3_predictors", width_mm = 180, height_mm = 165)
