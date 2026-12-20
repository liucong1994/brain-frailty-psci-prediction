# 补充图：敏感性分析与亚组判别能力 --------------------------------------------------------

library(tidyverse)
source("R/utils_fig.R")

# S1：16 个敏感性情景中 BFS 每分 OR -----------------------------------------------------
sens <- read_rds("results/sensitivity.rds")$sensitivity |>
  mutate(label_short = str_wrap(label, width = 44),
         primary = label == "Primary analysis",
         label_short = factor(label_short, levels = rev(label_short)))

panel_s1 <- sens |>
  ggplot(aes(odds_ratio, label_short)) +
  geom_vline(xintercept = 1, linetype = "22", colour = pal[["ref"]], linewidth = 0.4) +
  geom_errorbar(aes(xmin = or_low, xmax = or_high, colour = primary), width = 0.26,
                orientation = "y", linewidth = 0.42) +
  geom_point(aes(colour = primary), size = 1.7) +
  scale_colour_manual(values = c(`TRUE` = pal[["development"]], `FALSE` = "#5C8FB8"), guide = "none") +
  scale_x_log10(limits = c(0.95, 1.75), breaks = c(1, 1.2, 1.4, 1.6),
                labels = c("1.0", "1.2", "1.4", "1.6")) +
  labs(x = "Odds ratio per point of brain frailty score (95% CI)", y = NULL) +
  theme(axis.text.y = element_text(size = 6.6, lineheight = 0.95),
        plot.margin = margin(6, 10, 4, 4))

save_figure(panel_s1, "figureS1_sensitivity", width_mm = 165, height_mm = 125)

# S2：亚组 AUC（开发集 vs 外部 D）---------------------------------------------------------
subgroups <- read_rds("results/validation.rds")$subgroups |>
  filter(n >= 10) |>
  mutate(auc_conf_low = pmax(auc_conf_low, 0), auc_conf_high = pmin(auc_conf_high, 1),
         level = factor(level, levels = c("Female", "Male", "<65 years", "≥65 years",
                                          "≤12 years", ">12 years", "0–4", "5–14", "≥15")),
         dataset = factor(dataset, levels = c("Development", "External")),
         domain = factor(domain, levels = c("Sex", "Age", "Education", "Admission NIHSS")))

panel_s2 <- subgroups |>
  ggplot(aes(auc_estimate, level, colour = dataset)) +
  geom_vline(xintercept = 0.5, linetype = "22", colour = pal[["ref"]], linewidth = 0.4) +
  geom_errorbar(aes(xmin = auc_conf_low, xmax = auc_conf_high), width = 0.24,
                orientation = "y", linewidth = 0.4,
                position = position_dodge(width = 0.45)) +
  geom_point(size = 1.5, position = position_dodge(width = 0.45)) +
  scale_colour_manual(values = c(Development = pal[["development"]], External = pal[["external"]])) +
  scale_x_continuous(limits = c(0.45, 1.02), breaks = seq(0.5, 1, 0.1)) +
  facet_wrap(~ domain, nrow = 1, scales = "free_y") +
  labs(x = "AUC (95% CI)", y = NULL) +
  theme(legend.position = "top", strip.text = element_text(size = 7.2),
        axis.text.y = element_text(size = 6.8))

save_figure(panel_s2, "figureS2_subgroups", width_mm = 180, height_mm = 85)
