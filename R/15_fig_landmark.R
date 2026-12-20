# Figure 6：2 周 landmark 更新模型（Model B 对照 Model A-L）---------------------------------

library(tidyverse)
source("R/utils_fig.R")

lm_res <- read_rds("results/landmark.rds")

# A：两模型的交叉验证 AUC -----------------------------------------------------------------
auc_pair <- tibble(
  measure = c("auc_a_l", "auc_b"),
  model = c("Model A-L\n(inpatient predictors)", "Model B\n(+ 2-week update)"),
  auc = c(lm_res$landmark_point$auc_a_l, lm_res$landmark_point$auc_b)
) |>
  left_join(lm_res$landmark_ci, by = "measure") |>
  mutate(model = factor(model, levels = rev(model)))

delta_label <- sprintf("ΔAUC %.3f (95%% CI %.3f to %.3f)",
                       lm_res$landmark_point$delta_auc,
                       filter(lm_res$landmark_ci, measure == "delta_auc")$conf_low,
                       filter(lm_res$landmark_ci, measure == "delta_auc")$conf_high)

panel_a <- ggplot(auc_pair, aes(auc, model, colour = model)) +
  geom_errorbar(aes(xmin = conf_low, xmax = conf_high), width = 0.24, orientation = "y", linewidth = 0.45) +
  geom_point(size = 2.0) +
  annotate("text", x = 0.792, y = 2.62, label = delta_label, size = 6.4 / .pt, hjust = 0.5) +
  scale_colour_manual(values = c("Model A-L\n(inpatient predictors)" = pal[["development"]],
                                 "Model B\n(+ 2-week update)" = pal[["external"]]), guide = "none") +
  scale_x_continuous(limits = c(0.74, 0.85), breaks = seq(0.75, 0.85, 0.05)) +
  scale_y_discrete(expand = expansion(add = c(0.7, 1.0))) +
  labs(x = "AUC (5-fold cross-validated, 95% CI)", y = NULL) +
  theme(axis.text.y = element_text(size = 6.8, lineheight = 1.0))

# B：三分类风险重分类（<20%、20–40%、≥40%）---------------------------------------------------
reclass <- lm_res$reclass_summary |>
  mutate(status = factor(if_else(outcome == 1, "PSCI", "No PSCI"), levels = c("No PSCI", "PSCI")),
         total = same + up + down) |>
  pivot_longer(c(same, up, down), names_to = "direction", values_to = "n") |>
  mutate(direction = factor(str_to_title(direction), levels = c("Down", "Same", "Up")),
         percent = 100 * n / total,
         label_colour = if_else(direction == "Same", "grey15", "white")) |>
  group_by(status) |>
  mutate(y_center = c(percent[direction == "Up"] + percent[direction == "Same"] / 2,
                      percent[direction == "Up"] / 2,
                      percent[direction == "Up"] + percent[direction == "Same"] + percent[direction == "Down"] / 2)[match(direction, c("Same", "Up", "Down"))]) |>
  ungroup()

panel_b <- ggplot(reclass, aes(status, percent, fill = direction)) +
  geom_col(width = 0.55, colour = "white", linewidth = 0.3) +
  geom_text(data = filter(reclass, direction == "Same"),
            aes(y = y_center, label = str_c(n, " (", sprintf("%.0f", percent), "%)"), colour = label_colour),
            size = 6.3 / .pt, inherit.aes = TRUE) +
  scale_colour_identity() +
  scale_fill_manual(values = c(Down = "#3B6FA0", Same = "#D9D9D9", Up = "#D55E00")) +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(x = NULL, y = "Participants (%)") +
  theme(legend.position = "bottom",
        legend.title = element_blank())

# C：单一更新变量的 OR（Model B 中）---------------------------------------------------------
update_labels <- c(lm_nihss = "2-week NIHSS", lm_dysph = "2-week dysphagia",
                   lm_rehab = "Rehabilitation initiated", lm_comp = "Any complication")

update_or <- lm_res$single_update |>
  mutate(label = factor(update_labels[variable], levels = rev(unname(update_labels))),
         sig = p_value < 0.05)

panel_c <- ggplot(update_or, aes(odds_ratio, label, colour = sig)) +
  geom_vline(xintercept = 1, linetype = "22", colour = pal[["ref"]], linewidth = 0.4) +
  geom_errorbar(aes(xmin = or_low, xmax = or_high), width = 0.24, orientation = "y", linewidth = 0.45) +
  geom_point(size = 1.9) +
  scale_colour_manual(values = c(`TRUE` = pal[["external"]], `FALSE` = pal[["comparator"]]), guide = "none") +
  scale_x_log10(limits = c(0.3, 3.2), breaks = c(0.5, 1, 2, 3), labels = c("0.5", "1", "2", "3")) +
  labs(x = "Odds ratio for PSCI (95% CI), log scale", y = NULL) +
  theme(axis.text.y = element_text(size = 7))

# D：决策曲线 ---------------------------------------------------------------------------
dca <- lm_res$landmark_dca
dca_labels <- c(model_a_l = "Model A-L", model_b = "Model B", all = "Treat all", none = "Treat none")
dca <- dca |> mutate(variable = factor(dca_labels[variable], levels = dca_labels))

panel_d <- ggplot(dca, aes(threshold, net_benefit, colour = variable, linetype = variable)) +
  geom_line(linewidth = 0.5) +
  scale_colour_manual(values = c("Model A-L" = pal[["development"]], "Model B" = pal[["external"]],
                                 "Treat all" = pal[["treat_all"]], "Treat none" = "black")) +
  scale_linetype_manual(values = c("Model A-L" = "solid", "Model B" = "solid",
                                   "Treat all" = "dashed", "Treat none" = "dotted")) +
  scale_x_continuous(limits = c(0.05, 0.40), breaks = seq(0.05, 0.40, 0.05),
                     labels = c("0.05", "0.10", "0.15", "0.20", "0.25", "0.30", "0.35", "0.40")) +
  scale_y_continuous(limits = c(-0.05, 0.5), breaks = seq(0, 0.4, 0.1)) +
  labs(x = "Threshold probability", y = "Net benefit") +
  theme(legend.position = "right", legend.direction = "vertical",
        legend.text = element_text(size = 6.4))

fig6 <- (panel_a | panel_b) / (panel_c | panel_d) +
  plot_annotation(tag_levels = "A")

save_figure(fig6, "figure6_landmark", width_mm = 180, height_mm = 150)
