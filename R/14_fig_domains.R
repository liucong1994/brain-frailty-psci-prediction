# Figure 5：认知域特异性——各域预测因子 OR 热图与判别能力 --------------------------------

library(tidyverse)
source("R/utils_fig.R")

dm <- read_rds("results/domains.rds")

domain_labels <- c(
  imp_exec = "Executive/\nvisuospatial", imp_lang = "Language",
  imp_attn = "Attention", imp_mem = "Memory", out_strict = "Strict\nmulti-domain"
)
domain_full <- c(
  imp_exec = "Executive/visuospatial", imp_lang = "Language", imp_attn = "Attention",
  imp_mem = "Memory", out_strict = "Strict multi-domain impairment"
)

term_labels <- c(
  age = "Age", edu = "Education", nihss = "Admission NIHSS", cortical = "Cortical involvement",
  bfs = "Brain frailty score", log2_sii = "log₂ SII", pni = "PNI", pre_cfs = "Pre-stroke CFS",
  dysph = "Dysphagia"
)

# A：OR 热图（log2 OR 着色，中心 0），单元格标注 OR 与 BH-FDR 显著性 -------------------------
heat <- dm$domain_effects |>
  filter(term != "(Intercept)") |>
  mutate(term = as.character(term), outcome = as.character(outcome)) |>
  group_by(outcome) |>
  mutate(p_cell_fdr = p.adjust(p_value, method = "BH")) |>
  ungroup() |>
  mutate(domain_label = factor(domain_labels[outcome], levels = unname(domain_labels)),
         predictor = factor(term_labels[term], levels = rev(unname(term_labels))),
         y = as.numeric(predictor),
         log_or = log2(odds_ratio),
         star = if_else(p_cell_fdr < 0.05, "*", ""),
         cell_text = str_c(sprintf("%.2f", odds_ratio), star),
         text_colour = if_else(abs(log_or) > 0.75, "white", "grey10"))

interaction_col <- dm$domain_interaction |>
  mutate(y = match(term_labels[predictor], levels(heat$predictor)),
         p_text = if_else(p_fdr < 0.001, "<0.001", sprintf("%.3f", p_fdr)),
         sig = p_fdr < 0.05)

panel_a <- ggplot(heat, aes(x = as.integer(domain_label), y = y, fill = log_or)) +
  geom_tile(height = 1, colour = "white", linewidth = 0.6) +
  geom_text(aes(label = cell_text, colour = text_colour), size = 6.4 / .pt) +
  geom_text(data = interaction_col, aes(x = 6.05, y = y, label = p_text,
                                        fontface = if_else(sig, "bold", "plain")),
            inherit.aes = FALSE, size = 6.4 / .pt, hjust = 0.5) +
  annotate("text", x = 6.05, y = 9.9, label = "P interaction", size = 6.2 / .pt, fontface = "bold") +
  scale_colour_identity() +
  scale_fill_gradient2(low = "#2C6E9B", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                       limits = c(-1, 1), oob = scales::squish, name = "Odds ratio",
                       breaks = log2(c(0.5, 1, 2, 4)), labels = c("0.5", "1", "2", "4")) +
  scale_x_continuous(breaks = 1:5, labels = unname(domain_labels),
                     limits = c(0.5, 7.0), expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:9, labels = levels(heat$predictor),
                     limits = c(0.45, 10.2), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme(
    axis.text.x = element_text(size = 6.4, lineheight = 1.0, angle = 30, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 7),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "right",
    legend.key.height = unit(2.2, "mm"),
    legend.key.width = unit(2.4, "mm"),
    legend.title = element_text(size = 6.6),
    legend.text = element_text(size = 6),
    plot.margin = margin(8, 4, 4, 4)
  )

# B：各认知域结局的 5 折交叉验证 AUC（患者 bootstrap 95% CI）----------------------------------
auc_data <- dm$auc_ci |>
  mutate(outcome = as.character(measure)) |>
  left_join(select(dm$domain_performance, outcome, outcome_label), by = "outcome") |>
  mutate(label = factor(domain_labels[outcome], levels = rev(unname(domain_labels))),
         colour = case_when(
           outcome == "imp_exec" ~ "#3B6FA0", outcome == "imp_lang" ~ "#D08C3A",
           outcome == "imp_attn" ~ "#4C9F70", outcome == "imp_mem" ~ "#9A6FB0",
           .default = "#3F3F3F"
         ))

panel_b <- ggplot(auc_data, aes(auc_oof, label, colour = colour)) +
  geom_vline(xintercept = 0.5, linetype = "22", colour = pal[["ref"]], linewidth = 0.4) +
  geom_errorbar(aes(xmin = conf_low, xmax = conf_high), width = 0.26, orientation = "y",
                linewidth = 0.45) +
  geom_point(size = 1.9) +
  scale_colour_identity() +
  scale_x_continuous(limits = c(0.5, 0.9), breaks = seq(0.5, 0.9, 0.1)) +
  labs(x = "AUC (5-fold cross-validated, 95% CI)", y = NULL) +
  theme(axis.text.y = element_text(size = 7))

fig5 <- panel_a + panel_b + plot_layout(widths = c(1.35, 1)) +
  plot_annotation(tag_levels = "A")

save_figure(fig5, "figure5_domains", width_mm = 180, height_mm = 120)
