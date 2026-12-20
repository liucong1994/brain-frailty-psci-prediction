# Figure 2：结局图谱——PSCI 分布、中心差异、认知域受损 -----------------------------------

library(tidyverse)
source("R/utils_fig.R")

data_analysis <- read_rds("results/data_neat.rds")$analysis
desc <- read_rds("results/descriptive.rds")

wilson <- function(x, n) {
  z <- qnorm(0.975)
  p <- x / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  tibble(estimate = p, conf_low = centre - half, conf_high = centre + half)
}

cohort_labels <- c(`1` = "Development (centres A–C)", `0` = "External validation (centre D)")

# A：教育校正 MoCA 分布（按队列）-------------------------------------------------------
panel_a_data <- data_analysis |>
  mutate(cohort = factor(cohort_labels[as.character(development)], levels = cohort_labels)) |>
  count(cohort, score = moca_adj) |>
  group_by(cohort) |>
  mutate(percent = 100 * n / sum(n)) |>
  ungroup()

panel_a <- panel_a_data |>
  ggplot(aes(score, percent, colour = cohort)) +
  geom_vline(xintercept = 25.5, linetype = "22", colour = pal[["ref"]], linewidth = 0.4) +
  geom_line(linewidth = 0.55) +
  geom_point(size = 1.1) +
  annotate("text", x = 25.5, y = 15.5, label = "PSCI threshold (26)", hjust = 1.06,
           size = 6.6 / .pt, colour = "grey35") +
  annotate("segment", x = 0, xend = 0, y = 0, yend = 15, linewidth = 0) +
  scale_colour_manual(values = c(pal[["development"]], pal[["external"]])) +
  scale_x_continuous(breaks = seq(0, 30, 5), limits = c(0, 30.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 22), expand = c(0, 0)) +
  labs(x = "Education-adjusted MoCA score", y = "Participants (%)") +
  theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
        legend.background = element_rect(fill = "white", colour = NA))

# B：各中心 PSCI 患病率（Wilson 95% CI）---------------------------------------------------
panel_b_data <- desc$outcome_by_center |>
  mutate(cohort = if_else(center == "D", "external", "development"),
         centre_label = str_c(center, "\n(n = ", n, ")")) |>
  bind_cols(wilson(desc$outcome_by_center$psci, desc$outcome_by_center$n))

panel_b <- panel_b_data |>
  ggplot(aes(centre_label, 100 * estimate, fill = cohort)) +
  geom_col(width = 0.62, alpha = 0.9) +
  geom_errorbar(aes(ymin = 100 * conf_low, ymax = 100 * conf_high), width = 0.14, linewidth = 0.4) +
  scale_fill_manual(values = c(development = pal[["development"]], external = pal[["external"]])) +
  scale_y_continuous(limits = c(0, 70), expand = c(0, 0), breaks = seq(0, 60, 20)) +
  labs(x = "Centre", y = "3-month PSCI (%)") +
  theme(legend.position = "none")

# C：认知域受损率（MRI/CT 随访子集，n = 899）-----------------------------------------------
domain_labels <- c(imp_exec = "Executive/\nvisuospatial", imp_lang = "Language",
                   imp_attn = "Attention", imp_mem = "Memory", out_strict = "Strict\nmulti-domain")

panel_c_counts <- data_analysis |>
  filter(!is.na(imp_exec)) |>
  summarise(across(names(domain_labels), \(x) sum(x == 1)),
            n = n()) |>
  pivot_longer(-n, names_to = "domain", values_to = "events") |>
  mutate(domain = factor(domain, levels = names(domain_labels)))

panel_c_data <- bind_cols(panel_c_counts, wilson(panel_c_counts$events, panel_c_counts$n)) |>
  mutate(domain_label = factor(domain_labels[as.character(domain)], levels = rev(domain_labels)))

panel_c <- panel_c_data |>
  ggplot(aes(100 * estimate, domain_label)) +
  geom_segment(aes(x = 0, xend = 100 * estimate, yend = domain_label), linewidth = 1.6, colour = "#DCE5EE") +
  geom_errorbar(aes(xmin = 100 * conf_low, xmax = 100 * conf_high), width = 0.14, orientation = "y",
                linewidth = 0.4, colour = "grey25") +
  geom_point(size = 2.0, colour = pal[["development"]]) +
  scale_x_continuous(limits = c(0, 32), expand = c(0, 0), breaks = seq(0, 30, 10)) +
  labs(x = "Impaired within domain (%)", y = NULL) +
  theme(axis.text.y = element_text(size = 7))

# D：受损域数分布，按 PSCI 状态 -------------------------------------------------------------
panel_d_data <- data_analysis |>
  filter(!is.na(n_domains_impaired)) |>
  count(out_psci, n_domains_impaired) |>
  group_by(out_psci) |>
  mutate(percent = 100 * n / sum(n)) |>
  ungroup() |>
  mutate(status = factor(if_else(out_psci == 1, "PSCI", "No PSCI"), levels = c("No PSCI", "PSCI")),
         domains = factor(n_domains_impaired, levels = 0:4))

panel_d <- panel_d_data |>
  ggplot(aes(status, percent, fill = domains)) +
  geom_col(width = 0.6, colour = "white", linewidth = 0.2) +
  geom_text(aes(label = if_else(percent >= 5, sprintf("%.0f", percent), "")),
            position = position_stack(vjust = 0.5), size = 6.4 / .pt, colour = "white") +
  scale_fill_manual(values = c(`0` = "#DCE5EE", `1` = "#9DBFD9", `2` = "#5F95BF",
                               `3` = "#2F6C9E", `4` = "#17456E"),
                    labels = c(`0` = "0", `1` = "1", `2` = "2", `3` = "3", `4` = "4")) +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(x = NULL, y = "Participants within group (%)", fill = "Impaired domains") +
  theme(legend.position = "right", legend.direction = "vertical",
        legend.title = element_text(size = 7))

fig2 <- (panel_a | panel_b) / (panel_c | panel_d) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A")

save_figure(fig2, "figure2_outcome_landscape", width_mm = 180, height_mm = 150)
