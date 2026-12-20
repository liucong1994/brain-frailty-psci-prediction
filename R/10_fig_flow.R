# Figure 1：受试者流程 -------------------------------------------------------------

library(tidyverse)
source("R/utils_fig.R")

d <- read_rds("results/descriptive.rds")
counts <- d$flow_counts

reason_short <- c(
  "Onset-to-admission interval >7 days" = "Onset-to-admission >7 days",
  "Pre-stroke mRS ≥2" = "Pre-stroke mRS ≥2",
  "No baseline assessment within 72 h" = "No baseline assessment ≤72 h",
  "Severe psychiatric disorder, substance dependence or cognition-affecting drugs" =
    "Psychiatric disorder or substance use",
  "Ischaemic stroke not confirmed by imaging" = "Stroke not confirmed by imaging",
  "Pre-stroke dementia" = "Pre-stroke dementia",
  "Death before 3-month assessment" = "Died before assessment"
)
screening_lines <- d$excluded_screening |>
  arrange(desc(n)) |>
  mutate(label = str_c(reason_short[reason], " (", n, ")")) |>
  pull(label)

follow_up_lines <- c(
  str_c("No valid 3-month MoCA (", sum(d$follow_up_detail$n[d$follow_up_detail$FU_STATUS %in% c(2, 4)]), ")"),
  str_c("   lost to follow-up (", d$follow_up_detail$n[d$follow_up_detail$FU_STATUS == 2], ")"),
  str_c("   refused (", d$follow_up_detail$n[d$follow_up_detail$FU_STATUS == 4], ")"),
  str_c("Died (", d$follow_up_detail$n[d$follow_up_detail$FU_STATUS == 3], ")"),
  str_c("MoCA not validly administrable (", d$follow_up_detail$n[d$follow_up_detail$FU_STATUS == 5], ")")
)

box <- function(xmin, xmax, ymin, ymax, label, size = 7.3 / .pt, hjust = 0.5, fill = pal[["node"]]) {
  list(
    annotate("rect", xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
             fill = fill, colour = pal[["node_edge"]], linewidth = 0.35),
    annotate("text", x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label,
             size = size, hjust = hjust, lineheight = 1.05)
  )
}

arrow_down <- function(x, y, yend) {
  annotate("segment", x = x, xend = x, y = y, yend = yend,
           linewidth = 0.4, colour = "grey25",
           arrow = arrow(length = unit(2.0, "mm"), type = "closed"))
}

arrow_right <- function(x, xend, y) {
  annotate("segment", x = x, xend = xend, y = y, yend = y,
           linewidth = 0.4, colour = "grey25", linetype = "22",
           arrow = arrow(length = unit(2.0, "mm"), type = "closed"))
}

fig1 <- ggplot() +
  box(2, 42, 90, 98, str_c("Adults with acute ischaemic stroke screened\nn = ", counts$screened)) +
  box(2, 42, 70, 79, str_c("Entered follow-up\nn = ", counts$eligible_after_screening)) +
  box(2, 42, 50, 59, str_c("Included in the cohort\nn = ", counts$included)) +
  box(2, 42, 31, 40, str_c("Analysed\nn = ", counts$analysis)) +
  box(2, 21, 10, 22, str_c("Development cohort\ncentres A–C\nn = ", counts$development)) +
  box(23, 42, 10, 22, str_c("External validation\ncentre D\nn = ", counts$external)) +
  annotate("rect", xmin = 50, xmax = 99, ymin = 75, ymax = 99,
           fill = "white", colour = pal[["node_edge"]], linewidth = 0.35) +
  annotate("text", x = 52, y = 97, hjust = 0,
           label = str_c("Excluded at screening (n = ", sum(d$excluded_screening$n), ")"),
           size = 7.3 / .pt, fontface = "bold") +
  annotate("text", x = 52, y = 94.5, hjust = 0, vjust = 1, label = str_c(screening_lines, collapse = "\n"),
           size = 6.9 / .pt, lineheight = 1.12) +
  annotate("rect", xmin = 50, xmax = 99, ymin = 43.5, ymax = 62,
           fill = "white", colour = pal[["node_edge"]], linewidth = 0.35) +
  annotate("text", x = 52, y = 60, hjust = 0,
           label = str_c("Excluded during follow-up (n = ", sum(d$follow_up_detail$n), ")"),
           size = 7.3 / .pt, fontface = "bold") +
  annotate("text", x = 52, y = 56.5, hjust = 0, vjust = 1, label = str_c(follow_up_lines, collapse = "\n"),
           size = 6.9 / .pt, lineheight = 1.12) +
  arrow_down(22, 90, 79.4) +
  arrow_down(22, 70, 59.4) +
  arrow_down(22, 50, 40.4) +
  annotate("segment", x = 17.5, xend = 17.5, y = 31, yend = 25.5, linewidth = 0.4, colour = "grey25") +
  annotate("segment", x = 32.5, xend = 32.5, y = 31, yend = 25.5, linewidth = 0.4, colour = "grey25") +
  annotate("segment", x = 17.5, xend = 32.5, y = 30, yend = 30, linewidth = 0.4, colour = "grey25") +
  annotate("segment", x = 17.5, xend = 17.5, y = 30, yend = 22.4, linewidth = 0.4, colour = "grey25",
           arrow = arrow(length = unit(2.0, "mm"), type = "closed")) +
  annotate("segment", x = 32.5, xend = 32.5, y = 30, yend = 22.4, linewidth = 0.4, colour = "grey25",
           arrow = arrow(length = unit(2.0, "mm"), type = "closed")) +
  arrow_right(42, 49.6, 74.5) +
  arrow_right(42, 49.6, 54.5) +
  scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) +
  scale_y_continuous(limits = c(7, 99.5), expand = c(0, 0)) +
  theme_void(base_family = "Liberation Sans") +
  theme(plot.margin = margin(2, 2, 2, 2))

save_figure(fig1, "figure1_flow", width_mm = 180, height_mm = 118)
