# 图形统一样式、配色与导出 ---------------------------------------------------------
# 单一来源：所有统计图脚本加载本文件；配色为 CVD 安全的 Okabe–Ito 系变体

library(tidyverse)
library(patchwork)

pal <- c(
  development = "#1F5A92",   # 深蓝：开发集 / 主模型
  external    = "#D55E00",   # 朱红：外部验证 D
  temporal    = "#009E73",   # 蓝绿：时间验证
  loco        = "#7B5E9B",   # 紫：留一中心
  no_psci     = "#9FB3C8",   # 灰蓝：非 PSCI
  psci        = "#D55E00",   # 朱红：PSCI
  comparator  = "#8C8C8C",   # 中性灰：对照模型
  treat_all   = "#4D4D4D",   # 深灰：全部干预
  ref         = "#B3B3B3",   # 参考线
  node        = "#F2F5F8",   # 流程框填充
  node_edge   = "#5B6770"
)

pal_components <- c(
  "Base model (8 predictors)" = "#B8C4D0",
  "Base + BFS total" = "#1F5A92",
  "Base + MTA" = "#7FA8C9",
  "Base + Fazekas (DWMH)" = "#5C8FB8",
  "Base + lacunes" = "#3F77A5",
  "Base + ventricular enlargement" = "#A9B8C7"
)

theme_journal <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = "Liberation Sans") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "grey20"),
      axis.ticks = element_line(linewidth = 0.35, colour = "grey20"),
      axis.ticks.length = unit(1.5, "mm"),
      axis.text = element_text(size = base_size - 1, colour = "grey15"),
      axis.title = element_text(size = base_size, colour = "black"),
      plot.title = element_text(size = base_size, face = "plain", hjust = 0,
                                margin = margin(b = 3)),
      plot.subtitle = element_text(size = base_size - 1, colour = "grey25", hjust = 0),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size, face = "bold", hjust = 0),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1),
      legend.key.size = unit(3.2, "mm"),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.position = "top",
      legend.margin = margin(0, 0, 2, 0),
      panel.grid = element_blank(),
      plot.margin = margin(6, 8, 4, 4),
      plot.tag = element_text(size = base_size + 3, face = "bold")
    )
}

theme_set(theme_journal())

# 导出：TIFF（600 dpi, LZW）与矢量 PDF，另有 150 dpi PNG 供快速审阅
save_figure <- function(plot, name, width_mm, height_mm, dpi = 600) {
  dir.create("figures/preview", recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path("figures", str_c(name, ".pdf")), plot,
         width = width_mm, height = height_mm, units = "mm", device = cairo_pdf, bg = "white")
  ggsave(file.path("figures", str_c(name, ".tiff")), plot,
         width = width_mm, height = height_mm, units = "mm", dpi = dpi,
         device = ragg::agg_tiff, bg = "white", compression = "lzw")
  ggsave(file.path("figures/preview", str_c(name, ".png")), plot,
         width = width_mm, height = height_mm, units = "mm", dpi = 150, bg = "white")
  invisible(plot)
}
