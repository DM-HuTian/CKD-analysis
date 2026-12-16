# ============================================================
# make_F3_TnCD8.R
#   Figure 3 (聚焦 Naive CD8 T cells) 各 panel 单独生成
#   设计原则:
#     - 每个 PDF = 一个独立 panel, 无内部标题 (方便 AI 组图加 A/B/C 标注)
#     - 全部统一字体: 11pt sans (Helvetica/Arial)
#     - 全部统一颜色: HIGH=#4DBBD5 cyan, LOW=#E64B35 red, RdBu diverging
#     - 全部统一主题: theme_classic + 简洁 + 边框
#     - 散点图 size + 形状一致, 便于横向比较
#
#   输出 (~/brain/paper_figures/F3_TnCD8/):
#     F3A_Hallmark_vs_mGFR.pdf
#     F3B_Meyer_vs_mGFR.pdf
#     F3C_Tarkhov_vs_mGFR.pdf
#     F3D_Pseudotime_vs_mGFR.pdf
#     F3E_Stemness_vs_mGFR.pdf
#     F3F_Cytotoxic_vs_mGFR.pdf
#     F3G_keygenes_violin.pdf       — 8 基因 2×4 violin
#     F3H_robustness_table.pdf      — Tn_CD8 稳健性森林图
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel); library(patchwork)
  library(Seurat); library(RColorBrewer)
})

OUT  <- "~/brain/paper_figures/F3_TnCD8"
RES  <- "~/brain/HIAC_output_singleR/results"
DOWN <- "~/brain/HIAC_downstream"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 全局美学设置 (所有 panel 共用)
# ============================================================
COL_HIGH <- "#4DBBD5"   # 青蓝
COL_LOW  <- "#E64B35"   # 红
PALETTE  <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(101)

# 统一主题
F3_theme <- theme_classic(base_size = 11, base_family = "sans") +
  theme(
    plot.title       = element_blank(),    # ⭐ 删除 panel title
    plot.subtitle    = element_blank(),
    axis.title       = element_text(size = 11, color = "black"),
    axis.text        = element_text(size = 10, color = "black"),
    axis.line        = element_line(color = "black", linewidth = 0.4),
    axis.ticks       = element_line(color = "black", linewidth = 0.4),
    legend.title     = element_text(size = 10),
    legend.text      = element_text(size = 9),
    legend.position  = "right",
    legend.key.size  = unit(0.4, "cm"),
    panel.grid       = element_blank(),
    panel.background = element_blank(),
    plot.margin      = margin(8, 8, 8, 8)
  )

# 通用散点 panel 函数 (统一形式)
scatter_panel <- function(df, x_col, y_col, x_lab, y_lab,
                          show_label = TRUE) {
  d <- df[!is.na(df[[x_col]]) & !is.na(df[[y_col]]), ]
  if (nrow(d) < 4) return(ggplot() + theme_void())
  ct  <- suppressWarnings(cor.test(d[[x_col]], d[[y_col]], method = "pearson"))
  ann <- sprintf("r = %.3f, p = %.3f", unname(ct$estimate), ct$p.value)
  p <- ggplot(d, aes(x = .data[[x_col]], y = .data[[y_col]])) +
    geom_smooth(method = "lm", se = TRUE,
                color = "grey30", fill = "grey85",
                linetype = "dashed", linewidth = 0.5,
                inherit.aes = TRUE) +
    geom_point(aes(color = group, fill = group),
               shape = 21, size = 4, stroke = 0.6) +
    scale_color_manual(values = c(HIGH = "black", LOW = "black"),
                       guide = "none") +
    scale_fill_manual(values = c(HIGH = COL_HIGH, LOW = COL_LOW),
                      name = "Group") +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.5,
             label = ann, size = 3.4, color = "grey15",
             fontface = "italic") +
    labs(x = x_lab, y = y_lab) +
    F3_theme
  if (show_label) {
    p <- p + ggrepel::geom_text_repel(
      aes(label = sample), size = 2.8, color = "grey25",
      max.overlaps = 100, segment.size = 0.2)
  }
  p
}

# ============================================================
# Panel A: Tn_CD8 Hallmark Senescence × mGFR
# ============================================================
cat("[F3] Panel A: Hallmark Sen vs mGFR\n")
ms <- read.csv(file.path(DOWN, "07_multiclock/multi_signature_per_sample_ct.csv"))
d_A <- subset(ms, celltype == "Naive CD8 T cells")
pA <- scatter_panel(d_A, "mGFR", "Hallmark_Senescence_score",
                    x_lab = "mGFR (mL/min/1.73m²)",
                    y_lab = "Hallmark Senescence score")
ggsave(file.path(OUT, "F3A_Hallmark_vs_mGFR.pdf"),
       pA, width = 4.5, height = 4)

# ============================================================
# Panel B: Tn_CD8 Meyer stochastic × mGFR
# ============================================================
cat("[F3] Panel B: Meyer stochastic vs mGFR\n")
mey <- read.csv(file.path(DOWN, "tier3_01_stochastic/stochastic_age_per_sample_ct.csv"))
d_B <- subset(mey, celltype == "Naive CD8 T cells")
pB <- scatter_panel(d_B, "mGFR", "mean_stoch_age",
                    x_lab = "mGFR (mL/min/1.73m²)",
                    y_lab = "Meyer stochastic age")
ggsave(file.path(OUT, "F3B_Meyer_vs_mGFR.pdf"),
       pB, width = 4.5, height = 4)

# ============================================================
# Panel C: Tn_CD8 Tarkhov RNA × mGFR
# ============================================================
cat("[F3] Panel C: Tarkhov RNA vs mGFR\n")
d_C <- subset(ms, celltype == "Naive CD8 T cells")
pC <- scatter_panel(d_C, "mGFR", "Tarkhov_RNA_score",
                    x_lab = "mGFR (mL/min/1.73m²)",
                    y_lab = "Tarkhov RNA clock score")
ggsave(file.path(OUT, "F3C_Tarkhov_vs_mGFR.pdf"),
       pC, width = 4.5, height = 4)

# ============================================================
# Panel D: Tn_CD8 Pseudotime × mGFR
# ============================================================
cat("[F3] Panel D: Pseudotime vs mGFR\n")
ps <- read.csv(file.path(DOWN, "05_pseudotime/pseudotime_per_sample_ct.csv"))
d_D <- subset(ps, celltype == "Naive CD8 T cells")
pD <- scatter_panel(d_D, "mGFR", "mean_pt",
                    x_lab = "mGFR (mL/min/1.73m²)",
                    y_lab = "Slingshot pseudotime")
ggsave(file.path(OUT, "F3D_Pseudotime_vs_mGFR.pdf"),
       pD, width = 4.5, height = 4)

# ============================================================
# Panel E: Tn_CD8 Stemness × mGFR
# ============================================================
cat("[F3] Panel E: Stemness vs mGFR\n")
ft <- read.csv(file.path(DOWN, "tier3_05_TnCD8_fate/Naive.CD8.T.cells_fate_score_per_sample.csv"))
pE <- scatter_panel(ft, "mGFR", "Stemness_Naive_score",
                    x_lab = "mGFR (mL/min/1.73m²)",
                    y_lab = "Stemness / Naive score")
ggsave(file.path(OUT, "F3E_Stemness_vs_mGFR.pdf"),
       pE, width = 4.5, height = 4)

# ============================================================
# Panel F: Tn_CD8 Cytotoxic × mGFR
# ============================================================
cat("[F3] Panel F: Cytotoxic vs mGFR\n")
pF <- scatter_panel(ft, "mGFR", "Cytotoxic_score",
                    x_lab = "mGFR (mL/min/1.73m²)",
                    y_lab = "Cytotoxic score (GZMB/PRF1/GNLY)")
ggsave(file.path(OUT, "F3F_Cytotoxic_vs_mGFR.pdf"),
       pF, width = 4.5, height = 4)

# ============================================================
# Panel G: Tn_CD8 内 8 个关键基因 violin (2×4)
# ============================================================
cat("[F3] Panel G: Key gene violin\n")
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
obj <- readRDS(SEURAT_RDS)
obj_n8 <- subset(obj, singleR_label == "Naive CD8 T cells")

expr <- if (inherits(obj_n8[["RNA"]], "Assay5")) {
  o2 <- SeuratObject::JoinLayers(obj_n8, assay = "RNA")
  SeuratObject::LayerData(o2, assay = "RNA", layer = "data")
} else slot(obj_n8[["RNA"]], "data")

priority_genes <- c("JUNB","JUN","TXNIP","CCR7","SELL","LEF1","RPL23A","MT-CYB")
priority_genes <- intersect(priority_genes, rownames(obj_n8))

violin_one <- function(g) {
  d <- data.frame(expression = as.numeric(expr[g, ]),
                  group = obj_n8$group)
  m_hi <- mean(d$expression[d$group == "HIGH"])
  m_lo <- mean(d$expression[d$group == "LOW"])
  p_val <- tryCatch(wilcox.test(expression ~ group, data = d)$p.value,
                    error = function(e) NA)
  dir <- if (m_lo > m_hi) "↑ in LOW" else "↓ in LOW"
  ggplot(d, aes(group, expression, fill = group)) +
    geom_violin(scale = "width", trim = TRUE, alpha = .85,
                color = "black", linewidth = 0.3) +
    geom_boxplot(width = .12, fill = "white", outlier.shape = NA,
                 color = "black", linewidth = 0.3) +
    scale_fill_manual(values = c(HIGH = COL_HIGH, LOW = COL_LOW),
                      guide = "none") +
    annotate("text", x = 1.5, y = Inf, hjust = 0.5, vjust = 1.4,
             label = sprintf("p = %.1e", p_val),
             size = 3, color = "grey15", fontface = "italic") +
    labs(title = g, x = NULL, y = "Expression") +
    theme_classic(base_size = 10, base_family = "sans") +
    theme(plot.title       = element_text(face = "bold", size = 11,
                                           hjust = 0.5,
                                           margin = margin(b = 2)),
          axis.title.y     = element_text(size = 10),
          axis.text        = element_text(size = 9, color = "black"),
          axis.line        = element_line(color = "black", linewidth = 0.4),
          panel.grid       = element_blank(),
          plot.margin      = margin(4, 4, 4, 4))
}

violin_plots <- lapply(priority_genes, violin_one)
pG <- patchwork::wrap_plots(violin_plots, nrow = 2)
ggsave(file.path(OUT, "F3G_keygenes_violin.pdf"),
       pG, width = 14, height = 6)

# ============================================================
# Panel H: Tn_CD8 robustness 表 (Pearson/Spearman/Pcor/CI)
# ============================================================
cat("[F3] Panel H: Robustness summary\n")
rb <- read.csv(file.path(DOWN, "tier3_04_robustness/robustness_summary.csv"),
               stringsAsFactors = FALSE)
# 只看 Tn_CD8 相关的
rb_tn <- rb[grepl("Naive CD8", rb$metric), ]

# 长格式: 每个 metric × 每种统计方法 = 一行
rb_long <- rb_tn %>%
  dplyr::select(metric, pearson_r, spearman_r, pcor_r,
                boot_95CI_lo, boot_95CI_hi) %>%
  dplyr::mutate(metric_short = sub(".*: ", "", metric)) %>%
  dplyr::mutate(metric_short = sub(" Naive CD8 T cells.*", "", metric_short))

# 简化 metric 名称
rb_long$metric_short <- gsub("Naive CD8 T cells", "", rb_long$metric_short)
rb_long$metric_short <- trimws(rb_long$metric_short)

rb_plot <- rb_long %>%
  tidyr::pivot_longer(c(pearson_r, spearman_r, pcor_r),
                      names_to = "method", values_to = "r") %>%
  dplyr::mutate(method = factor(method,
                                levels = c("pearson_r","spearman_r","pcor_r"),
                                labels = c("Pearson","Spearman","Partial cor")))

pH <- ggplot(rb_plot, aes(x = r, y = metric_short)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  # bootstrap CI 横线 (用 pearson 的 CI 作为代表)
  geom_errorbarh(data = rb_long,
                 aes(y = metric_short, xmin = boot_95CI_lo,
                     xmax = boot_95CI_hi),
                 color = "grey75", height = 0.15,
                 inherit.aes = FALSE) +
  geom_point(aes(color = method, shape = method), size = 3.5,
             position = position_dodge(width = 0.35)) +
  scale_color_manual(values = c(Pearson = "#0073C2",
                                Spearman = "#EFC000",
                                `Partial cor` = "#868686")) +
  scale_shape_manual(values = c(Pearson = 16, Spearman = 17,
                                `Partial cor` = 15)) +
  scale_x_continuous(limits = c(-1, 1)) +
  labs(x = "Correlation with mGFR", y = NULL,
       color = "Method", shape = "Method") +
  F3_theme +
  theme(legend.position = "top")
ggsave(file.path(OUT, "F3H_robustness.pdf"),
       pH, width = 8, height = 4.5)

# ============================================================
cat("\n========== F3 全部 panel 完成 ==========\n")
cat("输出: ", OUT, "\n", sep = "")
print(list.files(OUT))
cat("\n下一步: 在 Adobe Illustrator 里:\n")
cat("  1. 新建 A4 横版画板 (297×210mm)\n")
cat("  2. File > Place 各 PDF 到对应位置\n")
cat("  3. 用文字工具加 'A.' 'B.' 'C.' ... 标注\n")
