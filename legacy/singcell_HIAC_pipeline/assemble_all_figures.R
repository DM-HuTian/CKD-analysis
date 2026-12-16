# ============================================================
# assemble_all_figures.R
#   自动把已有 PDF panel 合成 6 个主图 + 4 个补充图
#
# 输出到: ~/brain/paper_figures/assembled/
#
# 用法:
#   source("~/brain/assemble_all_figures.R")
#
# 依赖: magick, patchwork, grid, ggplot2
# ============================================================

# ---- 装包 ----
need <- c("magick","patchwork","grid","ggplot2")
miss <- need[!sapply(need, requireNamespace, quietly = TRUE)]
if (length(miss)) install.packages(miss)

suppressPackageStartupMessages({
  library(magick); library(patchwork); library(grid); library(ggplot2)
})

OUT  <- "~/brain/paper_figures/assembled"
DOWN <- "~/brain/HIAC_downstream"
RES  <- "~/brain/HIAC_output_singleR/results"
PUB  <- "~/brain/HIAC_figures_pub"
PAPER<- "~/brain/paper_figures"
MAIN <- "~/brain/HIAC_output_singleR/figures"  # 主 pipeline 图
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 工具函数: PDF → 可拼接的 ggplot 元素 ----
read_pdf_as_panel <- function(pdf_path, label = NULL,
                              label_size = 16, dens = 150) {
  if (!file.exists(pdf_path)) {
    cat("  [warn] 缺失:", pdf_path, "\n")
    p <- ggplot() + theme_void() +
      annotate("text", x = 0, y = 0,
               label = paste0("Missing:\n", basename(pdf_path)),
               color = "red", size = 4)
    if (!is.null(label))
      p <- p + ggtitle(label) +
        theme(plot.title = element_text(face = "bold", size = label_size,
                                        hjust = 0))
    return(p)
  }
  img <- tryCatch(image_read_pdf(pdf_path, density = dens, pages = 1),
                  error = function(e) {
                    cat("  [warn] 读 PDF 失败:", pdf_path, "\n");
                    NULL })
  if (is.null(img)) {
    p <- ggplot() + theme_void() +
      annotate("text", x = 0, y = 0,
               label = paste0("Failed:\n", basename(pdf_path)),
               color = "orange", size = 4)
  } else {
    g <- rasterGrob(img, interpolate = TRUE)
    p <- ggplot() + annotation_custom(g) + theme_void() +
      theme(plot.margin = margin(2, 2, 2, 2))
  }
  if (!is.null(label))
    p <- p + ggtitle(label) +
      theme(plot.title = element_text(face = "bold", size = label_size,
                                      hjust = 0, margin = margin(b = 2)))
  p
}

# ---- 一个空白占位 panel ----
blank_panel <- function(label, hint = "") {
  ggplot() + theme_void() +
    annotate("text", x = 0, y = 0.6,
             label = label, fontface = "bold", size = 6) +
    annotate("text", x = 0, y = 0.3,
             label = paste0("(放置: ", hint, ")"),
             color = "grey50", size = 4) +
    xlim(-1, 1) + ylim(0, 1)
}

cat("[assemble] 开始合成 figures...\n")

# ============================================================
# Figure 1: 研究设计与单细胞图谱总览
# ============================================================
cat("[assemble] Figure 1...\n")

p1a <- blank_panel("A", "研究设计 cartoon (BioRender 自做)")
p1b <- blank_panel("B", "12 样本临床特征表")
p1c <- read_pdf_as_panel(file.path(PUB, "Fig7_UMAP_overview.pdf"), "C")
p1d <- read_pdf_as_panel(file.path(MAIN, "02_proportions_boxplot.pdf"), "D")

fig1 <- (p1a | p1b) / (p1c) / (p1d) + plot_layout(heights = c(0.6, 1.5, 1))
ggsave(file.path(OUT, "Figure_1_overview.pdf"),
       fig1, width = 13, height = 16, limitsize = FALSE)
cat("  -> Figure_1_overview.pdf\n")

# ============================================================
# Figure 2: 多重独立衰老 metric 收敛证据
# ============================================================
cat("[assemble] Figure 2...\n")

p2a <- read_pdf_as_panel(file.path(PAPER, "Figure_2A_5metric_convergence.pdf"), "A")
p2b <- read_pdf_as_panel(file.path(DOWN, "07_multiclock/01_signature_cor_mGFR_heatmap.pdf"), "B")
p2c <- read_pdf_as_panel(file.path(DOWN, "tier3_01_stochastic/stochastic_age_cor_per_ct.pdf"), "C")
p2d <- read_pdf_as_panel(file.path(DOWN, "03_senescence/senescence_cor_mGFR_heatmap.pdf"), "D")

fig2 <- p2a / (p2b | p2c) / p2d + plot_layout(heights = c(1.4, 1, 1))
ggsave(file.path(OUT, "Figure_2_convergent_metrics.pdf"),
       fig2, width = 14, height = 18, limitsize = FALSE)
cat("  -> Figure_2_convergent_metrics.pdf\n")

# ============================================================
# Figure 3: Tn_CD8 是衰老核心靶点
# ============================================================
cat("[assemble] Figure 3...\n")

p3a <- read_pdf_as_panel(file.path(DOWN, "07_multiclock/02_TnCD8_multisig_panels.pdf"), "A")
p3b <- read_pdf_as_panel(file.path(DOWN, "tier3_01_stochastic/Tn_CD8_stochastic_age_vs_mGFR.pdf"), "B")
p3c <- read_pdf_as_panel(file.path(DOWN, "03_senescence/Tn_CD8_senescence_panels.pdf"), "C")
p3d <- read_pdf_as_panel(file.path(DOWN, "05_pseudotime/02_T_pseudotime_density.pdf"), "D")
p3e <- read_pdf_as_panel(file.path(DOWN, "tier3_05_TnCD8_fate/Naive.CD8.T.cells_naive_vs_effector_axis.pdf"), "E")

fig3 <- p3a / p3c / (p3b | p3e) / p3d +
  plot_layout(heights = c(1, 1, 1, 1.1))
ggsave(file.path(OUT, "Figure_3_TnCD8_target.pdf"),
       fig3, width = 14, height = 22, limitsize = FALSE)
cat("  -> Figure_3_TnCD8_target.pdf\n")

# ============================================================
# Figure 4: 分子机制 (饥饿应激 + AP-1 + 抗原呈递)
# ============================================================
cat("[assemble] Figure 4...\n")

p4a <- read_pdf_as_panel(file.path(DOWN, "01_pathway/Naive.CD8.T.cells..UP_dotplot.pdf"), "A")
p4b <- read_pdf_as_panel(file.path(DOWN, "01_pathway/Naive.CD8.T.cells..DN_dotplot.pdf"), "B")
p4c <- read_pdf_as_panel(file.path(DOWN, "02_TF/TF_activity_focus_heatmap.pdf"),         "C")
p4d <- read_pdf_as_panel(file.path(DOWN, "02_TF/TF_bar_Naive.CD8.T.cells.pdf"),           "D")
p4e <- read_pdf_as_panel(file.path(MAIN, "06_DEG_volcano.pdf"),                            "E")

fig4 <- (p4a | p4b) / p4c / (p4d | p4e) +
  plot_layout(heights = c(1.3, 1, 1.4))
ggsave(file.path(OUT, "Figure_4_mechanism.pdf"),
       fig4, width = 14, height = 18, limitsize = FALSE)
cat("  -> Figure_4_mechanism.pdf\n")

# ============================================================
# Figure 5: CellChat 抗原呈递通讯失能
# ============================================================
cat("[assemble] Figure 5...\n")

p5a <- read_pdf_as_panel(file.path(DOWN, "04_cellchat/01_overall_diff.pdf"),         "A")
p5b <- read_pdf_as_panel(file.path(DOWN, "04_cellchat/03_diff_network_heatmap.pdf"), "B")
p5c <- read_pdf_as_panel(file.path(DOWN, "04_cellchat/04_pathway_MHC-I.pdf"),        "C")
p5d <- read_pdf_as_panel(file.path(DOWN, "04_cellchat/04_pathway_MHC-II.pdf"),       "D")
p5e <- read_pdf_as_panel(file.path(DOWN, "04_cellchat/05_sender_receiver_change.pdf"), "E")

fig5 <- (p5a | p5b) / p5c / p5d / p5e +
  plot_layout(heights = c(1, 1.2, 1.2, 1))
ggsave(file.path(OUT, "Figure_5_communication.pdf"),
       fig5, width = 14, height = 22, limitsize = FALSE)
cat("  -> Figure_5_communication.pdf\n")

# ============================================================
# Figure 6: 整合 - 关键基因 + 稳健性
# ============================================================
cat("[assemble] Figure 6...\n")

p6a <- blank_panel("A", "机制 cartoon (BioRender 自做)")
p6b <- read_pdf_as_panel(file.path(DOWN, "tier3_04_robustness/LOO_per_metric.pdf"), "B")
p6c <- read_pdf_as_panel(file.path(PAPER, "Figure_6C_key_genes_TnCD8_violin.pdf"), "C")
p6d <- read_pdf_as_panel(file.path(DOWN, "tier3_05_TnCD8_fate/Naive.CD8.T.cells_stemness_vs_mGFR.pdf"), "D")

fig6 <- p6a / p6c / (p6b | p6d) +
  plot_layout(heights = c(1, 1.2, 1.3))
ggsave(file.path(OUT, "Figure_6_integration.pdf"),
       fig6, width = 14, height = 18, limitsize = FALSE)
cat("  -> Figure_6_integration.pdf\n")

# ============================================================
# Supp Fig 1: QC + 比例
# ============================================================
cat("[assemble] Supp Fig 1...\n")

ps1a <- blank_panel("A", "QC: nFeature/nCount per sample (自做)")
ps1b <- blank_panel("B", "UMAP by sample 看批次 (自做)")
ps1c <- read_pdf_as_panel(file.path(MAIN, "02_proportions_boxplot.pdf"), "C")
ps1d <- read_pdf_as_panel(file.path(MAIN, "06_violin_aging_score.pdf"), "D")

sf1 <- (ps1a | ps1b) / ps1c / ps1d + plot_layout(heights = c(1, 1, 1))
ggsave(file.path(OUT, "Supp_Fig_1_QC.pdf"), sf1,
       width = 13, height = 18, limitsize = FALSE)

# ============================================================
# Supp Fig 2: 全 ct metric 完整数据
# ============================================================
cat("[assemble] Supp Fig 2...\n")

ps2a <- read_pdf_as_panel(file.path(DOWN, "07_multiclock/01_signature_cor_mGFR_heatmap.pdf"), "A")
ps2b <- read_pdf_as_panel(file.path(DOWN, "03_senescence/senescence_cor_mGFR_heatmap.pdf"), "B")
ps2c <- read_pdf_as_panel(file.path(DOWN, "tier3_01_stochastic/stochastic_age_cor_per_ct.pdf"), "C")
ps2d <- read_pdf_as_panel(file.path(MAIN, "03_aging_pace_boxplot.pdf"), "D")

sf2 <- ps2a / ps2b / (ps2c | ps2d) + plot_layout(heights = c(1, 1, 1))
ggsave(file.path(OUT, "Supp_Fig_2_full_metrics.pdf"), sf2,
       width = 14, height = 22, limitsize = FALSE)

# ============================================================
# Supp Fig 3: 通路 + TF (集合页)
# ============================================================
cat("[assemble] Supp Fig 3...\n")

ps3a <- read_pdf_as_panel(file.path(PUB, "Fig7_UMAP_overview.pdf"), "A")
ps3b <- read_pdf_as_panel(file.path(DOWN, "02_TF/TF_activity_focus_heatmap.pdf"), "B")

# 各 ct 的 TF bar plot
tf_files <- list.files(file.path(DOWN, "02_TF"),
                        pattern = "^TF_bar_.*\\.pdf$", full.names = TRUE)
tf_panels <- lapply(seq_along(tf_files), function(i) {
  read_pdf_as_panel(tf_files[i], paste0("C", i))
})

sf3 <- ps3a / ps3b / patchwork::wrap_plots(tf_panels, ncol = 3) +
  plot_layout(heights = c(1, 1, 1.5))
ggsave(file.path(OUT, "Supp_Fig_3_pathway_TF.pdf"), sf3,
       width = 14, height = 22, limitsize = FALSE)

# ============================================================
# Supp Fig 4: 异质性 + Tn_CD8 子聚类 + Tn_CD4 对照
# ============================================================
cat("[assemble] Supp Fig 4...\n")

ps4a <- read_pdf_as_panel(file.path(DOWN, "tier3_03_heterogeneity/01_heterogeneity_boxplot_top.pdf"), "A")
ps4b <- read_pdf_as_panel(file.path(DOWN, "tier3_03_heterogeneity/02_per_gene_CV_scatter.pdf"), "B")
ps4c <- read_pdf_as_panel(file.path(DOWN, "06_TnCD8_subcluster/02_subcluster_umap.pdf"), "C")
ps4d <- read_pdf_as_panel(file.path(DOWN, "tier3_05_TnCD8_fate/Naive.CD4.T.cells_fate_boxplot.pdf"), "D")
ps4e <- read_pdf_as_panel(file.path(DOWN, "tier3_05_TnCD8_fate/Naive.CD4.T.cells_stemness_vs_mGFR.pdf"), "E")

sf4 <- (ps4a | ps4b) / ps4c / (ps4d | ps4e) +
  plot_layout(heights = c(1, 1, 1))
ggsave(file.path(OUT, "Supp_Fig_4_heterogeneity_sub.pdf"), sf4,
       width = 14, height = 18, limitsize = FALSE)

# ============================================================
cat("\n========== 全部完成 ==========\n")
cat("输出目录: ", OUT, "\n", sep = "")
print(list.files(OUT))
cat("\n建议下一步:\n")
cat("  1. 用 Adobe Illustrator/Inkscape 打开各 PDF, 微调 panel 大小和字号\n")
cat("  2. 标 'A' 'B' 'C' 等 panel letter 的位置可能需要手工调整\n")
cat("  3. Figure 1A 与 Figure 6A (机制 cartoon) 用 BioRender 自做\n")
