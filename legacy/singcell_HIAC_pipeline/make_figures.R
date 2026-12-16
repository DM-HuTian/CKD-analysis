# ============================================================================
# make_figures.R
#   基于 HIAC_output_singleR/ 已有结果生成发表级图表
#
#   使用:
#     source("~/brain/make_figures.R")
#
#   输入: HIAC_output_singleR/results/*.csv 与 *.rds
#   输出: ~/brain/HIAC_figures_pub/  下的 PDF
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(pheatmap)
  library(RColorBrewer)
})

# ---- 路径配置 ----
RES_DIR  <- "~/brain/HIAC_output_singleR/results"
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
FIG_DIR  <- "~/brain/HIAC_figures_pub"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- 全局美学 ----
GROUP_COLORS  <- c(HIGH = "#4DBBD5", LOW = "#E64B35")
PALETTE_DIV   <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)

theme_pub <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      panel.grid       = element_blank(),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold"),
      legend.position  = "right",
      plot.title       = element_text(face = "bold", size = base_size + 1),
      plot.subtitle    = element_text(size = base_size - 1, color = "grey30")
    )
}

# ---- 加载所有结果 ----
read_csv_safe <- function(p) {
  if (!file.exists(p)) {
    warning("Missing: ", p); return(NULL)
  }
  read.csv(p, stringsAsFactors = FALSE, check.names = FALSE)
}

clock_pred  <- read_csv_safe(file.path(RES_DIR, "03_published_clock_predictions.csv"))
clock_test  <- read_csv_safe(file.path(RES_DIR, "03_aging_pace_group_test.csv"))
score_smp   <- read_csv_safe(file.path(RES_DIR, "04_aging_score_per_sample_celltype.csv"))
score_test  <- read_csv_safe(file.path(RES_DIR, "04_aging_score_group_test.csv"))
deg_all     <- read_csv_safe(file.path(RES_DIR, "05_DEG_mGFR_low_vs_high_all.csv"))
deg_sig     <- read_csv_safe(file.path(RES_DIR, "05_DEG_mGFR_low_vs_high_significant.csv"))
deg_sum     <- read_csv_safe(file.path(RES_DIR, "05_DEG_summary_per_celltype.csv"))
prop_test   <- read_csv_safe(file.path(RES_DIR, "02_proportion_diff_test.csv"))
pb          <- if (file.exists(file.path(RES_DIR, "01_pseudobulk.rds")))
                 readRDS(file.path(RES_DIR, "01_pseudobulk.rds")) else NULL

cat("[info] Loaded results from", RES_DIR, "\n")

# ============================================================================
# Figure 1 — 核心: Naive CD8 T cells aging clock 与 mGFR 关系
# ============================================================================

#' 通用单 ct 散点图: y vs mGFR, 标 sample
plot_scatter <- function(df, y, ylab, ttl, sub = NULL) {
  d <- df
  d$.y <- d[[y]]
  cor_obj <- suppressWarnings(cor.test(d$mGFR, d$.y, method = "pearson"))
  if (is.null(sub))
    sub <- sprintf("Pearson r = %.3f, p = %.3f, n = %d",
                   cor_obj$estimate, cor_obj$p.value, nrow(d))
  ggplot(d, aes(mGFR, .y, color = group)) +
    geom_smooth(method = "lm", se = TRUE,
                color = "grey40", fill = "grey85",
                linetype = "dashed", inherit.aes = FALSE,
                aes(mGFR, .y)) +
    geom_point(size = 3.5) +
    geom_text_repel(aes(label = sample), size = 3, color = "grey20",
                    max.overlaps = 100) +
    scale_color_manual(values = GROUP_COLORS) +
    theme_pub() +
    labs(title = ttl, subtitle = sub,
         x = "mGFR (mL/min/1.73m²)", y = ylab,
         color = "Group")
}

fig1_panels <- list()

# 1A: Tn_CD8 aging score vs mGFR (核心: cor=-0.722, p=0.018)
if (!is.null(score_smp)) {
  d_tn8 <- subset(score_smp, celltype == "Naive CD8 T cells")
  if (nrow(d_tn8) > 0)
    fig1_panels$A <- plot_scatter(
      d_tn8, "mean_diff",
      "Aging score (up − down)",
      "1A. Naive CD8 T cells: aging score vs mGFR")
}

# 1B: Tn_CD8 predicted age vs mGFR (clock)
if (!is.null(clock_pred)) {
  d_tn8c <- subset(clock_pred, celltype == "Naive CD8 T cells")
  if (nrow(d_tn8c) > 0) {
    d_tn8c$mGFR <- as.numeric(d_tn8c$mGFR)
    fig1_panels$B <- plot_scatter(
      d_tn8c, "predicted_age",
      "Predicted age (yr) — Tn_CD8 clock",
      "1B. Naive CD8 T cells: clock predicted age vs mGFR")
  }
}

# 1C: Tn_CD8 aging pace vs mGFR
if (!is.null(clock_pred)) {
  d_tn8c <- subset(clock_pred, celltype == "Naive CD8 T cells")
  if (nrow(d_tn8c) > 0) {
    d_tn8c$mGFR       <- as.numeric(d_tn8c$mGFR)
    d_tn8c$aging_pace <- as.numeric(d_tn8c$aging_pace)
    fig1_panels$C <- plot_scatter(
      d_tn8c, "aging_pace",
      "Aging pace (predicted − actual, yr)",
      "1C. Naive CD8 T cells: clock aging pace vs mGFR")
  }
}

# 1D: Tn_CD8 score 组间 boxplot
if (!is.null(score_smp)) {
  d_tn8 <- subset(score_smp, celltype == "Naive CD8 T cells")
  if (nrow(d_tn8) > 0) {
    p_w <- tryCatch({
      hi <- d_tn8$mean_diff[d_tn8$group == "HIGH"]
      lo <- d_tn8$mean_diff[d_tn8$group == "LOW"]
      wilcox.test(lo, hi, exact = FALSE)$p.value
    }, error = function(e) NA)
    fig1_panels$D <- ggplot(d_tn8, aes(group, mean_diff, fill = group)) +
      geom_boxplot(width = .55, alpha = .7, outlier.shape = NA) +
      geom_jitter(width = .12, size = 3, color = "grey15") +
      ggrepel::geom_text_repel(aes(label = sample), size = 3, color = "grey20") +
      scale_fill_manual(values = GROUP_COLORS) +
      theme_pub() +
      labs(title = "1D. Naive CD8 T cells: score by group",
           subtitle = sprintf("Wilcoxon p = %.3f", p_w),
           x = NULL, y = "Aging score (up − down)",
           fill = "Group")
  }
}

if (length(fig1_panels) == 4) {
  fig1 <- (fig1_panels$A | fig1_panels$B) / (fig1_panels$C | fig1_panels$D) +
    plot_annotation(
      title = "Figure 1. Naive CD8 T cells link mGFR to immune aging",
      theme = theme(plot.title = element_text(face = "bold", size = 14)))
  ggsave(file.path(FIG_DIR, "Fig1_TnCD8_core.pdf"),
         fig1, width = 12, height = 10)
  cat("[fig1] -> Fig1_TnCD8_core.pdf\n")
}

# ============================================================================
# Figure 2 — Th 亚群协同信号 (Th1/Th2/Th17/Treg + Tn_CD8)
# ============================================================================

if (!is.null(score_smp)) {
  th_cts <- c("Naive CD8 T cells", "Th1 cells", "Th2 cells",
              "Th17 cells", "T regulatory cells", "Naive CD4 T cells")
  th_df <- subset(score_smp, celltype %in% th_cts)
  th_df$celltype <- factor(th_df$celltype, levels = th_cts)

  # 2A: 6 个 ct 的 score vs mGFR 散点 + 拟合线
  cors <- th_df %>%
    dplyr::group_by(celltype) %>%
    dplyr::summarise(r = suppressWarnings(cor(mGFR, mean_diff)),
                     p = suppressWarnings(
                       cor.test(mGFR, mean_diff)$p.value),
                     .groups = "drop") %>%
    dplyr::mutate(label = sprintf("r=%.2f, p=%.3f", r, p))

  p2a <- ggplot(th_df, aes(mGFR, mean_diff)) +
    geom_smooth(method = "lm", se = TRUE,
                color = "grey40", fill = "grey88", linetype = "dashed") +
    geom_point(aes(color = group), size = 2.5) +
    geom_text(data = cors, aes(label = label),
              x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3,
              size = 3, fontface = "italic", color = "grey15",
              inherit.aes = FALSE) +
    scale_color_manual(values = GROUP_COLORS) +
    facet_wrap(~ celltype, scales = "free_y", nrow = 2) +
    theme_pub() +
    labs(title = "Figure 2. T cell aging score is anti-correlated with mGFR",
         subtitle = "Coordinated aging signature across CD8 naive and Th subsets",
         x = "mGFR (mL/min/1.73m²)",
         y = "Aging score (up − down)",
         color = "Group")
  ggsave(file.path(FIG_DIR, "Fig2_Tcell_panel.pdf"),
         p2a, width = 11, height = 7)
  cat("[fig2] -> Fig2_Tcell_panel.pdf\n")
}

# ============================================================================
# Figure 3 — Forest plot: 各 ct 的 score-mGFR 相关性 95% CI
# ============================================================================

if (!is.null(score_test) && !is.null(score_smp)) {
  # 重新算每 ct 的相关性 + Fisher z 95% CI
  res <- score_smp %>%
    dplyr::group_by(celltype) %>%
    dplyr::summarise(
      n = sum(!is.na(mean_diff) & !is.na(mGFR)),
      r = suppressWarnings(cor(mean_diff, mGFR, use = "complete.obs")),
      .groups = "drop") %>%
    dplyr::filter(n >= 5, !is.na(r))

  # Fisher z transform
  res$z   <- 0.5 * log((1 + res$r) / (1 - res$r))
  res$se  <- 1 / sqrt(res$n - 3)
  res$z_lo <- res$z - 1.96 * res$se
  res$z_hi <- res$z + 1.96 * res$se
  res$r_lo <- (exp(2*res$z_lo) - 1) / (exp(2*res$z_lo) + 1)
  res$r_hi <- (exp(2*res$z_hi) - 1) / (exp(2*res$z_hi) + 1)

  res <- res %>% dplyr::arrange(r)
  res$celltype <- factor(res$celltype, levels = res$celltype)
  res$signif <- ifelse(res$r_hi < 0 | res$r_lo > 0, "sig", "ns")

  p3 <- ggplot(res, aes(x = r, y = celltype, color = signif)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_errorbarh(aes(xmin = r_lo, xmax = r_hi), height = .25) +
    geom_point(size = 3) +
    scale_color_manual(values = c(sig = "#E64B35", ns = "grey60")) +
    theme_pub() +
    labs(title = "Figure 3. Forest plot: aging score ~ mGFR per cell type",
         subtitle = "Negative r means lower mGFR predicts higher aging score",
         x = "Pearson r (95% CI, Fisher-z)",
         y = NULL, color = "95% CI excludes 0")
  ggsave(file.path(FIG_DIR, "Fig3_forest_score_mGFR.pdf"),
         p3, width = 9, height = 7)
  cat("[fig3] -> Fig3_forest_score_mGFR.pdf\n")
}

# ============================================================================
# Figure 4 — 衰老相关热图
# ============================================================================

# 4A: aging pace 热图 (sample × ct)
if (!is.null(clock_pred)) {
  d <- clock_pred[, c("sample", "celltype", "aging_pace")]
  d$aging_pace <- as.numeric(d$aging_pace)
  mat <- tidyr::pivot_wider(d, names_from = celltype,
                            values_from = aging_pace) %>%
    as.data.frame()
  rownames(mat) <- NULL
  rn <- mat$sample; mat$sample <- NULL
  mat <- as.matrix(mat); rownames(mat) <- rn
  smp_meta <- unique(clock_pred[, c("sample","group","mGFR","actual_age")])
  rownames(smp_meta) <- NULL
  rownames(smp_meta) <- smp_meta$sample
  smp_meta$sample <- NULL

  # NA 用列均值填补
  for (j in seq_len(ncol(mat))) {
    v <- mat[, j]; m <- mean(v, na.rm = TRUE)
    if (!is.finite(m)) m <- 0
    mat[is.na(v), j] <- m
  }

  ann_color <- list(
    group = GROUP_COLORS,
    mGFR  = colorRampPalette(c("#E64B35","white","#4DBBD5"))(100)
  )
  pdf(file.path(FIG_DIR, "Fig4A_aging_pace_heatmap.pdf"),
      width = max(8, 0.4 * ncol(mat) + 3),
      height = 5)
  pheatmap::pheatmap(
    mat,
    annotation_row = smp_meta,
    annotation_colors = ann_color,
    cluster_rows = TRUE, cluster_cols = TRUE,
    color = PALETTE_DIV, breaks = seq(-30, 30, length.out = 101),
    main = "Figure 4A. Aging pace (predicted − actual age)",
    fontsize_row = 9, fontsize_col = 8,
    border_color = NA)
  dev.off()
  cat("[fig4a] -> Fig4A_aging_pace_heatmap.pdf\n")
}

# 4B: aging score (per sample × ct) 热图
if (!is.null(score_smp)) {
  d <- score_smp[, c("sample", "celltype", "mean_diff")]
  mat <- tidyr::pivot_wider(d, names_from = celltype,
                            values_from = mean_diff) %>%
    as.data.frame()
  rownames(mat) <- NULL
  rn <- mat$sample; mat$sample <- NULL
  mat <- as.matrix(mat); rownames(mat) <- rn

  smp_meta2 <- unique(score_smp[, c("sample","group","mGFR","age")])
  rownames(smp_meta2) <- NULL
  rownames(smp_meta2) <- smp_meta2$sample
  smp_meta2$sample <- NULL

  for (j in seq_len(ncol(mat))) {
    v <- mat[, j]; m <- mean(v, na.rm = TRUE)
    if (!is.finite(m)) m <- 0
    mat[is.na(v), j] <- m
  }

  ann_color <- list(
    group = GROUP_COLORS,
    mGFR  = colorRampPalette(c("#E64B35","white","#4DBBD5"))(100)
  )
  pdf(file.path(FIG_DIR, "Fig4B_aging_score_heatmap.pdf"),
      width = max(8, 0.4 * ncol(mat) + 3), height = 5)
  pheatmap::pheatmap(
    mat,
    annotation_row = smp_meta2,
    annotation_colors = ann_color,
    cluster_rows = TRUE, cluster_cols = TRUE,
    scale = "column",
    color = PALETTE_DIV,
    main = "Figure 4B. Aging gene-set score (column z-scored)",
    fontsize_row = 9, fontsize_col = 8,
    border_color = NA)
  dev.off()
  cat("[fig4b] -> Fig4B_aging_score_heatmap.pdf\n")
}

# ============================================================================
# Figure 5 — DEG 火山图 (Tn_CD8, Tn_CD4, NK, Classical mono)
# ============================================================================

if (!is.null(deg_all)) {
  focus_cts <- c("Naive CD8 T cells",
                 "Naive CD4 T cells",
                 "Natural killer cells",
                 "Classical monocytes")
  plots <- lapply(focus_cts, function(ct) {
    d <- subset(deg_all, celltype == ct)
    if (nrow(d) == 0) return(NULL)
    d$logp <- -log10(pmax(d$p_val_adj, 1e-300))
    d$cls <- ifelse(d$is_sig & d$avg_log2FC > 0, "Up_in_LOW",
                    ifelse(d$is_sig & d$avg_log2FC < 0, "Dn_in_LOW", "ns"))
    top_up <- d %>% dplyr::filter(is_sig & avg_log2FC > 0) %>%
                    dplyr::arrange(p_val_adj) %>% head(8)
    top_dn <- d %>% dplyr::filter(is_sig & avg_log2FC < 0) %>%
                    dplyr::arrange(p_val_adj) %>% head(8)
    top <- rbind(top_up, top_dn)
    n_up <- sum(d$cls == "Up_in_LOW")
    n_dn <- sum(d$cls == "Dn_in_LOW")
    ggplot(d, aes(avg_log2FC, logp, color = cls)) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed",
                 color = "grey70") +
      geom_vline(xintercept = c(-0.05, 0.05), linetype = "dashed",
                 color = "grey80") +
      geom_point(size = 0.7, alpha = .65) +
      ggrepel::geom_text_repel(data = top, aes(label = gene),
                               size = 2.6, max.overlaps = 30,
                               box.padding = .3) +
      scale_color_manual(values = c(Up_in_LOW = "#E64B35",
                                    Dn_in_LOW = "#4DBBD5",
                                    ns = "grey80")) +
      theme_pub(9) +
      labs(title = ct,
           subtitle = sprintf("Up in LOW: %d   Down in LOW: %d", n_up, n_dn),
           x = "avg log2FC (LOW − HIGH)", y = "-log10 FDR",
           color = NULL)
  })
  plots <- plots[!sapply(plots, is.null)]
  if (length(plots)) {
    pp <- patchwork::wrap_plots(plots, ncol = 2) +
      plot_annotation(
        title = "Figure 5. DEGs in mGFR-LOW vs HIGH (focus cell types)",
        theme = theme(plot.title = element_text(face = "bold", size = 14)))
    ggsave(file.path(FIG_DIR, "Fig5_DEG_volcano_focus.pdf"),
           pp, width = 11, height = 9)
    cat("[fig5] -> Fig5_DEG_volcano_focus.pdf\n")
  }
}

# ============================================================================
# Figure 6 — Tn_CD8 + Th 子集 top DEG 热图 (sample × gene)
# ============================================================================

if (!is.null(deg_sig) && !is.null(pb)) {
  focus_cts <- c("Naive CD8 T cells",
                 "Th1 cells",
                 "Th2 cells",
                 "T regulatory cells")
  for (ct in focus_cts) {
    d <- subset(deg_sig, celltype == ct)
    if (nrow(d) < 4) next
    top_up <- d %>% dplyr::filter(avg_log2FC > 0) %>%
              dplyr::arrange(p_val_adj) %>% head(10)
    top_dn <- d %>% dplyr::filter(avg_log2FC < 0) %>%
              dplyr::arrange(p_val_adj) %>% head(10)
    top <- rbind(top_up, top_dn)

    keep <- pb$pb_meta$pb_id[pb$pb_meta$celltype == ct]
    if (length(keep) < 2) next
    feats <- intersect(top$gene, rownames(pb$pb_mat))
    if (length(feats) < 4) next
    mat <- pb$pb_mat[feats, keep, drop = FALSE]
    colnames(mat) <- pb$pb_meta[keep, "sample"]

    row_sd <- apply(mat, 1, sd)
    keep_rows <- !is.na(row_sd) & row_sd > 0
    if (sum(keep_rows) < 4) next
    mat <- mat[keep_rows, , drop = FALSE]
    mat[is.na(mat)] <- 0

    annot <- pb$pb_meta[keep, intersect(c("group","mGFR","age","sex"),
                                         colnames(pb$pb_meta))]
    rownames(annot) <- pb$pb_meta[keep, "sample"]
    ann_color <- list(group = GROUP_COLORS,
                      sex   = c(F = "#FBB4AE", M = "#B3CDE3"))

    pdf(file.path(FIG_DIR,
                  paste0("Fig6_DEG_heatmap_", make.names(ct), ".pdf")),
        width = 7, height = max(4, 0.25 * nrow(mat) + 2))
    pheatmap::pheatmap(
      mat, scale = "row",
      annotation_col = annot,
      annotation_colors = ann_color,
      cluster_rows = nrow(mat) > 1,
      cluster_cols = ncol(mat) > 1,
      color = PALETTE_DIV,
      main = paste0("Top DEGs (", nrow(mat), ") | ", ct),
      fontsize_row = 8, fontsize_col = 8,
      border_color = NA)
    dev.off()
    cat("[fig6] -> Fig6_DEG_heatmap_", make.names(ct), ".pdf\n", sep = "")
  }
}

# ============================================================================
# Figure 7 — UMAP + 衰老 score (需要 Seurat 对象)
# ============================================================================

if (file.exists(SEURAT_RDS)) {
  cat("[info] 加载 Seurat for UMAP...\n")
  obj <- readRDS(SEURAT_RDS)

  # 如果没有 UMAP, 跑一遍 (可能在 SingleR 流程后已存在)
  if (!"umap" %in% names(obj@reductions) &&
      !"UMAP" %in% names(obj@reductions)) {
    cat("[info] 没有 UMAP reduction, 跑 RunUMAP...\n")
    if (!"pca" %in% names(obj@reductions))
      obj <- RunPCA(obj, verbose = FALSE)
    obj <- RunUMAP(obj, dims = 1:30, verbose = FALSE)
  }

  # 如果 aging_diff 不在 metadata, 用 AddModuleScore 算一下
  if (!"aging_diff" %in% colnames(obj@meta.data)) {
    AGING_UP <- c("B2M","CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1",
                  "EOMES","CXCR3","KLRG1","TIGIT","LAG3","PDCD1","CTLA4",
                  "S100A8","S100A9","S100A4","IFI27","ISG15","IFI6","MX1",
                  "STAT1","IRF7","OAS1","IFITM3","TRBC1","TRBC2")
    AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28",
                  "RUNX1","RUNX3","FOXP1","BACH2","BCL11B","ETS1","ID3",
                  "S100B","PASK","NELL2","PIK3IP1","LDHB","EEF1A1")
    obj <- AddModuleScore(obj, features = list(intersect(AGING_UP, rownames(obj))),
                          name = "agingUp_",   nbin = 24, ctrl = 50)
    obj <- AddModuleScore(obj, features = list(intersect(AGING_DN, rownames(obj))),
                          name = "agingDown_", nbin = 24, ctrl = 50)
    obj$aging_diff <- obj$agingUp_1 - obj$agingDown_1
  }

  # 检测 ggrastr 是否可用; 不可用就关掉 raster (避免报错)
  use_raster <- requireNamespace("ggrastr", quietly = TRUE)
  if (!use_raster)
    cat("[fig7] ggrastr 未装, 用矢量模式 (PDF 会更大但不报错)\n")

  pA <- DimPlot(obj, group.by = "singleR_label",
                label = TRUE, repel = TRUE, label.size = 2.8,
                raster = use_raster) +
    theme_pub() +
    NoLegend() +
    labs(title = "7A. SingleR Monaco fine annotation",
         subtitle = sprintf("%d cells, %d cell types",
                            ncol(obj),
                            length(unique(obj$singleR_label))))

  pB <- DimPlot(obj, group.by = "group", raster = use_raster,
                cols = GROUP_COLORS, shuffle = TRUE) +
    theme_pub() +
    labs(title = "7B. mGFR group")

  pC <- FeaturePlot(obj, features = "aging_diff",
                    split.by = "group", order = TRUE,
                    cols = c("#3C5488", "#F5F5F5", "#E64B35"),
                    raster = use_raster) &
    theme_pub() &
    labs(title = "7C. Aging score (up − down)")

  fig7 <- (pA | pB) / pC + plot_layout(heights = c(1, 1))
  ggsave(file.path(FIG_DIR, "Fig7_UMAP_overview.pdf"),
         fig7, width = 13, height = 11)
  cat("[fig7] -> Fig7_UMAP_overview.pdf\n")
}

# ============================================================================
# Figure 8 — 通路富集 (需要 clusterProfiler; 失败则跳过)
# ============================================================================

run_enrichment <- function(genes, label, out_pdf) {
  if (!requireNamespace("clusterProfiler", quietly = TRUE) ||
      !requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    cat("[fig8] 跳过通路富集: 未装 clusterProfiler / org.Hs.eg.db\n")
    cat("       安装: BiocManager::install(c('clusterProfiler','org.Hs.eg.db'))\n")
    return(invisible(NULL))
  }
  suppressPackageStartupMessages({
    library(clusterProfiler)
    library(org.Hs.eg.db)
  })

  ent <- bitr(genes, fromType = "SYMBOL",
              toType = "ENTREZID", OrgDb = org.Hs.eg.db) %>% suppressMessages()
  if (nrow(ent) < 5) return(invisible(NULL))

  ego_bp <- enrichGO(ent$ENTREZID, OrgDb = org.Hs.eg.db,
                     ont = "BP", pAdjustMethod = "BH",
                     qvalueCutoff = 0.05, readable = TRUE)
  ekg <- enrichKEGG(ent$ENTREZID, organism = "hsa",
                    pAdjustMethod = "BH", qvalueCutoff = 0.05)

  plots <- list()
  if (!is.null(ego_bp) && nrow(as.data.frame(ego_bp)) > 0) {
    plots$bp <- dotplot(ego_bp, showCategory = 15,
                        title = paste0(label, " — GO BP")) +
      theme_pub(9)
  }
  if (!is.null(ekg) && nrow(as.data.frame(ekg)) > 0) {
    plots$kg <- dotplot(ekg, showCategory = 15,
                        title = paste0(label, " — KEGG")) +
      theme_pub(9)
  }
  if (length(plots) == 0) return(invisible(NULL))

  pp <- patchwork::wrap_plots(plots, ncol = length(plots)) +
    plot_annotation(title = paste0("Pathway enrichment | ", label),
                    theme = theme(plot.title = element_text(face = "bold")))
  ggsave(out_pdf, pp, width = 6 * length(plots), height = 7)
  cat("[fig8] ->", basename(out_pdf), "\n")

  # 保存富集表格
  if (!is.null(ego_bp))
    write.csv(as.data.frame(ego_bp),
              file.path(FIG_DIR,
                        paste0("Fig8_", make.names(label), "_GO_BP.csv")),
              row.names = FALSE)
  if (!is.null(ekg))
    write.csv(as.data.frame(ekg),
              file.path(FIG_DIR,
                        paste0("Fig8_", make.names(label), "_KEGG.csv")),
              row.names = FALSE)
}

if (!is.null(deg_sig)) {
  for (ct in c("Naive CD8 T cells", "Th1 cells", "Th2 cells",
               "T regulatory cells", "Natural killer cells",
               "Classical monocytes")) {
    d <- subset(deg_sig, celltype == ct)
    if (nrow(d) < 10) next
    # 分别富集 LOW 上调与下调
    up <- d$gene[d$avg_log2FC > 0]
    dn <- d$gene[d$avg_log2FC < 0]
    if (length(up) >= 10)
      run_enrichment(up, paste0(ct, " — UP in LOW"),
                     file.path(FIG_DIR,
                               paste0("Fig8_", make.names(ct),
                                      "_enrich_UP.pdf")))
    if (length(dn) >= 10)
      run_enrichment(dn, paste0(ct, " — DOWN in LOW"),
                     file.path(FIG_DIR,
                               paste0("Fig8_", make.names(ct),
                                      "_enrich_DOWN.pdf")))
  }
}

cat("\n========== 全部完成 ==========\n")
cat("Figures dir: ", FIG_DIR, "\n")
cat("Files:\n")
print(list.files(FIG_DIR))
