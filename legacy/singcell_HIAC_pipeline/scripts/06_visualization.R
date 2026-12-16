# ============================================================
# 06_visualization.R
#   - UMAP 叠加 aging score
#   - 各 cell type aging score 的 violin (mGFR 高低组)
#   - tAge clock top 贡献基因热图
#   - DEG 火山图
# ============================================================

.this_dir <- tryCatch({
  args <- commandArgs(trailingOnly = FALSE)
  m    <- grep("^--file=", args, value = TRUE)
  if (length(m)) dirname(normalizePath(sub("^--file=", "", m[1])))
  else { of <- sys.frame(1)$ofile
         if (!is.null(of)) dirname(normalizePath(of)) else getwd() }
}, error = function(e) getwd())
if (!exists("PROJECT_DIR")) source(file.path(.this_dir, "00_setup.R"))

theme_paper <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(strip.background = element_blank(),
          strip.text       = element_text(face = "bold"),
          legend.position  = "right",
          plot.title       = element_text(face = "bold"))
}

# ---------- 1. UMAP 叠加 aging score ----------
plot_umap_aging <- function(obj, out_pdf) {
  if (!"agingUp_score" %in% colnames(obj@meta.data)) {
    message("[06] 没有 aging score, 跳过 UMAP."); return(invisible())
  }
  p1 <- FeaturePlot(obj, features = "aging_diff",
                    split.by = META_GROUP, order = TRUE,
                    cols = c("#3C5488", "#F5F5F5", "#E64B35")) &
    theme_paper() &
    labs(title = "Aging score (up - down)")
  p2 <- DimPlot(obj, group.by = META_CELLTYPE, label = TRUE,
                repel = TRUE, label.size = 3) +
    theme_paper() +
    labs(title = "Cell-type annotation")
  ggsave(out_pdf, patchwork::wrap_plots(p2, p1, ncol = 1),
         width = 12, height = 10)
}

# ---------- 2. Violin: 各 ct aging score ----------
plot_violin_score <- function(obj, out_pdf) {
  if (!"aging_diff" %in% colnames(obj@meta.data)) return(invisible())
  d <- obj@meta.data
  d$.group <- d[[META_GROUP]]
  d$.ct    <- d[[META_CELLTYPE]]

  p <- ggplot(d, aes(x = .group, y = aging_diff, fill = .group)) +
    geom_violin(scale = "width", trim = TRUE, alpha = .8) +
    geom_boxplot(width = .15, outlier.size = .3, alpha = .7) +
    facet_wrap(~ .ct, scales = "free_y") +
    scale_fill_manual(values = setNames(c("#4DBBD5", "#E64B35"),
                                        c(GROUP_HIGH, GROUP_LOW))) +
    theme_paper() +
    labs(x = NULL, y = "Aging score (up - down)",
         fill = "mGFR group",
         title = "Aging score by cell type")
  ggsave(out_pdf, p, width = 12, height = 9)
}

# ---------- 3. 论文 clock top 贡献基因热图 ----------
#   使用论文 Table S3 系数表的 abs(coefficient) 排名,
#   显示这些"clock-driver"基因在您数据中的表达模式
plot_clock_top_genes <- function(coef_csv, pred_csv, pb, out_pdf,
                                 top_n_per_ct = 15,
                                 max_celltypes = 6) {
  if (!file.exists(coef_csv)) {
    message("[06] 找不到论文系数表, 跳过 clock heatmap."); return(invisible())
  }
  coef <- read.csv(coef_csv, stringsAsFactors = FALSE, check.names = FALSE)
  colnames(coef) <- tolower(colnames(coef))

  # 排名: 用 aging pace 显著性最高的 top N ct
  top_cts <- if (file.exists(pred_csv)) {
    test <- read.csv(pred_csv, stringsAsFactors = FALSE)
    head(test$celltype, max_celltypes)
  } else {
    head(unique(coef$celltype), max_celltypes)
  }

  for (ct in top_cts) {
    cf <- coef %>%
      dplyr::filter(celltype == ct,
                    feature != "(Intercept)", feature != "sex") %>%
      dplyr::mutate(abs_c = abs(coefficient)) %>%
      dplyr::arrange(dplyr::desc(abs_c)) %>%
      head(top_n_per_ct)
    if (nrow(cf) == 0) next

    keep_ids <- pb$pb_meta$pb_id[pb$pb_meta$celltype == ct]
    if (length(keep_ids) < 2) next
    feats <- intersect(cf$feature, rownames(pb$pb_mat))
    if (length(feats) == 0) next
    mat <- pb$pb_mat[feats, keep_ids, drop = FALSE]
    colnames(mat) <- pb$pb_meta[keep_ids, "sample"]

    annot <- pb$pb_meta[keep_ids, c("group", "mGFR", "age", "sex")]
    rownames(annot) <- pb$pb_meta[keep_ids, "sample"]

    pdf(file.path(dirname(out_pdf),
                  paste0("06_clock_topgenes_", make.names(ct), ".pdf")),
        width = 7, height = max(4, 0.25 * nrow(mat) + 2))
    pheatmap::pheatmap(
      mat,
      scale = "row",
      annotation_col = annot,
      cluster_rows = TRUE, cluster_cols = TRUE,
      color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
      main = paste0("Top ", nrow(mat), " clock-driver genes | ", ct),
      fontsize_row = 8, fontsize_col = 8
    )
    dev.off()
  }
}

# ---------- 3b. Aging-pace 热图 (sample × celltype) ----------
plot_pace_heatmap <- function(pred_csv, out_pdf) {
  if (!file.exists(pred_csv)) return(invisible())
  pred <- read.csv(pred_csv, stringsAsFactors = FALSE)
  if (nrow(pred) == 0) return(invisible())
  mat <- pred %>%
    dplyr::select(sample, celltype, aging_pace) %>%
    tidyr::pivot_wider(names_from = celltype, values_from = aging_pace) %>%
    tibble::column_to_rownames("sample")
  mat <- as.matrix(mat)

  smp_meta <- pred %>%
    dplyr::select(sample, group, mGFR, actual_age) %>%
    dplyr::distinct() %>%
    tibble::column_to_rownames("sample")

  pdf(out_pdf, width = max(7, 0.4 * ncol(mat) + 3),
      height = max(5, 0.25 * nrow(mat) + 3))
  pheatmap::pheatmap(
    mat,
    annotation_row = smp_meta,
    cluster_rows = TRUE, cluster_cols = TRUE,
    color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
    main = "Aging pace (predicted - actual age) per sample × celltype",
    fontsize_row = 8, fontsize_col = 8,
    na_col = "grey90"
  )
  dev.off()
}

# ---------- 4. DEG 火山图 ----------
plot_deg_volcano <- function(deg_csv, out_pdf, top_label = 10) {
  deg <- read.csv(deg_csv, stringsAsFactors = FALSE)
  if (nrow(deg) == 0) return(invisible())
  cts <- unique(deg$celltype)
  plots <- lapply(cts, function(ct) {
    d <- subset(deg, celltype == ct)
    d$logp <- -log10(pmax(d$p_val_adj, 1e-300))
    d$cls  <- ifelse(d$is_sig & d$avg_log2FC > 0, "Up_in_low",
                     ifelse(d$is_sig & d$avg_log2FC < 0, "Dn_in_low",
                            "ns"))
    top   <- d %>% dplyr::filter(is_sig) %>%
      dplyr::arrange(p_val_adj) %>% head(top_label)
    ggplot(d, aes(avg_log2FC, logp, color = cls)) +
      geom_point(size = .7, alpha = .7) +
      ggrepel::geom_text_repel(data = top,
                               aes(label = gene), size = 2.6,
                               max.overlaps = 30) +
      scale_color_manual(values = c(Up_in_low = "#E64B35",
                                    Dn_in_low = "#4DBBD5",
                                    ns        = "grey80")) +
      theme_paper(base_size = 9) +
      labs(title = ct, x = "avg log2FC (low - high)", y = "-log10 FDR")
  })
  if (requireNamespace("patchwork", quietly = TRUE)) {
    n  <- length(plots)
    nc <- min(3, n)
    nr <- ceiling(n / nc)
    pp <- patchwork::wrap_plots(plots, ncol = nc) +
      patchwork::plot_annotation(
        title = "DEGs: mGFR-low vs mGFR-high (per cell type)")
    ggsave(out_pdf, pp,
           width = 4.5 * nc, height = 4 * nr, limitsize = FALSE)
  }
}

# ---------- 执行 ----------
if (!interactive() && sys.nframe() == 0) {
  if (!requireNamespace("patchwork", quietly = TRUE))
    install.packages("patchwork")
  library(patchwork)

  # --- UMAP & violin ---
  rds <- file.path(RESULTS_DIR, "04_seurat_with_score.rds")
  if (file.exists(rds)) {
    obj <- readRDS(rds)
    plot_umap_aging(obj, file.path(FIGURES_DIR, "06_umap_aging.pdf"))
    plot_violin_score(obj, file.path(FIGURES_DIR, "06_violin_aging_score.pdf"))
  }

  # --- Clock-driver gene heatmap & aging-pace heatmap ---
  pb_rds   <- file.path(RESULTS_DIR, "01_pseudobulk.rds")
  pred_csv <- file.path(RESULTS_DIR, "03_aging_pace_group_test.csv")
  if (file.exists(pb_rds) && file.exists(PUBLISHED_COEFS_CSV)) {
    pb <- readRDS(pb_rds)
    plot_clock_top_genes(
      coef_csv = PUBLISHED_COEFS_CSV,
      pred_csv = pred_csv,
      pb       = pb,
      out_pdf  = file.path(FIGURES_DIR, "06_clock_topgenes.pdf")
    )
  }
  pace_pred_csv <- file.path(RESULTS_DIR, "03_published_clock_predictions.csv")
  if (file.exists(pace_pred_csv)) {
    plot_pace_heatmap(pace_pred_csv,
                      file.path(FIGURES_DIR, "06_aging_pace_heatmap.pdf"))
  }

  # --- DEG 火山 ---
  deg_csv <- file.path(RESULTS_DIR, "05_DEG_mGFR_low_vs_high_all.csv")
  if (file.exists(deg_csv)) {
    plot_deg_volcano(deg_csv, file.path(FIGURES_DIR, "06_DEG_volcano.pdf"))
  }

  message("[06] 所有可视化已写入 ", FIGURES_DIR)
}
