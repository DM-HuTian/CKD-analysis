# ============================================================
# tier3_03_heterogeneity.R
#   单细胞 transcriptome 异质性分析
#
#   假说: 衰老导致 transcriptional noise 升高 (epigenetic dysregulation)
#         → LOW mGFR 组细胞间异质性 > HIGH 组
#
#   3 个 metric:
#     1. Mean pairwise distance (between cells in same ct, same sample)
#        — 越高 = 越异质
#     2. Coefficient of variation (CV) per gene per ct
#        — LOW vs HIGH 比较高 CV 基因数
#     3. SCN1 (Single-Cell Noise) — entropy of expression
#
#   输入: SingleR 注释 Seurat
#   输出: ~/brain/HIAC_downstream/tier3_03_heterogeneity/
# ============================================================

OUT        <- "~/brain/HIAC_downstream/tier3_03_heterogeneity"
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(tidyr)
  library(ggplot2); library(ggrepel); library(matrixStats)
})

# ---- 1. 加载 ----
cat("[t3_03] Loading...\n")
obj <- readRDS(SEURAT_RDS)
get_data <- function(o) {
  a <- o[["RNA"]]
  if (inherits(a, "Assay5")) {
    o <- SeuratObject::JoinLayers(o, assay = "RNA")
    SeuratObject::LayerData(o, assay = "RNA", layer = "data")
  } else slot(a, "data")
}
expr <- get_data(obj)
md   <- obj@meta.data

# 取高变基因加快 (可调)
if (length(VariableFeatures(obj)) == 0)
  obj <- FindVariableFeatures(obj, nfeatures = 2000, verbose = FALSE)
hvg  <- intersect(VariableFeatures(obj)[1:2000], rownames(expr))
expr_hvg <- expr[hvg, , drop = FALSE]
cat("[t3_03] HVG:", length(hvg), "\n")

# ---- 2. Metric 1: 每 sample × ct 的细胞间平均 Euclidean 距离 ----
cat("\n[t3_03] === Metric 1: pairwise distance ===\n")
dist_results <- list()
for (s in unique(md$orig.ident)) {
  for (ct in unique(md$singleR_label)) {
    cells <- rownames(md)[md$orig.ident == s & md$singleR_label == ct]
    if (length(cells) < 20) next      # 需要至少 20 细胞才算
    # 大群体下采样到 200 细胞 (避免计算爆炸)
    if (length(cells) > 200) cells <- sample(cells, 200)
    sub_expr <- t(as.matrix(expr_hvg[, cells, drop = FALSE]))  # cell × gene
    d <- dist(sub_expr)               # Euclidean
    dist_results[[paste(s, ct)]] <- data.frame(
      sample   = s,
      celltype = ct,
      mean_dist  = mean(d),
      median_dist = median(d),
      n_cells    = length(cells),
      stringsAsFactors = FALSE)
  }
  cat(sprintf("  %s done\n", s))
}
dist_df <- do.call(rbind, dist_results)
dist_df <- dist_df %>%
  dplyr::left_join(unique(md[, c("orig.ident","group","mGFR","age","sex")]) %>%
                   dplyr::rename(sample = orig.ident),
                   by = "sample")
write.csv(dist_df, file.path(OUT, "pairwise_distance_per_sample_ct.csv"),
          row.names = FALSE)
cat("[t3_03] -> pairwise_distance_per_sample_ct.csv\n")

# 检验
test_dist <- dist_df %>%
  dplyr::group_by(celltype) %>%
  dplyr::group_modify(~{
    d <- .x
    hi <- d$mean_dist[d$group == "HIGH"]
    lo <- d$mean_dist[d$group == "LOW"]
    if (length(hi) < 3 || length(lo) < 3)
      return(tibble::tibble(p_wilcox = NA, cor_r = NA, cor_p = NA,
                            mean_high = NA, mean_low = NA, delta = NA))
    w <- wilcox.test(lo, hi, exact = FALSE)
    ct <- suppressWarnings(cor.test(d$mean_dist, d$mGFR))
    tibble::tibble(p_wilcox = w$p.value,
                   cor_r    = unname(ct$estimate),
                   cor_p    = ct$p.value,
                   mean_high = mean(hi),
                   mean_low  = mean(lo),
                   delta     = mean(lo) - mean(hi))
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(fdr = p.adjust(p_wilcox, "BH")) %>%
  dplyr::arrange(p_wilcox)
write.csv(test_dist, file.path(OUT, "heterogeneity_test_pairwise_dist.csv"),
          row.names = FALSE)
cat("[t3_03] heterogeneity test (top 10):\n")
print(head(test_dist, 10))

# ---- 3. Metric 2: 每基因 CV in HIGH vs LOW (per ct) ----
cat("\n[t3_03] === Metric 2: gene-level CV ===\n")
cv_results <- list()
focus_cts <- c("Naive CD8 T cells","Th1 cells","Th2 cells","T regulatory cells",
               "Naive CD4 T cells","Natural killer cells","Classical monocytes")
for (ct in intersect(focus_cts, unique(md$singleR_label))) {
  hi_cells <- rownames(md)[md$singleR_label == ct & md$group == "HIGH"]
  lo_cells <- rownames(md)[md$singleR_label == ct & md$group == "LOW"]
  if (length(hi_cells) < 100 || length(lo_cells) < 100) next
  # 下采样到相同细胞数 (避免 n 偏倚)
  n_use <- min(length(hi_cells), length(lo_cells), 500)
  hi_cells <- sample(hi_cells, n_use)
  lo_cells <- sample(lo_cells, n_use)
  e_hi <- as.matrix(expr_hvg[, hi_cells])
  e_lo <- as.matrix(expr_hvg[, lo_cells])
  cv_hi <- matrixStats::rowSds(e_hi) / (matrixStats::rowMeans2(e_hi) + 1e-6)
  cv_lo <- matrixStats::rowSds(e_lo) / (matrixStats::rowMeans2(e_lo) + 1e-6)
  cv_results[[ct]] <- data.frame(
    celltype = ct,
    gene     = rownames(expr_hvg),
    cv_high  = cv_hi,
    cv_low   = cv_lo,
    delta_cv = cv_lo - cv_hi,
    stringsAsFactors = FALSE)
}
cv_df <- do.call(rbind, cv_results)
write.csv(cv_df, file.path(OUT, "per_gene_CV.csv"), row.names = FALSE)

# 每 ct 总 CV (summary): 多少 genes 在 LOW 组 CV 升高
cv_summary <- cv_df %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(
    n_genes        = dplyr::n(),
    mean_cv_high   = mean(cv_high, na.rm = TRUE),
    mean_cv_low    = mean(cv_low,  na.rm = TRUE),
    delta_cv_mean  = mean(delta_cv, na.rm = TRUE),
    n_cv_up_in_low = sum(delta_cv > 0.05, na.rm = TRUE),
    n_cv_dn_in_low = sum(delta_cv < -0.05, na.rm = TRUE),
    pct_up_in_low  = round(100 * sum(delta_cv > 0, na.rm = TRUE) / n_genes, 1),
    .groups = "drop")
write.csv(cv_summary, file.path(OUT, "CV_summary_per_ct.csv"), row.names = FALSE)
cat("[t3_03] CV summary:\n")
print(cv_summary)

# ---- 4. 可视化 ----
# 4A. Distance heterogeneity boxplot per ct
top_ct <- head(test_dist$celltype, 8)
plot_df <- subset(dist_df, celltype %in% top_ct)
p1 <- ggplot(plot_df, aes(x = group, y = mean_dist, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = .7) +
  geom_jitter(width = .15, size = 1.5, color = "grey15") +
  facet_wrap(~ celltype, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = c(HIGH = "#4DBBD5", LOW = "#E64B35")) +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold")) +
  labs(title = "Cell-cell heterogeneity (mean pairwise distance)",
       subtitle = "Higher = more heterogeneous transcriptome",
       x = NULL, y = "Mean pairwise Euclidean distance",
       fill = "mGFR group")
ggsave(file.path(OUT, "01_heterogeneity_boxplot_top.pdf"),
       p1, width = 11, height = 6)

# 4B. CV mean-vs-mean scatter (LOW vs HIGH) per ct
if (nrow(cv_df) > 0) {
  p2 <- ggplot(cv_df, aes(cv_high, cv_low)) +
    geom_point(alpha = .15, size = .6, color = "grey40") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "red") +
    facet_wrap(~ celltype, ncol = 3, scales = "fixed") +
    coord_equal() +
    theme_classic(base_size = 10) +
    theme(strip.background = element_blank(),
          strip.text = element_text(face = "bold")) +
    labs(title = "Per-gene coefficient of variation (LOW vs HIGH)",
         subtitle = "Above red line = noisier in LOW",
         x = "CV in HIGH group", y = "CV in LOW group")
  ggsave(file.path(OUT, "02_per_gene_CV_scatter.pdf"),
         p2, width = 11, height = 9)
}

# 4C. Tn_CD8 异质性散点 vs mGFR (核心)
tn8 <- subset(dist_df, celltype == "Naive CD8 T cells")
if (nrow(tn8) >= 6) {
  ct_obj <- suppressWarnings(cor.test(tn8$mGFR, tn8$mean_dist))
  p3 <- ggplot(tn8, aes(mGFR, mean_dist, color = group)) +
    geom_smooth(method = "lm", se = TRUE,
                color = "grey40", fill = "grey88", linetype = "dashed") +
    geom_point(size = 4) +
    geom_text_repel(aes(label = sample), size = 3) +
    scale_color_manual(values = c(HIGH = "#4DBBD5", LOW = "#E64B35")) +
    theme_classic(base_size = 12) +
    labs(title = "Tn_CD8 transcriptome heterogeneity vs mGFR",
         subtitle = sprintf("r = %.3f, p = %.3f",
                            ct_obj$estimate, ct_obj$p.value),
         x = "mGFR (mL/min/1.73m²)",
         y = "Mean pairwise distance (within sample)",
         color = "Group")
  ggsave(file.path(OUT, "03_TnCD8_heterogeneity_vs_mGFR.pdf"),
         p3, width = 7, height = 5.5)
}

cat("\n[t3_03] 输出:\n"); print(list.files(OUT))
cat("\n关键解读:\n")
cat("  - heterogeneity_test_pairwise_dist.csv: cor_r < 0 = LOW 异质性更高\n")
cat("  - CV_summary_per_ct.csv: pct_up_in_low > 50% 说明大部分基因变得更 noisy\n")
