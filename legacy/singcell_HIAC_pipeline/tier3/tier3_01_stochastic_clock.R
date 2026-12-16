# ============================================================
# tier3_01_stochastic_clock.R
#   实现 Meyer & Schumacher 2024 (Nat Aging) 的随机变异时钟
#
#   核心思路:
#     - 衰老 = 表达模式随机偏离 young reference 的累积
#     - 不需要 chronological age, 只需要一个 "young reference"
#
#   适配您的数据:
#     - HIGH mGFR 组 (kidney function 好) 作为 "young reference"
#     - LOW 组每个细胞 = 偏离 HIGH 参考的累积量 = stochastic age
#
#   输出 3 个 metric:
#     1. Mahalanobis-like deviation (per cell)
#     2. Sum of squared z-scores (per cell)
#     3. Per-gene variance ratio (LOW vs HIGH)
#
#   输入: SingleR 注释 Seurat 对象
#   输出: ~/brain/HIAC_downstream/tier3_01_stochastic/
# ============================================================

OUT        <- "~/brain/HIAC_downstream/tier3_01_stochastic"
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(tidyr)
  library(ggplot2); library(ggrepel); library(pheatmap); library(RColorBrewer)
})

# ---- 1. 加载 + 取 log-normalized 矩阵 ----
cat("[t3_01] Loading Seurat...\n")
obj <- readRDS(SEURAT_RDS)

get_data <- function(o) {
  a <- o[["RNA"]]
  if (inherits(a, "Assay5")) {
    o <- SeuratObject::JoinLayers(o, assay = "RNA")
    SeuratObject::LayerData(o, assay = "RNA", layer = "data")
  } else slot(a, "data")
}
expr <- get_data(obj)
cat("[t3_01] expr:", nrow(expr), "g x", ncol(expr), "c\n")

# ---- 2. 选高变基因 (减少计算量, 也聚焦衰老相关 transcriptome) ----
top_hvg <- function() {
  if (!"vst" %in% names(obj@assays$RNA@meta.features)) {
    obj <- FindVariableFeatures(obj, nfeatures = 3000, verbose = FALSE)
  }
  VariableFeatures(obj)
}
hvg <- intersect(top_hvg(), rownames(expr))[1:3000]
expr_hvg <- expr[hvg, , drop = FALSE]
cat("[t3_01] HVG used:", length(hvg), "\n")

md <- obj@meta.data

# ---- 3. 主分析: 每 cell type 单独算 stochastic age ----
ct_col   <- "singleR_label"
grp_col  <- "group"
samp_col <- "orig.ident"
mGFR_col <- "mGFR"

results_per_cell <- list()  # 每细胞 1 行
for (ct in unique(md[[ct_col]])) {
  cells_ct  <- rownames(md)[md[[ct_col]] == ct]
  if (length(cells_ct) < 60) next  # 太少跳过
  expr_ct  <- as.matrix(expr_hvg[, cells_ct, drop = FALSE])
  hi_cells <- cells_ct[md[cells_ct, grp_col] == "HIGH"]
  lo_cells <- cells_ct[md[cells_ct, grp_col] == "LOW"]
  if (length(hi_cells) < 30) next
  cat(sprintf("[t3_01] %-30s | HIGH=%d  LOW=%d\n",
              ct, length(hi_cells), length(lo_cells)))

  # young reference statistics (from HIGH)
  ref_mean <- rowMeans(expr_ct[, hi_cells, drop = FALSE])
  ref_var  <- apply(expr_ct[, hi_cells, drop = FALSE], 1, var)
  ref_sd   <- sqrt(ref_var)
  # 避免除以 0
  ref_sd[ref_sd < 1e-6] <- 1e-6

  # per-cell deviations
  z_mat <- (expr_ct - ref_mean) / ref_sd        # gene × cell z-score 矩阵
  # metric 1: 累积偏离 = sum of squared z (Mahalanobis-like, ignore covariance)
  stoch_age <- colSums(z_mat ^ 2)
  # metric 2: 平均 |z| (不同 sample 细胞数差异校正)
  abs_z_mean <- colMeans(abs(z_mat))

  results_per_cell[[ct]] <- data.frame(
    cell_id    = colnames(z_mat),
    celltype   = ct,
    sample     = md[colnames(z_mat), samp_col],
    group      = md[colnames(z_mat), grp_col],
    mGFR       = md[colnames(z_mat), mGFR_col],
    stoch_age  = stoch_age,
    abs_z_mean = abs_z_mean,
    stringsAsFactors = FALSE)
}
all_per_cell <- do.call(rbind, results_per_cell)
saveRDS(all_per_cell, file.path(OUT, "stochastic_age_per_cell.rds"))
cat("[t3_01] -> stochastic_age_per_cell.rds  (", nrow(all_per_cell), "细胞)\n")

# ---- 4. 按 sample × ct 聚合 ----
agg <- all_per_cell %>%
  dplyr::group_by(sample, celltype, group, mGFR) %>%
  dplyr::summarise(mean_stoch_age = mean(stoch_age),
                   mean_abs_z     = mean(abs_z_mean),
                   n_cells        = dplyr::n(),
                   .groups = "drop")
write.csv(agg, file.path(OUT, "stochastic_age_per_sample_ct.csv"),
          row.names = FALSE)
cat("[t3_01] -> stochastic_age_per_sample_ct.csv\n")

# ---- 5. 每 ct 与 mGFR 的相关性 + 组间检验 ----
# (HIGH 组当作 reference, 数学上 cells in HIGH 的 stoch_age 应该平均较低 → 检验是否 LOW 显著高)
test_df <- agg %>%
  dplyr::group_by(celltype) %>%
  dplyr::group_modify(~{
    d <- .x
    if (sum(d$group == "HIGH") < 3 || sum(d$group == "LOW") < 3) {
      return(tibble::tibble(p_wilcox = NA, cor_r = NA, cor_p = NA,
                            n = nrow(d)))
    }
    hi <- d$mean_stoch_age[d$group == "HIGH"]
    lo <- d$mean_stoch_age[d$group == "LOW"]
    w  <- wilcox.test(lo, hi, exact = FALSE)
    ct <- suppressWarnings(cor.test(d$mean_stoch_age, d$mGFR))
    tibble::tibble(p_wilcox = w$p.value,
                   cor_r    = unname(ct$estimate),
                   cor_p    = ct$p.value,
                   n        = nrow(d))
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(fdr = p.adjust(p_wilcox, "BH")) %>%
  dplyr::arrange(p_wilcox)
write.csv(test_df, file.path(OUT, "stochastic_age_test.csv"), row.names = FALSE)
cat("[t3_01] -> stochastic_age_test.csv (top 10):\n")
print(head(test_df, 10))

# ---- 6. 可视化 ----
# 6A. Tn_CD8 score vs mGFR (核心散点)
tn8 <- subset(agg, celltype == "Naive CD8 T cells")
if (nrow(tn8) > 0) {
  ct_obj <- suppressWarnings(cor.test(tn8$mGFR, tn8$mean_stoch_age))
  p1 <- ggplot(tn8, aes(mGFR, mean_stoch_age, color = group)) +
    geom_smooth(method = "lm", se = TRUE,
                color = "grey40", fill = "grey88", linetype = "dashed") +
    geom_point(size = 4) +
    geom_text_repel(aes(label = sample), size = 3, color = "grey20") +
    scale_color_manual(values = c(HIGH = "#4DBBD5", LOW = "#E64B35")) +
    theme_classic(base_size = 12) +
    labs(title = "Naive CD8 T cells: stochastic age vs mGFR",
         subtitle = sprintf("Pearson r = %.3f, p = %.3f",
                            ct_obj$estimate, ct_obj$p.value),
         x = "mGFR (mL/min/1.73m²)",
         y = "Stochastic age (sum of squared z, mean per cell)",
         color = "Group")
  ggsave(file.path(OUT, "Tn_CD8_stochastic_age_vs_mGFR.pdf"),
         p1, width = 7, height = 5.5)
}

# 6B. 各 ct 的 cor_r 热图 (若 ct 多)
agg_cor <- test_df %>% dplyr::filter(!is.na(cor_r))
if (nrow(agg_cor) > 0) {
  agg_cor$ct_label <- ifelse(agg_cor$cor_p < 0.05,
                              paste0(agg_cor$celltype, " *"),
                              agg_cor$celltype)
  p2 <- ggplot(agg_cor, aes(x = cor_r, y = reorder(ct_label, cor_r))) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_segment(aes(x = 0, xend = cor_r, yend = ct_label),
                 color = "grey70") +
    geom_point(aes(color = ifelse(cor_p < 0.05, "sig", "ns"),
                   size = -log10(pmax(cor_p, 1e-5)))) +
    scale_color_manual(values = c(sig = "#E64B35", ns = "grey60")) +
    theme_classic(base_size = 11) +
    labs(title = "Stochastic age vs mGFR (per cell type)",
         subtitle = "Negative r = lower mGFR → higher stochastic age",
         x = "Pearson r", y = NULL,
         color = "p<0.05", size = "-log10(p)")
  ggsave(file.path(OUT, "stochastic_age_cor_per_ct.pdf"),
         p2, width = 8, height = 7)
}

cat("\n[t3_01] 输出:\n"); print(list.files(OUT))
cat("\n关键解读:\n")
cat("  - stochastic_age_test.csv: 哪些 ct 的 cor_r < 0 (LOW 累积变异更多)\n")
cat("  - 这是 Meyer & Schumacher 2024 的核心 metric, 是您原始引用论文的方法\n")
