# ============================================================
# make_paper_figures.R
#   合成论文级图表 (基于已有 csv/rds 重组)
#
#   输出: ~/brain/paper_figures/
#     Figure_2A_5metric_convergence.pdf      (5 metric × ct 主热图)
#     Figure_6C_key_genes_TnCD8_violin.pdf   (8 关键基因 violin)
#     SuppTable_S2_all_metrics_per_ct.csv    (合成主表)
#
#   用法: source("~/brain/make_paper_figures.R")
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(patchwork)
  library(pheatmap); library(RColorBrewer)
  library(Seurat)
})

PAPER <- "~/brain/paper_figures"
dir.create(PAPER, showWarnings = FALSE, recursive = TRUE)

RES   <- "~/brain/HIAC_output_singleR/results"
DOWN  <- "~/brain/HIAC_downstream"

# ============================================================
# 1. 合成主表 (5 metric × 全 ct, Pearson r vs mGFR)
# ============================================================
cat("[fig] 合成 5 metric × ct 主表...\n")
m1 <- tryCatch(read.csv(file.path(RES, "04_aging_score_group_test.csv")), error = function(e) NULL)
if (!is.null(m1))
  m1 <- m1 |> dplyr::transmute(celltype, metric = "Ping_aging_score",
                                cor_r = cor_mGFR, p = cor_p)

m2 <- tryCatch(read.csv(file.path(DOWN, "07_multiclock/multi_signature_test.csv")),
               error = function(e) NULL)
if (!is.null(m2))
  m2 <- m2 |> dplyr::filter(signature %in% c("Hallmark_Senescence","Tarkhov_RNA",
                                              "GenAge_Core","SenMayo")) |>
              dplyr::transmute(celltype, metric = signature, cor_r, p = cor_p)

m3 <- tryCatch(read.csv(file.path(DOWN, "tier3_01_stochastic/stochastic_age_test.csv")),
               error = function(e) NULL)
if (!is.null(m3))
  m3 <- m3 |> dplyr::transmute(celltype, metric = "Meyer_stochastic",
                                cor_r, p = cor_p)

m4 <- tryCatch(read.csv(file.path(RES, "03_aging_pace_group_test.csv")), error = function(e) NULL)
if (!is.null(m4))
  m4 <- m4 |> dplyr::transmute(celltype, metric = "Clock_pace",
                                cor_r = cor_mGFR, p = cor_p)

main_table <- dplyr::bind_rows(m1, m2, m3, m4) |>
  dplyr::mutate(direction = ifelse(cor_r < 0,
                                   "Aging UP in LOW mGFR",
                                   "Aging DOWN in LOW mGFR")) |>
  dplyr::arrange(metric, p)

write.csv(main_table,
          file.path(PAPER, "SuppTable_S2_all_metrics_per_ct.csv"),
          row.names = FALSE)
cat("  -> SuppTable_S2_all_metrics_per_ct.csv (", nrow(main_table), "行)\n")

# ============================================================
# 2. Figure 2A 主热图: 5 metric × top 12 ct
# ============================================================
cat("[fig] 画 Figure 2A 主热图...\n")

mat <- main_table |>
  dplyr::select(celltype, metric, cor_r) |>
  tidyr::pivot_wider(names_from = metric, values_from = cor_r,
                     values_fn = list(cor_r = mean)) |>
  tibble::column_to_rownames("celltype") |>
  as.matrix()

# 选 |mean cor_r| 最高的 top 12 ct
ct_score   <- abs(rowMeans(mat, na.rm = TRUE))
top_ct     <- names(sort(ct_score, decreasing = TRUE))[1:min(12, length(ct_score))]
mat        <- mat[top_ct, , drop = FALSE]

# 显著性星号矩阵
p_mat <- main_table |>
  dplyr::mutate(star = ifelse(p < 0.001, "***",
                       ifelse(p < 0.01,  "**",
                       ifelse(p < 0.05,  "*", "")))) |>
  dplyr::select(celltype, metric, star) |>
  tidyr::pivot_wider(names_from = metric, values_from = star,
                     values_fn = list(star = function(x) x[1])) |>
  tibble::column_to_rownames("celltype") |>
  as.matrix()
p_mat <- p_mat[top_ct, colnames(mat), drop = FALSE]
p_mat[is.na(p_mat)] <- ""

display <- matrix("", nrow = nrow(mat), ncol = ncol(mat),
                  dimnames = list(rownames(mat), colnames(mat)))   # ⭐ 加 dimnames
for (i in seq_len(nrow(mat))) for (j in seq_len(ncol(mat))) {
  if (!is.na(mat[i, j]))
    display[i, j] <- sprintf("%.2f%s", mat[i, j], p_mat[i, j])
}

mat_clean <- mat; mat_clean[is.na(mat_clean)] <- 0

# 列重排 (按 metric 类型)
col_order <- intersect(c("Ping_aging_score","Hallmark_Senescence","Tarkhov_RNA",
                         "Meyer_stochastic","GenAge_Core","SenMayo","Clock_pace"),
                       colnames(mat_clean))
mat_clean <- mat_clean[, col_order, drop = FALSE]
display   <- display[, col_order, drop = FALSE]

pdf(file.path(PAPER, "Figure_2A_5metric_convergence.pdf"),
    width = 10, height = 6)
pheatmap::pheatmap(
  mat_clean,
  cluster_rows = FALSE, cluster_cols = FALSE,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks = seq(-1, 1, length.out = 101),
  display_numbers = display,
  fontsize_number = 10, number_color = "black",
  main = "Five aging metrics convergent across cell types (Pearson r vs mGFR)\n* p<0.05  ** p<0.01  *** p<0.001",
  fontsize_row = 11, fontsize_col = 10,
  border_color = NA, na_col = "grey90",
  angle_col = 45)
dev.off()
cat("  -> Figure_2A_5metric_convergence.pdf\n")

# ============================================================
# 3. Figure 6C: Tn_CD8 内 8 关键基因 violin (HIGH vs LOW)
# ============================================================
cat("[fig] 画 Figure 6C 关键基因 violin...\n")

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
if (file.exists(SEURAT_RDS)) {
  obj <- readRDS(SEURAT_RDS)
  obj_n8 <- subset(obj, singleR_label == "Naive CD8 T cells")
  cat("  Tn_CD8 cells:", ncol(obj_n8), "\n")

  key_genes <- c("RUNX1","JUNB","JUN","TXNIP",
                 "CCR7","TCF7","GZMK","KLRG1")
  key_genes <- intersect(key_genes, rownames(obj_n8))

  plots <- lapply(key_genes, function(g) {
    VlnPlot(obj_n8, features = g, group.by = "group",
            pt.size = 0, cols = c(HIGH = "#4DBBD5", LOW = "#E64B35")) +
      NoLegend() +
      theme_classic(base_size = 10) +
      theme(plot.title = element_text(face = "bold")) +
      labs(title = g, x = NULL, y = "Expression")
  })
  pp <- patchwork::wrap_plots(plots, nrow = 2) +
    patchwork::plot_annotation(
      title = "Naive CD8 T cells: key gene expression by group",
      theme = theme(plot.title = element_text(face = "bold", size = 13)))
  ggsave(file.path(PAPER, "Figure_6C_key_genes_TnCD8_violin.pdf"),
         pp, width = 13, height = 6)
  cat("  -> Figure_6C_key_genes_TnCD8_violin.pdf\n")
} else {
  cat("  ⚠ Seurat 对象不存在, 跳过 Figure 6C\n")
}

# ============================================================
cat("\n========== 全部输出 ==========\n")
cat("目录: ", PAPER, "\n", sep = "")
print(list.files(PAPER))
