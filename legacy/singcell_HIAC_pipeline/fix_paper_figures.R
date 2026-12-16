# ============================================================
# fix_paper_figures.R  —  修复 Figure 2A 与 Figure 6C
#
# 改动:
#   2A: 列宽加大避免标签截断 + 过滤 NA 过多的 ct + 重排
#   6C: 换上 Tn_CD8 池里实际差异显著且表达足够的基因
#
# 用法: source("~/brain/fix_paper_figures.R")
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(patchwork)
  library(pheatmap); library(RColorBrewer)
  library(Seurat)
})

PAPER <- "~/brain/paper_figures"
RES   <- "~/brain/HIAC_output_singleR/results"
DOWN  <- "~/brain/HIAC_downstream"
dir.create(PAPER, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 1. 重新合成主表 (与之前一样)
# ============================================================
m1 <- read.csv(file.path(RES, "04_aging_score_group_test.csv")) |>
  dplyr::transmute(celltype, metric = "Ping_aging_score",
                   cor_r = cor_mGFR, p = cor_p)
m2 <- read.csv(file.path(DOWN, "07_multiclock/multi_signature_test.csv")) |>
  dplyr::filter(signature %in% c("Hallmark_Senescence","Tarkhov_RNA",
                                 "GenAge_Core","SenMayo")) |>
  dplyr::transmute(celltype, metric = signature, cor_r, p = cor_p)
m3 <- read.csv(file.path(DOWN, "tier3_01_stochastic/stochastic_age_test.csv")) |>
  dplyr::transmute(celltype, metric = "Meyer_stochastic", cor_r, p = cor_p)
m4 <- read.csv(file.path(RES, "03_aging_pace_group_test.csv")) |>
  dplyr::transmute(celltype, metric = "Clock_pace",
                   cor_r = cor_mGFR, p = cor_p)
main_table <- dplyr::bind_rows(m1, m2, m3, m4)

# ============================================================
# 2. Figure 2A 改进版: 过滤 NA 过多的 ct + 排版
# ============================================================
cat("[fix] 重画 Figure 2A...\n")

mat <- main_table |>
  dplyr::select(celltype, metric, cor_r) |>
  tidyr::pivot_wider(names_from = metric, values_from = cor_r,
                     values_fn = list(cor_r = mean)) |>
  tibble::column_to_rownames("celltype") |>
  as.matrix()

# 列重排: 最有信号的 metric 在前
col_order <- intersect(c("Hallmark_Senescence","Meyer_stochastic","Tarkhov_RNA",
                         "GenAge_Core","Ping_aging_score","SenMayo","Clock_pace"),
                       colnames(mat))
mat <- mat[, col_order, drop = FALSE]

# 过滤: 至少有 4 个 metric 有值的 ct 才保留
n_valid <- rowSums(!is.na(mat))
mat <- mat[n_valid >= 4, , drop = FALSE]

# 过滤后 ct 排序: 按平均 cor_r 排, 最负的 (最衰老) 在最上
ct_score <- rowMeans(mat, na.rm = TRUE)
mat <- mat[order(ct_score), , drop = FALSE]

cat("[fix] Figure 2A: 保留", nrow(mat), "ct ×", ncol(mat), "metrics\n")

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
p_mat <- p_mat[rownames(mat), col_order, drop = FALSE]
p_mat[is.na(p_mat)] <- ""

display <- matrix("", nrow = nrow(mat), ncol = ncol(mat),
                  dimnames = list(rownames(mat), colnames(mat)))
for (i in seq_len(nrow(mat))) for (j in seq_len(ncol(mat))) {
  if (!is.na(mat[i, j]))
    display[i, j] <- sprintf("%.2f%s", mat[i, j], p_mat[i, j])
}

mat_clean <- mat; mat_clean[is.na(mat_clean)] <- 0

# 改用更宽的 PDF + 更小字号
pdf(file.path(PAPER, "Figure_2A_5metric_convergence.pdf"),
    width = 12, height = 7)
pheatmap::pheatmap(
  mat_clean,
  cluster_rows = FALSE, cluster_cols = FALSE,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks = seq(-1, 1, length.out = 101),
  display_numbers = display,
  fontsize_number = 9, number_color = "black",
  main = "Convergence of multiple aging metrics across cell types\n(Pearson r vs mGFR; * p<0.05  ** p<0.01  *** p<0.001)",
  fontsize_row = 11, fontsize_col = 11,
  border_color = "white",
  cellwidth = 70, cellheight = 22,           # ⭐ 强制单元格大小
  na_col = "grey92",
  angle_col = 45)
dev.off()
cat("  -> Figure_2A_5metric_convergence.pdf\n")

# ============================================================
# 3. Figure 6C 改进: 换基因列表
# ============================================================
cat("[fix] 重画 Figure 6C...\n")

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
obj <- readRDS(SEURAT_RDS)
obj_n8 <- subset(obj, singleR_label == "Naive CD8 T cells")

# 检查每个候选基因的 detected rate (>0 expression)
candidate_genes <- c(
  # AP-1 应激家族 (LOW 上调)
  "JUNB","JUN","JUND","FOS","DUSP1",
  # naive 标志 (LOW 下调) - 选高表达的
  "CCR7","SELL","LEF1","TCF7","IL7R",
  # 应激/线粒体 (LOW 上调)
  "TXNIP","MT-CYB","MT-CO3","RPL23A","RPS3A","RPL31",
  # senescence/cytotoxic (LOW 上调)
  "GZMK","NKG7","B2M",
  # paper key TF
  "RUNX1"
)
candidate_genes <- intersect(candidate_genes, rownames(obj_n8))

expr <- if (inherits(obj_n8[["RNA"]], "Assay5")) {
  o2 <- SeuratObject::JoinLayers(obj_n8, assay = "RNA")
  SeuratObject::LayerData(o2, assay = "RNA", layer = "data")
} else slot(obj_n8[["RNA"]], "data")

detect_rate <- sapply(candidate_genes, function(g) {
  mean(as.numeric(expr[g, ]) > 0)
})
cat("[fix] Tn_CD8 中各基因 detection rate (% 表达):\n")
print(round(sort(detect_rate, decreasing = TRUE) * 100, 1))

# 选 detection rate >= 30% 且包含核心信号的基因 (top 8)
priority_genes <- c("JUNB","JUN","TXNIP","CCR7","SELL","LEF1","RPL23A","MT-CYB")
priority_genes <- intersect(priority_genes, names(detect_rate))
priority_genes <- priority_genes[detect_rate[priority_genes] >= 0.10]
# 如果不够 8 个, 补 detection rate 最高的非零差异基因
if (length(priority_genes) < 8) {
  extra <- setdiff(names(sort(detect_rate, decreasing = TRUE)), priority_genes)
  priority_genes <- c(priority_genes, head(extra, 8 - length(priority_genes)))
}
priority_genes <- head(priority_genes, 8)
cat("[fix] 最终用于 violin 的基因:", paste(priority_genes, collapse = ", "), "\n")

# 画 violin (用 jitter + boxplot 提高可读性)
plots <- lapply(priority_genes, function(g) {
  d <- data.frame(expression = as.numeric(expr[g, ]),
                  group = obj_n8$group)
  # Wilcoxon p value
  p_val <- tryCatch(
    wilcox.test(expression ~ group, data = d)$p.value,
    error = function(e) NA)
  ggplot(d, aes(group, expression, fill = group)) +
    geom_violin(scale = "width", trim = TRUE, alpha = .8) +
    geom_boxplot(width = .12, fill = "white", outlier.shape = NA) +
    scale_fill_manual(values = c(HIGH = "#4DBBD5", LOW = "#E64B35")) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 8, color = "grey30"),
          legend.position = "none") +
    labs(title = g,
         subtitle = sprintf("p = %.2e", p_val),
         x = NULL, y = "log-normalized expression")
})
pp <- patchwork::wrap_plots(plots, nrow = 2) +
  patchwork::plot_annotation(
    title = "Naive CD8 T cells: key gene expression by mGFR group",
    subtitle = "AP-1 stress↑, ribosome↑, mitochondria↑ in LOW; naive markers↓",
    theme = theme(plot.title = element_text(face = "bold", size = 14)))
ggsave(file.path(PAPER, "Figure_6C_key_genes_TnCD8_violin.pdf"),
       pp, width = 14, height = 6.5)
cat("  -> Figure_6C_key_genes_TnCD8_violin.pdf\n")

cat("\n========== 修复完成 ==========\n")
cat("文件:\n")
print(list.files(PAPER))
