# ============================================================
# fix_paper_figures_v2.R  —  v2: 修复布局
#
# v1 → v2 改动:
#   2A: PDF 加高 + cell types 上限 18 个 (按信号强度筛)
#       + 单元格高度调小, 列标签设旋转防截断
#   6C: 标题 hjust 左对齐 + 用 "UP/DN" 文字替代 ↑↓ 防字符渲染问题
#       + ggsave 加足够的边距
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(patchwork)
  library(pheatmap); library(RColorBrewer)
  library(Seurat); library(grid)
})

PAPER <- "~/brain/paper_figures"
RES   <- "~/brain/HIAC_output_singleR/results"
DOWN  <- "~/brain/HIAC_downstream"
dir.create(PAPER, showWarnings = FALSE, recursive = TRUE)

# ---- 重新合成主表 ----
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
# Figure 2A v2: 紧凑 + 适配单页
# ============================================================
cat("[v2] 重画 Figure 2A...\n")

mat <- main_table |>
  dplyr::select(celltype, metric, cor_r) |>
  tidyr::pivot_wider(names_from = metric, values_from = cor_r,
                     values_fn = list(cor_r = mean)) |>
  tibble::column_to_rownames("celltype") |>
  as.matrix()

col_order <- intersect(c("Hallmark_Senescence","Meyer_stochastic","Tarkhov_RNA",
                         "GenAge_Core","Ping_aging_score","SenMayo","Clock_pace"),
                       colnames(mat))
mat <- mat[, col_order, drop = FALSE]

# 收紧过滤: 至少 5 个 metric 有值
n_valid <- rowSums(!is.na(mat))
mat <- mat[n_valid >= 5, , drop = FALSE]

# ⭐ 限制最多 18 个 ct (按平均 cor_r 升序: 最负的=最衰老在最上面)
ct_score <- rowMeans(mat, na.rm = TRUE)
mat <- mat[order(ct_score), , drop = FALSE]
if (nrow(mat) > 18) mat <- mat[1:18, , drop = FALSE]

cat("[v2] Figure 2A: ", nrow(mat), "ct ×", ncol(mat), "metrics\n")

# 显著性矩阵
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

# ⭐ 充分加宽加高 + cellwidth/height 调小让全部内容容下
pdf(file.path(PAPER, "Figure_2A_5metric_convergence.pdf"),
    width = 13, height = 10)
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
  cellwidth = 75, cellheight = 26,
  na_col = "grey92",
  angle_col = 45,
  treeheight_row = 0, treeheight_col = 0)
dev.off()
cat("  -> Figure_2A_5metric_convergence.pdf\n")

# ============================================================
# Figure 6C v2: 修标题/副标题字符
# ============================================================
cat("[v2] 重画 Figure 6C...\n")

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
obj <- readRDS(SEURAT_RDS)
obj_n8 <- subset(obj, singleR_label == "Naive CD8 T cells")

expr <- if (inherits(obj_n8[["RNA"]], "Assay5")) {
  o2 <- SeuratObject::JoinLayers(obj_n8, assay = "RNA")
  SeuratObject::LayerData(o2, assay = "RNA", layer = "data")
} else slot(obj_n8[["RNA"]], "data")

priority_genes <- c("JUNB","JUN","TXNIP","CCR7","SELL","LEF1","RPL23A","MT-CYB")
priority_genes <- intersect(priority_genes, rownames(obj_n8))

# 给每个基因预先计算上下调方向 + p
gene_meta <- do.call(rbind, lapply(priority_genes, function(g) {
  d <- data.frame(expression = as.numeric(expr[g, ]),
                  group = obj_n8$group)
  m_hi <- mean(d$expression[d$group == "HIGH"])
  m_lo <- mean(d$expression[d$group == "LOW"])
  p_val <- tryCatch(wilcox.test(expression ~ group, data = d)$p.value,
                    error = function(e) NA)
  dir <- if (m_lo > m_hi) "UP in LOW" else "DN in LOW"
  data.frame(gene = g, mean_high = m_hi, mean_low = m_lo,
             direction = dir, p = p_val)
}))
print(gene_meta)

plots <- lapply(priority_genes, function(g) {
  d <- data.frame(expression = as.numeric(expr[g, ]),
                  group = obj_n8$group)
  meta_g <- gene_meta[gene_meta$gene == g, ]
  ggplot(d, aes(group, expression, fill = group)) +
    geom_violin(scale = "width", trim = TRUE, alpha = .8) +
    geom_boxplot(width = .12, fill = "white", outlier.shape = NA) +
    scale_fill_manual(values = c(HIGH = "#4DBBD5", LOW = "#E64B35")) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
          plot.subtitle = element_text(size = 8, color = "grey30", hjust = 0.5),
          legend.position = "none",
          plot.margin = margin(8, 8, 8, 8)) +
    labs(title = g,
         subtitle = sprintf("%s | p = %.1e", meta_g$direction, meta_g$p),
         x = NULL, y = "log-norm expression")
})
pp <- patchwork::wrap_plots(plots, nrow = 2) +
  patchwork::plot_annotation(
    title = "Naive CD8 T cells: key gene expression by mGFR group",
    subtitle = "AP-1 stress UP, ribosome UP, mitochondria UP in LOW; naive markers DN",
    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0,
                                             margin = margin(b = 4)),
                  plot.subtitle = element_text(size = 10, color = "grey25",
                                                hjust = 0,
                                                margin = margin(b = 8)),
                  plot.margin = margin(15, 15, 10, 15)))

ggsave(file.path(PAPER, "Figure_6C_key_genes_TnCD8_violin.pdf"),
       pp, width = 15, height = 7.5)
cat("  -> Figure_6C_key_genes_TnCD8_violin.pdf\n")

cat("\n========== v2 修复完成 ==========\n")
print(list.files(PAPER))
