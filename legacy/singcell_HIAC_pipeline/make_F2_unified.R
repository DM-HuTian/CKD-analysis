# ============================================================
# make_F2_unified.R
#   重画 Figure 2 的 4 个 panel, 解决两个问题:
#     1. C 和 D 合并: 去重后的 13 个 signature × 全 ct 大热图
#     2. 统一颜色 scale: 全部 RdBu, [-1, +1] 对称
#
#   输出 (~/brain/paper_figures/F2_unified/):
#     F2A_convergence.pdf       — 5 metric × 18 ct (top 收敛, 与之前同)
#     F2B_meyer_forest.pdf      — Meyer stochastic 全 ct forest 增强版
#     F2C_unified_signatures.pdf — 13 signature × 全 ct 整合主热图
#     F2_combined.pdf           — 上述 3 panel 合成一页 (A4 横版)
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel); library(patchwork)
  library(pheatmap); library(RColorBrewer)
})

OUT  <- "~/brain/paper_figures/F2_unified"
RES  <- "~/brain/HIAC_output_singleR/results"
DOWN <- "~/brain/HIAC_downstream"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# 统一颜色 (全部 panel 用同一调色)
PALETTE <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(101)
CMAP_LIM <- c(-1, 1)

stars <- function(p) ifelse(is.na(p), "",
                     ifelse(p < 0.001, "***",
                     ifelse(p < 0.01,  "**",
                     ifelse(p < 0.05,  "*", ""))))

# ============================================================
# 1. 收集所有 signature × ct 数据 (去重统一)
# ============================================================
cat("[F2] 收集所有 signature × ct 数据...\n")

# 来源 1: 7 个 aging signature (07_multiclock)
mc <- read.csv(file.path(DOWN, "07_multiclock/multi_signature_test.csv"),
               stringsAsFactors = FALSE) %>%
  dplyr::transmute(signature, celltype, cor_r, cor_p,
                   category = "Aging clock") %>%
  dplyr::mutate(category = ifelse(grepl("IFN", signature),
                                  "Control", category))

# 来源 2: 6 个 senescence signature (03_senescence)
sn <- read.csv(file.path(DOWN, "03_senescence/senescence_test_per_ct.csv"),
               stringsAsFactors = FALSE) %>%
  dplyr::transmute(signature, celltype, cor_r, cor_p,
                   category = "Senescence")

# 来源 3: aging score (主 pipeline) + clock pace
ag <- read.csv(file.path(RES, "04_aging_score_group_test.csv")) %>%
  dplyr::transmute(signature = "Ping_aging", celltype,
                   cor_r = cor_mGFR, cor_p = cor_p,
                   category = "Aging clock")
pc <- read.csv(file.path(RES, "03_aging_pace_group_test.csv")) %>%
  dplyr::transmute(signature = "Clock_pace", celltype,
                   cor_r = cor_mGFR, cor_p = cor_p,
                   category = "Aging clock")
ms <- read.csv(file.path(DOWN, "tier3_01_stochastic/stochastic_age_test.csv")) %>%
  dplyr::transmute(signature = "Meyer_stochastic", celltype,
                   cor_r, cor_p, category = "Aging clock")

# 合并
all_sig <- dplyr::bind_rows(mc, sn, ag, pc, ms)

# ⭐ 去重: 同一 signature × ct 只保留一条 (取 cor_p 最小的)
all_sig <- all_sig %>%
  dplyr::group_by(signature, celltype) %>%
  dplyr::slice_min(cor_p, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

# Signature 重命名 (人类可读)
sig_rename <- c(
  "Hallmark_Senescence"   = "Hallmark Senescence",
  "Tarkhov_RNA"           = "Tarkhov RNA clock",
  "Meyer_stochastic"      = "Meyer stochastic",
  "GenAge_Core"           = "GenAge Core",
  "Ping_aging"            = "Ping aging score",
  "Ping_aging_score"      = "Ping aging score",
  "SenMayo"               = "SenMayo",
  "SASP_Factors"          = "SASP factors",
  "Senescence_Classic"    = "Classic senescence",
  "Reactome_CSenescence"  = "Reactome CSen",
  "AgingAtlas_T"          = "AgingAtlas T",
  "Clock_pace"            = "Clock pace (residual)",
  "IFN_Response_CTRL"     = "IFN Response (CTRL)"
)
all_sig$signature_label <- sig_rename[all_sig$signature]
all_sig$signature_label[is.na(all_sig$signature_label)] <- all_sig$signature[is.na(all_sig$signature_label)]

# 去除冗余 (Ping_aging 与 Ping_aging_score 重名, 取一)
all_sig <- all_sig %>%
  dplyr::distinct(signature_label, celltype, .keep_all = TRUE)

cat(sprintf("  保留 %d signatures × %d ct = %d 行\n",
            length(unique(all_sig$signature_label)),
            length(unique(all_sig$celltype)),
            nrow(all_sig)))

# ============================================================
# 2. Panel C 合并版: 整合主热图
# ============================================================
cat("[F2] 画 Panel C 合并版...\n")

# 排序 signature: aging clock 在上, senescence 在下, control 最下
sig_order <- c(
  # Aging clocks (按重要性)
  "Hallmark Senescence",
  "Meyer stochastic",
  "Tarkhov RNA clock",
  "GenAge Core",
  "Ping aging score",
  "AgingAtlas T",
  "Clock pace (residual)",
  # Senescence specific
  "SenMayo",
  "SASP factors",
  "Classic senescence",
  "Reactome CSen",
  # Control
  "IFN Response (CTRL)"
)
sig_order <- intersect(sig_order, unique(all_sig$signature_label))

# 排序 ct: 按所有 signature 的平均 r 升序 (最负 = 最衰老在最左)
mat_full <- all_sig %>%
  dplyr::select(signature_label, celltype, cor_r) %>%
  tidyr::pivot_wider(names_from = celltype, values_from = cor_r) %>%
  tibble::column_to_rownames("signature_label") %>%
  as.matrix()
mat_full <- mat_full[sig_order, , drop = FALSE]

ct_score <- colMeans(mat_full, na.rm = TRUE)
ct_order <- names(sort(ct_score))   # 升序 = 最负在最左

mat_full <- mat_full[, ct_order, drop = FALSE]

# 显著性矩阵
p_mat_full <- all_sig %>%
  dplyr::select(signature_label, celltype, cor_p) %>%
  tidyr::pivot_wider(names_from = celltype, values_from = cor_p) %>%
  tibble::column_to_rownames("signature_label") %>%
  as.matrix()
p_mat_full <- p_mat_full[sig_order, ct_order, drop = FALSE]

display_full <- matrix("", nrow = nrow(mat_full), ncol = ncol(mat_full),
                       dimnames = list(rownames(mat_full), colnames(mat_full)))
for (i in seq_len(nrow(mat_full))) for (j in seq_len(ncol(mat_full))) {
  if (!is.na(mat_full[i, j]))
    display_full[i, j] <- sprintf("%.2f%s", mat_full[i, j],
                                  stars(p_mat_full[i, j]))
}

# 行间分组注释 (aging clock vs senescence vs control)
ann_row <- data.frame(
  Category = ifelse(rownames(mat_full) == "IFN Response (CTRL)", "Control",
             ifelse(rownames(mat_full) %in% c("SenMayo","SASP factors",
                                              "Classic senescence","Reactome CSen"),
                    "Senescence", "Aging clock")),
  row.names = rownames(mat_full))
ann_colors <- list(
  Category = c("Aging clock" = "#3B7CB6",
               "Senescence"  = "#E07F3F",
               "Control"     = "#888888"))

mat_full_clean <- mat_full
mat_full_clean[is.na(mat_full_clean)] <- 0

pdf(file.path(OUT, "F2C_unified_signatures.pdf"),
    width = max(13, 0.5 * ncol(mat_full) + 4),
    height = max(5, 0.45 * nrow(mat_full) + 3))
pheatmap::pheatmap(
  mat_full_clean,
  cluster_rows = FALSE, cluster_cols = FALSE,
  color = PALETTE,
  breaks = seq(CMAP_LIM[1], CMAP_LIM[2], length.out = length(PALETTE) + 1),
  display_numbers = display_full,
  fontsize_number = 7, number_color = "black",
  annotation_row = ann_row,
  annotation_colors = ann_colors,
  main = "Panel C (unified): Aging & senescence signatures vs mGFR\n* p<0.05  ** p<0.01  *** p<0.001  |  Cell types ordered by mean r (most aged first)",
  fontsize_row = 11, fontsize_col = 9,
  border_color = "white",
  cellwidth = 30, cellheight = 22,
  na_col = "grey92",
  angle_col = 45)
dev.off()
cat("  -> F2C_unified_signatures.pdf\n")

# ============================================================
# 3. Panel A 重画: 同一颜色规则
# ============================================================
cat("[F2] 重画 Panel A (统一颜色)...\n")

mc_for_A <- all_sig %>%
  dplyr::filter(signature_label %in% c("Hallmark Senescence","Meyer stochastic",
                                       "Tarkhov RNA clock","GenAge Core",
                                       "Ping aging score","SenMayo",
                                       "Clock pace (residual)"))

mat_A <- mc_for_A %>%
  dplyr::select(signature_label, celltype, cor_r) %>%
  tidyr::pivot_wider(names_from = signature_label, values_from = cor_r) %>%
  tibble::column_to_rownames("celltype") %>%
  as.matrix()

# 同样的列顺序
col_A <- intersect(c("Hallmark Senescence","Meyer stochastic","Tarkhov RNA clock",
                     "GenAge Core","Ping aging score","SenMayo",
                     "Clock pace (residual)"), colnames(mat_A))
mat_A <- mat_A[, col_A, drop = FALSE]

# 至少 5 个 metric 有值 + 取 top 18
n_valid <- rowSums(!is.na(mat_A))
mat_A <- mat_A[n_valid >= 5, , drop = FALSE]
ct_score_A <- rowMeans(mat_A, na.rm = TRUE)
mat_A <- mat_A[order(ct_score_A), , drop = FALSE]
if (nrow(mat_A) > 18) mat_A <- mat_A[1:18, , drop = FALSE]

p_mat_A <- mc_for_A %>%
  dplyr::select(signature_label, celltype, cor_p) %>%
  tidyr::pivot_wider(names_from = signature_label, values_from = cor_p) %>%
  tibble::column_to_rownames("celltype") %>%
  as.matrix()
p_mat_A <- p_mat_A[rownames(mat_A), col_A, drop = FALSE]

display_A <- matrix("", nrow = nrow(mat_A), ncol = ncol(mat_A),
                    dimnames = list(rownames(mat_A), colnames(mat_A)))
for (i in seq_len(nrow(mat_A))) for (j in seq_len(ncol(mat_A))) {
  if (!is.na(mat_A[i, j]))
    display_A[i, j] <- sprintf("%.2f%s", mat_A[i, j], stars(p_mat_A[i, j]))
}
mat_A_clean <- mat_A; mat_A_clean[is.na(mat_A_clean)] <- 0

pdf(file.path(OUT, "F2A_convergence.pdf"), width = 13, height = 10)
pheatmap::pheatmap(
  mat_A_clean,
  cluster_rows = FALSE, cluster_cols = FALSE,
  color = PALETTE,
  breaks = seq(CMAP_LIM[1], CMAP_LIM[2], length.out = length(PALETTE) + 1),
  display_numbers = display_A,
  fontsize_number = 9, number_color = "black",
  main = "Panel A: Convergence of aging metrics across top 18 cell types",
  fontsize_row = 11, fontsize_col = 11,
  border_color = "white",
  cellwidth = 75, cellheight = 26,
  na_col = "grey92",
  angle_col = 45,
  treeheight_row = 0, treeheight_col = 0)
dev.off()
cat("  -> F2A_convergence.pdf\n")

# ============================================================
# 4. Panel B 重画: Meyer stochastic forest, 同一调色
# ============================================================
cat("[F2] 重画 Panel B (Meyer forest 增强版)...\n")

stoch <- read.csv(file.path(DOWN, "tier3_01_stochastic/stochastic_age_test.csv")) %>%
  dplyr::filter(!is.na(cor_r)) %>%
  dplyr::mutate(neglog_p = -log10(pmax(cor_p, 1e-10)),
                signif = ifelse(cor_p < 0.05, "p < 0.05", "ns"))
stoch$celltype <- factor(stoch$celltype,
                          levels = stoch$celltype[order(stoch$cor_r)])

p_B <- ggplot(stoch, aes(x = cor_r, y = celltype)) +
  geom_vline(xintercept = 0, color = "grey60", linetype = "dashed") +
  geom_segment(aes(x = 0, xend = cor_r, yend = celltype),
               color = "grey75", linewidth = 0.4) +
  geom_point(aes(color = cor_r, size = neglog_p)) +
  scale_color_gradientn(colors = PALETTE,
                        limits = CMAP_LIM,
                        name = "Pearson r") +
  scale_size_continuous(range = c(2, 7), name = "-log10(p)") +
  scale_x_continuous(limits = c(-1, 1)) +
  theme_classic(base_size = 11) +
  theme(panel.grid.major.y = element_line(color = "grey92"),
        plot.title = element_text(face = "bold")) +
  labs(title = "Panel B: Meyer stochastic age vs mGFR per cell type",
       subtitle = "Negative r = lower mGFR predicts higher stochastic age",
       x = "Pearson r", y = NULL)
ggsave(file.path(OUT, "F2B_meyer_forest.pdf"),
       p_B, width = 9, height = 8)
cat("  -> F2B_meyer_forest.pdf\n")

# ============================================================
# 5. 合成最终 Figure 2 (A | B / C)
# ============================================================
cat("[F2] 合成 Figure_2 全图...\n")

# 用 magick 拼装
if (requireNamespace("magick", quietly = TRUE)) {
  library(magick); library(grid)

  read_pdf_grob <- function(pdf, label) {
    img <- magick::image_read_pdf(pdf, density = 200, pages = 1)
    g <- grid::rasterGrob(img, interpolate = TRUE)
    ggplot() + annotation_custom(g) + theme_void() +
      ggtitle(label) +
      theme(plot.title = element_text(face = "bold", size = 16,
                                      hjust = 0, margin = margin(b = 4)))
  }
  pA <- read_pdf_grob(file.path(OUT, "F2A_convergence.pdf"), "A")
  pB <- read_pdf_grob(file.path(OUT, "F2B_meyer_forest.pdf"), "B")
  pC <- read_pdf_grob(file.path(OUT, "F2C_unified_signatures.pdf"), "C")

  fig2 <- (pA | pB) / pC + plot_layout(heights = c(1, 1.4))
  ggsave(file.path(OUT, "F2_combined.pdf"),
         fig2, width = 17, height = 16, limitsize = FALSE)
  cat("  -> F2_combined.pdf\n")
}

cat("\n========== 全部完成 ==========\n")
cat("输出: ", OUT, "\n")
print(list.files(OUT))
