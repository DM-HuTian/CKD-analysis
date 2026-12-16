# ============================================================
# fix_pdfs.R  —  重新生成 3 张坏 PDF
#
# 修复:
#   1. 03_senescence/senescence_cor_mGFR_heatmap.pdf  (空 PDF)
#   2. 04_cellchat/02_diff_network_circle.pdf         (0 字节)
#   3. 07_multiclock/01_signature_cor_mGFR_heatmap.pdf (xref 损坏)
#
# 用法: source("~/brain/downstream/fix_pdfs.R")
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(pheatmap)
  library(RColorBrewer)
})

DOWN <- "~/brain/HIAC_downstream"
PALETTE <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)

# ============================================================
# Fix 1: senescence_cor_mGFR_heatmap.pdf
# ============================================================
cat("\n[Fix 1] senescence_cor_mGFR_heatmap.pdf\n")

f1 <- file.path(DOWN, "03_senescence/senescence_test_per_ct.csv")
if (file.exists(f1)) {
  df <- read.csv(f1, stringsAsFactors = FALSE)
  mat <- df %>%
    dplyr::select(signature, celltype, cor_r) %>%
    tidyr::pivot_wider(names_from = celltype, values_from = cor_r) %>%
    tibble::column_to_rownames("signature") %>%
    as.matrix()
  cat("  Matrix dim:", dim(mat)[1], "×", dim(mat)[2],
      "| NA cells:", sum(is.na(mat)), "/", length(mat), "\n")

  # NA → 0 (用于 cluster + 显示)
  mat_clean <- mat; mat_clean[is.na(mat_clean)] <- 0

  # display_numbers 用纯字符矩阵 (避免 NA 与数字混在一起)
  disp <- matrix(sprintf("%.2f", mat_clean), nrow = nrow(mat))
  disp[is.na(mat)] <- ""    # 原 NA 显示为空
  rownames(disp) <- rownames(mat); colnames(disp) <- colnames(mat)

  pdf(file.path(DOWN, "03_senescence/senescence_cor_mGFR_heatmap.pdf"),
      width = max(8, 0.45 * ncol(mat) + 3),
      height = max(4, 0.55 * nrow(mat) + 2))
  pheatmap::pheatmap(
    mat_clean,
    cluster_rows = TRUE, cluster_cols = TRUE,
    color = PALETTE,
    breaks = seq(-1, 1, length.out = 101),
    display_numbers = disp,
    fontsize_number = 7, number_color = "black",
    main = "Senescence signature score ~ mGFR (Pearson r)",
    fontsize_row = 10, fontsize_col = 8,
    border_color = NA, na_col = "grey90"
  )
  dev.off()
  cat("  ✓ 修复完成\n")
} else cat("  ⚠ 找不到 senescence_test_per_ct.csv\n")

# ============================================================
# Fix 2: 02_diff_network_circle.pdf  (用 weight 差异 heatmap 替代)
# ============================================================
cat("\n[Fix 2] 02_diff_network_circle.pdf  (改为 weight 差异热图)\n")

f2 <- file.path(DOWN, "04_cellchat/cellchat_per_group.rds")
if (file.exists(f2)) {
  cc_list <- readRDS(f2)
  w_hi <- cc_list$HIGH@net$weight
  w_lo <- cc_list$LOW@net$weight
  common <- intersect(rownames(w_hi), rownames(w_lo))
  w_hi <- w_hi[common, common]
  w_lo <- w_lo[common, common]
  diff_mat <- w_lo - w_hi   # LOW - HIGH; 负值=LOW 减弱
  cat("  Diff matrix:", nrow(diff_mat), "×", ncol(diff_mat),
      "| range:", round(range(diff_mat), 3), "\n")

  rng <- max(abs(diff_mat), na.rm = TRUE)
  pdf(file.path(DOWN, "04_cellchat/02_diff_network_circle.pdf"),
      width = max(11, 0.35 * ncol(diff_mat) + 4),
      height = max(9, 0.32 * nrow(diff_mat) + 3))
  pheatmap::pheatmap(
    diff_mat,
    cluster_rows = TRUE, cluster_cols = TRUE,
    color = PALETTE,
    breaks = seq(-rng, rng, length.out = 101),
    main = "CellChat communication weight difference (LOW - HIGH)\nRed = LOW > HIGH (增强)  Blue = LOW < HIGH (减弱)",
    fontsize_row = 8, fontsize_col = 8,
    border_color = NA,
    display_numbers = matrix(sprintf("%.2f", diff_mat), nrow = nrow(diff_mat)),
    fontsize_number = 5, number_color = "black"
  )
  dev.off()
  cat("  ✓ 修复完成 (weight 差异热图)\n")
} else cat("  ⚠ 找不到 cellchat_per_group.rds\n")

# ============================================================
# Fix 3: 01_signature_cor_mGFR_heatmap.pdf
# ============================================================
cat("\n[Fix 3] 01_signature_cor_mGFR_heatmap.pdf\n")

f3 <- file.path(DOWN, "07_multiclock/multi_signature_test.csv")
if (file.exists(f3)) {
  df <- read.csv(f3, stringsAsFactors = FALSE)
  mat <- df %>%
    dplyr::select(signature, celltype, cor_r) %>%
    tidyr::pivot_wider(names_from = celltype, values_from = cor_r) %>%
    tibble::column_to_rownames("signature") %>%
    as.matrix()

  star_mat <- with(df, ifelse(cor_p < 0.001, "***",
                       ifelse(cor_p < 0.01,  "**",
                       ifelse(cor_p < 0.05,  "*",
                       ifelse(cor_p < 0.1,   ".", "")))))
  star_df <- df %>%
    dplyr::mutate(star = star_mat) %>%
    dplyr::select(signature, celltype, star) %>%
    tidyr::pivot_wider(names_from = celltype, values_from = star) %>%
    tibble::column_to_rownames("signature") %>%
    as.matrix()
  star_df[is.na(star_df)] <- ""

  # 把 r 与 star 合并到同一字符矩阵 (避免 pheatmap PDF xref bug)
  combined <- matrix("", nrow = nrow(mat), ncol = ncol(mat))
  for (i in seq_len(nrow(mat))) for (j in seq_len(ncol(mat))) {
    if (!is.na(mat[i, j])) {
      combined[i, j] <- if (star_df[i, j] != "")
        sprintf("%.2f%s", mat[i, j], star_df[i, j])
      else
        sprintf("%.2f", mat[i, j])
    }
  }
  rownames(combined) <- rownames(mat); colnames(combined) <- colnames(mat)

  mat_clean <- mat; mat_clean[is.na(mat_clean)] <- 0

  pdf(file.path(DOWN, "07_multiclock/01_signature_cor_mGFR_heatmap.pdf"),
      width = max(9, 0.45 * ncol(mat) + 3),
      height = max(4, 0.55 * nrow(mat) + 2))
  pheatmap::pheatmap(
    mat_clean,
    cluster_rows = FALSE, cluster_cols = TRUE,
    color = PALETTE,
    breaks = seq(-1, 1, length.out = 101),
    display_numbers = combined,
    fontsize_number = 8, number_color = "black",
    main = "Aging signature score ~ mGFR (Pearson r)\n. p<0.1   * p<0.05   ** p<0.01   *** p<0.001",
    fontsize_row = 11, fontsize_col = 8,
    border_color = NA, na_col = "grey90"
  )
  dev.off()
  cat("  ✓ 修复完成\n")
} else cat("  ⚠ 找不到 multi_signature_test.csv\n")

cat("\n========== 全部完成 ==========\n")
cat("请重新打开这 3 张 PDF 验证.\n")
