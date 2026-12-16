# ============================================================
# 00_test_config.R
#   验证 00_config.R 加载正确, RNA assay 能切回去
# ============================================================

source("~/brain/HIAC_v2/00_config.R")

cat("\n========== Config 加载验证 ==========\n")
cat("✓ ASSAY_VIS:   ", ASSAY_VIS, "\n", sep="")
cat("✓ ASSAY_CLOCK: ", ASSAY_CLOCK, "\n", sep="")
cat("✓ COL_CT:      ", COL_CT, "\n", sep="")
cat("✓ COL_BMI:     ", COL_BMI, "\n", sep="")
cat("✓ MIN_CELLS:   ", MIN_CELLS_PER_SAMPLE_CT, "\n", sep="")

cat("\n========== Seurat 加载 + assay 切换测试 ==========\n")
obj <- readRDS(SEURAT_RDS)
cat("DefaultAssay (原): ", DefaultAssay(obj), "\n", sep="")

# 取 RNA log-norm data
expr_rna <- get_data(obj, assay = "RNA", layer = "data")
cat("RNA log-norm:  ", nrow(expr_rna), " gene × ",
    ncol(expr_rna), " cell\n", sep="")
cat("  范围: ", round(min(expr_rna), 2), " ~ ",
    round(max(expr_rna), 2), "\n", sep="")
cat("  非零比例: ", round(100 * Matrix::nnzero(expr_rna) /
                            (nrow(expr_rna) * ncol(expr_rna)), 2),
    "%\n", sep="")

# 取 SCT data
expr_sct <- get_data(obj, assay = "SCT", layer = "data")
cat("SCT data:      ", nrow(expr_sct), " gene × ",
    ncol(expr_sct), " cell\n", sep="")
cat("  范围: ", round(min(expr_sct), 2), " ~ ",
    round(max(expr_sct), 2), "\n", sep="")

cat("\n========== Lineage 映射测试 (29 ct → 9 lineage) ==========\n")
ct_uniq <- unique(obj@meta.data[[COL_CT]])
lin_map <- data.frame(
  celltype = ct_uniq,
  lineage  = ct_to_lineage(ct_uniq),
  stringsAsFactors = FALSE)
lin_map <- lin_map[order(lin_map$lineage, lin_map$celltype), ]
print(lin_map)

cat("\n========== Lineage 计数 ==========\n")
print(table(ct_to_lineage(obj@meta.data[[COL_CT]])))

cat("\n========== 全部验证通过 ==========\n")
cat("下一步: source('~/brain/HIAC_v2/01_overview_umap.R')\n")
