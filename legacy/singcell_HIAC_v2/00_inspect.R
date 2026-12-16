# ============================================================
# 00_inspect.R
#   只跑一次, 弄清楚 Seurat 对象的真实结构
#   把所有输出贴给 Claude, 然后再调 00_config.R
# ============================================================

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(dplyr)
})

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"

cat("\n========== 1. 基本信息 ==========\n")
obj <- readRDS(SEURAT_RDS)
cat("class: ", paste(class(obj), collapse=", "), "\n")
cat("cells: ", ncol(obj), "\n")
cat("genes: ", nrow(obj), "\n")
cat("assays: ", paste(Assays(obj), collapse=", "), "\n")
cat("default assay: ", DefaultAssay(obj), "\n")
cat("reductions: ", paste(Reductions(obj), collapse=", "), "\n")

cat("\n========== 2. Assay 结构 (v4 vs v5) ==========\n")
a <- obj[[DefaultAssay(obj)]]
cat("class: ", paste(class(a), collapse=", "), "\n")
if (inherits(a, "Assay5")) {
  cat("layers: ", paste(SeuratObject::Layers(a), collapse=", "), "\n")
}

cat("\n========== 3. meta.data 全部列名 ==========\n")
print(colnames(obj@meta.data))

cat("\n========== 4. meta.data 前 3 行 ==========\n")
print(head(obj@meta.data, 3))

cat("\n========== 5. 每列的类型 + unique 数 ==========\n")
for (cn in colnames(obj@meta.data)) {
  v <- obj@meta.data[[cn]]
  nu <- length(unique(v))
  cat(sprintf("  %-30s  %-10s  unique=%-5d", cn, class(v)[1], nu))
  if (nu <= 12) cat("  values: ", paste(sort(unique(v)), collapse=", "))
  cat("\n")
}

cat("\n========== 6. 临床信息字段确认 ==========\n")
# 试探多个可能的命名
for (want in c("group","Group","mGFR","GFR","age","Age","sex","Sex",
               "BMI","bmi","sample","Sample","orig.ident","singleR_label",
               "celltype","cell_type","final_celltype","customclassif",
               "lineage","cluster","seurat_clusters")) {
  if (want %in% colnames(obj@meta.data)) {
    v <- obj@meta.data[[want]]
    cat(sprintf("  ✓ %-20s  class=%s  unique=%d\n",
                want, class(v)[1], length(unique(v))))
  }
}

cat("\n========== 7. sample × group 细胞数 ==========\n")
# 自动猜 sample 列和 group 列
samp_col <- intersect(c("orig.ident","sample","Sample"), colnames(obj@meta.data))[1]
grp_col  <- intersect(c("group","Group"), colnames(obj@meta.data))[1]
if (!is.na(samp_col) && !is.na(grp_col)) {
  tab <- as.data.frame(table(obj@meta.data[[samp_col]],
                              obj@meta.data[[grp_col]]))
  colnames(tab) <- c("sample","group","n_cells")
  tab <- tab[tab$n_cells > 0, ]
  print(tab)
}

cat("\n========== 8. 临床数据 per sample ==========\n")
clin_cols <- intersect(c(samp_col, grp_col,
                          "mGFR","GFR","age","Age","sex","Sex","BMI"),
                        colnames(obj@meta.data))
if (length(clin_cols) >= 3) {
  clin <- unique(obj@meta.data[, clin_cols])
  rownames(clin) <- NULL
  print(clin)
}

cat("\n========== 9. cell type 注释 (按数量降序) ==========\n")
ct_col <- intersect(c("singleR_label","celltype","cell_type",
                       "final_celltype","customclassif"),
                     colnames(obj@meta.data))[1]
if (!is.na(ct_col)) {
  ct_tab <- sort(table(obj@meta.data[[ct_col]]), decreasing = TRUE)
  cat("使用列: ", ct_col, "\n", sep="")
  cat("总 ct 数: ", length(ct_tab), "\n")
  print(as.data.frame(ct_tab))
}

cat("\n========== 10. Reductions 详细 ==========\n")
for (r in Reductions(obj)) {
  cat("  ", r, ": ", paste(dim(obj[[r]]), collapse=" × "), "\n", sep="")
}

cat("\n========== 完成 ==========\n")
cat("把上面全部输出贴给 Claude, 用来校准 00_config.R\n")
