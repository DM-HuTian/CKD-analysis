# ============================================================
# add_singleR.R
#   用 Monaco 免疫参考 (SingleR) 给 Seurat 重新注释,
#   恢复论文的 24 ct 精度.
#
#   输入: HIGH_vs_LOW_celltypenew_with_meta.rds (含 mGFR/age/sex)
#   输出: HIGH_vs_LOW_celltypenew_with_meta_singleR.rds
#         (额外两列: singleR_label, singleR_pruned)
#
#   预计耗时: 10-30 分钟 (69525 细胞, 8 线程)
#
#   使用方法:
#     source("~/brain/add_singleR.R")
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleR)
  library(celldex)
  library(BiocParallel)
})

INPUT_RDS  <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta.rds"
OUTPUT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"

# ---- 1. 加载 Seurat 对象 ----
cat("[info] Loading:", INPUT_RDS, "\n")
obj <- readRDS(INPUT_RDS)
cat("[info] cells =", ncol(obj),
    " | RNA assay class =", class(obj[["RNA"]])[1], "\n")

# ---- 2. 取 log-normalized 矩阵 (兼容 v4 Assay / v5 Assay5) ----
get_data <- function(o) {
  a <- o[["RNA"]]
  if (inherits(a, "Assay5")) {
    o <- SeuratObject::JoinLayers(o, assay = "RNA")
    SeuratObject::LayerData(o, assay = "RNA", layer = "data")
  } else {
    slot(a, "data")
  }
}
expr <- get_data(obj)

# 自动判断是否需要归一化 (raw counts max 通常 > 100)
if (max(expr[, 1]) > 100) {
  cat("[info] 检测到未归一化, 运行 NormalizeData...\n")
  obj  <- NormalizeData(obj, verbose = FALSE)
  expr <- get_data(obj)
}
cat("[info] expression matrix:", nrow(expr), "genes ×", ncol(expr), "cells\n")

# ---- 3. 加载 Monaco 免疫参考 (~30 fine labels) ----
cat("[info] Loading Monaco reference...\n")
ref <- celldex::MonacoImmuneData()
cat("[info] Monaco fine labels (", length(unique(ref$label.fine)), "):\n",
    sep = "")
print(sort(unique(ref$label.fine)))

# ---- 4. SingleR 注释 (并行) ----
n_cores <- min(8, max(1, parallel::detectCores() - 1))
cat("\n[info] SingleR running on", n_cores, "cores...\n")
bp <- MulticoreParam(workers = n_cores, RNGseed = 42)

t0 <- Sys.time()
pred <- SingleR(test            = expr,
                ref             = ref,
                labels          = ref$label.fine,
                assay.type.test = 1,          # log-normalized
                BPPARAM         = bp)
cat("[info] SingleR done in",
    round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

# ---- 5. 写入 Seurat metadata ----
obj$singleR_label  <- pred$labels
obj$singleR_pruned <- pred$pruned.labels    # 低置信度的细胞被设为 NA

cat("\n--- SingleR 注释分布 ---\n")
print(sort(table(obj$singleR_label), decreasing = TRUE))

n_pruned <- sum(is.na(obj$singleR_pruned))
cat("\n[info] 低置信度细胞 (pruned NA): ", n_pruned,
    " / ", ncol(obj),
    " (", round(100 * n_pruned / ncol(obj), 1), "%)\n", sep = "")

# ---- 6. 保存 ----
saveRDS(obj, OUTPUT_RDS)
cat("\n[done] 已保存:", OUTPUT_RDS, "\n")
cat("[next] 修改 HIAC_full_pipeline.R 顶部:\n")
cat("        SEURAT_RDS    <- '", OUTPUT_RDS, "'\n", sep = "")
cat("        META_CELLTYPE <- 'singleR_label'\n")
cat("       然后 source('~/brain/HIAC_full_pipeline.R')\n")
