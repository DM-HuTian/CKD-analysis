# ============================================================
# 01_pseudobulk.R
#   按 sample × celltype 聚合表达矩阵 (mean of log-normalized)
#
#   论文 tAge clock 的输入:
#     "log-transformed transcriptomic data" 用 ElasticNet 训练
#   这里按论文做法: 取 NormalizeData (logNormalize) 后的均值
# ============================================================

.this_dir <- tryCatch({
  args <- commandArgs(trailingOnly = FALSE)
  m    <- grep("^--file=", args, value = TRUE)
  if (length(m)) {
    dirname(normalizePath(sub("^--file=", "", m[1])))
  } else {
    of <- sys.frame(1)$ofile
    if (!is.null(of)) dirname(normalizePath(of)) else getwd()
  }
}, error = function(e) getwd())
if (!exists("PROJECT_DIR")) source(file.path(.this_dir, "00_setup.R"))

# ---------- 主函数 ----------

#' 计算每个 sample × celltype 的伪散装表达矩阵
#'
#' @param obj 已 NormalizeData 的 Seurat 对象
#' @param sample_col / celltype_col meta 列名
#' @param min_cells 一个 sample × celltype 至少需要多少细胞才纳入
#' @return list:
#'   - pb_mat: gene × (sample__celltype) 矩阵 (log-normalized 均值)
#'   - pb_meta: data.frame (sample, celltype, n_cells, group, mGFR, age, sex)
compute_pseudobulk <- function(obj,
                               sample_col   = META_SAMPLE,
                               celltype_col = META_CELLTYPE,
                               min_cells    = MIN_CELLS_PER_CT_PER_SAMPLE) {
  message("[01] 计算 pseudobulk...")

  # 确保已 NormalizeData (兼容 Seurat v4/v5)
  data_slot   <- tryCatch(GetAssayData(obj, assay = "RNA", slot = "data"),
                          error = function(e) NULL)
  counts_slot <- tryCatch(GetAssayData(obj, assay = "RNA", slot = "counts"),
                          error = function(e) NULL)
  need_norm <- is.null(data_slot) ||
               (!is.null(counts_slot) && identical(data_slot, counts_slot))
  if (need_norm) {
    message("[01] 检测到尚未 NormalizeData, 运行中...")
    obj <- NormalizeData(obj, normalization.method = "LogNormalize",
                         scale.factor = 1e4, verbose = FALSE)
  }

  expr <- GetAssayData(obj, assay = "RNA", slot = "data")  # log-normalized
  md   <- obj@meta.data

  # 构造 sample__celltype 的复合 ID
  md$.pb_id <- paste(md[[sample_col]], md[[celltype_col]], sep = "__")
  groups    <- split(rownames(md), md$.pb_id)

  # 过滤细胞数过少的组合
  n_cells   <- vapply(groups, length, integer(1))
  keep_grps <- names(n_cells)[n_cells >= min_cells]
  message("[01] sample×celltype 组合: 总 ", length(groups),
          " | 通过过滤 ", length(keep_grps),
          " (>= ", min_cells, " cells)")
  groups    <- groups[keep_grps]

  # 计算行均值 (基因 × 组合)
  pb_mat <- vapply(groups, function(cells) {
    Matrix::rowMeans(expr[, cells, drop = FALSE])
  }, numeric(nrow(expr)))
  colnames(pb_mat) <- names(groups)

  # 元数据表
  pb_meta <- data.frame(
    pb_id    = names(groups),
    n_cells  = vapply(groups, length, integer(1)),
    stringsAsFactors = FALSE
  ) %>%
    tidyr::separate(pb_id, into = c("sample", "celltype"),
                    sep = "__", remove = FALSE)

  smp_md <- sample_level_metadata(obj)
  pb_meta <- pb_meta %>%
    dplyr::left_join(
      smp_md %>%
        dplyr::rename(sample = !!META_SAMPLE,
                      group  = !!META_GROUP,
                      mGFR   = !!META_MGFR,
                      age    = !!META_AGE,
                      sex    = !!META_SEX),
      by = "sample"
    )
  rownames(pb_meta) <- pb_meta$pb_id

  list(pb_mat = pb_mat, pb_meta = pb_meta)
}

# ---------- 执行 ----------
if (!interactive() && sys.nframe() == 0) {
  obj <- load_and_validate_seurat(SEURAT_RDS)
  pb  <- compute_pseudobulk(obj)

  saveRDS(pb, file.path(RESULTS_DIR, "01_pseudobulk.rds"))
  write.csv(pb$pb_meta,
            file.path(RESULTS_DIR, "01_pseudobulk_meta.csv"),
            row.names = FALSE)

  message("[01] 已保存:")
  message("  -> ", file.path(RESULTS_DIR, "01_pseudobulk.rds"))
  message("  -> ", file.path(RESULTS_DIR, "01_pseudobulk_meta.csv"))
  message("[01] 矩阵维度: ", nrow(pb$pb_mat), " genes × ",
          ncol(pb$pb_mat), " (sample×celltype)")
}
