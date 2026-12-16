# ============================================================
# 05_DEG_MAST.R
#   每个 cell type 的 mGFR-high vs mGFR-low DEG 分析
#
#   论文方法 (Identification of aging pace-associated DEGs):
#     "MAST package was used to identify DEGs associated with
#      aging pace ... adjusted for age and sex.
#      FDR < 0.05 and |log2FC| > 0.05 considered significant."
# ============================================================

.this_dir <- tryCatch({
  args <- commandArgs(trailingOnly = FALSE)
  m    <- grep("^--file=", args, value = TRUE)
  if (length(m)) dirname(normalizePath(sub("^--file=", "", m[1])))
  else { of <- sys.frame(1)$ofile
         if (!is.null(of)) dirname(normalizePath(of)) else getwd() }
}, error = function(e) getwd())
if (!exists("PROJECT_DIR")) source(file.path(.this_dir, "00_setup.R"))

#' 单个 cell type 的 DEG (MAST + age/sex 协变量)
deg_one_celltype <- function(obj_ct,
                             group_col = META_GROUP,
                             ident.1   = GROUP_LOW,
                             ident.2   = GROUP_HIGH,
                             min_cells_per_group = 30) {
  Idents(obj_ct) <- group_col
  groups_present <- unique(as.character(Idents(obj_ct)))
  if (!all(c(ident.1, ident.2) %in% groups_present)) return(NULL)
  n1 <- sum(Idents(obj_ct) == ident.1)
  n2 <- sum(Idents(obj_ct) == ident.2)
  if (n1 < min_cells_per_group || n2 < min_cells_per_group) return(NULL)

  # 把 age / sex 转 numeric, 加进 meta 供 latent.vars
  obj_ct$.age_num <- as.numeric(obj_ct@meta.data[[META_AGE]])
  obj_ct$.sex_bin <- encode_sex(obj_ct@meta.data[[META_SEX]])

  res <- tryCatch(
    FindMarkers(obj_ct,
                ident.1 = ident.1, ident.2 = ident.2,
                test.use     = "MAST",
                latent.vars  = c(".age_num", ".sex_bin"),
                logfc.threshold = 0,         # 取所有, 后续自己阈值
                min.pct      = 0.1,
                verbose      = FALSE),
    error = function(e) {
      message("[05] FindMarkers 失败: ", conditionMessage(e)); NULL
    })
  if (is.null(res) || nrow(res) == 0) return(NULL)

  res$gene <- rownames(res)
  res
}

#' 主流程
run_deg_all_celltypes <- function(obj,
                                  celltype_col = META_CELLTYPE) {
  cts <- unique(obj@meta.data[[celltype_col]])
  results <- list()
  for (ct in cts) {
    cells <- rownames(obj@meta.data)[
      obj@meta.data[[celltype_col]] == ct & !is.na(obj@meta.data[[celltype_col]])
    ]
    if (length(cells) < 60) next
    obj_ct <- subset(obj, cells = cells)
    message("[05] DEG | ", ct, " | n=", ncol(obj_ct))
    res <- deg_one_celltype(obj_ct)
    if (is.null(res)) next
    res$celltype <- ct
    results[[ct]] <- res
  }
  combined <- do.call(rbind, results)
  if (is.null(combined) || nrow(combined) == 0) return(NULL)

  # 按论文阈值标记显著
  combined$is_sig <- (combined$p_val_adj < DEG_FDR_CUTOFF) &
                     (abs(combined$avg_log2FC) > DEG_LOG2FC_CUTOFF)
  combined %>%
    dplyr::arrange(celltype, p_val_adj) %>%
    dplyr::select(celltype, gene, avg_log2FC, p_val, p_val_adj,
                  pct.1, pct.2, is_sig)
}

# ---------- 执行 ----------
if (!interactive() && sys.nframe() == 0) {
  # 优先使用 04 的输出 (已加 score), 没有则加载原始
  src_rds <- file.path(RESULTS_DIR, "04_seurat_with_score.rds")
  if (!file.exists(src_rds)) src_rds <- SEURAT_RDS
  obj <- if (basename(src_rds) == "04_seurat_with_score.rds")
           readRDS(src_rds) else load_and_validate_seurat(src_rds)

  deg_all <- run_deg_all_celltypes(obj)

  if (is.null(deg_all)) {
    message("[05] 未生成任何 DEG 结果, 检查样本细胞数.")
  } else {
    write.csv(deg_all,
              file.path(RESULTS_DIR, "05_DEG_mGFR_low_vs_high_all.csv"),
              row.names = FALSE)
    sig <- subset(deg_all, is_sig)
    write.csv(sig,
              file.path(RESULTS_DIR, "05_DEG_mGFR_low_vs_high_significant.csv"),
              row.names = FALSE)

    summary_tbl <- deg_all %>%
      dplyr::group_by(celltype) %>%
      dplyr::summarise(n_total = dplyr::n(),
                       n_sig   = sum(is_sig, na.rm = TRUE),
                       n_up_in_low  = sum(is_sig & avg_log2FC > 0, na.rm = TRUE),
                       n_dn_in_low  = sum(is_sig & avg_log2FC < 0, na.rm = TRUE),
                       .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(n_sig))
    write.csv(summary_tbl,
              file.path(RESULTS_DIR, "05_DEG_summary_per_celltype.csv"),
              row.names = FALSE)

    message("[05] 已保存:")
    message("  -> 05_DEG_mGFR_low_vs_high_all.csv")
    message("  -> 05_DEG_mGFR_low_vs_high_significant.csv")
    message("  -> 05_DEG_summary_per_celltype.csv  (top ct: ",
            paste(head(summary_tbl$celltype, 3), collapse = ", "), ")")
  }
}
