# ============================================================
# 04_aging_score.R
#   细胞级 aging score (用 Seurat::AddModuleScore)
#
#   论文方法:
#     "These gene sets were used to score each input cell with
#      AddModuleScore. Average pathway score per individual was
#      then correlated with age."
#
#   适配场景:
#     - 我们用 mGFR 替代 age, 计算 score 与 mGFR 的相关性
#     - 同时比较 high vs low mGFR 两组的 score 差异 (Wilcoxon)
# ============================================================

.this_dir <- tryCatch({
  args <- commandArgs(trailingOnly = FALSE)
  m    <- grep("^--file=", args, value = TRUE)
  if (length(m)) dirname(normalizePath(sub("^--file=", "", m[1])))
  else { of <- sys.frame(1)$ofile
         if (!is.null(of)) dirname(normalizePath(of)) else getwd() }
}, error = function(e) getwd())
if (!exists("PROJECT_DIR")) source(file.path(.this_dir, "00_setup.R"))

#' 给 Seurat 对象加 aging-up / aging-down score
add_aging_scores <- function(obj,
                             up_genes   = AGING_UP_GENES,
                             down_genes = AGING_DOWN_GENES) {
  message("[04] 计算 aging-up/down score (AddModuleScore)...")
  up_in   <- intersect(up_genes,   rownames(obj))
  down_in <- intersect(down_genes, rownames(obj))
  if (length(up_in) < 5 || length(down_in) < 5) {
    warning("基因集和数据交集过少: up=", length(up_in),
            " down=", length(down_in))
  }
  obj <- AddModuleScore(obj, features = list(up_in),
                        name = "agingUp_",   nbin = 24, ctrl = 50)
  obj <- AddModuleScore(obj, features = list(down_in),
                        name = "agingDown_", nbin = 24, ctrl = 50)
  # 重命名: AddModuleScore 会加 _1 后缀
  obj$agingUp_score   <- obj$agingUp_1
  obj$agingDown_score <- obj$agingDown_1
  obj$aging_diff      <- obj$agingUp_score - obj$agingDown_score
  obj$agingUp_1 <- obj$agingDown_1 <- NULL
  obj
}

#' 按 sample × celltype 聚合 score, 检验 mGFR 高低组差异
score_group_test <- function(obj) {
  md <- obj@meta.data
  agg <- md %>%
    dplyr::group_by(.data[[META_SAMPLE]], .data[[META_CELLTYPE]]) %>%
    dplyr::summarise(
      mean_up   = mean(agingUp_score,   na.rm = TRUE),
      mean_down = mean(agingDown_score, na.rm = TRUE),
      mean_diff = mean(aging_diff,      na.rm = TRUE),
      n_cells   = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::rename(sample = !!META_SAMPLE,
                  celltype = !!META_CELLTYPE)

  smp_md <- sample_level_metadata(obj) %>%
    dplyr::rename(sample = !!META_SAMPLE,
                  group  = !!META_GROUP,
                  mGFR   = !!META_MGFR,
                  age    = !!META_AGE,
                  sex    = !!META_SEX)
  agg <- dplyr::left_join(agg, smp_md, by = "sample")

  # 每个 celltype: Wilcoxon 比较 high vs low
  test_res <- agg %>%
    dplyr::filter(n_cells >= MIN_CELLS_PER_CT_PER_SAMPLE) %>%
    dplyr::group_by(celltype) %>%
    dplyr::group_modify(~{
      d <- .x
      hi <- d$mean_diff[d$group == GROUP_HIGH]
      lo <- d$mean_diff[d$group == GROUP_LOW]
      if (length(hi) < 3 || length(lo) < 3)
        return(tibble::tibble(p_wilcox = NA_real_,
                              cor_mGFR = NA_real_,
                              cor_p    = NA_real_,
                              n_high   = length(hi),
                              n_low    = length(lo)))
      w  <- wilcox.test(hi, lo, exact = FALSE)
      ct <- suppressWarnings(cor.test(d$mean_diff, d$mGFR,
                                      method = "pearson"))
      tibble::tibble(p_wilcox = w$p.value,
                     cor_mGFR = ct$estimate,
                     cor_p    = ct$p.value,
                     n_high   = length(hi),
                     n_low    = length(lo))
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(fdr_wilcox = p.adjust(p_wilcox, method = "BH")) %>%
    dplyr::arrange(p_wilcox)

  list(per_sample = agg, per_celltype_test = test_res)
}

# ---------- 执行 ----------
if (!interactive() && sys.nframe() == 0) {
  obj <- load_and_validate_seurat(SEURAT_RDS)
  obj <- add_aging_scores(obj)

  out <- score_group_test(obj)

  saveRDS(obj, file.path(RESULTS_DIR, "04_seurat_with_score.rds"))
  write.csv(out$per_sample,
            file.path(RESULTS_DIR, "04_aging_score_per_sample_celltype.csv"),
            row.names = FALSE)
  write.csv(out$per_celltype_test,
            file.path(RESULTS_DIR, "04_aging_score_group_test.csv"),
            row.names = FALSE)

  message("[04] 已保存:")
  message("  -> 04_seurat_with_score.rds (含 agingUp_score / agingDown_score / aging_diff)")
  message("  -> 04_aging_score_per_sample_celltype.csv")
  message("  -> 04_aging_score_group_test.csv  (top: ",
          paste(head(out$per_celltype_test$celltype, 3), collapse = ", "),
          ")")
}
