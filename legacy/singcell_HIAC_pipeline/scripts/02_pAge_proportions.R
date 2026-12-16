# ============================================================
# 02_pAge_proportions.R
#   pAge 类似分析: 细胞类型比例对比 mGFR 高低组
#
#   论文方法 (Cell type composition analysis):
#     "Binary logistic regression was then used for comparisons,
#      adjusted for age and sex."
# ============================================================

.this_dir <- tryCatch({
  args <- commandArgs(trailingOnly = FALSE)
  m    <- grep("^--file=", args, value = TRUE)
  if (length(m)) dirname(normalizePath(sub("^--file=", "", m[1])))
  else { of <- sys.frame(1)$ofile
         if (!is.null(of)) dirname(normalizePath(of)) else getwd() }
}, error = function(e) getwd())
if (!exists("PROJECT_DIR")) source(file.path(.this_dir, "00_setup.R"))

#' 计算每个样本的细胞类型比例
#' @return data.frame (sample, celltype, n_cells, total, prop, group, age, sex, mGFR)
celltype_proportions <- function(obj,
                                 sample_col   = META_SAMPLE,
                                 celltype_col = META_CELLTYPE) {
  md <- obj@meta.data
  tab <- md %>%
    dplyr::group_by(.data[[sample_col]], .data[[celltype_col]]) %>%
    dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(.data[[sample_col]]) %>%
    dplyr::mutate(total = sum(n_cells),
                  prop  = n_cells / total) %>%
    dplyr::ungroup() %>%
    dplyr::rename(sample   = !!sample_col,
                  celltype = !!celltype_col)

  smp_md <- sample_level_metadata(obj) %>%
    dplyr::rename(sample = !!META_SAMPLE,
                  group  = !!META_GROUP,
                  mGFR   = !!META_MGFR,
                  age    = !!META_AGE,
                  sex    = !!META_SEX)

  dplyr::left_join(tab, smp_md, by = "sample")
}

#' 论文式 binary logistic regression: 组别 ~ prop + age + sex
#' 返回每个 celltype 的 estimate, p-value
test_proportion_diff <- function(prop_df) {
  prop_df %>%
    dplyr::mutate(group_bin = ifelse(group == GROUP_HIGH, 1L, 0L),
                  sex_bin   = encode_sex(sex)) %>%
    dplyr::group_by(celltype) %>%
    dplyr::group_modify(~{
      d <- .x
      # 至少需要 4 个样本且两组都存在
      if (length(unique(d$group_bin)) < 2 || nrow(d) < 4) {
        return(tibble::tibble(estimate = NA_real_, std_err = NA_real_,
                              p_value  = NA_real_, n = nrow(d)))
      }
      fit <- tryCatch(
        glm(group_bin ~ prop + age + sex_bin, data = d,
            family = binomial(link = "logit")),
        error = function(e) NULL)
      if (is.null(fit)) {
        return(tibble::tibble(estimate = NA_real_, std_err = NA_real_,
                              p_value  = NA_real_, n = nrow(d)))
      }
      co <- summary(fit)$coefficients
      if (!"prop" %in% rownames(co)) {
        return(tibble::tibble(estimate = NA_real_, std_err = NA_real_,
                              p_value  = NA_real_, n = nrow(d)))
      }
      tibble::tibble(estimate = co["prop", "Estimate"],
                     std_err  = co["prop", "Std. Error"],
                     p_value  = co["prop", "Pr(>|z|)"],
                     n        = nrow(d))
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(fdr = p.adjust(p_value, method = "BH")) %>%
    dplyr::arrange(p_value)
}

# ---------- 执行 ----------
if (!interactive() && sys.nframe() == 0) {
  obj      <- load_and_validate_seurat(SEURAT_RDS)
  prop_df  <- celltype_proportions(obj)
  test_df  <- test_proportion_diff(prop_df)

  write.csv(prop_df,
            file.path(RESULTS_DIR, "02_celltype_proportions.csv"),
            row.names = FALSE)
  write.csv(test_df,
            file.path(RESULTS_DIR, "02_proportion_diff_test.csv"),
            row.names = FALSE)

  # 简单 boxplot
  p <- ggplot(prop_df, aes(x = group, y = prop, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = .8) +
    geom_jitter(width = .15, size = 1.2, alpha = .8) +
    facet_wrap(~ celltype, scales = "free_y") +
    scale_fill_manual(values = c(high = "#4DBBD5", low = "#E64B35")) +
    theme_classic(base_size = 11) +
    theme(legend.position = "top",
          strip.background = element_blank()) +
    labs(x = NULL, y = "Cell-type proportion",
         title = "Cell-type proportions: mGFR-high vs mGFR-low")
  ggsave(file.path(FIGURES_DIR, "02_proportions_boxplot.pdf"),
         p, width = 10, height = 8)

  message("[02] 已保存:")
  message("  -> 02_celltype_proportions.csv")
  message("  -> 02_proportion_diff_test.csv  (top: ",
          paste(head(test_df$celltype, 3), collapse = ", "), ")")
  message("  -> figures/02_proportions_boxplot.pdf")
}
