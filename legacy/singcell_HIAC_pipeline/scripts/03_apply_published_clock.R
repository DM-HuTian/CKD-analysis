# ============================================================
# 03_apply_published_clock.R
#   套用 Ping et al. 2026 Immunity 论文公开训练好的 tAge 时钟
#   到本数据 (而不是重新训练)
#
#   论文 ElasticNet 时钟的预测公式:
#     predicted_age = Intercept
#                   + Σ_g coef_g * log_norm_expr_g
#                   + coef_sex * sex_bin    (女=0, 男=1)
#
#   每个 cell type 一套独立的系数 (论文 Table S3).
#   论文模型的 target = chronological age (年).
#
#   "Aging pace" = predicted_age - actual_age  (论文定义)
#   高 pace = age-accelerator, 低 pace = age-decelerator.
# ============================================================

.this_dir <- tryCatch({
  args <- commandArgs(trailingOnly = FALSE)
  m    <- grep("^--file=", args, value = TRUE)
  if (length(m)) dirname(normalizePath(sub("^--file=", "", m[1])))
  else { of <- sys.frame(1)$ofile
         if (!is.null(of)) dirname(normalizePath(of)) else getwd() }
}, error = function(e) getwd())
if (!exists("PROJECT_DIR")) source(file.path(.this_dir, "00_setup.R"))

# 论文 Table S3 整理后的系数 csv 路径 (用户需自行下载并整理)
# 期望格式 (long):
#   celltype, feature, coefficient
#   Th2,     (Intercept),   12.3
#   Th2,     sex,            1.5
#   Th2,     CCR7,          -0.32
#   Th2,     RUNX1,         -0.18
#   Tn_CD8,  (Intercept),    8.7
#   ...
PUBLISHED_COEFS_CSV <- file.path(PROJECT_DIR, "data",
                                 "tAge_coefficients_TableS3.csv")

# Cell-type 名称对齐: 论文里的 ct 名 → 您 Seurat 里的 ct 名
# 如果您的注释用了不同写法 (例如 "CD4_Tn" 论文叫 "Tn_CD4"),
# 在这里做映射. key=论文名, value=您数据里的名
CELLTYPE_NAME_MAP <- list(
  "Tn_CD4" = "Tn_CD4",
  "Tn_CD8" = "Tn_CD8",
  "Tcm"    = "Tcm",
  "Tem"    = "Tem",
  "Th1"    = "Th1",
  "Th2"    = "Th2",
  "Th17"   = "Th17",
  "Treg"   = "Treg",
  "Tex"    = "Tex",
  "CTL"    = "CTL"
  # ... 您可以按需扩展
)

# ---------- 主函数 ----------

#' 读取并校验系数表
load_published_coefs <- function(csv_path = PUBLISHED_COEFS_CSV) {
  if (!file.exists(csv_path)) {
    stop("找不到论文系数文件: ", csv_path,
         "\n请按 README 步骤 4 把论文 Table S3 整理为 long-format csv.")
  }
  co <- read.csv(csv_path, stringsAsFactors = FALSE,
                 check.names = FALSE)
  # 标准化列名
  required <- c("celltype", "feature", "coefficient")
  if (!all(required %in% tolower(colnames(co)))) {
    stop("系数 csv 必须含列: celltype, feature, coefficient")
  }
  colnames(co) <- tolower(colnames(co))

  # 每个 cell type 必须包含 (Intercept)
  has_int <- co %>%
    dplyr::group_by(celltype) %>%
    dplyr::summarise(has_intercept = any(feature == "(Intercept)"),
                     .groups = "drop")
  bad <- has_int$celltype[!has_int$has_intercept]
  if (length(bad)) {
    warning("以下 ct 缺 (Intercept) 行, 将假设 intercept=0: ",
            paste(bad, collapse = ", "))
  }

  message("[03] 读取论文系数: ", nrow(co), " 行 | ",
          length(unique(co$celltype)), " cell types")
  co
}

#' 把论文 ct 名映射到本数据 ct 名
remap_celltypes <- function(coefs, name_map) {
  rev_map <- setNames(names(name_map), unlist(name_map, use.names = FALSE))
  # name_map: 论文名 -> 本数据名
  # 这里把论文 ct 名 (出现在 coefs 表中) 替换成本数据 ct 名
  for (paper_name in names(name_map)) {
    your_name <- name_map[[paper_name]]
    if (paper_name %in% coefs$celltype && paper_name != your_name) {
      coefs$celltype[coefs$celltype == paper_name] <- your_name
    }
  }
  coefs
}

#' 单个 cell type 的预测
#' @param coef_ct data.frame (feature, coefficient) for one cell type
#' @param expr_mat  gene × sample 的 log-normalized 表达矩阵
#' @param sex_bin   0/1 vector, 与 expr_mat 列对齐
#' @return predicted age 向量
predict_one_celltype <- function(coef_ct, expr_mat, sex_bin) {
  intercept <- coef_ct$coefficient[coef_ct$feature == "(Intercept)"]
  if (length(intercept) == 0) intercept <- 0

  sex_coef <- coef_ct$coefficient[coef_ct$feature == "sex"]
  if (length(sex_coef) == 0) sex_coef <- 0

  gene_co <- coef_ct[!coef_ct$feature %in% c("(Intercept)", "sex"), ]

  shared <- intersect(gene_co$feature, rownames(expr_mat))
  missing_n <- nrow(gene_co) - length(shared)
  if (missing_n > 0) {
    message(sprintf("    [warn] %d / %d 基因在您数据中缺失, 视为 0",
                    missing_n, nrow(gene_co)))
  }
  if (length(shared) == 0) {
    return(rep(NA_real_, ncol(expr_mat)))
  }

  co_vec <- setNames(gene_co$coefficient, gene_co$feature)[shared]
  pred   <- as.numeric(crossprod(as.matrix(expr_mat[shared, , drop = FALSE]),
                                 co_vec))
  pred   <- pred + intercept + sex_coef * sex_bin
  pred
}

#' 主流程: 应用所有 cell type 的时钟
apply_published_clocks <- function(pb, coefs) {
  out <- list()
  for (ct in unique(coefs$celltype)) {
    coef_ct  <- coefs[coefs$celltype == ct, , drop = FALSE]
    keep_ids <- pb$pb_meta$pb_id[pb$pb_meta$celltype == ct]
    if (length(keep_ids) == 0) {
      message("[03] skip ", ct, " (本数据无此 cell type)")
      next
    }
    expr_mat <- pb$pb_mat[, keep_ids, drop = FALSE]
    meta     <- pb$pb_meta[keep_ids, , drop = FALSE]
    pred     <- predict_one_celltype(
      coef_ct  = coef_ct,
      expr_mat = expr_mat,
      sex_bin  = encode_sex(meta$sex)
    )
    df <- data.frame(
      sample        = meta$sample,
      celltype      = ct,
      n_cells       = meta$n_cells,
      group         = meta$group,
      mGFR          = meta$mGFR,
      actual_age    = meta$age,
      predicted_age = pred,
      stringsAsFactors = FALSE
    )
    df$aging_pace <- df$predicted_age - df$actual_age
    out[[ct]]    <- df
    message(sprintf("[03] %-20s | n=%d | mean(pred-act)=%.2f y",
                    ct, length(keep_ids),
                    mean(df$aging_pace, na.rm = TRUE)))
  }
  do.call(rbind, out)
}

#' 比较 mGFR 高低组的 aging pace
compare_pace_by_group <- function(pred_df) {
  pred_df %>%
    dplyr::filter(!is.na(aging_pace)) %>%
    dplyr::group_by(celltype) %>%
    dplyr::group_modify(~{
      d   <- .x
      hi  <- d$aging_pace[d$group == GROUP_HIGH]
      lo  <- d$aging_pace[d$group == GROUP_LOW]
      if (length(hi) < 3 || length(lo) < 3) {
        return(tibble::tibble(p_wilcox = NA_real_,
                              mean_pace_high = mean(hi, na.rm = TRUE),
                              mean_pace_low  = mean(lo, na.rm = TRUE),
                              delta = NA_real_,
                              cor_pace_mGFR = NA_real_,
                              cor_p = NA_real_,
                              n_high = length(hi), n_low = length(lo)))
      }
      w  <- wilcox.test(lo, hi, exact = FALSE)
      ct <- suppressWarnings(cor.test(d$aging_pace, d$mGFR,
                                      method = "pearson"))
      tibble::tibble(p_wilcox       = w$p.value,
                     mean_pace_high = mean(hi),
                     mean_pace_low  = mean(lo),
                     delta          = mean(lo) - mean(hi),  # 低 mGFR - 高 mGFR
                     cor_pace_mGFR  = ct$estimate,
                     cor_p          = ct$p.value,
                     n_high         = length(hi),
                     n_low          = length(lo))
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(fdr_wilcox = p.adjust(p_wilcox, method = "BH")) %>%
    dplyr::arrange(p_wilcox)
}

# ---------- 执行 ----------
if (!interactive() && sys.nframe() == 0) {
  pb_rds <- file.path(RESULTS_DIR, "01_pseudobulk.rds")
  if (!file.exists(pb_rds)) {
    stop("找不到 01_pseudobulk.rds, 请先 source 01_pseudobulk.R")
  }
  pb    <- readRDS(pb_rds)
  coefs <- load_published_coefs()
  coefs <- remap_celltypes(coefs, CELLTYPE_NAME_MAP)

  pred_df <- apply_published_clocks(pb, coefs)
  test_df <- compare_pace_by_group(pred_df)

  write.csv(pred_df,
            file.path(RESULTS_DIR, "03_published_clock_predictions.csv"),
            row.names = FALSE)
  write.csv(test_df,
            file.path(RESULTS_DIR, "03_aging_pace_group_test.csv"),
            row.names = FALSE)

  # 可视化: 每 ct 的 aging pace 箱线图
  p <- ggplot(pred_df, aes(x = group, y = aging_pace, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = .8) +
    geom_jitter(width = .15, size = 1.5, alpha = .8) +
    facet_wrap(~ celltype, scales = "free_y") +
    scale_fill_manual(values = setNames(c("#4DBBD5", "#E64B35"),
                                        c(GROUP_HIGH, GROUP_LOW))) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    theme_classic(base_size = 11) +
    theme(strip.background = element_blank(),
          legend.position = "top") +
    labs(x = NULL, y = "Aging pace (predicted - actual age, years)",
         fill = "mGFR group",
         title = "Per-celltype aging pace (Ping 2026 published clock)",
         subtitle = "正值 = 加速衰老, 负值 = 减速衰老")
  ggsave(file.path(FIGURES_DIR, "03_aging_pace_boxplot.pdf"),
         p, width = 12, height = 9)

  # 全局: 把每个样本所有 ct 的 pace 平均一下
  global_pace <- pred_df %>%
    dplyr::group_by(sample, group, mGFR, actual_age) %>%
    dplyr::summarise(global_aging_pace = mean(aging_pace, na.rm = TRUE),
                     .groups = "drop")
  write.csv(global_pace,
            file.path(RESULTS_DIR, "03_global_aging_pace_per_sample.csv"),
            row.names = FALSE)

  message("[03] 已保存:")
  message("  -> 03_published_clock_predictions.csv  (每 sample×ct 的预测年龄)")
  message("  -> 03_aging_pace_group_test.csv  (top: ",
          paste(head(test_df$celltype, 3), collapse = ", "), ")")
  message("  -> 03_global_aging_pace_per_sample.csv")
  message("  -> figures/03_aging_pace_boxplot.pdf")
}
