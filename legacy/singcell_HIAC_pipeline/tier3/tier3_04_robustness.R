# ============================================================
# tier3_04_robustness.R
#   稳健性 / 敏感性分析 (防御审稿 "n=12 太小")
#
#   对核心发现 Tn_CD8 aging score r=-0.722, p=0.018 做 4 个稳健性检验:
#     A. Spearman 替代 Pearson (防 outlier 主导)
#     B. Leave-one-out (LOO): 逐一去掉 12 个样本看 cor 稳定性
#     C. Partial correlation: 校正 age/sex/BMI 协变量
#     D. Bootstrap 95% CI for r
#
#   不只针对 Tn_CD8 aging score, 也适用于:
#     - 多个 senescence signatures
#     - aging clock pace
#     - Hallmark senescence in 多 ct
#
#   输入: 之前已生成的 csv
#   输出: ~/brain/HIAC_downstream/tier3_04_robustness/
# ============================================================

OUT  <- "~/brain/HIAC_downstream/tier3_04_robustness"
RES  <- "~/brain/HIAC_output_singleR/results"
DOWN <- "~/brain/HIAC_downstream"

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

if (!requireNamespace("ppcor", quietly = TRUE)) install.packages("ppcor")
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggrepel)
  library(ppcor)
})

# ---- helper: 完整稳健性套件 ----
robust_check <- function(d, x_col = "mGFR", y_col, label = "",
                          covars = c("age","sex_bin","bmi")) {
  # 输入 d: data.frame, 行 = sample, 列含 x, y, covars
  d <- d[!is.na(d[[x_col]]) & !is.na(d[[y_col]]), ]
  n <- nrow(d)
  if (n < 5) return(NULL)

  # A. Pearson + Spearman
  pearson  <- suppressWarnings(cor.test(d[[x_col]], d[[y_col]], method = "pearson"))
  spearman <- suppressWarnings(cor.test(d[[x_col]], d[[y_col]], method = "spearman"))

  # B. LOO
  loo <- t(sapply(seq_len(n), function(i) {
    dd <- d[-i, ]
    ct <- suppressWarnings(cor.test(dd[[x_col]], dd[[y_col]],
                                    method = "pearson"))
    c(r = unname(ct$estimate), p = ct$p.value)   # ⭐ unname 防命名传递
  }))
  rownames(loo) <- d$sample
  colnames(loo) <- c("r", "p")                    # ⭐ 强制列名
  loo_n_sig <- sum(loo[, "p"] < 0.05, na.rm = TRUE)

  # C. Partial correlation (校正 age, sex, bmi)
  cov_use <- intersect(covars, colnames(d))
  if (length(cov_use) > 0) {
    cov_df <- d[, cov_use, drop = FALSE]
    if ("sex" %in% colnames(d) && !"sex_bin" %in% cov_use) {
      d$sex_bin <- ifelse(toupper(substr(d$sex,1,1))=="F", 0, 1)
      cov_use <- c(cov_use, "sex_bin")
      cov_df <- d[, cov_use, drop = FALSE]
    }
    pcor_res <- tryCatch(
      ppcor::pcor.test(d[[x_col]], d[[y_col]], cov_df,
                       method = "pearson"),
      error = function(e) NULL)
  } else { pcor_res <- NULL }

  # D. Bootstrap 95% CI for Pearson r
  set.seed(42)
  boot_r <- replicate(1000, {
    idx <- sample(seq_len(n), replace = TRUE)
    if (length(unique(idx)) < 3) return(NA)
    suppressWarnings(cor(d[[x_col]][idx], d[[y_col]][idx]))
  })
  boot_r <- boot_r[!is.na(boot_r)]
  ci_lo <- quantile(boot_r, 0.025, na.rm = TRUE)
  ci_hi <- quantile(boot_r, 0.975, na.rm = TRUE)

  list(
    label   = label,
    n       = n,
    pearson_r = unname(pearson$estimate),
    pearson_p = pearson$p.value,
    spearman_r = unname(spearman$estimate),
    spearman_p = spearman$p.value,
    loo_n_sig_p05 = loo_n_sig,
    loo_min_r = min(loo[, "r"], na.rm = TRUE),
    loo_max_r = max(loo[, "r"], na.rm = TRUE),
    pcor_r  = if (!is.null(pcor_res)) pcor_res$estimate else NA,
    pcor_p  = if (!is.null(pcor_res)) pcor_res$p.value  else NA,
    boot_ci_low  = unname(ci_lo),
    boot_ci_high = unname(ci_hi),
    loo_per_sample = as.data.frame(loo)
  )
}

# ---- 1. 准备 sample 元数据 ----
# 读 Seurat metadata 取 age/sex/bmi/mGFR
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
if (file.exists(SEURAT_RDS)) {
  obj <- readRDS(SEURAT_RDS)
  smp_meta <- unique(obj@meta.data[, c("orig.ident","group","mGFR","age","sex","bmi")])
  colnames(smp_meta)[1] <- "sample"
  smp_meta$sex_bin <- ifelse(toupper(substr(smp_meta$sex,1,1))=="F", 0, 1)
  rm(obj); gc()
} else {
  stop("没找到 Seurat .rds, 请改 SEURAT_RDS")
}

# ---- 2. 检查不同来源的核心 metric ----
all_results <- list()

# (a) Aging score (Ping signature) per sample × ct
ag_csv <- file.path(RES, "04_aging_score_per_sample_celltype.csv")
if (file.exists(ag_csv)) {
  d <- read.csv(ag_csv) %>%
    dplyr::left_join(smp_meta %>% dplyr::select(-group, -mGFR), by = "sample")
  for (ct in c("Naive CD8 T cells","Naive CD4 T cells","Th1 cells","Th2 cells",
               "T regulatory cells","Th17 cells","Natural killer cells")) {
    sub <- subset(d, celltype == ct)
    r <- robust_check(sub, "mGFR", "mean_diff",
                      label = paste("Ping_score:", ct))
    if (!is.null(r)) all_results[[paste("Ping", ct)]] <- r
  }
}

# (b) Multi-clock signatures
mc_csv <- file.path(DOWN, "07_multiclock/multi_signature_per_sample_ct.csv")
if (file.exists(mc_csv)) {
  d <- read.csv(mc_csv) %>%
    dplyr::left_join(smp_meta %>% dplyr::select(-group, -mGFR), by = "sample")
  for (ct in c("Naive CD8 T cells")) {
    for (sig in c("Hallmark_Senescence_score","SenMayo_score",
                  "Tarkhov_RNA_score","GenAge_Core_score","Ping_aging_score")) {
      if (!sig %in% colnames(d)) next
      sub <- subset(d, celltype == ct)
      r <- robust_check(sub, "mGFR", sig,
                        label = paste(sub("_score$","", sig), ct))
      if (!is.null(r)) all_results[[paste(sig, ct)]] <- r
    }
  }
}

# (c) Aging pace (clock predicted age - actual)
pace_csv <- file.path(RES, "03_published_clock_predictions.csv")
if (file.exists(pace_csv)) {
  d_long <- read.csv(pace_csv)
  for (ct in c("Naive CD8 T cells","Th1 cells","Th2 cells")) {
    sub <- subset(d_long, celltype == ct) %>%
      dplyr::left_join(smp_meta %>% dplyr::select(-group, -mGFR, -age),
                       by = "sample")
    if (!"aging_pace" %in% colnames(sub)) next
    r <- robust_check(sub, "mGFR", "aging_pace",
                      label = paste("clock_pace:", ct))
    if (!is.null(r)) all_results[[paste("Pace", ct)]] <- r
  }
}

# ---- 3. 整合 summary 表格 ----
summ_df <- do.call(rbind, lapply(names(all_results), function(k) {
  r <- all_results[[k]]
  data.frame(
    metric         = r$label,
    n              = r$n,
    pearson_r      = round(r$pearson_r, 3),
    pearson_p      = signif(r$pearson_p, 3),
    spearman_r     = round(r$spearman_r, 3),
    spearman_p     = signif(r$spearman_p, 3),
    pcor_r         = round(r$pcor_r, 3),
    pcor_p         = signif(r$pcor_p, 3),
    boot_95CI_lo   = round(r$boot_ci_low, 3),
    boot_95CI_hi   = round(r$boot_ci_high, 3),
    LOO_p_below_05 = paste0(r$loo_n_sig_p05, "/", r$n),
    LOO_min_r      = round(r$loo_min_r, 3),
    LOO_max_r      = round(r$loo_max_r, 3),
    stringsAsFactors = FALSE
  )
}))
write.csv(summ_df, file.path(OUT, "robustness_summary.csv"), row.names = FALSE)
cat("[t3_04] -> robustness_summary.csv\n")
print(summ_df)

# ---- 4. LOO 可视化 (Tn_CD8 Hallmark Senescence 为例) ----
focus_keys <- c("Hallmark_Senescence_score Naive CD8 T cells",
                "Ping Naive CD8 T cells",
                "SenMayo_score Naive CD8 T cells",
                "Pace Naive CD8 T cells")
focus_keys <- intersect(focus_keys, names(all_results))

`%||%` <- function(a,b) if (is.null(a) || all(is.na(a))) b else a

if (length(focus_keys) > 0) {
  loo_df <- do.call(rbind, lapply(focus_keys, function(k) {
    r <- all_results[[k]]
    lp <- r$loo_per_sample
    # 兼容 r.cor / r 两种列名
    r_col <- if ("r" %in% colnames(lp)) "r"
             else if ("r.cor" %in% colnames(lp)) "r.cor"
             else colnames(lp)[1]
    p_col <- if ("p" %in% colnames(lp)) "p"
             else colnames(lp)[2]
    data.frame(
      metric  = r$label,
      sample  = rownames(lp),
      loo_r   = lp[[r_col]],
      loo_p   = lp[[p_col]],
      stringsAsFactors = FALSE)
  }))

  full_r <- sapply(focus_keys, function(k) all_results[[k]]$pearson_r)

  p_loo <- ggplot(loo_df, aes(x = sample, y = loo_r, fill = loo_p < 0.05)) +
    geom_col() +
    geom_hline(aes(yintercept = full_r[metric]), linetype = "dashed", color = "red") +
    facet_wrap(~ metric, scales = "free_y", ncol = 1) +
    scale_fill_manual(values = c(`TRUE` = "#E64B35", `FALSE` = "grey60")) +
    theme_classic(base_size = 9) +
    theme(strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Leave-one-out: 每去掉 1 个样本后的 Pearson r",
         subtitle = "红虚线 = 全样本 r; 红色柱 = 去除该样本后 p < 0.05",
         x = "Removed sample", y = "LOO Pearson r",
         fill = "p < 0.05")
  ggsave(file.path(OUT, "LOO_per_metric.pdf"),
         p_loo, width = 9, height = max(4, 2.5 * length(focus_keys)))
  cat("[t3_04] -> LOO_per_metric.pdf\n")
}

cat("\n[t3_04] 输出:\n"); print(list.files(OUT))
cat("\n关键解读:\n")
cat("  - robustness_summary.csv: 看 spearman_p 与 pcor_p 是否仍 < 0.05\n")
cat("  - LOO_p_below_05: 12/12 = 完全稳健; 10+/12 也很稳健\n")
cat("  - boot_95CI: 不跨 0 = 强证据\n")
