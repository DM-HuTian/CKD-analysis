# ============================================================
# add_metadata.R
#   给您的 Seurat 对象添加 mGFR / age / sex / BMI / height / weight 列
#   从原文件 HIGH_vs_LOW_celltypenew.rds 读入,
#   写出新文件 HIGH_vs_LOW_celltypenew_with_meta.rds
#
#   使用方法 (在 R 里):
#     source("~/brain/add_metadata.R")
# ============================================================

library(Seurat)
library(dplyr)

INPUT_RDS  <- "~/brain/HIGH_vs_LOW_celltypenew.rds"
OUTPUT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta.rds"

# ---- 12 个样本的真实元数据 (用户提供) ----
# 注意:
#   - 原始 sex 列里 "W" = Woman (女), 已转成 "F" 与生物学标准一致
#   - HIGH3 mGFR=61.9 处于 60 边界附近, 但仍归在 HIGH 组
#   - LOW6 原数据写成 "31,19" (欧式小数点), 这里改回 31.19
sample_metadata <- data.frame(
  sample = c("HIGH1", "HIGH2", "HIGH3", "HIGH4", "HIGH5", "HIGH6",
             "LOW1",  "LOW2",  "LOW3",  "LOW4",  "LOW5",  "LOW6"),
  mGFR   = c( 85.8,    86.4,    61.9,    88.2,    93.9,    94.5,
              21.7,    33.7,    34.8,    37.1,     9.4,    31.19),
  age    = c(   83,      70,      85,      75,      71,      75,
                84,      72,      70,      87,      83,      74),
  sex    = c(  "F",     "M",     "M",     "M",     "F",     "F",
               "F",     "M",     "M",     "M",     "M",     "F"),
  # birth dates removed from the repository (identifiers)
  height = c( 161.0,   178.0,   156.4,   175.5,   150.0,   156.0,
              158.9,   162.0,   174.0,   182.0,   180.1,   162.0),
  weight = c(  58.4,    74.6,    68.0,   109.8,    60.4,    96.7,
               71.6,    71.0,    91.1,   101.5,   108.0,    58.1),
  bmi    = c( 36.27,   41.91,   43.48,   62.56,   40.27,   61.99,
              45.06,   43.83,   52.36,   55.77,   59.97,   35.86),
  stringsAsFactors = FALSE
)

# ---- 校验 ----
stopifnot(all(c("sample", "mGFR", "age", "sex") %in% colnames(sample_metadata)))
stopifnot(!any(is.na(sample_metadata[, c("mGFR", "age", "sex")])))

cat("[info] 加载 Seurat:", INPUT_RDS, "\n")
obj <- readRDS(INPUT_RDS)
cat("[info] 细胞数 =", ncol(obj), "\n")

data_samples <- unique(as.character(obj$orig.ident))
miss <- setdiff(data_samples, sample_metadata$sample)
if (length(miss) > 0)
  stop("以下样本在 sample_metadata 中缺失: ",
       paste(miss, collapse = ", "))

# ---- 按样本广播到每个细胞 ----
md_lookup    <- setNames(sample_metadata$mGFR,   sample_metadata$sample)
ag_lookup    <- setNames(sample_metadata$age,    sample_metadata$sample)
sex_lookup   <- setNames(sample_metadata$sex,    sample_metadata$sample)
bmi_lookup   <- setNames(sample_metadata$bmi,    sample_metadata$sample)
ht_lookup    <- setNames(sample_metadata$height, sample_metadata$sample)
wt_lookup    <- setNames(sample_metadata$weight, sample_metadata$sample)

ids <- as.character(obj$orig.ident)
# ⚠ 必须 unname(), 否则 lookup 后向量带 names="HIGH1/HIGH2/...",
#   Seurat 的 obj$xxx <- 会按 names 匹配 cell barcode 报 "No cell overlap"
obj$mGFR   <- unname(md_lookup[ids])
obj$age    <- unname(ag_lookup[ids])
obj$sex    <- unname(sex_lookup[ids])
obj$bmi    <- unname(bmi_lookup[ids])
obj$height <- unname(ht_lookup[ids])
obj$weight <- unname(wt_lookup[ids])

# ---- 验证: 每个样本的元数据是否唯一 ----
cat("\n--- 写入后的 sample-level metadata ---\n")
chk <- obj@meta.data %>%
  dplyr::select(orig.ident, group, mGFR, age, sex, bmi, height, weight) %>%
  dplyr::distinct() %>%
  dplyr::arrange(orig.ident)
print(chk)

# ---- 简单 sanity check ----
chk_uniq <- obj@meta.data %>%
  dplyr::group_by(orig.ident) %>%
  dplyr::summarise(n_mGFR = length(unique(mGFR)),
                   n_age  = length(unique(age)),
                   n_sex  = length(unique(sex)))
if (any(chk_uniq$n_mGFR != 1) ||
    any(chk_uniq$n_age != 1) ||
    any(chk_uniq$n_sex != 1))
  stop("某个样本的 mGFR/age/sex 在不同细胞间不唯一, 请检查.")

cat("\n--- 组间元数据汇总 ---\n")
sum_tbl <- obj@meta.data %>%
  dplyr::select(orig.ident, group, mGFR, age, sex, bmi) %>%
  dplyr::distinct() %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_samples   = dplyr::n(),
    n_F         = sum(sex == "F"),
    n_M         = sum(sex == "M"),
    mean_mGFR   = round(mean(mGFR), 2),
    range_mGFR  = sprintf("%.1f-%.1f", min(mGFR), max(mGFR)),
    mean_age    = round(mean(age), 1),
    range_age   = sprintf("%d-%d", min(age), max(age)),
    mean_BMI    = round(mean(bmi), 1),
    .groups = "drop"
  )
print(sum_tbl)

# ---- 保存 ----
saveRDS(obj, OUTPUT_RDS)
cat("\n[done] 已保存到:", OUTPUT_RDS, "\n")
cat("[next] 现在可以 source('~/brain/HIAC_full_pipeline.R') 跑主分析\n")
