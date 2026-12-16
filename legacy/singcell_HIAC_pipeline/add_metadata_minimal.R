# ============================================================
# add_metadata_minimal.R
#   极简版 add_metadata: 只用 Seurat + base R, 不 library(dplyr)
#   万一 dplyr / Rcpp 冲突, 用这个版本.
# ============================================================

library(Seurat)

INPUT_RDS  <- "~/brain/HIGH_vs_LOW_celltypenew.rds"
OUTPUT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta.rds"

# ---- 12 个样本的真实元数据 ----
sample_metadata <- data.frame(
  sample = c("HIGH1","HIGH2","HIGH3","HIGH4","HIGH5","HIGH6",
             "LOW1", "LOW2", "LOW3", "LOW4", "LOW5", "LOW6"),
  mGFR   = c( 85.8,  86.4,  61.9,  88.2,  93.9,  94.5,
              21.7,  33.7,  34.8,  37.1,   9.4, 31.19),
  age    = c(  83,   70,   85,   75,   71,   75,
               84,   72,   70,   87,   83,   74),
  sex    = c("F","M","M","M","F","F",
             "F","M","M","M","M","F"),
  height = c(161.0,178.0,156.4,175.5,150.0,156.0,
             158.9,162.0,174.0,182.0,180.1,162.0),
  weight = c( 58.4, 74.6, 68.0,109.8, 60.4, 96.7,
              71.6, 71.0, 91.1,101.5,108.0, 58.1),
  bmi    = c(36.27,41.91,43.48,62.56,40.27,61.99,
             45.06,43.83,52.36,55.77,59.97,35.86),
  stringsAsFactors = FALSE
)

cat("[info] 加载 Seurat:", INPUT_RDS, "\n")
obj <- readRDS(INPUT_RDS)
cat("[info] 细胞数 =", ncol(obj), "\n")

ids <- as.character(obj$orig.ident)

# match() 返回 ids 在 sample_metadata$sample 里的位置, base R, 无 names
idx <- match(ids, sample_metadata$sample)
if (any(is.na(idx)))
  stop("有些细胞的 orig.ident 在 sample_metadata 里找不到: ",
       paste(unique(ids[is.na(idx)]), collapse = ", "))

obj$mGFR   <- sample_metadata$mGFR  [idx]
obj$age    <- sample_metadata$age   [idx]
obj$sex    <- sample_metadata$sex   [idx]
obj$bmi    <- sample_metadata$bmi   [idx]
obj$height <- sample_metadata$height[idx]
obj$weight <- sample_metadata$weight[idx]

cat("\n--- sample-level metadata ---\n")
md  <- obj@meta.data
chk <- unique(md[, c("orig.ident","group","mGFR","age","sex","bmi")])
chk <- chk[order(chk$orig.ident), ]
print(chk)

saveRDS(obj, OUTPUT_RDS)
cat("\n[done] 已保存到:", OUTPUT_RDS, "\n")
