# ============================================================
# run_scImmuAging.R  (v2 - 适配真实 API)
#
#   应用 scImmuAging (Sun et al., Nat Aging 2025) 预训练 LASSO 时钟
#
#   真实 API (来自 GitHub README):
#     models   <- readRDS(system.file("data", "all_model.RDS",
#                                      package = "scImmuAging"))
#     features <- readRDS(system.file("data", "all_model_inputfeatures.RDS",
#                                      package = "scImmuAging"))
#
#   论文: Sun et al., Nature Aging (2025)
#   GitHub: https://github.com/CiiM-Bioinformatics-group/scImmuAging
#
#   输出 (~/brain/HIAC_downstream/scImmuAging/):
#     scImmuAging_per_cell.rds         - 每细胞 Tx_age
#     scImmuAging_per_lineage.csv      - sample × lineage Tx_age (主用)
#     scImmuAging_per_celltype.csv     - sample × ct Tx_age
#     scImmuAging_group_test.csv       - 各 lineage HIGH vs LOW + cor mGFR
# ============================================================

# ============================================================
# Step 0: 装包
# ============================================================
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("scImmuAging", quietly = TRUE)) {
  cat("[install] scImmuAging from GitHub...\n")
  remotes::install_github("CiiM-Bioinformatics-group/scImmuAging",
                          quiet = FALSE, upgrade = "never")
}
# org.Hs.eg.db 用于 ENSG ↔ SYMBOL 映射
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  cat("[install] org.Hs.eg.db (Bioconductor)...\n")
  BiocManager::install("org.Hs.eg.db", update = FALSE, ask = FALSE)
}
if (!requireNamespace("AnnotationDbi", quietly = TRUE))
  BiocManager::install("AnnotationDbi", update = FALSE, ask = FALSE)
if (!requireNamespace("glmnet", quietly = TRUE)) install.packages("glmnet")

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(glmnet)
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel); library(patchwork)
  library(org.Hs.eg.db); library(AnnotationDbi)
})

# ============================================================
# Step 1: 配置 + 加载模型 (真实 API)
# ============================================================
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT        <- "~/brain/HIAC_downstream/scImmuAging"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

cat("[1/5] 加载 scImmuAging 预训练模型\n")

model_path <- system.file("data", "all_model.RDS", package = "scImmuAging")
feat_path  <- system.file("data", "all_model_inputfeatures.RDS",
                           package = "scImmuAging")
cat("  model:    ", model_path, "\n", sep="")
cat("  features: ", feat_path, "\n", sep="")

if (!nchar(model_path) || !file.exists(model_path)) {
  # 兜底: data() 系统也试一下
  tryCatch({
    data("all_model", package = "scImmuAging", envir = environment())
    if (exists("all_model")) {
      models <- all_model
    }
  }, error = function(e) NULL)
  if (!exists("models"))
    stop("找不到 all_model.RDS, 包可能没装好. 重装: ",
         "remotes::install_github('CiiM-Bioinformatics-group/scImmuAging')")
} else {
  models   <- readRDS(model_path)
  features <- if (file.exists(feat_path)) readRDS(feat_path) else NULL
}

cat("  模型结构:\n")
str(models, max.level = 2)
cat("\n  feature 结构:\n")
str(features, max.level = 2)

# ============================================================
# Step 2: 加载 Seurat + ct 映射
# ============================================================
cat("\n[2/5] 加载 Seurat 对象\n")

obj <- readRDS(SEURAT_RDS)
cat("  cells = ", ncol(obj),
    " | ct =", length(unique(obj$singleR_label)), "\n", sep="")

# scImmuAging 论文 5 个 lineage
SCIMMU_CT_MAP <- list(
  CD4 = c("Naive CD4 T cells",
          "Central memory CD4 T cells",
          "Effector memory CD4 T cells",
          "Terminal effector CD4 T cells",
          "Th1 cells", "Th2 cells", "Th17 cells", "Th1/Th17 cells",
          "T regulatory cells", "Follicular helper T cells"),
  CD8 = c("Naive CD8 T cells",
          "Central memory CD8 T cells",
          "Effector memory CD8 T cells",
          "Terminal effector CD8 T cells"),
  Monocytes = c("Classical monocytes",
                "Non classical monocytes",
                "Intermediate monocytes",
                "Non-classical monocytes"),
  NK = c("Natural killer cells"),
  B = c("Naive B cells", "Non-switched memory B cells",
        "Switched memory B cells", "Exhausted B cells", "Plasmablasts")
)

# 自动适配 model name (大小写、命名差异)
match_model <- function(want, have) {
  hits <- character(0)
  # 直接匹配
  if (want %in% have) return(want)
  # 不区分大小写
  hit <- have[tolower(have) == tolower(want)]
  if (length(hit)) return(hit[1])
  # 模糊
  patterns <- list(CD4="CD4", CD8="CD8", Monocytes="Mono",
                   NK="NK", B="^B$|B_|B[^a-zA-Z]")
  pat <- patterns[[want]]
  if (!is.null(pat)) {
    hit <- grep(pat, have, value=TRUE, ignore.case=TRUE)
    if (length(hit)) return(hit[1])
  }
  NA_character_
}

cat("  模型 keys: ", paste(names(models), collapse=", "), "\n", sep="")
if (!is.null(features))
  cat("  feature keys: ", paste(names(features), collapse=", "), "\n", sep="")

# ============================================================
# Step 3: 应用 LASSO
# ============================================================
cat("\n[3/5] 应用预训练 LASSO\n")

get_data <- function(o) {
  a <- o[["RNA"]]
  if (inherits(a, "Assay5")) {
    o <- SeuratObject::JoinLayers(o, assay = "RNA")
    SeuratObject::LayerData(o, assay = "RNA", layer = "data")
  } else slot(a, "data")
}

# 全局: 一次性建 SYMBOL ↔ ENSG 映射 (覆盖整个 Seurat rownames)
build_sym2ensg <- function(symbols) {
  cat("  [annot] SYMBOL → ENSG via org.Hs.eg.db...\n")
  m <- suppressMessages(AnnotationDbi::select(
    org.Hs.eg.db, keys = symbols,
    columns = "ENSEMBL", keytype = "SYMBOL"))
  m <- m[!is.na(m$ENSEMBL), ]
  m <- m[!duplicated(m$SYMBOL), ]   # 一个 symbol 取首个 ENSG
  setNames(m$ENSEMBL, m$SYMBOL)
}

# 通用应用函数: 用 predict.cv.glmnet, 自动 ENSG 映射
apply_clock <- function(model, expr_mat, feat_list, sym2ensg) {
  if (!inherits(model, c("cv.glmnet","glmnet","elnet")))
    stop("model 不是 glmnet object: ", class(model)[1])
  if (!is.character(feat_list))
    stop("features 必须是字符向量")

  syms <- rownames(expr_mat)

  # 1. 把 expr_mat (symbol × cell) 重 index 为 ENSG × cell
  ensg_per_row <- sym2ensg[syms]
  keep <- !is.na(ensg_per_row) & ensg_per_row %in% feat_list
  if (sum(keep) < 5) {
    cat("    [warn] 能匹配到 ENSG feature 的基因太少: ", sum(keep), "\n", sep="")
    return(NULL)
  }
  cat(sprintf("    SYMBOL→ENSG match: %d / %d (%.0f%%)\n",
              sum(keep), length(feat_list),
              100 * sum(keep) / length(feat_list)))

  # 2. 处理重复 ENSG (多个 symbol 撞到同一个 ENSG, 罕见 — 求和)
  ensg_used <- ensg_per_row[keep]
  expr_keep <- expr_mat[keep, , drop = FALSE]
  if (anyDuplicated(ensg_used)) {
    expr_keep <- as.matrix(expr_keep)
    expr_keep <- rowsum(expr_keep, ensg_used)
  } else {
    rownames(expr_keep) <- ensg_used
  }

  # 3. 构造 newx: features × cells, 缺失 feature 补 0
  newx <- Matrix::Matrix(0, nrow = length(feat_list), ncol = ncol(expr_mat),
                         dimnames = list(feat_list, colnames(expr_mat)),
                         sparse = TRUE)
  newx[rownames(expr_keep), ] <- as(expr_keep, "CsparseMatrix")

  # 4. predict 期待 cells × features (newx 的转置)
  pred <- predict(model, newx = t(newx), s = "lambda.min")
  as.numeric(pred)
}

expr <- get_data(obj)

# 一次性构建 SYMBOL → ENSG 映射 (用于所有 lineage)
sym2ensg <- build_sym2ensg(rownames(expr))
cat("  [annot] 映射成功: ", length(sym2ensg), " / ", nrow(expr),
    " 个 symbol 找到 ENSG\n", sep="")

# ============================================================
# Pseudobulk: per sample × lineage → 求 mean(log-normalized expression)
# scImmuAging 是 sample-level clock (1081 个体训练),
# 不是 single-cell clock, 必须先 aggregate.
# ============================================================
cat("\n  [pseudobulk] 按 sample × lineage 聚合\n")

predictions_list <- list()

for (lineage in names(SCIMMU_CT_MAP)) {
  cat("\n[", lineage, "] ", sep="")

  user_cts <- SCIMMU_CT_MAP[[lineage]]
  cells <- rownames(obj@meta.data)[obj$singleR_label %in% user_cts]
  cat("cells = ", length(cells), "\n", sep="")
  if (length(cells) < 30) { cat("  跳过 (太少)\n"); next }

  mname <- match_model(lineage, names(models))
  fname <- if (!is.null(features)) match_model(lineage, names(features)) else NA
  if (is.na(mname)) {
    cat("  [warn] 没找到", lineage, "对应模型\n")
    next
  }
  cat("  使用模型: ", mname, " | features: ", fname, "\n", sep="")

  m <- models[[mname]]
  f <- features[[fname]]

  # ========== 关键改动: 先 pseudobulk ==========
  cell_samples <- obj$orig.ident[cells]
  expr_sub <- expr[, cells, drop = FALSE]

  # 按 sample 求均值 → gene × n_sample 矩阵
  samples <- sort(unique(cell_samples))
  pb <- sapply(samples, function(s) {
    idx <- cell_samples == s
    if (sum(idx) < 5) return(rep(NA_real_, nrow(expr_sub)))
    Matrix::rowMeans(expr_sub[, idx, drop = FALSE])
  })
  rownames(pb) <- rownames(expr_sub)
  pb <- pb[, !apply(pb, 2, function(x) any(is.na(x))), drop = FALSE]
  cat("  pseudobulk: ", nrow(pb), " gene × ", ncol(pb), " sample\n", sep="")

  if (ncol(pb) < 4) { cat("  样本太少, 跳过\n"); next }

  # 应用模型 (pb 是 sample-level matrix)
  pred <- tryCatch(apply_clock(m, pb, feat_list = f, sym2ensg = sym2ensg),
                   error = function(e) {
                     cat("  apply 失败: ", conditionMessage(e), "\n", sep="")
                     NULL
                   })
  if (is.null(pred)) next
  names(pred) <- colnames(pb)

  predictions_list[[lineage]] <- data.frame(
    sample  = colnames(pb),
    lineage = lineage,
    Tx_age  = pred,
    n_cells = sapply(colnames(pb), function(s) sum(cell_samples == s)),
    stringsAsFactors = FALSE)
  cat(sprintf("  Tx_age range: %.1f -- %.1f (median %.1f)\n",
              min(pred), max(pred), median(pred)))
}

if (length(predictions_list) == 0)
  stop("没有任何 lineage 跑出预测")

all_pred <- do.call(rbind, predictions_list)
rownames(all_pred) <- NULL

# ============================================================
# Step 4: 加 sample meta
# ============================================================
cat("\n[4/5] 加 sample meta\n")

smp <- unique(obj@meta.data[, c("orig.ident","group","mGFR","age","sex")])
colnames(smp)[1] <- "sample"

agg_lineage <- all_pred %>%
  dplyr::left_join(smp, by = "sample")

write.csv(agg_lineage, file.path(OUT, "scImmuAging_per_lineage.csv"),
          row.names = FALSE)
write.csv(agg_lineage, file.path(OUT, "scImmuAging_per_sample.csv"),
          row.names = FALSE)

# 同时输出 per-celltype (在每 lineage 里继续按 SingleR ct 拆分聚合)
cat("  per-celltype 二次聚合\n")
predictions_ct <- list()
for (lineage in names(SCIMMU_CT_MAP)) {
  if (!lineage %in% all_pred$lineage) next
  user_cts <- SCIMMU_CT_MAP[[lineage]]
  cells <- rownames(obj@meta.data)[obj$singleR_label %in% user_cts]
  if (length(cells) < 30) next

  mname <- match_model(lineage, names(models))
  fname <- if (!is.null(features)) match_model(lineage, names(features)) else NA
  m <- models[[mname]]; f <- features[[fname]]

  cell_samples <- obj$orig.ident[cells]
  cell_cts     <- obj$singleR_label[cells]
  expr_sub     <- expr[, cells, drop = FALSE]

  for (ct in unique(cell_cts)) {
    for (s in unique(cell_samples)) {
      idx <- cell_samples == s & cell_cts == ct
      if (sum(idx) < 10) next
      pb_vec <- Matrix::rowMeans(expr_sub[, idx, drop = FALSE])
      pb_mat <- matrix(pb_vec, ncol = 1,
                       dimnames = list(rownames(expr_sub), s))
      pred <- tryCatch(apply_clock(m, pb_mat, feat_list = f,
                                    sym2ensg = sym2ensg),
                       error = function(e) NA_real_)
      if (length(pred) == 0 || is.null(pred)) next
      predictions_ct[[paste(lineage, ct, s, sep="_")]] <- data.frame(
        sample = s, celltype = ct, lineage = lineage,
        Tx_age = as.numeric(pred), n_cells = sum(idx),
        stringsAsFactors = FALSE)
    }
  }
}
agg_ct <- do.call(rbind, predictions_ct)
rownames(agg_ct) <- NULL
agg_ct <- agg_ct %>% dplyr::left_join(smp, by = "sample")

write.csv(agg_ct, file.path(OUT, "scImmuAging_per_celltype.csv"),
          row.names = FALSE)
write.csv(agg_ct, file.path(OUT, "scImmuAging_per_sample_per_ct.csv"),
          row.names = FALSE)
saveRDS(list(per_lineage = agg_lineage, per_celltype = agg_ct),
        file.path(OUT, "scImmuAging_predictions.rds"))

# ============================================================
# Step 5: 检验
# ============================================================
cat("\n[5/5] HIGH vs LOW + cor with mGFR\n")

test_lineage <- agg_lineage %>%
  dplyr::group_by(lineage) %>%
  dplyr::group_modify(~{
    d <- .x
    if (length(unique(d$group)) < 2)
      return(tibble::tibble(p_wilcox=NA, mean_high=NA, mean_low=NA,
                            delta=NA, cor_r=NA, cor_p=NA))
    w  <- suppressWarnings(wilcox.test(
      d$Tx_age[d$group=="LOW"], d$Tx_age[d$group=="HIGH"], exact=FALSE))
    ct <- suppressWarnings(cor.test(d$Tx_age, d$mGFR))
    tibble::tibble(
      p_wilcox  = w$p.value,
      mean_high = mean(d$Tx_age[d$group=="HIGH"]),
      mean_low  = mean(d$Tx_age[d$group=="LOW"]),
      delta     = mean(d$Tx_age[d$group=="LOW"]) -
                  mean(d$Tx_age[d$group=="HIGH"]),
      cor_r     = unname(ct$estimate),
      cor_p     = ct$p.value)
  }) %>% dplyr::ungroup()

write.csv(test_lineage, file.path(OUT, "scImmuAging_group_test.csv"),
          row.names = FALSE)

cat("\n========== 完成 ==========\n")
cat("输出: ", OUT, "\n", sep="")
print(list.files(OUT))
cat("\n关键结果:\n")
print(test_lineage)
cat("\n下一步: source('~/brain/make_scImmuAging_figure.R')\n")
