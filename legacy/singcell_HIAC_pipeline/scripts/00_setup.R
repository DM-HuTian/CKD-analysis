# ============================================================
# 00_setup.R
#   人类免疫衰老时钟 (HIAC) Pipeline -- 环境与参数配置
#
#   本 pipeline 改编自 Ping et al., 2026, Immunity
#   "Human immune aging clock identifies RUNX1 as a decelerator
#    of T cell senescence"  (doi: 10.1016/j.immuni.2026.02.007)
#
#   适配场景:
#     - 6v6 PBMC scRNA-seq 数据
#     - 两组: mGFR > 60 (high) vs mGFR < 60 (low)
#     - 全部 >65 岁 (无连续年龄, 用 mGFR 作生物学年龄代理)
#     - Seurat 对象, 已完成 cell type 注释
# ============================================================

# null-coalescing 操作符 (后续所有脚本依赖)
`%||%` <- function(a, b) if (!is.null(a)) a else b

# 解析当前脚本所在目录 (兼容 source / Rscript / RStudio)
hiac_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  m    <- grep("^--file=", args, value = TRUE)
  if (length(m)) return(dirname(normalizePath(sub("^--file=", "", m[1]))))
  fr <- sys.frames()
  for (i in rev(seq_along(fr))) {
    ofile <- fr[[i]]$ofile
    if (!is.null(ofile)) return(dirname(normalizePath(ofile)))
  }
  if (exists("rstudioapi", mode = "environment")) {
    p <- try(rstudioapi::getActiveDocumentContext()$path, silent = TRUE)
    if (!inherits(p, "try-error") && nzchar(p)) return(dirname(p))
  }
  getwd()
}

suppressPackageStartupMessages({
  library(Seurat)        # >= 4.1.1
  library(harmony)
  library(glmnet)        # ElasticNet
  library(MAST)          # DEG
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(Matrix)
  library(matrixStats)   # rowVars
  library(future)
  library(future.apply)
})

# ---------- 路径配置 ----------
PROJECT_DIR  <- "/Users/ht/Documents/Claude/Projects/singcell/HIAC_pipeline"
SCRIPTS_DIR  <- file.path(PROJECT_DIR, "scripts")
RESULTS_DIR  <- file.path(PROJECT_DIR, "results")
FIGURES_DIR  <- file.path(PROJECT_DIR, "figures")
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------- 输入数据 ----------
# 已注释的 Seurat 对象路径 (.rds)
SEURAT_RDS <- file.path(PROJECT_DIR, "data", "pbmc_annotated.rds")

# Seurat meta.data 中关键列名 (按您的实际列名修改)
META_SAMPLE   <- "orig.ident"   # 样本ID列, 12 个 level
META_CELLTYPE <- "celltype"     # 已注释的细胞类型列
META_GROUP    <- "mGFR_group"   # 分组列, 取值 "high" / "low"
META_MGFR     <- "mGFR"         # 连续 mGFR 数值列 (用于 tAge 训练)
META_AGE      <- "age"          # 年龄列 (协变量)
META_SEX      <- "sex"          # 性别列, "F" / "M" (协变量)

GROUP_HIGH <- "high"            # mGFR > 60
GROUP_LOW  <- "low"             # mGFR < 60

# ---------- 分析参数 ----------
# 论文 QC 标准
MIN_GENES_PER_CELL <- 400
MAX_GENES_PER_CELL <- 4000
MAX_PCT_MITO       <- 5

# tAge 训练参数 (按论文设定)
ALPHA_GRID    <- seq(0.01, 0.99, length.out = 99)   # ElasticNet alpha 网格
CV_NFOLDS     <- 6                                  # 小样本用 LOO 或 6-fold
N_HVG_PER_CT  <- 2000                               # 每细胞类型保留的高变基因数
MIN_CELLS_PER_CT_PER_SAMPLE <- 10                   # 一个样本一个细胞类型 < 此数则该样本该 ct 缺失

# 比较检验阈值 (论文)
DEG_FDR_CUTOFF      <- 0.05
DEG_LOG2FC_CUTOFF   <- 0.05    # 论文用 |log2FC| > 0.05

# 论文 Table S4 / S5 公开的 age-up / age-down 基因集
# 这里给一个示例, 实际使用时建议从论文 supp 下载完整 Table S4
# (可以替换为读取 csv 的逻辑)
AGING_UP_GENES <- c(
  "B2M", "CCL5", "GZMA", "GZMB", "GZMH", "GZMK", "NKG7", "PRF1",
  "EOMES", "CXCR3", "KLRG1", "TIGIT", "LAG3", "PDCD1", "CTLA4",
  "S100A8", "S100A9", "S100A4", "IFI27", "ISG15", "IFI6", "MX1",
  "STAT1", "IRF7", "OAS1", "IFITM3", "TRBC1", "TRBC2"
)
AGING_DOWN_GENES <- c(
  "CCR7", "SELL", "TCF7", "LEF1", "IL7R", "CD27", "CD28",
  "RUNX1", "RUNX3", "FOXP1", "BACH2", "BCL11B", "ETS1", "ID3",
  "S100B", "PASK", "NELL2", "PIK3IP1", "LDHB", "EEF1A1"
)

# ---------- 通用工具函数 ----------

#' 读取并校验 Seurat 对象的元数据列
#' @param obj Seurat object
load_and_validate_seurat <- function(rds_path) {
  message("[setup] Loading Seurat object: ", rds_path)
  obj <- readRDS(rds_path)
  stopifnot(inherits(obj, "Seurat"))

  required_cols <- c(META_SAMPLE, META_CELLTYPE, META_GROUP, META_MGFR,
                     META_AGE, META_SEX)
  missing_cols <- setdiff(required_cols, colnames(obj@meta.data))
  if (length(missing_cols) > 0) {
    stop("Seurat meta.data 缺少必需列: ", paste(missing_cols, collapse = ", "),
         "\n请在 00_setup.R 中修改 META_* 变量为您实际的列名.")
  }

  # group 必须只含两组
  groups <- unique(obj@meta.data[[META_GROUP]])
  if (!all(c(GROUP_HIGH, GROUP_LOW) %in% groups)) {
    stop("Group 列 (", META_GROUP, ") 必须包含 '", GROUP_HIGH,
         "' 和 '", GROUP_LOW, "', 实际为: ", paste(groups, collapse = ", "))
  }

  message("[setup] OK | cells=", ncol(obj),
          " | samples=", length(unique(obj@meta.data[[META_SAMPLE]])),
          " | celltypes=", length(unique(obj@meta.data[[META_CELLTYPE]])))
  obj
}

#' 提取每个样本的 metadata (供建模用)
sample_level_metadata <- function(obj) {
  md <- obj@meta.data %>%
    as.data.frame() %>%
    dplyr::select(all_of(c(META_SAMPLE, META_GROUP, META_MGFR,
                           META_AGE, META_SEX))) %>%
    dplyr::distinct()
  rownames(md) <- md[[META_SAMPLE]]
  stopifnot(!any(duplicated(md[[META_SAMPLE]])))
  md
}

#' 把性别转为 0/1 (女=0, 男=1, 论文一致)
encode_sex <- function(x) {
  ifelse(toupper(substr(x, 1, 1)) == "F", 0, 1)
}

message("[setup] Source 完成. 修改 SEURAT_RDS 与 META_* 后 source 进入下游脚本.")
