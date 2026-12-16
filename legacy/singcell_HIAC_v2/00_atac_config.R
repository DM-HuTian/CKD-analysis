# ============================================================
# 00_atac_config.R
#   Part 5 扩展分析共享头. 所有 50_~54_ 脚本第一行:
#     source("~/brain/HIAC_v2/00_config.R")
#     source("~/brain/HIAC_v2/00_atac_config.R")
#
#   前提: Part 5 (40_~48_) 已跑完, 落盘一个带 label transfer +
#   chromVAR + motif + links 的 Signac 对象. 本头只负责:
#     (1) 定位该对象
#     (2) 提供 motif name<->id / donor 聚合 / 取 assay 的小工具
#   不重算上游 (LSI/Harmony/chromVAR), 只做下游扩展.
# ============================================================

suppressPackageStartupMessages({
  library(Signac)
  library(Seurat)
  library(GenomicRanges)
})

# ---------- 处理后对象路径 (按 Part5 实际落盘名改这一行即可) ----------
# 期望对象内容:
#   assays: "ATAC" (ChromatinAssay, 含 Motifs + Links), "chromvar", "ACTIVITY"(GeneActivity)
#   meta:   predicted.id (29 ct 标签迁移), group (factor HIGH/LOW),
#           donor/orig.ident (样本), prediction.score.max
ATAC_OBJ_PATH <- file.path(OUT_ATAC, "atac_labeled_chromvar_links.rds")

# 备选名 (Part5 不同步骤可能落盘不同名), 自动挑第一个存在的
.atac_candidates <- c(
  ATAC_OBJ_PATH,
  file.path(OUT_ATAC, "atac_chromvar.rds"),
  file.path(OUT_ATAC, "atac_labeled.rds"),
  file.path(OUT_ATAC, "atac_final.rds")
)

load_atac <- function() {
  hit <- .atac_candidates[file.exists(.atac_candidates)]
  if (length(hit) == 0)
    stop("找不到 Part5 处理后的 ATAC 对象. 请把 ATAC_OBJ_PATH 改成实际路径.\n",
         "  尝试过: ", paste(.atac_candidates, collapse = "\n           "))
  cat("[atac] 读取 ", hit[1], "\n", sep = "")
  o <- readRDS(hit[1])
  # 统一字段名
  if (!"group" %in% colnames(o@meta.data) && "Group" %in% colnames(o@meta.data))
    o$group <- o$Group
  if (!"predicted.id" %in% colnames(o@meta.data) &&
      "predicted_id" %in% colnames(o@meta.data))
    o$predicted.id <- o$predicted_id
  # donor 列自动识别
  donor_col <- intersect(c("donor", "orig.ident", "sample", "Sample"),
                         colnames(o@meta.data))[1]
  if (is.na(donor_col))
    stop("ATAC 对象缺 donor/orig.ident 列 — donor-level 检验需要.")
  o$donor <- o@meta.data[[donor_col]]
  o$group <- factor(o$group, levels = c("HIGH", "LOW"))
  stopifnot("predicted.id" %in% colnames(o@meta.data))
  o
}

# ---------- 目标 ct (与 RNA 主结论一致) ----------
ATAC_FOCUS_CT <- "Naive CD8 T cells"

# 主结论关注的 naive/stemness/AP-1 基因与 TF
NAIVE_GENES <- c("TCF7", "LEF1", "SELL", "CCR7", "BACH2", "IL7R", "KLF2")
AP1_TFS     <- c("FOS", "FOSB", "JUN", "JUNB", "JUND", "ATF3", "BATF")
FOCUS_TFS   <- c("TCF7", "LEF1", AP1_TFS, "KLF2", "STAT1")

# ---------- chromVAR motif name <-> JASPAR id ----------
# Signac 把 chromvar assay 行名设成 JASPAR id (MA####.#). 用 ATAC assay 的
# Motifs 对象做 name<->id 转换.
get_motif_map <- function(o, assay = "ATAC") {
  mo <- Signac::Motifs(o[[assay]])
  if (is.null(mo)) stop("ATAC assay 没有 Motifs 对象 (需先 AddMotifs).")
  nm <- mo@motif.names                       # named list: id -> TF name
  id2name <- setNames(unlist(nm), names(nm))
  name2id <- setNames(names(nm), toupper(unlist(nm)))
  list(id2name = id2name, name2id = name2id)
}
tf_to_id <- function(tf, mm) {
  ids <- mm$name2id[toupper(tf)]
  ids[!is.na(ids)]
}

# ---------- donor 聚合: cell-level z 矩阵 -> donor 均值 ----------
# 返回 data.frame: feature × donor (long), 带 group
aggregate_to_donor <- function(o, assay = "chromvar", slot = "data",
                                ct = ATAC_FOCUS_CT, features = NULL) {
  cells <- rownames(o@meta.data)[o$predicted.id == ct]
  if (length(cells) < 20) stop("目标 ct 细胞太少: ", length(cells))
  m <- SeuratObject::GetAssayData(o, assay = assay, slot = slot)[, cells, drop = FALSE]
  if (!is.null(features)) m <- m[intersect(features, rownames(m)), , drop = FALSE]
  meta <- o@meta.data[cells, ]
  donors <- unique(meta$donor)
  agg <- sapply(donors, function(d) {
    idx <- rownames(meta)[meta$donor == d]
    Matrix::rowMeans(m[, idx, drop = FALSE])
  })
  list(
    mat   = agg,                              # feature × donor
    group = setNames(meta$group[match(donors, meta$donor)], donors),
    ncell = setNames(as.integer(table(meta$donor)[donors]), donors)
  )
}

cat("[atac-config] Part5 扩展头加载完毕. 目标 ct = ", ATAC_FOCUS_CT, "\n", sep = "")
