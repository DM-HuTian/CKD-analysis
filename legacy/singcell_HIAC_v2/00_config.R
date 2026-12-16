# ============================================================
# 00_config.R
#   HIAC v2 全局配置. 所有脚本第一行: source("~/brain/HIAC_v2/00_config.R")
# ============================================================

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix)
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel); library(patchwork)
  library(RColorBrewer)
})

# ====================== 路径 ======================
PROJ_ROOT <- "~/brain"
SEURAT_RDS <- file.path(PROJ_ROOT,
                        "HIGH_vs_LOW_celltypenew_with_meta_singleR.rds")

# scATAC 数据路径 (3v3 paired) — 用户提供后填入
ATAC_DIR <- file.path(PROJ_ROOT, "scATAC")   # 期待: 6 个 sample × cellranger-atac output
ATAC_FRAGMENTS <- list(                       # sample_id → fragments.tsv.gz
  HIGH1 = file.path(ATAC_DIR, "HIGH1/fragments.tsv.gz"),
  HIGH3 = file.path(ATAC_DIR, "HIGH3/fragments.tsv.gz"),
  HIGH5 = file.path(ATAC_DIR, "HIGH5/fragments.tsv.gz"),
  LOW1  = file.path(ATAC_DIR, "LOW1/fragments.tsv.gz"),
  LOW3  = file.path(ATAC_DIR, "LOW3/fragments.tsv.gz"),
  LOW5  = file.path(ATAC_DIR, "LOW5/fragments.tsv.gz")
)
# ⚠ 用户跑 scATAC 前要修改: 6 个 sample id + fragments 路径

# 输出根目录
OUT_ROOT     <- file.path(PROJ_ROOT, "HIAC_v2_output")
OUT_RNA      <- file.path(OUT_ROOT, "01_scRNA")
OUT_CLOCK    <- file.path(OUT_ROOT, "02_clock")
OUT_CORE     <- file.path(OUT_ROOT, "03_core_ct")
OUT_CHAT     <- file.path(OUT_ROOT, "04_cellchat")
OUT_ATAC     <- file.path(OUT_ROOT, "05_scATAC")
OUT_FIG      <- file.path(OUT_ROOT, "figures")
for (p in c(OUT_RNA, OUT_CLOCK, OUT_CORE, OUT_CHAT, OUT_ATAC, OUT_FIG))
  dir.create(p, showWarnings = FALSE, recursive = TRUE)

# ====================== 全局参数 ======================
SAMPLES_HIGH <- paste0("HIGH", 1:6)
SAMPLES_LOW  <- paste0("LOW", 1:6)
SAMPLES_ALL  <- c(SAMPLES_HIGH, SAMPLES_LOW)

# scATAC 配对 (3 HIGH + 3 LOW 同 donor)
SAMPLES_ATAC <- names(ATAC_FRAGMENTS)
ATAC_HIGH    <- grep("HIGH", SAMPLES_ATAC, value = TRUE)
ATAC_LOW     <- grep("LOW",  SAMPLES_ATAC, value = TRUE)

# ====================== Assay 策略 ======================
# 当前 obj 默认 SCT, 但 aging clock 必须切回 RNA log-normalized
# 因为 Ping/Meyer/Tarkhov/scImmuAging 全部在 NormalizeData 上训练
ASSAY_VIS    <- "SCT"   # UMAP / clustering / visualization
ASSAY_CLOCK  <- "RNA"   # aging clock 应用 / pseudobulk
LAYER_CLOCK  <- "data"  # log-normalized

# ====================== 注释字段 (已验证) ======================
COL_CT       <- "singleR_label"     # 29 ct (Monaco) - 主用
COL_CT_BROAD <- "final_celltype"    # 12 ct 备用
COL_SAMPLE   <- "orig.ident"
COL_GROUP    <- "group"             # factor HIGH / LOW
COL_MGFR     <- "mGFR"
COL_AGE      <- "age"
COL_SEX      <- "sex"
COL_BMI      <- "bmi"               # ⚠ 小写
COL_HEIGHT   <- "height"
COL_WEIGHT   <- "weight"

# ====================== 细胞数过滤阈值 ======================
# 部分 sample 偏小: HIGH5=1075, HIGH6=1255, LOW6=860
# 部分 ct 偏小: Plasmablasts=151, neutrophils=94, basophils=45
MIN_CELLS_PER_SAMPLE_CT <- 30   # pseudobulk / clock 应用
MIN_SAMPLES_FOR_TEST    <- 8    # 12 样本中至少 8 个有效才做 cor.test

# ====================== 调色板 ======================
COL_HIGH  <- "#4DBBD5"
COL_LOW   <- "#E64B35"
COL_GROUP_VEC <- c(HIGH = COL_HIGH, LOW = COL_LOW)

# 28 ct (lineage 着色)
COL_LINEAGE <- c(
  Tcell      = "#3B7CB6",
  CD8        = "#1F4E79",
  CD4        = "#5B9BD5",
  Treg       = "#9DC3E6",
  Bcell      = "#7E6BC4",
  NK         = "#E07F3F",
  Mono       = "#C0392B",
  DC         = "#E67E22",
  Other      = "#888888"
)

# divergent palette for heatmaps
PAL_DIVERGE <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(101)
PAL_SEQ     <- colorRampPalette(brewer.pal(9, "YlOrRd"))(101)

# ====================== 主题 ======================
theme_paper <- theme_classic(base_size = 11, base_family = "sans") +
  theme(
    axis.title    = element_text(size = 11, color = "black"),
    axis.text     = element_text(size = 10, color = "black"),
    axis.line     = element_line(color = "black", linewidth = 0.4),
    axis.ticks    = element_line(color = "black", linewidth = 0.4),
    legend.title  = element_text(size = 10),
    legend.text   = element_text(size = 9),
    legend.key.size = unit(0.4, "cm"),
    panel.grid    = element_blank(),
    plot.margin   = margin(8, 8, 8, 8),
    strip.background = element_blank(),
    strip.text    = element_text(face = "bold", size = 11)
  )

# ====================== 工具函数 ======================
# Seurat v5 兼容 + 自动切 RNA assay (clock 应用专用)
get_data <- function(o, assay = ASSAY_CLOCK, layer = LAYER_CLOCK) {
  if (!assay %in% Assays(o))
    stop("Assay '", assay, "' 不存在. 可用: ",
         paste(Assays(o), collapse=", "))
  a <- o[[assay]]
  if (inherits(a, "Assay5")) {
    o <- SeuratObject::JoinLayers(o, assay = assay)
    SeuratObject::LayerData(o, assay = assay, layer = layer)
  } else if (inherits(a, "SCTAssay")) {
    # SCTAssay 直接拿 @data
    SeuratObject::GetAssayData(o, assay = assay, slot = layer)
  } else {
    SeuratObject::GetAssayData(o, assay = assay, slot = layer)
  }
}

# pseudobulk: 按 sample × ct mean log-norm 聚合
# 返回 list: per ct → matrix (gene × sample)
pseudobulk_by_ct <- function(o, ct_col = COL_CT,
                              sample_col = COL_SAMPLE,
                              assay = ASSAY_CLOCK,
                              min_cells = MIN_CELLS_PER_SAMPLE_CT) {
  expr <- get_data(o, assay = assay, layer = LAYER_CLOCK)
  meta <- o@meta.data
  cts  <- unique(meta[[ct_col]])
  out <- list()
  for (ct in cts) {
    cells_ct <- rownames(meta)[meta[[ct_col]] == ct]
    if (length(cells_ct) < min_cells) next
    samps <- unique(meta[cells_ct, sample_col])
    mat <- sapply(samps, function(s) {
      idx <- cells_ct[meta[cells_ct, sample_col] == s]
      if (length(idx) < min_cells) return(rep(NA_real_, nrow(expr)))
      Matrix::rowMeans(expr[, idx, drop = FALSE])
    })
    rownames(mat) <- rownames(expr)
    # 保留至少有 N 个有效 sample 的 ct
    keep_samp <- !apply(mat, 2, function(x) any(is.na(x)))
    if (sum(keep_samp) < MIN_SAMPLES_FOR_TEST) next
    out[[ct]] <- mat[, keep_samp, drop = FALSE]
  }
  out
}

# 显著性星号
stars <- function(p) ifelse(is.na(p), "",
                     ifelse(p < 0.001, "***",
                     ifelse(p < 0.01,  "**",
                     ifelse(p < 0.05,  "*", "ns"))))

# ct → lineage 大类映射
ct_to_lineage <- function(ct) {
  l <- rep("Other", length(ct))
  l[grepl("CD8",  ct)] <- "CD8"
  l[grepl("CD4",  ct) & !grepl("regulatory", ct)] <- "CD4"
  l[grepl("Th[1-9]|helper", ct)]                 <- "CD4"
  l[grepl("regulatory", ct)]                     <- "Treg"
  l[grepl("B cell|Plasma", ct)]                  <- "Bcell"
  l[grepl("Natural killer", ct)]                 <- "NK"
  l[grepl("monocyte", ct, ignore.case = TRUE)]   <- "Mono"
  l[grepl("dendritic", ct, ignore.case = TRUE)]  <- "DC"
  l
}

# 标准 ggsave 包装
save_pdf <- function(p, file, w = 7, h = 5) {
  ggsave(file, p, width = w, height = h, useDingbats = FALSE)
  invisible(file)
}

cat("[config] HIAC v2 配置加载完毕\n")
cat("  Seurat: ", SEURAT_RDS, "\n")
cat("  输出根: ", OUT_ROOT, "\n")
