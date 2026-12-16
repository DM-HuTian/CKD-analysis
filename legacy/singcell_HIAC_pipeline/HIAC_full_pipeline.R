# ============================================================================
#  HIAC_full_pipeline.R   —  纯 R 单文件版 (无命令行依赖)
#
#  基于 Ping et al., 2026, Immunity
#  "Human immune aging clock identifies RUNX1 as a decelerator
#   of T cell senescence"  (doi: 10.1016/j.immuni.2026.02.007)
#
#  用法 (在 R 控制台里):
#     1. 修改下面 "USER CONFIG" 块的参数为您的实际路径与列名
#     2. source("HIAC_full_pipeline.R")
#  脚本会按顺序跑 6 个分析步骤, 输出到 OUTDIR.
#
#  适配场景:
#    - 6v6 PBMC scRNA-seq 已注释 Seurat 对象
#    - 两组: mGFR > 60 (high) vs mGFR < 60 (low), 全部 >65 岁
#    - 直接套用论文公开的 tAge ElasticNet 系数 (不自训练)
# ============================================================================


# ╔═══════════════════════════════════════════════════════════════════════════╗
# ║                            USER CONFIG                                    ║
# ║                  ⬇⬇  请按您的实际情况修改这一块  ⬇⬇                          ║
# ╚═══════════════════════════════════════════════════════════════════════════╝

# ---- 输入文件 ----
# 注意: 这里指向 add_singleR.R 重新注释后的文件 (含 mGFR/age/sex + singleR_label)
SEURAT_RDS  <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
COEFS_CSV   <- "~/brain/tAge_coefficients_TableS3.csv"  # 论文 Table S3 整理后的系数
OUTDIR      <- "~/brain/HIAC_output_singleR"            # SingleR 注释版独立输出

# ---- Seurat meta.data 列名 (按您实际列名改) ----
# 必需:
META_SAMPLE   <- "orig.ident"     # 样本ID列 (HIGH1, HIGH2, ..., LOW1, LOW2 ...)
META_CELLTYPE <- "singleR_label"  # ⭐ SingleR Monaco fine 注释 (29 个 ct)
META_GROUP    <- "group"          # 分组列, 取 "HIGH" / "LOW"
# 可选 (缺失就填 NULL, 脚本会自动跳过相应协变量与 pace 计算):
META_MGFR     <- "mGFR"           # 连续 mGFR 数值 (add_metadata.R 已添加)
META_AGE      <- "age"            # 年龄列 (add_metadata.R 已添加)
META_SEX      <- "sex"            # "F"/"M" (add_metadata.R 已添加)

# ---- 分组取值 ----
GROUP_HIGH    <- "HIGH"           # mGFR > 60
GROUP_LOW     <- "LOW"            # mGFR < 60

# ---- 分析阈值 ----
MIN_CELLS_PER_CT_PER_SAMPLE <- 10   # 一个 sample × ct 至少多少细胞才纳入
MIN_CELLS_FOR_DEG           <- 60   # 一个 ct 总细胞数 < 此值则不做 DEG
DEG_FDR_CUTOFF              <- 0.05
DEG_LOG2FC_CUTOFF           <- 0.05

# ---- 跳过哪些步骤 (用字符向量, 例: c("04","05") 跳过 aging-score 与 DEG) ----
#       "01" = pseudobulk
#       "02" = 细胞比例对比
#       "03" = 套用论文时钟 (核心)
#       "04" = aging score (AddModuleScore)
#       "05" = DEG (MAST)
#       "06" = 可视化
SKIP_STEPS    <- character(0)

# ---- 论文 age-related 基因集 (示例; 建议从论文 Table S4 扩充) ----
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

# ---- 论文 ct 名 → 您 SingleR Monaco fine 标签映射 ----
# key   = 论文 Table S3 csv 里 'celltype' 列的值
# value = 您 singleR_label 列里的值
#
# 论文 Table S3 实际 24 ct 命名:
#   Bm, Bn, CTL, HSPC, NK1, NK2, Pla, Tcm_CD4, Tcm_CD8, Tem,
#   Tex_CD4, Tex_CD8, Th1, Th17, Th2, Tn_CD4, Tn_CD8, Treg,
#   cDC, cMC, nMC, pDC, proT, γδT
#
# SingleR Monaco fine 标签 (您实际跑出的 29 个 ct + 细胞数):
#   Natural killer cells (13836), Classical monocytes (10477),
#   Naive CD4 T cells (5516), Th2 cells (3941), T regulatory cells (3846),
#   Th1 cells (3808), Vd2 gd T cells (2871), Non-Vd2 gd T cells (2563),
#   Th17 cells (2525), Intermediate monocytes (2489), Naive B cells (2479),
#   Th1/Th17 cells (2279), Follicular helper T cells (2066),
#   Non-switched memory B cells (1781), Central memory CD8 T cells (1198),
#   Non classical monocytes (1186), Terminal effector CD8 T cells (1037),
#   Naive CD8 T cells (973), MAIT cells (862),
#   Terminal effector CD4 T cells (850), Myeloid dendritic cells (721),
#   Effector memory CD8 T cells (555), Progenitor cells (500),
#   Switched memory B cells (314), Exhausted B cells (294),
#   Plasmacytoid dendritic cells (268), Plasmablasts (151),
#   Low-density neutrophils (94), Low-density basophils (45)
#
CELLTYPE_NAME_MAP <- list(
  # T cells (核心衰老 ct)
  "Tn_CD4"  = "Naive CD4 T cells",                 # n=5516
  "Tn_CD8"  = "Naive CD8 T cells",                 # ⭐ 论文最敏感时钟, n=973
  "Tcm_CD8" = "Central memory CD8 T cells",        # n=1198
  "Tem"     = "Effector memory CD8 T cells",       # n=555
  "Tex_CD4" = "Terminal effector CD4 T cells",     # n=850
  "Tex_CD8" = "Terminal effector CD8 T cells",     # n=1037
  "Th1"     = "Th1 cells",                         # n=3808
  "Th2"     = "Th2 cells",                         # ⭐ 论文 MAE 最低, n=3941
  "Th17"    = "Th17 cells",                        # n=2525
  "Treg"    = "T regulatory cells",                # n=3846
  "γδT"     = "Vd2 gd T cells",                    # n=2871
  # B cells
  "Bn"      = "Naive B cells",                     # n=2479
  "Bm"      = "Non-switched memory B cells",       # n=1781
  "Pla"     = "Plasmablasts",                      # n=151, ⚠ 可能被过滤
  # NK / DC / Mono / 干细胞
  "NK1"     = "Natural killer cells",              # n=13836 (Monaco 不分 NK1/NK2)
  "cDC"     = "Myeloid dendritic cells",           # n=721
  "cMC"     = "Classical monocytes",               # n=10477
  "nMC"     = "Non classical monocytes",           # n=1186 (注意空格不连字符!)
  "pDC"     = "Plasmacytoid dendritic cells",      # n=268
  "HSPC"    = "Progenitor cells"                   # n=500
)
# 共 20 个时钟可用 (vs 上一版仅 10 个).
# 论文里 Tcm_CD4 / NK2 / proT / CTL 在 Monaco 中无对应, 跳过.
# SingleR 标签里下面这些没在论文 24 ct 中, 不参与时钟:
#   Th1/Th17 (混合), Follicular helper, MAIT, Intermediate mono,
#   Non-Vd2 gd T, Switched/Exhausted memory B, Low-density neutro/baso

# ╔═══════════════════════════════════════════════════════════════════════════╗
# ║                       END OF USER CONFIG                                  ║
# ║                    下面通常不需要修改                                       ║
# ╚═══════════════════════════════════════════════════════════════════════════╝


# ============================================================================
#                          1. LOAD PACKAGES
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)        # >= 4.1.1
  library(harmony)
  library(glmnet)
  library(MAST)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(Matrix)
  library(matrixStats)
  library(patchwork)
})

# ============================================================================
#                          2. UTILITY FUNCTIONS
# ============================================================================

`%||%` <- function(a, b) if (!is.null(a)) a else b

log_msg <- function(...) {
  ts <- format(Sys.time(), "%H:%M:%S")
  message(sprintf("[%s] %s", ts, paste0(..., collapse = "")))
}

# 兼容 Seurat v4 (Assay) / v5 (Assay5) 的表达矩阵提取
# 完全绕过 GetAssayData, 永不触发 "slot defunct" 错误
get_assay_data <- function(obj, assay = "RNA", which = "data") {
  a <- obj[[assay]]
  s <- slotNames(a)

  # v5 Assay5: 有 layers slot, 是 named list
  if ("layers" %in% s) {
    layers <- slot(a, "layers")
    # v5 split-layer 时可能有 data.HIGH1, data.HIGH2 等
    if (which %in% names(layers)) return(layers[[which]])
    pat <- paste0("^", which, "(\\.|$)")
    hits <- grep(pat, names(layers), value = TRUE)
    if (length(hits) == 1) return(layers[[hits]])
    if (length(hits) > 1)
      stop("layer '", which, "' 在 Assay5 中是 split (",
           paste(hits, collapse = ", "),
           "), 请先 SeuratObject::JoinLayers(obj, assay='", assay, "') 再跑.")
  }

  # v4 Assay: data/counts/scale.data 是直接 slot
  if (which %in% s) return(slot(a, which))

  # 最后的兜底 (理论上跑不到)
  ver <- utils::packageVersion("SeuratObject")
  if (ver >= "5.0.0") {
    GetAssayData(obj, assay = assay, layer = which)
  } else {
    GetAssayData(obj, assay = assay, slot = which)
  }
}

# 启动时自检, 让您一眼看到正在跑的是新版
.HIAC_VERSION <- "2026-05-06b"
log_msg("HIAC pipeline build: ", .HIAC_VERSION,
        " | Seurat=", as.character(utils::packageVersion("Seurat")),
        " | SeuratObject=", as.character(utils::packageVersion("SeuratObject")))

encode_sex <- function(x) {
  ifelse(toupper(substr(as.character(x), 1, 1)) == "F", 0, 1)
}

ensure_dir <- function(p) {
  if (!dir.exists(p)) dir.create(p, recursive = TRUE)
  p
}

theme_paper <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(strip.background = element_blank(),
          strip.text       = element_text(face = "bold"),
          legend.position  = "right",
          plot.title       = element_text(face = "bold"))
}

#' 哪些可选列存在? 返回 TRUE/FALSE
has_col <- function(cfg, key) {
  v <- cfg[[key]]
  !is.null(v) && nzchar(v)
}

#' 从 Seurat 对象提取每个样本一行的 metadata
#' 返回列: sample, group [, mGFR, age, sex] (后三列只有存在时才有)
sample_level_metadata <- function(obj, cfg) {
  cols <- c(cfg$meta_sample, cfg$meta_group)
  if (has_col(cfg, "meta_mgfr")) cols <- c(cols, cfg$meta_mgfr)
  if (has_col(cfg, "meta_age"))  cols <- c(cols, cfg$meta_age)
  if (has_col(cfg, "meta_sex"))  cols <- c(cols, cfg$meta_sex)
  md <- obj@meta.data %>%
    as.data.frame() %>%
    dplyr::select(dplyr::all_of(cols)) %>%
    dplyr::distinct()
  # 重命名为统一的内部列名
  rename_map <- c(sample = cfg$meta_sample, group = cfg$meta_group)
  if (has_col(cfg, "meta_mgfr")) rename_map <- c(rename_map, mGFR = cfg$meta_mgfr)
  if (has_col(cfg, "meta_age"))  rename_map <- c(rename_map, age  = cfg$meta_age)
  if (has_col(cfg, "meta_sex"))  rename_map <- c(rename_map, sex  = cfg$meta_sex)
  for (new_name in names(rename_map)) {
    old_name <- rename_map[[new_name]]
    if (old_name %in% colnames(md) && new_name != old_name)
      colnames(md)[colnames(md) == old_name] <- new_name
  }
  rownames(md) <- md$sample
  if (any(duplicated(md$sample)))
    stop("某个 sample 在 meta 中对应多种 group/mGFR/age/sex 取值, 请检查.")
  md
}

#' 加载并校验 Seurat 对象
load_and_validate_seurat <- function(rds_path, cfg) {
  log_msg("Loading Seurat: ", rds_path)
  obj <- readRDS(rds_path)
  stopifnot(inherits(obj, "Seurat"))
  # 必需列
  required_cols <- c(cfg$meta_sample, cfg$meta_celltype, cfg$meta_group)
  # 可选列 (用户填了就检查)
  optional_cols <- c()
  if (has_col(cfg, "meta_mgfr")) optional_cols <- c(optional_cols, cfg$meta_mgfr)
  if (has_col(cfg, "meta_age"))  optional_cols <- c(optional_cols, cfg$meta_age)
  if (has_col(cfg, "meta_sex"))  optional_cols <- c(optional_cols, cfg$meta_sex)
  all_cols <- c(required_cols, optional_cols)
  missing_cols <- setdiff(all_cols, colnames(obj@meta.data))
  if (length(missing_cols) > 0) {
    stop("Seurat meta.data 缺少必需列: ", paste(missing_cols, collapse = ", "),
         "\n请修改脚本顶部 META_* 变量, 不存在的可选列设为 NULL.")
  }
  groups <- unique(as.character(obj@meta.data[[cfg$meta_group]]))
  if (!all(c(cfg$group_high, cfg$group_low) %in% groups)) {
    stop("Group 列 (", cfg$meta_group, ") 必须含 '", cfg$group_high,
         "' 和 '", cfg$group_low, "'; 实际: ",
         paste(groups, collapse = ", "))
  }
  has_str <- function(k) if (has_col(cfg, k)) "✓" else "✗"
  log_msg("OK | cells=", ncol(obj),
          " | samples=", length(unique(obj@meta.data[[cfg$meta_sample]])),
          " | celltypes=", length(unique(obj@meta.data[[cfg$meta_celltype]])),
          " | mGFR=", has_str("meta_mgfr"),
          " age=",  has_str("meta_age"),
          " sex=",  has_str("meta_sex"))
  obj
}

# ============================================================================
#                          3. STEP 01 — PSEUDOBULK
# ============================================================================

step_pseudobulk <- function(obj, cfg) {
  log_msg("==== STEP 01: pseudobulk (sample × celltype) ====")

  # Seurat v5 可能把矩阵按样本切成多 layer (counts.HIGH1...), 先合并
  if (exists("JoinLayers", where = "package:SeuratObject", inherits = FALSE) ||
      "JoinLayers" %in% getNamespaceExports("SeuratObject")) {
    obj <- tryCatch(SeuratObject::JoinLayers(obj, assay = "RNA"),
                    error = function(e) obj)
    log_msg("  v5 JoinLayers: 已尝试合并 layer")
  }

  # 兼容 Seurat v4/v5: 检测是否已 NormalizeData
  data_slot   <- tryCatch(get_assay_data(obj, "RNA", "data"),
                          error = function(e) NULL)
  counts_slot <- tryCatch(get_assay_data(obj, "RNA", "counts"),
                          error = function(e) NULL)
  need_norm <- is.null(data_slot) ||
               (!is.null(counts_slot) && identical(data_slot, counts_slot))
  if (need_norm) {
    log_msg("  尚未 NormalizeData, 运行中...")
    obj <- NormalizeData(obj, normalization.method = "LogNormalize",
                         scale.factor = 1e4, verbose = FALSE)
  }
  expr <- get_assay_data(obj, "RNA", "data")
  md   <- obj@meta.data
  md$.pb_id <- paste(md[[cfg$meta_sample]], md[[cfg$meta_celltype]],
                     sep = "__")
  groups <- split(rownames(md), md$.pb_id)
  n_cells <- vapply(groups, length, integer(1))
  keep <- names(n_cells)[n_cells >= cfg$min_cells_per_ct_per_sample]
  log_msg("  组合: 总 ", length(groups),
          " | 通过过滤 (>= ", cfg$min_cells_per_ct_per_sample,
          " cells) ", length(keep))
  groups <- groups[keep]

  pb_mat <- vapply(groups, function(cells) {
    Matrix::rowMeans(expr[, cells, drop = FALSE])
  }, numeric(nrow(expr)))
  colnames(pb_mat) <- names(groups)

  pb_meta <- data.frame(
    pb_id   = names(groups),
    n_cells = vapply(groups, length, integer(1)),
    stringsAsFactors = FALSE
  ) %>%
    tidyr::separate(pb_id, into = c("sample", "celltype"),
                    sep = "__", remove = FALSE)
  smp_md  <- sample_level_metadata(obj, cfg)   # 已统一列名 (sample, group, [mGFR, age, sex])
  pb_meta <- dplyr::left_join(pb_meta, smp_md, by = "sample")
  rownames(pb_meta) <- pb_meta$pb_id

  saveRDS(list(pb_mat = pb_mat, pb_meta = pb_meta),
          file.path(cfg$results_dir, "01_pseudobulk.rds"))
  write.csv(pb_meta,
            file.path(cfg$results_dir, "01_pseudobulk_meta.csv"),
            row.names = FALSE)
  log_msg("  -> 01_pseudobulk.rds  (", nrow(pb_mat), " genes × ",
          ncol(pb_mat), " sample×ct)")
  list(pb_mat = pb_mat, pb_meta = pb_meta)
}

# ============================================================================
#               4. STEP 02 — CELL-TYPE PROPORTION
# ============================================================================

step_proportions <- function(obj, cfg) {
  log_msg("==== STEP 02: cell-type proportion comparison ====")
  md <- obj@meta.data
  tab <- md %>%
    dplyr::group_by(.data[[cfg$meta_sample]], .data[[cfg$meta_celltype]]) %>%
    dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(.data[[cfg$meta_sample]]) %>%
    dplyr::mutate(total = sum(n_cells), prop = n_cells / total) %>%
    dplyr::ungroup() %>%
    dplyr::rename(sample = !!cfg$meta_sample,
                  celltype = !!cfg$meta_celltype)
  smp_md  <- sample_level_metadata(obj, cfg)
  prop_df <- dplyr::left_join(tab, smp_md, by = "sample")

  # 按可用列动态构造回归式
  covars <- c()
  if ("age" %in% colnames(prop_df)) covars <- c(covars, "age")
  if ("sex" %in% colnames(prop_df)) covars <- c(covars, "sex_bin")
  rhs <- paste(c("prop", covars), collapse = " + ")
  formula_str <- paste("group_bin ~", rhs)
  log_msg("  proportion test formula: ", formula_str)

  test_df <- prop_df %>%
    dplyr::mutate(group_bin = ifelse(group == cfg$group_high, 1L, 0L),
                  sex_bin   = if ("sex" %in% colnames(.))
                                encode_sex(sex) else 0L) %>%
    dplyr::group_by(celltype) %>%
    dplyr::group_modify(~{
      d <- .x
      if (length(unique(d$group_bin)) < 2 || nrow(d) < 4) {
        return(tibble::tibble(estimate = NA_real_, std_err = NA_real_,
                              p_value = NA_real_, n = nrow(d)))
      }
      fit <- tryCatch(
        glm(as.formula(formula_str), data = d,
            family = binomial(link = "logit")),
        error = function(e) NULL)
      if (is.null(fit) || !"prop" %in% rownames(summary(fit)$coefficients))
        return(tibble::tibble(estimate = NA_real_, std_err = NA_real_,
                              p_value = NA_real_, n = nrow(d)))
      co <- summary(fit)$coefficients
      tibble::tibble(estimate = co["prop", "Estimate"],
                     std_err  = co["prop", "Std. Error"],
                     p_value  = co["prop", "Pr(>|z|)"],
                     n        = nrow(d))
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(fdr = p.adjust(p_value, method = "BH")) %>%
    dplyr::arrange(p_value)

  write.csv(prop_df,
            file.path(cfg$results_dir, "02_celltype_proportions.csv"),
            row.names = FALSE)
  write.csv(test_df,
            file.path(cfg$results_dir, "02_proportion_diff_test.csv"),
            row.names = FALSE)

  p <- ggplot(prop_df, aes(x = group, y = prop, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = .8) +
    geom_jitter(width = .15, size = 1.2, alpha = .8) +
    facet_wrap(~ celltype, scales = "free_y") +
    scale_fill_manual(values = setNames(c("#4DBBD5", "#E64B35"),
                                        c(cfg$group_high, cfg$group_low))) +
    theme_paper() +
    labs(x = NULL, y = "Cell-type proportion",
         title = "Cell-type proportions: mGFR groups")
  ggsave(file.path(cfg$figures_dir, "02_proportions_boxplot.pdf"),
         p, width = 11, height = 8)
  log_msg("  -> 02_*.csv | top diff ct: ",
          paste(head(test_df$celltype, 3), collapse = ", "))
  invisible(list(prop_df = prop_df, test_df = test_df))
}

# ============================================================================
#         5. STEP 03 — APPLY PUBLISHED CLOCK (核心)
# ============================================================================

load_published_coefs <- function(csv_path) {
  if (!file.exists(csv_path))
    stop("找不到论文系数文件: ", csv_path,
         "\n请把论文 Table S3 整理为 csv (列: celltype, feature, coefficient).")
  co <- read.csv(csv_path, stringsAsFactors = FALSE, check.names = FALSE)
  colnames(co) <- tolower(colnames(co))
  required <- c("celltype", "feature", "coefficient")
  miss <- setdiff(required, colnames(co))
  if (length(miss))
    stop("系数 csv 缺列: ", paste(miss, collapse = ", "))
  log_msg("  论文系数: ", nrow(co), " 行 | ",
          length(unique(co$celltype)), " ct")
  co
}

remap_celltypes <- function(coefs, name_map) {
  for (paper_name in names(name_map)) {
    your_name <- name_map[[paper_name]]
    if (!is.null(your_name) && paper_name %in% coefs$celltype &&
        paper_name != your_name) {
      coefs$celltype[coefs$celltype == paper_name] <- your_name
    }
  }
  coefs
}

predict_one_celltype <- function(coef_ct, expr_mat, sex_bin) {
  intercept <- coef_ct$coefficient[coef_ct$feature == "(Intercept)"]
  if (length(intercept) == 0) intercept <- 0
  sex_coef <- coef_ct$coefficient[coef_ct$feature == "sex"]
  if (length(sex_coef) == 0) sex_coef <- 0

  gene_co <- coef_ct[!coef_ct$feature %in% c("(Intercept)", "sex"), ]
  shared  <- intersect(gene_co$feature, rownames(expr_mat))
  miss_n  <- nrow(gene_co) - length(shared)
  if (miss_n > 0)
    log_msg(sprintf("    [warn] %d / %d 基因缺失, 视为 0",
                    miss_n, nrow(gene_co)))
  if (length(shared) == 0) return(rep(NA_real_, ncol(expr_mat)))

  co_vec <- setNames(gene_co$coefficient, gene_co$feature)[shared]
  pred   <- as.numeric(crossprod(as.matrix(expr_mat[shared, , drop = FALSE]),
                                 co_vec))
  pred + intercept + sex_coef * sex_bin
}

step_apply_clock <- function(pb, cfg) {
  log_msg("==== STEP 03: apply published tAge clock ====")
  if (!file.exists(cfg$coefs_csv)) {
    log_msg("  ⚠ 找不到 ", cfg$coefs_csv, ", 跳过 STEP 03")
    return(invisible(NULL))
  }
  coefs <- load_published_coefs(cfg$coefs_csv)
  coefs <- remap_celltypes(coefs, cfg$celltype_name_map)

  out <- list()
  has_age <- "age" %in% colnames(pb$pb_meta)
  has_sex <- "sex" %in% colnames(pb$pb_meta)
  has_mgfr <- "mGFR" %in% colnames(pb$pb_meta)
  for (ct in unique(coefs$celltype)) {
    coef_ct <- coefs[coefs$celltype == ct, , drop = FALSE]
    keep <- pb$pb_meta$pb_id[pb$pb_meta$celltype == ct]
    if (length(keep) == 0) {
      log_msg("  skip ", ct, " (本数据无此 ct)"); next
    }
    expr_mat <- pb$pb_mat[, keep, drop = FALSE]
    meta     <- pb$pb_meta[keep, , drop = FALSE]
    sex_bin  <- if (has_sex) encode_sex(meta$sex) else rep(0L, nrow(meta))
    pred     <- predict_one_celltype(coef_ct, expr_mat, sex_bin)
    df <- data.frame(
      sample = meta$sample, celltype = ct,
      n_cells = meta$n_cells, group = meta$group,
      mGFR = if (has_mgfr) meta$mGFR else NA_real_,
      actual_age = if (has_age) meta$age else NA_real_,
      predicted_age = pred,
      stringsAsFactors = FALSE
    )
    df$aging_pace <- if (has_age) df$predicted_age - df$actual_age
                     else NA_real_
    out[[ct]] <- df
    msg_metric <- if (has_age) sprintf("mean(pace)=%.2f y",
                                       mean(df$aging_pace, na.rm = TRUE))
                  else sprintf("mean(pred_age)=%.2f y",
                               mean(df$predicted_age, na.rm = TRUE))
    log_msg(sprintf("  %-30s | n=%d | %s",
                    ct, length(keep), msg_metric))
  }
  pred_df <- do.call(rbind, out)
  if (is.null(pred_df) || nrow(pred_df) == 0) {
    log_msg("  ⚠ 无任何 ct 完成预测"); return(invisible(NULL))
  }

  # 组间检验: 没有 age 就比较 predicted_age, 有 age 就比 aging_pace
  metric_col   <- if (has_age) "aging_pace" else "predicted_age"
  metric_label <- if (has_age) "pace" else "pred_age"
  log_msg("  组间检验对象: ", metric_col)

  test_df <- pred_df %>%
    dplyr::filter(!is.na(.data[[metric_col]])) %>%
    dplyr::group_by(celltype) %>%
    dplyr::group_modify(~{
      d   <- .x
      val <- d[[metric_col]]
      hi  <- val[d$group == cfg$group_high]
      lo  <- val[d$group == cfg$group_low]
      if (length(hi) < 3 || length(lo) < 3) {
        return(tibble::tibble(p_wilcox = NA_real_,
                              mean_high = mean(hi, na.rm = TRUE),
                              mean_low  = mean(lo, na.rm = TRUE),
                              delta = NA_real_,
                              cor_mGFR = NA_real_, cor_p = NA_real_,
                              n_high = length(hi), n_low = length(lo)))
      }
      w  <- wilcox.test(lo, hi, exact = FALSE)
      cor_r <- NA_real_; cor_p <- NA_real_
      if (has_mgfr && length(unique(d$mGFR)) > 2) {
        ct <- suppressWarnings(cor.test(val, d$mGFR, method = "pearson"))
        cor_r <- ct$estimate; cor_p <- ct$p.value
      }
      tibble::tibble(p_wilcox = w$p.value,
                     mean_high = mean(hi),
                     mean_low  = mean(lo),
                     delta = mean(lo) - mean(hi),
                     cor_mGFR = cor_r, cor_p = cor_p,
                     n_high = length(hi), n_low = length(lo))
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(fdr_wilcox = p.adjust(p_wilcox, method = "BH")) %>%
    dplyr::arrange(p_wilcox)
  attr(test_df, "metric") <- metric_col

  group_keys <- c("sample", "group")
  if (has_mgfr) group_keys <- c(group_keys, "mGFR")
  if (has_age)  group_keys <- c(group_keys, "actual_age")
  global_pace <- pred_df %>%
    dplyr::group_by(across(all_of(group_keys))) %>%
    dplyr::summarise(global_predicted_age = mean(predicted_age, na.rm = TRUE),
                     global_aging_pace    = if (has_age)
                       mean(aging_pace, na.rm = TRUE) else NA_real_,
                     .groups = "drop")

  write.csv(pred_df,
            file.path(cfg$results_dir, "03_published_clock_predictions.csv"),
            row.names = FALSE)
  write.csv(test_df,
            file.path(cfg$results_dir, "03_aging_pace_group_test.csv"),
            row.names = FALSE)
  write.csv(global_pace,
            file.path(cfg$results_dir, "03_global_aging_pace_per_sample.csv"),
            row.names = FALSE)

  y_label    <- if (has_age) "Aging pace (predicted - actual, years)"
                else "Predicted immune age (years)"
  plot_title <- if (has_age)
    "Per-celltype aging pace (Ping 2026 clock)"
    else "Per-celltype predicted immune age (Ping 2026 clock)"
  plot_sub   <- if (has_age)
    "正值 = 加速衰老; 负值 = 减速衰老"
    else "比较 mGFR 高低组的 predicted age"
  p <- ggplot(pred_df, aes_string(x = "group", y = metric_col,
                                  fill = "group")) +
    geom_boxplot(outlier.shape = NA, alpha = .8) +
    geom_jitter(width = .15, size = 1.5, alpha = .8) +
    facet_wrap(~ celltype, scales = "free_y") +
    scale_fill_manual(values = setNames(c("#4DBBD5", "#E64B35"),
                                        c(cfg$group_high, cfg$group_low))) +
    theme_paper() +
    labs(x = NULL, y = y_label, fill = "mGFR group",
         title = plot_title, subtitle = plot_sub)
  if (has_age)
    p <- p + geom_hline(yintercept = 0, linetype = "dashed",
                        color = "grey50")
  ggsave(file.path(cfg$figures_dir, "03_aging_pace_boxplot.pdf"),
         p, width = 12, height = 9)

  log_msg("  -> 03_*.csv | top diff ct: ",
          paste(head(test_df$celltype, 3), collapse = ", "))
  invisible(list(pred_df = pred_df, test_df = test_df, coefs = coefs))
}

# ============================================================================
#               6. STEP 04 — AGING SCORE (AddModuleScore)
# ============================================================================

step_aging_score <- function(obj, cfg) {
  log_msg("==== STEP 04: aging score (AddModuleScore) ====")
  up_in   <- intersect(cfg$aging_up_genes,   rownames(obj))
  down_in <- intersect(cfg$aging_down_genes, rownames(obj))
  if (length(up_in) < 5 || length(down_in) < 5)
    log_msg("  ⚠ 基因集交集偏少: up=", length(up_in),
            " down=", length(down_in))

  obj <- AddModuleScore(obj, features = list(up_in),
                        name = "agingUp_",   nbin = 24, ctrl = 50)
  obj <- AddModuleScore(obj, features = list(down_in),
                        name = "agingDown_", nbin = 24, ctrl = 50)
  obj$agingUp_score   <- obj$agingUp_1
  obj$agingDown_score <- obj$agingDown_1
  obj$aging_diff      <- obj$agingUp_score - obj$agingDown_score
  obj$agingUp_1 <- obj$agingDown_1 <- NULL

  md <- obj@meta.data
  agg <- md %>%
    dplyr::group_by(.data[[cfg$meta_sample]], .data[[cfg$meta_celltype]]) %>%
    dplyr::summarise(mean_up   = mean(agingUp_score,   na.rm = TRUE),
                     mean_down = mean(agingDown_score, na.rm = TRUE),
                     mean_diff = mean(aging_diff,      na.rm = TRUE),
                     n_cells   = dplyr::n(),
                     .groups   = "drop") %>%
    dplyr::rename(sample = !!cfg$meta_sample,
                  celltype = !!cfg$meta_celltype)
  smp_md <- sample_level_metadata(obj, cfg)
  agg    <- dplyr::left_join(agg, smp_md, by = "sample")

  has_mgfr <- "mGFR" %in% colnames(agg)
  test_res <- agg %>%
    dplyr::filter(n_cells >= cfg$min_cells_per_ct_per_sample) %>%
    dplyr::group_by(celltype) %>%
    dplyr::group_modify(~{
      d <- .x
      hi <- d$mean_diff[d$group == cfg$group_high]
      lo <- d$mean_diff[d$group == cfg$group_low]
      if (length(hi) < 3 || length(lo) < 3)
        return(tibble::tibble(p_wilcox = NA_real_,
                              cor_mGFR = NA_real_, cor_p = NA_real_,
                              n_high = length(hi), n_low = length(lo)))
      w <- wilcox.test(hi, lo, exact = FALSE)
      cor_r <- NA_real_; cor_p <- NA_real_
      if (has_mgfr && length(unique(d$mGFR)) > 2) {
        ct <- suppressWarnings(cor.test(d$mean_diff, d$mGFR,
                                        method = "pearson"))
        cor_r <- ct$estimate; cor_p <- ct$p.value
      }
      tibble::tibble(p_wilcox = w$p.value,
                     cor_mGFR = cor_r, cor_p = cor_p,
                     n_high = length(hi), n_low = length(lo))
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(fdr_wilcox = p.adjust(p_wilcox, method = "BH")) %>%
    dplyr::arrange(p_wilcox)

  saveRDS(obj, file.path(cfg$results_dir, "04_seurat_with_score.rds"))
  write.csv(agg,
            file.path(cfg$results_dir, "04_aging_score_per_sample_celltype.csv"),
            row.names = FALSE)
  write.csv(test_res,
            file.path(cfg$results_dir, "04_aging_score_group_test.csv"),
            row.names = FALSE)
  log_msg("  -> 04_*.csv | top diff ct: ",
          paste(head(test_res$celltype, 3), collapse = ", "))
  obj
}

# ============================================================================
#                          7. STEP 05 — DEG (MAST)
# ============================================================================

step_deg <- function(obj, cfg) {
  log_msg("==== STEP 05: DEG (MAST, mGFR-low vs high) ====")
  cts <- unique(obj@meta.data[[cfg$meta_celltype]])
  results <- list()
  for (ct in cts) {
    cells <- rownames(obj@meta.data)[
      obj@meta.data[[cfg$meta_celltype]] == ct &
      !is.na(obj@meta.data[[cfg$meta_celltype]])]
    if (length(cells) < cfg$min_cells_for_deg) next
    obj_ct <- subset(obj, cells = cells)

    Idents(obj_ct) <- cfg$meta_group
    if (!all(c(cfg$group_high, cfg$group_low) %in%
             unique(as.character(Idents(obj_ct))))) next
    n_lo <- sum(Idents(obj_ct) == cfg$group_low)
    n_hi <- sum(Idents(obj_ct) == cfg$group_high)
    if (n_lo < 30 || n_hi < 30) next

    # 按可用列动态构造 latent.vars
    latent <- c()
    if (has_col(cfg, "meta_age")) {
      obj_ct$.age_num <- as.numeric(obj_ct@meta.data[[cfg$meta_age]])
      latent <- c(latent, ".age_num")
    }
    if (has_col(cfg, "meta_sex")) {
      obj_ct$.sex_bin <- encode_sex(obj_ct@meta.data[[cfg$meta_sex]])
      latent <- c(latent, ".sex_bin")
    }

    log_msg("  DEG | ", ct, " | n_low=", n_lo, " n_high=", n_hi,
            " | latent=", if (length(latent)) paste(latent, collapse=",")
                          else "none")
    res <- tryCatch(
      FindMarkers(obj_ct,
                  ident.1 = cfg$group_low, ident.2 = cfg$group_high,
                  test.use = "MAST",
                  latent.vars = if (length(latent)) latent else NULL,
                  logfc.threshold = 0, min.pct = 0.1, verbose = FALSE),
      error = function(e) {
        log_msg("    FindMarkers 失败: ", conditionMessage(e)); NULL
      })
    if (is.null(res) || nrow(res) == 0) next
    res$gene <- rownames(res)
    res$celltype <- ct
    results[[ct]] <- res
  }
  combined <- do.call(rbind, results)
  if (is.null(combined) || nrow(combined) == 0) {
    log_msg("  ⚠ 无 DEG 结果"); return(invisible(NULL))
  }
  combined$is_sig <- (combined$p_val_adj < cfg$deg_fdr_cutoff) &
                     (abs(combined$avg_log2FC) > cfg$deg_log2fc_cutoff)
  combined <- combined %>%
    dplyr::arrange(celltype, p_val_adj) %>%
    dplyr::select(celltype, gene, avg_log2FC, p_val, p_val_adj,
                  pct.1, pct.2, is_sig)

  summary_tbl <- combined %>%
    dplyr::group_by(celltype) %>%
    dplyr::summarise(n_total = dplyr::n(),
                     n_sig   = sum(is_sig, na.rm = TRUE),
                     n_up_in_low = sum(is_sig & avg_log2FC > 0, na.rm = TRUE),
                     n_dn_in_low = sum(is_sig & avg_log2FC < 0, na.rm = TRUE),
                     .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(n_sig))

  write.csv(combined,
            file.path(cfg$results_dir, "05_DEG_mGFR_low_vs_high_all.csv"),
            row.names = FALSE)
  write.csv(subset(combined, is_sig),
            file.path(cfg$results_dir, "05_DEG_mGFR_low_vs_high_significant.csv"),
            row.names = FALSE)
  write.csv(summary_tbl,
            file.path(cfg$results_dir, "05_DEG_summary_per_celltype.csv"),
            row.names = FALSE)
  log_msg("  -> 05_*.csv | top sig ct: ",
          paste(head(summary_tbl$celltype, 3), collapse = ", "))
  invisible(combined)
}

# ============================================================================
#                          8. STEP 06 — VISUALIZATION
# ============================================================================

step_visualize <- function(obj_with_score, pb, clock_res, deg_df, cfg) {
  log_msg("==== STEP 06: visualization ====")

  # ---- UMAP ----
  if (!is.null(obj_with_score) &&
      "aging_diff" %in% colnames(obj_with_score@meta.data)) {
    p1 <- DimPlot(obj_with_score, group.by = cfg$meta_celltype,
                  label = TRUE, repel = TRUE, label.size = 3) +
      theme_paper() + labs(title = "Cell-type annotation")
    p2 <- FeaturePlot(obj_with_score, features = "aging_diff",
                      split.by = cfg$meta_group, order = TRUE,
                      cols = c("#3C5488", "#F5F5F5", "#E64B35")) &
      theme_paper() &
      labs(title = "Aging score (up - down)")
    ggsave(file.path(cfg$figures_dir, "06_umap_aging.pdf"),
           patchwork::wrap_plots(p1, p2, ncol = 1),
           width = 12, height = 10)
  }

  # ---- Violin ----
  if (!is.null(obj_with_score) &&
      "aging_diff" %in% colnames(obj_with_score@meta.data)) {
    d <- obj_with_score@meta.data
    d$.group <- d[[cfg$meta_group]]
    d$.ct    <- d[[cfg$meta_celltype]]
    p <- ggplot(d, aes(x = .group, y = aging_diff, fill = .group)) +
      geom_violin(scale = "width", trim = TRUE, alpha = .8) +
      geom_boxplot(width = .15, outlier.size = .3, alpha = .7) +
      facet_wrap(~ .ct, scales = "free_y") +
      scale_fill_manual(values = setNames(c("#4DBBD5", "#E64B35"),
                                          c(cfg$group_high, cfg$group_low))) +
      theme_paper() +
      labs(x = NULL, y = "Aging score", fill = "mGFR group",
           title = "Aging score by cell type")
    ggsave(file.path(cfg$figures_dir, "06_violin_aging_score.pdf"),
           p, width = 12, height = 9)
  }

  # ---- Aging-pace 热图 ----
  if (!is.null(clock_res$pred_df) && nrow(clock_res$pred_df) > 0) {
    mat <- clock_res$pred_df %>%
      dplyr::select(sample, celltype, aging_pace) %>%
      tidyr::pivot_wider(names_from = celltype,
                         values_from = aging_pace) %>%
      tibble::remove_rownames() %>%
      tibble::column_to_rownames("sample")
    mat <- as.matrix(mat)
    smp_meta <- clock_res$pred_df %>%
      dplyr::select(sample, group, mGFR, actual_age) %>%
      dplyr::distinct() %>%
      tibble::remove_rownames() %>%
      tibble::column_to_rownames("sample")

    has_any_na <- any(is.na(mat))
    # NA 会让 hclust 报错, 用列均值填补; 全 NA 列填 0
    mat_clean <- mat
    for (j in seq_len(ncol(mat_clean))) {
      v <- mat_clean[, j]
      m <- mean(v, na.rm = TRUE)
      if (!is.finite(m)) m <- 0
      mat_clean[is.na(v), j] <- m
    }
    do_cluster_rows <- nrow(mat_clean) > 1 &&
      all(apply(mat_clean, 1, function(x) sd(x) > 0))
    do_cluster_cols <- ncol(mat_clean) > 1 &&
      all(apply(mat_clean, 2, function(x) sd(x) > 0))

    pdf(file.path(cfg$figures_dir, "06_aging_pace_heatmap.pdf"),
        width = max(7, 0.4 * ncol(mat_clean) + 3),
        height = max(5, 0.25 * nrow(mat_clean) + 3))
    pheatmap::pheatmap(
      mat_clean,
      annotation_row = smp_meta,
      cluster_rows = do_cluster_rows,
      cluster_cols = do_cluster_cols,
      color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
      main = paste0("Aging pace per sample × celltype",
                    if (has_any_na) " (NA -> col mean)" else ""),
      fontsize_row = 8, fontsize_col = 8)
    dev.off()
  }

  # ---- Clock top genes 热图 ----
  if (!is.null(clock_res$coefs) && !is.null(pb)) {
    top_cts <- if (!is.null(clock_res$test_df))
      head(clock_res$test_df$celltype, 6)
    else head(unique(clock_res$coefs$celltype), 6)

    for (ct in top_cts) {
      cf <- clock_res$coefs %>%
        dplyr::filter(celltype == ct,
                      feature != "(Intercept)", feature != "sex") %>%
        dplyr::mutate(abs_c = abs(coefficient)) %>%
        dplyr::arrange(dplyr::desc(abs_c)) %>%
        head(15)
      if (nrow(cf) == 0) next
      keep <- pb$pb_meta$pb_id[pb$pb_meta$celltype == ct]
      if (length(keep) < 2) next
      feats <- intersect(cf$feature, rownames(pb$pb_mat))
      if (length(feats) == 0) next
      mat <- pb$pb_mat[feats, keep, drop = FALSE]
      colnames(mat) <- pb$pb_meta[keep, "sample"]
      # scale="row" 时零方差基因会变 NaN, 先剔除
      row_sd <- apply(mat, 1, sd)
      keep_rows <- !is.na(row_sd) & row_sd > 0
      if (sum(keep_rows) < 2) next
      mat <- mat[keep_rows, , drop = FALSE]

      # 同样保险: 若有 NA 用 0 填
      mat[is.na(mat)] <- 0

      annot <- pb$pb_meta[keep, intersect(
        c("group", "mGFR", "age", "sex"),
        colnames(pb$pb_meta))]
      rownames(annot) <- pb$pb_meta[keep, "sample"]

      pdf(file.path(cfg$figures_dir,
                    paste0("06_clock_topgenes_", make.names(ct), ".pdf")),
          width = 7, height = max(4, 0.25 * nrow(mat) + 2))
      pheatmap::pheatmap(
        mat, scale = "row",
        annotation_col = annot,
        cluster_rows = nrow(mat) > 1,
        cluster_cols = ncol(mat) > 1,
        color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
        main = paste0("Top ", nrow(mat), " clock-driver genes | ", ct),
        fontsize_row = 8, fontsize_col = 8)
      dev.off()
    }
  }

  # ---- DEG 火山 ----
  if (!is.null(deg_df) && nrow(deg_df) > 0) {
    cts <- unique(deg_df$celltype)
    plots <- lapply(cts, function(ct) {
      d <- subset(deg_df, celltype == ct)
      d$logp <- -log10(pmax(d$p_val_adj, 1e-300))
      d$cls <- ifelse(d$is_sig & d$avg_log2FC > 0, "Up_in_low",
                      ifelse(d$is_sig & d$avg_log2FC < 0, "Dn_in_low", "ns"))
      top <- d %>% dplyr::filter(is_sig) %>%
        dplyr::arrange(p_val_adj) %>% head(10)
      ggplot(d, aes(avg_log2FC, logp, color = cls)) +
        geom_point(size = .7, alpha = .7) +
        ggrepel::geom_text_repel(data = top, aes(label = gene),
                                 size = 2.6, max.overlaps = 30) +
        scale_color_manual(values = c(Up_in_low = "#E64B35",
                                      Dn_in_low = "#4DBBD5",
                                      ns = "grey80")) +
        theme_paper(9) +
        labs(title = ct, x = "avg log2FC (low - high)", y = "-log10 FDR")
    })
    n  <- length(plots); nc <- min(3, n); nr <- ceiling(n / nc)
    pp <- patchwork::wrap_plots(plots, ncol = nc) +
      patchwork::plot_annotation(
        title = "DEGs: mGFR-low vs mGFR-high")
    ggsave(file.path(cfg$figures_dir, "06_DEG_volcano.pdf"),
           pp, width = 4.5 * nc, height = 4 * nr, limitsize = FALSE)
  }

  log_msg("  所有 PDF 已写入 ", cfg$figures_dir)
}

# ============================================================================
#                       9. MAIN PIPELINE
# ============================================================================

run_pipeline <- function(cfg) {
  ensure_dir(cfg$outdir)
  cfg$results_dir <- ensure_dir(file.path(cfg$outdir, "results"))
  cfg$figures_dir <- ensure_dir(file.path(cfg$outdir, "figures"))

  do_step <- function(id) !id %in% cfg$skip

  log_msg("============================================================")
  log_msg("HIAC pipeline (Ping et al., 2026 Immunity)")
  log_msg("Seurat: ", cfg$seurat_rds)
  log_msg("Coefs : ", cfg$coefs_csv)
  log_msg("Outdir: ", cfg$outdir)
  log_msg("============================================================")

  obj <- load_and_validate_seurat(cfg$seurat_rds, cfg)

  pb <- if (do_step("01")) step_pseudobulk(obj, cfg) else
        readRDS(file.path(cfg$results_dir, "01_pseudobulk.rds"))

  if (do_step("02")) step_proportions(obj, cfg)

  clock_res <- if (do_step("03")) step_apply_clock(pb, cfg) else NULL

  obj_with_score <- if (do_step("04")) step_aging_score(obj, cfg) else obj

  deg_df <- if (do_step("05")) step_deg(obj_with_score, cfg) else NULL

  if (do_step("06"))
    step_visualize(obj_with_score, pb, clock_res, deg_df, cfg)

  log_msg("============================================================")
  log_msg("DONE.")
  log_msg("  results -> ", cfg$results_dir)
  log_msg("  figures -> ", cfg$figures_dir)
  log_msg("============================================================")
  invisible(list(pb = pb, clock_res = clock_res,
                 deg_df = deg_df, obj = obj_with_score))
}

# ============================================================================
#                       10. RUN
# ============================================================================

# 把顶部用户配置整理成一个 list, 喂给 run_pipeline()
.cfg <- list(
  seurat_rds    = SEURAT_RDS,
  coefs_csv     = COEFS_CSV,
  outdir        = OUTDIR,
  meta_sample   = META_SAMPLE,
  meta_celltype = META_CELLTYPE,
  meta_group    = META_GROUP,
  meta_mgfr     = META_MGFR,
  meta_age      = META_AGE,
  meta_sex      = META_SEX,
  group_high    = GROUP_HIGH,
  group_low     = GROUP_LOW,
  min_cells_per_ct_per_sample = MIN_CELLS_PER_CT_PER_SAMPLE,
  min_cells_for_deg           = MIN_CELLS_FOR_DEG,
  deg_fdr_cutoff              = DEG_FDR_CUTOFF,
  deg_log2fc_cutoff           = DEG_LOG2FC_CUTOFF,
  skip               = SKIP_STEPS,
  aging_up_genes     = AGING_UP_GENES,
  aging_down_genes   = AGING_DOWN_GENES,
  celltype_name_map  = CELLTYPE_NAME_MAP
)

# source() 时会自动跑全流程; 跑完结果存在 .hiac_result 里供进一步查看
.hiac_result <- run_pipeline(.cfg)
