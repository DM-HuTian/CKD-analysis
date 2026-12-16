# ============================================================
# 01_overview_umap.R
#   UMAP overview: 注释展示 + sample/group/age 分布
#
#   输出 (~/brain/HIAC_v2_output/01_scRNA/):
#     01_UMAP_celltype.pdf      — 29 ct 大图
#     01_UMAP_lineage.pdf       — 9 lineage 简化版 (CD8/CD4/Mono/B/NK...)
#     01_UMAP_split_group.pdf   — HIGH vs LOW 并排
#     01_UMAP_split_sample.pdf  — 12 sample 网格
#     01_QC_violin.pdf          — nFeature/nCount/mt% by sample
#     01_cellcount_table.csv    — 每 sample × ct 细胞数
# ============================================================

source("~/brain/HIAC_v2/00_config.R")
OUT <- OUT_RNA

cat("[01] Loading Seurat\n")
obj <- readRDS(SEURAT_RDS)
cat("  cells = ", ncol(obj), ", genes = ", nrow(obj), "\n", sep = "")
cat("  meta cols: ", paste(colnames(obj@meta.data), collapse = ", "), "\n", sep = "")

# 确保关键字段存在
stopifnot(COL_CT %in% colnames(obj@meta.data))
stopifnot(COL_GROUP %in% colnames(obj@meta.data))
stopifnot("umap" %in% Reductions(obj) | "UMAP" %in% Reductions(obj))

# 标准化 reduction 名
red_name <- intersect(c("umap","UMAP","umap.rna","wnn.umap"), Reductions(obj))[1]
cat("  使用 reduction: ", red_name, "\n", sep = "")

# 加 lineage 列
obj$lineage <- ct_to_lineage(obj@meta.data[[COL_CT]])

# ============================================================
# Panel 1: 全 ct UMAP
# ============================================================
cat("[01] UMAP by 29 cell types\n")

n_ct <- length(unique(obj@meta.data[[COL_CT]]))
ct_pal <- if (n_ct <= 12) brewer.pal(max(3, n_ct), "Paired")
          else colorRampPalette(brewer.pal(12, "Paired"))(n_ct)

p_ct <- DimPlot(obj, group.by = COL_CT, reduction = red_name,
                cols = ct_pal, raster = TRUE,
                raster.dpi = c(800, 800), pt.size = 0.2,
                label = TRUE, label.size = 2.6, repel = TRUE) +
  theme_paper +
  theme(legend.position = "right",
        legend.text = element_text(size = 7)) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1),
                              ncol = 1)) +
  labs(title = NULL, x = "UMAP-1", y = "UMAP-2")
save_pdf(p_ct, file.path(OUT, "01_UMAP_celltype.pdf"), w = 11, h = 8)

# ============================================================
# Panel 2: lineage 简化版
# ============================================================
cat("[01] UMAP by lineage\n")

p_lin <- DimPlot(obj, group.by = "lineage", reduction = red_name,
                 cols = COL_LINEAGE, raster = TRUE,
                 raster.dpi = c(800, 800), pt.size = 0.2,
                 label = TRUE, label.size = 4) +
  theme_paper +
  labs(title = NULL, x = "UMAP-1", y = "UMAP-2")
save_pdf(p_lin, file.path(OUT, "01_UMAP_lineage.pdf"), w = 8, h = 6.5)

# ============================================================
# Panel 3: HIGH vs LOW 并排
# ============================================================
cat("[01] UMAP split by group\n")

p_grp <- DimPlot(obj, group.by = "lineage", reduction = red_name,
                 split.by = COL_GROUP, cols = COL_LINEAGE,
                 raster = TRUE, raster.dpi = c(800, 800), pt.size = 0.15,
                 ncol = 2) +
  theme_paper +
  labs(title = NULL)
save_pdf(p_grp, file.path(OUT, "01_UMAP_split_group.pdf"), w = 12, h = 6.5)

# ============================================================
# Panel 4: 12 sample 网格
# ============================================================
cat("[01] UMAP split by sample (12 samples)\n")

obj$sample_ordered <- factor(obj@meta.data[[COL_SAMPLE]],
                             levels = c(SAMPLES_HIGH, SAMPLES_LOW))
p_samp <- DimPlot(obj, group.by = "lineage", reduction = red_name,
                  split.by = "sample_ordered", cols = COL_LINEAGE,
                  raster = TRUE, raster.dpi = c(600, 600), pt.size = 0.1,
                  ncol = 6) +
  theme_paper +
  theme(legend.position = "bottom") +
  labs(title = NULL)
save_pdf(p_samp, file.path(OUT, "01_UMAP_split_sample.pdf"), w = 18, h = 7)

# ============================================================
# Panel 5: QC violin
# ============================================================
cat("[01] QC violin\n")

qc_cols <- intersect(c("nFeature_RNA","nCount_RNA","percent.mt","percent_mt"),
                     colnames(obj@meta.data))
if (length(qc_cols)) {
  p_qc <- VlnPlot(obj, features = qc_cols, group.by = COL_SAMPLE,
                  pt.size = 0, ncol = length(qc_cols)) &
    theme_paper &
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          legend.position = "none") &
    labs(title = NULL, x = NULL)
  save_pdf(p_qc, file.path(OUT, "01_QC_violin.pdf"),
           w = 4 * length(qc_cols), h = 4)
}

# ============================================================
# Panel 6: 细胞数表
# ============================================================
cat("[01] Cell count table\n")

cnt <- obj@meta.data %>%
  dplyr::group_by(.data[[COL_SAMPLE]], .data[[COL_GROUP]],
                  .data[[COL_CT]]) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::rename(sample := !!COL_SAMPLE,
                group := !!COL_GROUP,
                celltype := !!COL_CT)

cnt_wide <- cnt %>%
  tidyr::pivot_wider(id_cols = c(sample, group),
                     names_from = celltype, values_from = n,
                     values_fill = 0) %>%
  dplyr::arrange(group, sample)
write.csv(cnt_wide, file.path(OUT, "01_cellcount_per_sample_ct.csv"),
          row.names = FALSE)

# 总数
summ <- obj@meta.data %>%
  dplyr::count(.data[[COL_SAMPLE]], .data[[COL_GROUP]], name = "n_cells") %>%
  dplyr::rename(sample := !!COL_SAMPLE, group := !!COL_GROUP) %>%
  dplyr::arrange(group, sample)
write.csv(summ, file.path(OUT, "01_cellcount_per_sample.csv"),
          row.names = FALSE)

cat("\n[01] 完成\n")
print(list.files(OUT, pattern = "^01_"))
print(summ)
