suppressPackageStartupMessages({
  library(Signac)
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

OUT_ATAC <- "~/brain/HIAC_v2_output/05_scATAC"

# 读 QC 后的对象
atac_objs_qc <- readRDS(file.path(OUT_ATAC, "40_atac_objs_QCfiltered.rds"))
cat("Loaded ", length(atac_objs_qc), " ATAC objects\n", sep="")
for (s in names(atac_objs_qc)) {
  cat("  ", s, ": ", ncol(atac_objs_qc[[s]]), " cells\n", sep="")
}

# ============================================================
# 41. 找 common peak set (reduce 所有 sample 的 peak)
# ============================================================
cat("\n[41] 构建 common peak set\n")
all_peaks_list <- lapply(atac_objs_qc, function(o) {
  granges(o[["ATAC"]])
})
combined_peaks <- GenomicRanges::reduce(unlist(GenomicRanges::GRangesList(all_peaks_list)))

# 过滤怪 peak (长度异常)
peak_widths <- GenomicRanges::width(combined_peaks)
combined_peaks <- combined_peaks[peak_widths > 20 & peak_widths < 10000]
cat("  common peaks: ", length(combined_peaks), "\n", sep="")

# ============================================================
# 重新 quantify 每个 sample 在 common peaks 上
# ============================================================
cat("\n[41] 在 common peaks 上 re-quantify (慢, 每 sample 2-5 min)\n")

atac_objs_re <- list()
for (s in names(atac_objs_qc)) {
  cat("\n  ", s, " ... ", sep=""); ts <- Sys.time()
  o <- atac_objs_qc[[s]]
  frags <- Fragments(o[["ATAC"]])
  counts_new <- FeatureMatrix(
    fragments = frags,
    features = combined_peaks,
    cells = colnames(o))
  chrom_assay <- CreateChromatinAssay(
    counts = counts_new,
    fragments = frags,
    annotation = Annotation(o[["ATAC"]]),
    min.cells = -1, min.features = -1)
  o_new <- CreateSeuratObject(
    counts = chrom_assay, assay = "ATAC", meta.data = o@meta.data)
  atac_objs_re[[s]] <- o_new
  cat(round(as.numeric(Sys.time() - ts, units="mins"), 1), " min, ",
      nrow(o_new), " peaks × ", ncol(o_new), " cells\n", sep="")
}

# ============================================================
# Merge
# ============================================================
cat("\n[41] Merge\n")
atac_merged <- merge(atac_objs_re[[1]],
                     y = atac_objs_re[2:length(atac_objs_re)],
                     add.cell.ids = names(atac_objs_re))
cat("  merged: ", nrow(atac_merged), " peaks × ",
    ncol(atac_merged), " cells\n", sep="")

# ============================================================
# 42. TF-IDF + Top features + LSI (SVD)
# ============================================================
cat("\n[42] TF-IDF + LSI\n")
DefaultAssay(atac_merged) <- "ATAC"
atac_merged <- RunTFIDF(atac_merged)
atac_merged <- FindTopFeatures(atac_merged, min.cutoff = "q5")
atac_merged <- RunSVD(atac_merged)

# 检查 LSI 跟 depth 的 correlation (PC1 通常跟 depth 高相关, 要扔)
cat("\n  LSI vs depth correlation:\n")
print(DepthCor(atac_merged, n = 30) +
        labs(title = "LSI ~ sequencing depth"))
ggsave(file.path(OUT_ATAC, "42_depth_correlation.pdf"),
       width = 7, height = 4)

# UMAP without integration
atac_merged <- RunUMAP(atac_merged, reduction = "lsi", dims = 2:30,
                       reduction.name = "umap.lsi")

# ============================================================
# Harmony integration
# ============================================================
if (!requireNamespace("harmony", quietly = TRUE))
  install.packages("harmony")
library(harmony)

cat("\n[42] Harmony integration\n")
atac_merged <- RunHarmony(atac_merged,
                          group.by.vars = "sample",
                          reduction.use = "lsi",
                          reduction.save = "harmony",
                          dims.use = 2:30)

atac_merged <- RunUMAP(atac_merged, reduction = "harmony", dims = 1:29,
                       reduction.name = "umap.harmony")
atac_merged <- FindNeighbors(atac_merged, reduction = "harmony",
                             dims = 1:29)
atac_merged <- FindClusters(atac_merged, resolution = 0.5,
                            algorithm = 3)  # SLM

saveRDS(atac_merged, file.path(OUT_ATAC, "42_atac_merged_harmony.rds"))

# UMAP 对比图: 整合前 vs 整合后
p_lsi <- DimPlot(atac_merged, reduction = "umap.lsi",
                 group.by = "sample", pt.size = 0.3) +
  ggtitle("Before integration (LSI)") +
  scale_color_manual(values = c(LOW6="#E64B35", LOW7="#F39B7F",
                                HIGH5="#4DBBD5", HIGH6="#3C5488"))
p_har <- DimPlot(atac_merged, reduction = "umap.harmony",
                 group.by = "sample", pt.size = 0.3) +
  ggtitle("After Harmony") +
  scale_color_manual(values = c(LOW6="#E64B35", LOW7="#F39B7F",
                                HIGH5="#4DBBD5", HIGH6="#3C5488"))

cairo_pdf(file.path(OUT_ATAC, "42_UMAP_pre_vs_post_harmony.pdf"),
          width = 12, height = 5)
print(p_lsi + p_har); dev.off()

cat("\n[42] 完成\n")
print(list.files(OUT_ATAC, pattern = "^4[12]"))