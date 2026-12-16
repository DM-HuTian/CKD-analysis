library(harmony)
library(uwot)

# 拿 LSI embeddings (drop PC1)
lsi_emb <- Embeddings(atac_merged, "lsi")[, 2:30]
meta_df <- data.frame(
  sample = atac_merged@meta.data$sample,
  row.names = rownames(lsi_emb))

cat("LSI input shape: ", paste(dim(lsi_emb), collapse=" × "), "\n", sep="")

# 直接 matrix 接口跑 Harmony
cat("[fix] Harmony on LSI matrix...\n")
set.seed(42)
harmony_emb <- tryCatch({
  # 新版 API
  harmony::RunHarmony(
    data_mat = lsi_emb,
    meta_data = meta_df,
    vars_use = "sample",
    verbose = TRUE)
}, error = function(e) {
  cat("  新 API 失败, 用 HarmonyMatrix\n")
  harmony::HarmonyMatrix(
    data_mat = lsi_emb,
    meta_data = meta_df,
    vars_use = "sample",
    do_pca = FALSE,
    verbose = TRUE)
})

cat("harmony output: ", paste(dim(harmony_emb), collapse=" × "), "\n", sep="")
rownames(harmony_emb) <- rownames(lsi_emb)
colnames(harmony_emb) <- paste0("harmony_", seq_len(ncol(harmony_emb)))

# 手动塞回 Seurat object
atac_merged[["harmony"]] <- CreateDimReducObject(
  embeddings = harmony_emb,
  key = "harmony_",
  assay = DefaultAssay(atac_merged))

cat("Reductions: ", paste(Reductions(atac_merged), collapse=", "), "\n", sep="")
saveRDS(atac_merged, file.path(OUT_ATAC, "42_atac_merged_harmony.rds"))

# uwot UMAP from harmony
emb_h <- Embeddings(atac_merged, "harmony")
set.seed(42)
umap_h <- umap(emb_h, n_neighbors = 30, n_components = 2,
               min_dist = 0.3, metric = "cosine", verbose = TRUE)
rownames(umap_h) <- rownames(emb_h)
colnames(umap_h) <- c("umapharmony_1","umapharmony_2")
atac_merged[["umap.harmony"]] <- CreateDimReducObject(
  embeddings = umap_h, key = "umapharmony_",
  assay = DefaultAssay(atac_merged))

# Cluster
atac_merged <- FindNeighbors(atac_merged, reduction = "harmony",
                             dims = 1:ncol(harmony_emb))
atac_merged <- FindClusters(atac_merged, resolution = 0.5, algorithm = 3)

saveRDS(atac_merged, file.path(OUT_ATAC, "42_atac_merged_harmony.rds"))

# 对比图
SAMPLE_COL <- c(LOW6 = "#E64B35", LOW7 = "#F39B7F",
                HIGH5 = "#4DBBD5", HIGH6 = "#3C5488")

p_lsi <- DimPlot(atac_merged, reduction = "umap.lsi",
                 group.by = "sample", pt.size = 0.3, raster = TRUE) +
  ggtitle("Before (LSI)") +
  scale_color_manual(values = SAMPLE_COL) +
  theme_void(base_size = 11)
p_har <- DimPlot(atac_merged, reduction = "umap.harmony",
                 group.by = "sample", pt.size = 0.3, raster = TRUE) +
  ggtitle("After Harmony") +
  scale_color_manual(values = SAMPLE_COL) +
  theme_void(base_size = 11)
p_clu <- DimPlot(atac_merged, reduction = "umap.harmony",
                 group.by = "seurat_clusters",
                 label = TRUE, pt.size = 0.3, raster = TRUE) +
  ggtitle("Clusters") +
  theme_void(base_size = 11)

cairo_pdf(file.path(OUT_ATAC, "42_UMAP_pre_vs_post_harmony.pdf"),
          width = 16, height = 5)
print(p_lsi + p_har + p_clu); dev.off()

cat("\n[42] 完成\n")
print(table(atac_merged$sample, atac_merged$seurat_clusters))
print(list.files(OUT_ATAC, pattern = "^42_"))