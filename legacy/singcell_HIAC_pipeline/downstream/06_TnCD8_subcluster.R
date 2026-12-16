# ============================================================
# 06_TnCD8_subcluster.R  —  Tn_CD8 内部精细聚类找衰老亚群
#
# 取出 Naive CD8 T cells (~973 cells) 重新聚类,
# 看是否有 LOW 组特异富集的"aged Tn_CD8 subcluster".
# 期待发现: 一个 cluster 高表达 GZMK/EOMES/KLRG1, 在 LOW 组占比升高,
#         可能是 "T_TE_aged" 或 "Naive-like exhausted" 群体.
#
# 输入: SingleR 注释 Seurat
# 输出: ~/brain/HIAC_downstream/06_TnCD8_subcluster/
# ============================================================

OUT        <- "~/brain/HIAC_downstream/06_TnCD8_subcluster"
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
})

# ---- 1. 加载 + 取 Tn_CD8 ----
cat("[06] Loading Seurat...\n")
obj <- readRDS(SEURAT_RDS)
obj_n8 <- subset(obj, singleR_label == "Naive CD8 T cells")
cat("[06] Naive CD8 T cells:", ncol(obj_n8), "\n")
if (ncol(obj_n8) < 100) stop("Tn_CD8 太少, 跳过亚聚类")

# ---- 2. 重新 PCA + UMAP + cluster ----
cat("[06] re-PCA, re-UMAP, re-cluster...\n")
obj_n8 <- NormalizeData(obj_n8, verbose = FALSE)
obj_n8 <- FindVariableFeatures(obj_n8, nfeatures = 1500, verbose = FALSE)
obj_n8 <- ScaleData(obj_n8, verbose = FALSE)
obj_n8 <- RunPCA(obj_n8, npcs = 30, verbose = FALSE)

# 试一系列分辨率, 选第一个产出 ≥2 cluster 的
obj_n8 <- FindNeighbors(obj_n8, dims = 1:15, verbose = FALSE)
res_grid <- c(0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5)
for (r in res_grid) {
  obj_n8 <- FindClusters(obj_n8, resolution = r, verbose = FALSE)
}
obj_n8 <- RunUMAP(obj_n8, dims = 1:15, verbose = FALSE)

# 自动挑选合适分辨率 (产出 2-6 cluster 优先)
chosen_res <- NULL
for (r in res_grid) {
  col <- paste0("RNA_snn_res.", r)
  n_clu <- length(unique(obj_n8@meta.data[[col]]))
  cat(sprintf("  res=%.1f: %d clusters\n", r, n_clu))
  if (n_clu >= 2 && n_clu <= 8 && is.null(chosen_res)) chosen_res <- r
}
if (is.null(chosen_res)) {
  cat("[06] ⚠ 所有分辨率都只出 1 cluster, Tn_CD8 内部太均一, 跳过亚聚类下游\n")
  cat("    保存当前对象后, 仅做 HIGH vs LOW 整体 DEG.\n")
  saveRDS(obj_n8, file.path(OUT, "Tn_CD8_homogeneous.rds"))
  obj_n8$subcluster <- factor("Tn_CD8_all")
  Idents(obj_n8) <- "subcluster"
  HOMOGENEOUS <- TRUE
} else {
  cat("[06] 选用 res =", chosen_res, "\n")
  Idents(obj_n8) <- paste0("RNA_snn_res.", chosen_res)
  obj_n8$subcluster <- Idents(obj_n8)
  HOMOGENEOUS <- FALSE
}
n_clu <- length(unique(obj_n8$subcluster))
cat("[06] 最终亚 cluster 数:", n_clu, "\n")

# ---- 3. 亚 cluster 标志基因 ----
if (!HOMOGENEOUS && n_clu >= 2) {
  mk <- tryCatch(
    FindAllMarkers(obj_n8, only.pos = TRUE, min.pct = 0.25,
                   logfc.threshold = 0.25, verbose = FALSE),
    error = function(e) data.frame())
  if (nrow(mk) > 0) {
    write.csv(mk, file.path(OUT, "subcluster_markers.csv"), row.names = FALSE)
    cat("[06] -> subcluster_markers.csv\n")
    top_mk <- mk %>%
      dplyr::group_by(cluster) %>%
      dplyr::slice_min(p_val_adj, n = 8) %>%
      dplyr::ungroup()
    cat("[06] Top markers per subcluster:\n")
    print(top_mk[, c("cluster","gene","avg_log2FC","p_val_adj")])
  }
} else {
  cat("[06] 单 cluster 无需 FindAllMarkers, 跳过.\n")
}

# ---- 4. HIGH vs LOW 在每个 sub-cluster 内的占比 ----
md <- obj_n8@meta.data
prop_tab <- md %>%
  dplyr::group_by(orig.ident, group, mGFR, subcluster) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(orig.ident) %>%
  dplyr::mutate(total = sum(n), prop = n / total) %>%
  dplyr::ungroup()
write.csv(prop_tab, file.path(OUT, "subcluster_proportion_per_sample.csv"),
          row.names = FALSE)

# 每个 subcluster 跑组间 wilcox
test_prop <- prop_tab %>%
  dplyr::group_by(subcluster) %>%
  dplyr::group_modify(~{
    d <- .x
    hi <- d$prop[d$group == "HIGH"]
    lo <- d$prop[d$group == "LOW"]
    w <- if (length(hi) >= 3 && length(lo) >= 3)
           wilcox.test(lo, hi, exact = FALSE)$p.value else NA_real_
    cor_p <- if (length(unique(d$mGFR)) > 2)
               suppressWarnings(cor.test(d$prop, d$mGFR))$p.value else NA_real_
    cor_r <- if (length(unique(d$mGFR)) > 2)
               suppressWarnings(cor(d$prop, d$mGFR)) else NA_real_
    tibble::tibble(p_wilcox = w, mean_high = mean(hi, na.rm = TRUE),
                   mean_low = mean(lo, na.rm = TRUE),
                   delta = mean(lo, na.rm = TRUE) - mean(hi, na.rm = TRUE),
                   cor_mGFR = cor_r, cor_p = cor_p,
                   n_high = length(hi), n_low = length(lo))
  }) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(p_wilcox)
write.csv(test_prop, file.path(OUT, "subcluster_proportion_test.csv"),
          row.names = FALSE)
cat("\n[06] subcluster proportion test:\n")
print(test_prop)

# ---- 5. 关键标志基因可视化 (经典 Tn_CD8 亚群标志) ----
key_genes <- c(
  # naive
  "CCR7","SELL","LEF1","TCF7","IL7R",
  # stem-like memory
  "BACH2","FOXP1","ID3",
  # exhaustion / aging
  "GZMK","EOMES","KLRG1","GZMA","GZMB","NKG7","PRF1",
  "TIGIT","LAG3","PDCD1","CTLA4","CXCR3",
  # senescence
  "B3GAT1","CD57","KLRC1","KLRG1",
  # AP-1 / stress
  "FOS","JUN","DUSP1","JUND","TXNIP",
  # RUNX1 (论文核心)
  "RUNX1","RUNX3"
)
key_genes <- intersect(key_genes, rownames(obj_n8))

p_dot <- DotPlot(obj_n8, features = key_genes, group.by = "subcluster") +
  RotatedAxis() +
  scale_color_gradient2(low = "#3C5488", mid = "#F5F5F5", high = "#E64B35",
                        midpoint = 0) +
  theme(axis.text.x = element_text(size = 8)) +
  labs(title = "Tn_CD8 subcluster marker dotplot")
ggsave(file.path(OUT, "01_subcluster_dotplot.pdf"),
       p_dot, width = max(11, 0.3 * length(key_genes) + 5), height = 5)

# UMAP 三联
p1 <- DimPlot(obj_n8, group.by = "subcluster", label = TRUE) +
  theme_classic() + labs(title = "Tn_CD8 subclusters (res=0.4)")
p2 <- DimPlot(obj_n8, group.by = "group",
              cols = c(HIGH = "#4DBBD5", LOW = "#E64B35"),
              shuffle = TRUE) +
  theme_classic() + labs(title = "mGFR group")
p3 <- DimPlot(obj_n8, group.by = "orig.ident") +
  theme_classic() + labs(title = "Sample")
ggsave(file.path(OUT, "02_subcluster_umap.pdf"),
       p1 + p2 + p3, width = 16, height = 5)

# 比例对比堆叠图
comp <- prop_tab %>%
  dplyr::group_by(subcluster, group) %>%
  dplyr::summarise(mean_prop = mean(prop), .groups = "drop")
p_bar <- ggplot(comp, aes(x = group, y = mean_prop,
                          fill = factor(subcluster))) +
  geom_col(position = "stack") +
  scale_fill_brewer(palette = "Set3") +
  theme_classic() +
  labs(x = "mGFR group", y = "Mean fraction of Tn_CD8",
       title = "Subcluster composition", fill = "subcluster")
ggsave(file.path(OUT, "03_subcluster_composition.pdf"),
       p_bar, width = 6, height = 5)

# ---- 7. Bonus: HIGH vs LOW 在整 Tn_CD8 池内做 DEG (即使无亚聚类也有用) ----
cat("\n[06] HIGH vs LOW DEG within Tn_CD8 pool...\n")
Idents(obj_n8) <- "group"
deg_h_l <- tryCatch(
  FindMarkers(obj_n8, ident.1 = "LOW", ident.2 = "HIGH",
              test.use = "wilcox",
              logfc.threshold = 0, min.pct = 0.1,
              verbose = FALSE),
  error = function(e) NULL)
if (!is.null(deg_h_l) && nrow(deg_h_l) > 0) {
  deg_h_l$gene <- rownames(deg_h_l)
  deg_h_l <- deg_h_l[order(deg_h_l$p_val_adj), ]
  write.csv(deg_h_l, file.path(OUT, "TnCD8_HIGH_vs_LOW_DEG.csv"),
            row.names = FALSE)
  cat("[06] -> TnCD8_HIGH_vs_LOW_DEG.csv (top 10):\n")
  print(head(deg_h_l[, c("gene","avg_log2FC","p_val","p_val_adj")], 10))
}

cat("\n[06] 输出:\n"); print(list.files(OUT))
cat("\n关键解读:\n")
cat("  - subcluster_proportion_test.csv: 哪个 subcluster 在 LOW 组显著富集?\n")
cat("  - TnCD8_HIGH_vs_LOW_DEG.csv: Tn_CD8 池内 LOW vs HIGH 直接差异基因\n")
