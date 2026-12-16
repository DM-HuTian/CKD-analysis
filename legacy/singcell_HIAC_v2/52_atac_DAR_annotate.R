# ============================================================
# 52_atac_DAR_annotate.R
#   全基因组差异可及区域 (DAR): Naive CD8 内 HIGH vs LOW.
#   不止 5 个 motif 位点, 而是整个 peak set, 再:
#     (1) 注释每个 DAR 到最近基因 (Signac::ClosestFeature)
#     (2) 看 DAR 是否落在 naive/stemness 基因附近 (TCF7/LEF1/SELL/CCR7...)
#     (3) DAR 邻近基因做 GO 富集 (若装了 clusterProfiler)
#
#   输出 (~/brain/HIAC_v2_output/05_scATAC/):
#     52_DAR_NaiveCD8_HIGHvsLOW.csv   全 DAR + 最近基因注释
#     52_DAR_naive_gene_hits.csv      落在主结论基因附近的 DAR
#     52_DAR_GO_downInLOW.csv         LOW 中关闭的 DAR 邻近基因 GO
#     52_DAR_volcano.pdf              DAR 火山 (avg_log2FC vs -log10p)
# ============================================================

source("~/brain/HIAC_v2/00_config.R")
source("~/brain/HIAC_v2/00_atac_config.R")
OUT <- OUT_ATAC

obj <- load_atac()
DefaultAssay(obj) <- "ATAC"

# ---- 子集到目标 ct ----
sub <- subset(obj, subset = predicted.id == ATAC_FOCUS_CT)
cat("[52] Naive CD8 = ", ncol(sub), " 细胞; peaks = ", nrow(sub), "\n", sep = "")
Idents(sub) <- "group"

# ---- DAR: LR 检验, 以 nCount_ATAC 为 latent (测序深度) ----
lat <- intersect(c("nCount_ATAC", "nCount_peaks", "peak_region_fragments"),
                 colnames(sub@meta.data))[1]
cat("[52] DAR latent.var = ", lat, "\n", sep = "")
dar <- FindMarkers(sub, ident.1 = "LOW", ident.2 = "HIGH",
                   test.use = "LR", latent.vars = lat,
                   min.pct = 0.05, logfc.threshold = 0.1)
dar$region <- rownames(dar)

# ---- 注释最近基因 ----
cf <- ClosestFeature(obj, regions = dar$region)
dar <- merge(dar, cf[, c("query_region", "gene_name", "distance", "type")],
             by.x = "region", by.y = "query_region", all.x = TRUE)
dar <- dar[order(dar$p_val_adj, -abs(dar$avg_log2FC)), ]
write.csv(dar, file.path(OUT, "52_DAR_NaiveCD8_HIGHvsLOW.csv"), row.names = FALSE)

sig <- subset(dar, p_val_adj < 0.05)
cat("[52] 显著 DAR: ", nrow(sig),
    " (LOW 升 ", sum(sig$avg_log2FC > 0),
    " / LOW 降 ", sum(sig$avg_log2FC < 0), ")\n", sep = "")

# ---- 主结论基因附近的 DAR ----
hits <- subset(dar, toupper(gene_name) %in% toupper(c(NAIVE_GENES, AP1_TFS)))
write.csv(hits, file.path(OUT, "52_DAR_naive_gene_hits.csv"), row.names = FALSE)

# ---- GO: LOW 中关闭 (avg_log2FC<0 & 显著) 的 DAR 邻近基因 ----
if (requireNamespace("clusterProfiler", quietly = TRUE) &&
    requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  down_genes <- unique(na.omit(subset(sig, avg_log2FC < 0)$gene_name))
  if (length(down_genes) >= 10) {
    ego <- clusterProfiler::enrichGO(
      gene = down_genes, OrgDb = org.Hs.eg.db::org.Hs.eg.db,
      keyType = "SYMBOL", ont = "BP",
      pAdjustMethod = "BH", qvalueCutoff = 0.1)
    if (!is.null(ego) && nrow(as.data.frame(ego)) > 0)
      write.csv(as.data.frame(ego),
                file.path(OUT, "52_DAR_GO_downInLOW.csv"), row.names = FALSE)
  } else cat("[52] down DAR 邻近基因 <10, 跳过 GO.\n")
} else cat("[52] 未装 clusterProfiler/org.Hs.eg.db, 跳过 GO.\n")

# ---- DAR 火山 ----
dar$neglog10p <- -log10(pmax(dar$p_val, .Machine$double.xmin))
dar$cat <- ifelse(dar$p_val_adj < 0.05 & dar$avg_log2FC < 0, "closed_in_LOW",
            ifelse(dar$p_val_adj < 0.05 & dar$avg_log2FC > 0, "open_in_LOW", "ns"))
dar$lab <- ifelse(toupper(dar$gene_name) %in% toupper(c("TCF7", "LEF1", "SELL", "CCR7")) &
                  dar$p_val_adj < 0.05, dar$gene_name, NA)
p <- ggplot(dar, aes(avg_log2FC, neglog10p, color = cat)) +
  geom_point(size = 1, alpha = 0.6) +
  ggrepel::geom_text_repel(aes(label = lab), size = 3, color = "black",
                           max.overlaps = 25) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, color = "grey50") +
  scale_color_manual(values = c(ns = "grey75",
                                closed_in_LOW = COL_LOW, open_in_LOW = COL_HIGH),
                     name = "FDR<0.05") +
  labs(x = "avg log2FC  (LOW / HIGH)", y = "-log10 p",
       title = "Differential accessible regions: Naive CD8 LOW vs HIGH",
       subtitle = paste0(nrow(sig), " significant DAR (FDR<0.05)")) +
  theme_paper
save_pdf(p, file.path(OUT, "52_DAR_volcano.pdf"), w = 7, h = 6)

cat("[52] done.\n")
