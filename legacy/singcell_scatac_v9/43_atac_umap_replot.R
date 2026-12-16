# 重画 ATAC UMAP, 让颜色不淡
suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(patchwork); library(ggrepel)
})

# 9 lineage 配色 (跟 scRNA 一致)
COL_LINEAGE_NAMED <- c(
  "CD4 T cells" = "#1F77B4", "CD8 T cells" = "#56B4E9",
  "Treg cells" = "#CC79A7", "Other T cells" = "#0099A8",
  "NK cells" = "#009E73", "B cells" = "#E69F00",
  "Monocytes" = "#8C510A", "Dendritic cells" = "#F0E442",
  "Other cells" = "#BDBDBD")

# ============================================================
# 提取 UMAP coords + label, 用 ggplot 直接画 (不走 DimPlot raster)
# ============================================================
emb <- Embeddings(atac_merged, "umap.harmony")
df <- data.frame(
  UMAP_1 = emb[,1], UMAP_2 = emb[,2],
  predicted_ct = atac_merged$predicted.id,
  predicted_lineage = factor(atac_merged$predicted_lineage,
                             levels = names(COL_LINEAGE_NAMED)),
  prediction_score = atac_merged$prediction.score.max,
  sample = atac_merged$sample,
  group = atac_merged$group)

# centroid for labels
cent_lin <- df %>%
  dplyr::group_by(predicted_lineage) %>%
  dplyr::summarise(UMAP_1 = median(UMAP_1),
                   UMAP_2 = median(UMAP_2),
                   n = dplyr::n(), .groups = "drop")
cent_ct <- df %>%
  dplyr::group_by(predicted_ct) %>%
  dplyr::summarise(UMAP_1 = median(UMAP_1),
                   UMAP_2 = median(UMAP_2),
                   n = dplyr::n(), .groups = "drop") %>%
  dplyr::filter(n >= 100)   # 只标大 cluster

theme_dr <- function() {
  theme_void(base_size = 11) +
    theme(plot.margin = margin(15,15,15,15),
          legend.title = element_text(size = 10, face = "bold"),
          legend.text = element_text(size = 9),
          legend.key.size = unit(0.42, "cm"))
}

# Panel A: lineage (9 类大色块)
p_lin <- ggplot(df, aes(UMAP_1, UMAP_2)) +
  geom_point(aes(color = predicted_lineage), size = 0.6, alpha = 0.9) +
  scale_color_manual(values = COL_LINEAGE_NAMED, name = "Major lineage",
                     guide = guide_legend(override.aes = list(size = 4, alpha = 1))) +
  geom_label_repel(data = cent_lin,
                   aes(label = predicted_lineage),
                   size = 4, fontface = "bold", color = "grey15",
                   fill = alpha("white", 0.85), label.size = 0,
                   label.padding = unit(0.18, "lines"),
                   box.padding = 0.3, max.overlaps = Inf, seed = 42) +
  ggtitle("scATAC: predicted lineage") +
  theme_dr() +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5))

# Panel B: fine ct (29 类, 用 lineage 着色 + 数字标签)
# 用每个 ct 内的颜色变化, 同 lineage 同色
ct_order <- df %>%
  dplyr::group_by(predicted_ct, predicted_lineage) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::arrange(predicted_lineage, dplyr::desc(n)) %>%
  dplyr::mutate(num = dplyr::row_number())

ct_pal <- character(0)
for (lin in names(COL_LINEAGE_NAMED)) {
  cts <- ct_order %>% dplyr::filter(predicted_lineage == lin) %>%
    dplyr::pull(predicted_ct)
  if (length(cts) == 0) next
  base <- COL_LINEAGE_NAMED[lin]
  if (length(cts) == 1) ct_pal[cts] <- base
  else ct_pal[cts] <- colorRampPalette(c(base, "white"))(length(cts)+2)[seq_len(length(cts))]
}

df$predicted_ct <- factor(df$predicted_ct, levels = ct_order$predicted_ct)
cent_ct$num <- ct_order$num[match(cent_ct$predicted_ct, ct_order$predicted_ct)]

p_ct <- ggplot(df, aes(UMAP_1, UMAP_2)) +
  geom_point(aes(color = predicted_ct), size = 0.6, alpha = 0.85) +
  scale_color_manual(values = ct_pal, name = "Cell type",
                     guide = guide_legend(override.aes = list(size = 3, alpha = 1),
                                          ncol = 1)) +
  geom_label_repel(data = cent_ct, aes(label = num),
                   size = 3, fontface = "bold", color = "grey15",
                   fill = alpha("white", 0.9), label.size = 0.2,
                   box.padding = 0.15, max.overlaps = Inf, seed = 42) +
  ggtitle("scATAC: predicted cell type (29)") +
  theme_dr() +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.3, "cm"))

# Panel C: prediction score (viridis, 颜色显眼)
p_score <- ggplot(df, aes(UMAP_1, UMAP_2)) +
  geom_point(aes(color = prediction_score), size = 0.6, alpha = 0.85) +
  scale_color_viridis_c(option = "viridis", name = "Score",
                        limits = c(0, 1)) +
  ggtitle("scATAC: prediction score (max)") +
  theme_dr() +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5))

cairo_pdf(file.path(OUT_ATAC, "43_UMAP_predicted_ct.pdf"),
          width = 22, height = 6.5)
print(p_lin | p_ct | p_score); dev.off()

# ============================================================
# 编号对照表
# ============================================================
write.csv(ct_order %>% dplyr::select(num, predicted_lineage, predicted_ct, n),
          file.path(OUT_ATAC, "43_ct_number_legend.csv"),
          row.names = FALSE)

# ============================================================
# bonus: prediction score 分布直方图 + per-ct
# ============================================================
p_hist <- ggplot(df, aes(prediction_score)) +
  geom_histogram(bins = 50, fill = "#56B4E9", color = "white",
                 linewidth = 0.2) +
  geom_vline(xintercept = 0.5, linetype = "dashed",
             color = "red", linewidth = 0.4) +
  labs(x = "Prediction score (max)",
       y = "Number of cells",
       title = "scATAC label transfer score distribution",
       subtitle = sprintf("median = %.2f; %.1f%% cells > 0.5",
                          median(df$prediction_score),
                          100 * mean(df$prediction_score > 0.5))) +
  theme_classic(base_size = 11)

cairo_pdf(file.path(OUT_ATAC, "43_prediction_score_hist.pdf"),
          width = 7, height = 4)
print(p_hist); dev.off()

cat("\n[43 重画] 完成\n")
print(list.files(OUT_ATAC, pattern = "^43_"))
cat("\n编号对照表前 10 行:\n")
print(head(ct_order, 10))