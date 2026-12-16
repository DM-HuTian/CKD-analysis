# ============================================================
# Three optional/supplementary panels.
# RUN AFTER F1_all.R in the SAME session (reuses obj, atac, meta, qc,
# pal_ct, pal_atac, coarse(), theme, COL_*, BASE, FONT, OUT).
# Outputs: SuppFig_multiome.pdf, SuppFig_cellcount.pdf, SuppFig_featureplots.pdf
# ============================================================

suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(scales)
})

# ============================================================
# (1) Multiome overview — RNA vs ATAC coarse-type composition, side by side
# Shows both modalities recover the same populations at similar proportions.
# ============================================================
rna_coarse_map <- c(
  "T cells"="T cells", "CD4 Effector Memory T cells"="T cells", "NKT cells"="T cells",
  "NK cells"="NK cells", "Classical monocytes"="Monocytes", "Non-classical monocytes"="Monocytes",
  "Myeloid dendritic cells"="Dendritic cells", "Plasmacytoid dendritic cells"="Dendritic cells",
  "B cells"="B cells", "Plasmablasts"="B cells", "Neutrophils"="Granulocytes", "Platelets"="Other")
# ATAC coarse -> same coarse space (collapse CD4/CD8/Other T -> T cells)
atac_to_common <- function(x) dplyr::recode(x,
  "CD8 T cells"="T cells", "CD4 T cells"="T cells", "Other T cells"="T cells",
  "Monocytes"="Monocytes", "Dendritic cells"="Dendritic cells", "NK cells"="NK cells",
  "B cells"="B cells", "Granulocytes"="Granulocytes", "Progenitor"="Other", "Other"="Other")

common_lev <- c("T cells","NK cells","B cells","Monocytes","Dendritic cells","Granulocytes","Other")
pal_common <- c("T cells"="#3C77AF","NK cells"="#00A087","B cells"="#E64B35","Monocytes"="#E8802A",
                "Dendritic cells"="#F5C26B","Granulocytes"="#C9C9C9","Other"="#8A8A8A")

rna_comp <- data.frame(type = rna_coarse_map[meta$.cell]) %>% count(type) %>%
  mutate(frac = n/sum(n), modality = "scRNA")
atac_comp <- data.frame(type = atac_to_common(atac$coarse)) %>% filter(!is.na(type)) %>%
  count(type) %>% mutate(frac = n/sum(n), modality = "scATAC")
mm <- bind_rows(rna_comp, atac_comp) %>%
  mutate(type = factor(type, common_lev), modality = factor(modality, c("scRNA","scATAC")))

pM1 <- ggplot(mm, aes(modality, frac, fill = type)) +
  geom_col(width = .6, linewidth = 0) +
  scale_fill_manual(values = pal_common, name = NULL) +
  scale_y_continuous(expand = c(0,0), labels = percent_format(1)) +
  labs(x = NULL, y = "Fraction of cells") +
  guides(fill = guide_legend(ncol = 1, keyheight = unit(2.4,"mm"))) +
  theme_nat() + theme(legend.position = "right", legend.text = element_text(size = 5.5))

# concordance scatter: RNA fraction vs ATAC fraction per common type
conc <- mm %>% select(type, modality, frac) %>% pivot_wider(names_from = modality, values_from = frac)
r_pear <- cor(conc$scRNA, conc$scATAC)
pM2 <- ggplot(conc, aes(scRNA, scATAC)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = .35) +
  geom_point(aes(colour = type), size = 2) +
  ggrepel::geom_text_repel(aes(label = type), size = 1.9, family = FONT, max.overlaps = 20) +
  scale_colour_manual(values = pal_common, guide = "none") +
  scale_x_continuous(labels = percent_format(1)) + scale_y_continuous(labels = percent_format(1)) +
  labs(x = "scRNA fraction", y = "scATAC fraction",
       subtitle = sprintf("Pearson r = %.2f", r_pear)) +
  theme_nat() + theme(plot.subtitle = element_text(size = BASE-1.5))

multi <- (pM1 | pM2) + plot_layout(widths = c(1, 1.1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
grDevices::cairo_pdf(file.path(OUT,"SuppFig_multiome.pdf"), width=183/25.4, height=75/25.4); print(multi); dev.off()
png(file.path(OUT,"SuppFig_multiome.png"), width=183/25.4, height=75/25.4, units="in", res=300); print(multi); dev.off()
cat("multiome overview ->", OUT, "\n")

# ============================================================
# (2) Cell-type x donor count heatmap (data completeness)
# log10 cells; shows every donor has every major type.
# ============================================================
cc <- meta %>% count(.donor, .cell) %>%
  mutate(.donor = factor(.donor, levels = qc$.donor[order(qc$group, qc$.donor)]),
         .cell  = factor(.cell,  levels = rev(names(pal_ct))),
         l10 = log10(n + 1))
dcol <- ifelse(qc$group[match(levels(cc$.donor), qc$.donor)]=="HIGH", COL_HIGH, COL_LOW)
pCnt <- ggplot(cc, aes(.donor, .cell, fill = l10)) +
  geom_tile(colour = "white", linewidth = .3) +
  geom_text(aes(label = n), size = 1.5, family = FONT, colour = "grey15") +
  scale_fill_gradient(low = "#f2f7fb", high = "#2166AC", name = expression(log[10]~"(cells+1)")) +
  scale_x_discrete(expand = c(0,0)) + scale_y_discrete(expand = c(0,0)) +
  labs(x = NULL, y = NULL) +
  theme_nat() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 5.5, colour = dcol, face = "bold"),
        axis.text.y = element_text(size = 5.5),
        legend.position = "right", legend.key.width = unit(2.4,"mm"))
grDevices::cairo_pdf(file.path(OUT,"SuppFig_cellcount.pdf"), width=183/25.4, height=95/25.4); print(pCnt); dev.off()
png(file.path(OUT,"SuppFig_cellcount.png"), width=183/25.4, height=95/25.4, units="in", res=300); print(pCnt); dev.off()
cat("cell-count heatmap ->", OUT, "\n")

# ============================================================
# (3) Marker FeaturePlots on RNA UMAP (lineage anchors)
# ============================================================
feats <- intersect(c("CD3D","CD8A","IL7R","NKG7","CD14","LYZ","MS4A1","FCER1A"),
                   rownames(obj[["RNA"]]))
embF <- as.data.frame(Embeddings(obj, "umap"))[,1:2]; colnames(embF) <- c("d1","d2")
expr <- FetchData(obj, vars = feats, layer = "data")
xr <- quantile(embF$d1, c(.006,.994)); yr <- quantile(embF$d2, c(.006,.994))
fp_list <- lapply(feats, function(g) {
  df <- data.frame(d1=embF$d1, d2=embF$d2, val=expr[[g]])
  df <- df[order(df$val), ]
  ggplot(df, aes(d1, d2, colour = val)) +
    geom_point(size = .12, alpha = .7, stroke = 0, shape = 16) +
    scale_colour_gradient(low = "grey88", high = "#B2182B", name = NULL) +
    coord_cartesian(xlim = xr, ylim = yr) +
    labs(title = g, x = NULL, y = NULL) +
    theme_void(base_family = FONT) +
    theme(plot.title = element_text(size = 6.5, face = "italic", hjust = .5, margin = margin(b=1)),
          legend.position = "none", plot.margin = margin(1,1,1,1))
})
fp <- wrap_plots(fp_list, nrow = 2) + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold", family = FONT))
grDevices::cairo_pdf(file.path(OUT,"SuppFig_featureplots.pdf"), width=183/25.4, height=95/25.4); print(fp); dev.off()
png(file.path(OUT,"SuppFig_featureplots.png"), width=183/25.4, height=95/25.4, units="in", res=300); print(fp); dev.off()
cat("feature plots ->", OUT, "\n")
