# ============================================================
# Figure 1 — scATAC panels (h, i) + final composed figure
# RUN AFTER F1_rebuild.R in the SAME R session (reuses pA..pG, qc, theme, COL_*).
# scATAC = 4 samples (2 HIGH vs 2 LOW). Descriptive atlas only — NO group P values.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Signac)
  library(ggplot2); library(patchwork); library(dplyr); library(ggrepel); library(scales)
})

ATAC_RDS <- "~/brain/HIAC_v2_output/05_scATAC/44G_atac_with_links.rds"
if (!exists("atac") || !inherits(atac, "Seurat")) atac <- readRDS(ATAC_RDS)

# ---- collapse fine predicted.id -> coarse types (echo RNA palette) ----
coarse <- function(x) {
  x <- as.character(x)
  dplyr::case_when(
    grepl("monocyte", x, ignore.case = TRUE)                     ~ "Monocytes",
    grepl("dendritic", x, ignore.case = TRUE)                    ~ "Dendritic cells",
    grepl("killer", x, ignore.case = TRUE)                       ~ "NK cells",
    grepl("B cells|Plasmablast", x, ignore.case = TRUE)          ~ "B cells",
    grepl("neutrophil|basophil", x, ignore.case = TRUE)          ~ "Granulocytes",
    grepl("Progenitor", x, ignore.case = TRUE)                   ~ "Progenitor",
    grepl("CD8", x)                                              ~ "CD8 T cells",
    grepl("CD4|Th1|Th2|Th17|regulatory|Follicular|helper", x, ignore.case = TRUE) ~ "CD4 T cells",
    grepl("T cells|MAIT|gd T", x, ignore.case = TRUE)            ~ "Other T cells",
    TRUE ~ "Other")
}
atac$coarse <- coarse(atac$predicted.id)

pal_atac <- c("CD8 T cells"="#3C77AF", "CD4 T cells"="#8FC0E0", "Other T cells"="#1F4E79",
              "NK cells"="#00A087", "Monocytes"="#E8802A", "Dendritic cells"="#F5C26B",
              "B cells"="#E64B35", "Granulocytes"="#C9C9C9", "Progenitor"="#8E6FB0",
              "Other"="#8A8A8A")

# ---- panel h: ATAC UMAP (umap.harmony), coloured by coarse type ----
emA <- as.data.frame(Embeddings(atac, "umap.harmony"))[, 1:2]
colnames(emA) <- c("d1","d2"); emA$cell <- atac$coarse
emA <- emA[!is.na(emA$cell), ]
labA <- emA %>% group_by(cell) %>% summarise(d1 = median(d1), d2 = median(d2), .groups="drop")
nA <- sprintf("%s cells | %d samples (2 vs 2)", format(nrow(emA), big.mark=","),
              length(unique(atac$sample)))
pH <- ggplot(emA, aes(d1, d2, colour = cell)) +
  geom_point(size = .18, alpha = .6, stroke = 0, shape = 16) +
  geom_text_repel(data = labA, aes(label = cell), size = 1.9, family = FONT, colour = "black",
                  box.padding = .12, point.padding = 0, min.segment.length = .2,
                  segment.size = .18, max.overlaps = 40) +
  annotate("text", x = -Inf, y = Inf, label = nA, hjust = -0.06, vjust = 1.4,
           size = 1.85, family = FONT, colour = "grey35") +
  scale_colour_manual(values = pal_atac) +
  coord_cartesian(xlim = quantile(emA$d1, c(.006,.994)), ylim = quantile(emA$d2, c(.006,.994))) +
  labs(x = "ATAC UMAP 1", y = "ATAC UMAP 2", title = NULL) +
  theme(legend.position = "none", axis.text = element_blank(), axis.ticks = element_blank(),
        axis.title = element_text(size = BASE - 0.5))

# ---- panel i: gene activity (GA) dot plot — chromatin echoes RNA markers ----
DefaultAssay(atac) <- "GA"
gam <- intersect(c("CD3D","CD8A","IL7R","NKG7","GNLY","CD14","LYZ","FCGR3A",
                   "MS4A1","CD79A","FCER1A"), rownames(atac[["GA"]]))
Idents(atac) <- factor(atac$coarse, levels = names(pal_atac))
pI <- DotPlot(atac, features = gam, assay = "GA") +
  scale_colour_gradient2(low = "#3C5488", mid = "grey93", high = "#E64B35", midpoint = 0,
                         name = "Gene\nactivity") +
  scale_size(range = c(0, 3.2), name = "% cells") +
  labs(x = NULL, y = NULL) +
  guides(colour = guide_colourbar(barwidth = unit(2,"mm"), barheight = unit(12,"mm"), order=1),
         size = guide_legend(order = 2)) +
  theme_nat() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 5),
        axis.text.y = element_text(size = 5.2), legend.key.size = unit(2.4,"mm"))

# ============================================================
# final composed Figure 1 (a b | c | d e | f | g h)
# a design, b clinical, c mGFR axis, d RNA UMAP, e markers,
# f per-donor composition, g ATAC UMAP, h gene-activity
# ============================================================
rowB <- wrap_elements(full = pB + pBs + plot_layout(widths = c(3, 1.05)))
fig1 <- (pA + rowB + plot_layout(widths = c(.72, 1.28))) /
        (wrap_elements(full = pC)) /
        (pD + pE + plot_layout(widths = c(1.25, 1))) /
        (wrap_elements(full = pF)) /
        (pH + pI + plot_layout(widths = c(1.15, 1))) +
  plot_layout(heights = c(.78, .58, 1.0, .62, 1.0)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 9, face = "bold", family = FONT),
        plot.tag.position = c(0, 1))

W <- 183/25.4; H <- 270/25.4
grDevices::cairo_pdf(file.path(OUT, "Figure1_full.pdf"), width = W, height = H); print(fig1); dev.off()
png(file.path(OUT, "Figure1_full.png"), width = W, height = H, units = "in", res = 300); print(fig1); dev.off()
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(file.path(OUT, "Figure1_full.svg"), width = W, height = H); print(fig1); dev.off()
}
cat("Full Figure 1 (with scATAC) ->", file.path(OUT, "Figure1_full.pdf"), "\n")

# source data for ATAC panel
write.csv(as.data.frame(table(sample = atac$sample, type = atac$coarse)),
          file.path(OUT, "SourceData_F1_ATAC_composition.csv"), row.names = FALSE)
