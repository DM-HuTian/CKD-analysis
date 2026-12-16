# ============================================================
# F3 v12 patch — two cosmetic fixes, no recomputation
#
# 1. panel b: the "glycolysis" legend key renders with no glyph, because no
#    glycolytic gene reaches P < 0.01 and there is nothing for ggplot to draw
#    the key from. An empty key reads as a rendering fault; the subtitle
#    already states the fact, so the class comes out of the legend.
# 2. panel c: XMAX already reserves 30% of the range for the NES column and
#    the scale expansion then added another 34% on top, leaving a wide gap
#    between the longest bar and the labels.
#
# Reuses the objects F3_figure_v12.R left in the session. Paste into R.
# ============================================================
stopifnot(exists("dv"), exists("ed"), exists("pGSEA"), exists("pGene"), exists("pA"))

pC <- ggplot(dv, aes(log2FoldChange, -log10(pvalue))) +
  geom_hline(yintercept = 2, colour = "grey85", linewidth = .3, linetype = "22") +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = .3) +
  geom_point(data = subset(dv, !sig), colour = "grey87", size = .45) +
  geom_point(data = subset(dv, sig & cls == "other"), colour = "grey62", size = .6) +
  geom_point(data = subset(dv, sig & cls != "other" & cls != CLS_LV[5]),
             aes(colour = cls), size = 1.6) +
  geom_point(data = subset(dv, sig & cls == CLS_LV[5]),
             aes(colour = cls), shape = 21, fill = NA, size = 1.7, stroke = .5) +
  geom_text_repel(data = lab, aes(label = gene), size = 1.85, fontface = "italic",
                  segment.size = .22, min.segment.length = 0, box.padding = .14,
                  max.overlaps = 30) +
  scale_colour_manual(values = CLSCOL, name = NULL, drop = FALSE,
                      breaks = setdiff(names(CLSCOL), "glycolysis")) +
  labs(x = "log2 fold change (LOW / HIGH mGFR), batch-controlled", y = "-log10 P",
       subtitle = sprintf("no gene passes FDR; %d genes at P < 0.01; no single glycolytic transcript among them",
                          sum(dv$sig))) +
  theme(legend.position = "bottom", legend.margin = margin(t = -4),
        legend.text = element_text(size = 4.6),
        plot.subtitle = element_text(size = 4.4, colour = "grey45")) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE,
                               override.aes = list(size = 1.8)))

pD <- ggplot(ed, aes(-log10(padj), label, fill = cat)) +
  geom_vline(xintercept = -log10(0.05), colour = "grey35", linetype = "22", linewidth = .35) +
  geom_col(width = .66) +
  geom_text(aes(x = XMAX, label = sprintf("NES %+.2f", NES)), hjust = 1,
            size = 1.7, colour = "grey25") +
  geom_text(aes(x = -Inf, label = comp), hjust = -0.25, size = 1.5, colour = "grey99") +
  scale_fill_manual(values = c(metabolic = "#4393C3", inflammation = "#E08214",
                               ageing = "#B2182B"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, .02)), limits = c(0, XMAX)) +
  labs(x = "-log10 adjusted P", y = NULL,
       subtitle = "white: leading-edge ribosomal / immediate-early genes") +
  theme(axis.text.y = element_text(size = 5, lineheight = .88), legend.position = "bottom",
        legend.margin = margin(t = -4), legend.text = element_text(size = 5),
        plot.subtitle = element_text(size = 4.4, colour = "grey45"),
        plot.margin = margin(10, 10, 3, 3))

fig3 <- (pA + pC) / (pD + pGSEA) / pGene +
  plot_layout(heights = c(1, 1, .72)) +
  plot_annotation(tag_levels = "a", theme = theme(plot.margin = margin(3, 2, 2, 2))) &
  theme(plot.tag = element_text(size = 9, face = "bold", family = FONT),
        plot.tag.position = c(0, 1))
grDevices::cairo_pdf(file.path(path.expand(OUT), "Figure3_v12.pdf"), width = W, height = H)
print(fig3); dev.off()
png(file.path(path.expand(OUT), "Figure3_v12.png"), width = W, height = H, units = "in", res = 400)
print(fig3); dev.off()
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(file.path(path.expand(OUT), "Figure3_v12.svg"), width = W, height = H)
  print(fig3); dev.off() }
cat("re-exported ->", file.path(OUT, "Figure3_v12.pdf"), "\n")
