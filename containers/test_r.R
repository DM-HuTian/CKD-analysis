# test_r.R - Test of the built image (%test in hiac.def; also: singularity exec hiac.sif Rscript /opt/hiac/test_r.R).
# 1. The main analysis packages load. 2. ggplot2 draws the kinds of panels the workflow draws (theme and elements,
#    facets, error bars, jitter, repelled labels, colour bars, patchwork), on the PDF device the workflow uses.
#    Loading alone does not show whether ggplot2 and S7 fit together; drawing does.
for (p in c("Seurat", "Signac", "DESeq2", "CellChat", "glmmTMB", "fgsea", "decoupleR")) library(p, character.only = TRUE)
cat("R packages OK\n")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggrepel) })
theme_set(theme_classic(base_size = 7, base_family = "sans") +
  theme(axis.line = element_line(linewidth = .4), axis.ticks.length = unit(1.4, "pt"),
        axis.text = element_text(colour = "black", size = 6), legend.key.size = unit(2.6, "mm"),
        legend.margin = margin(0, 0, 0, 0), strip.background = element_blank(), plot.title = element_blank(),
        plot.margin = margin(3, 3, 3, 3), panel.grid = element_blank()))
set.seed(1)
d <- data.frame(group = rep(c("HIGH", "LOW"), each = 6), var = rep(c("Age (y)", "BMI (kg m⁻²)"), 6), val = runif(12, 20, 80),
                u1 = rnorm(12), u2 = rnorm(12), lab = letters[1:12], pct = runif(12, 0, 100), sc = rnorm(12))
bars <- aggregate(val ~ var + group, d, mean)
p1 <- ggplot() + geom_col(data = bars, aes(group, val, fill = group), width = .62) +
  geom_errorbar(data = bars, aes(group, ymin = val - 5, ymax = val + 5), width = .18, linewidth = .35) +
  geom_point(data = d, aes(group, val), position = position_jitter(width = .11, height = 0, seed = 1), shape = 21, fill = "white") +
  facet_wrap(~ var, scales = "free_y") + scale_y_continuous(expand = expansion(mult = c(0, .26))) +
  scale_x_discrete(labels = c(HIGH = "High", LOW = "Low")) + labs(x = NULL, y = NULL) + theme(legend.position = "none")
p2 <- ggplot(d, aes(u1, u2, colour = group)) + geom_point(size = .5) +
  geom_text_repel(aes(label = lab), size = 2, colour = "black", seed = 1, max.overlaps = 40) +
  annotate("text", x = -Inf, y = Inf, label = "12 cells", hjust = -.06, vjust = 1.4, size = 1.9) +
  annotate("segment", x = 0, xend = 1, y = 0, yend = 1, arrow = arrow(length = unit(1.1, "mm"), type = "closed")) +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
p3 <- ggplot(d, aes(var, lab)) + geom_point(aes(size = pct, colour = sc)) +
  scale_colour_gradient2(low = "#3C5488", mid = "grey93", high = "#E64B35", midpoint = 0) + scale_size(range = c(0, 3.2)) +
  guides(colour = guide_colourbar(barwidth = unit(2, "mm"), barheight = unit(12, "mm"), order = 1), size = guide_legend(order = 2)) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5))
p4 <- ggplot(d, aes(group, val, fill = group)) + geom_violin(scale = "width", linewidth = .2) + theme_void()
f <- tempfile(fileext = ".pdf")
if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf(f, 7, 4) else grDevices::pdf(f, 7, 4)
g <- patchworkGrob(p1 + p2 + p3 + p4 + plot_layout(widths = c(3, 2, 2, 1)) + plot_annotation(tag_levels = "a") &
                   theme(plot.tag = element_text(size = 8, face = "bold")))
grid::grid.draw(g); invisible(dev.off()); unlink(f)
cat("ggplot2 OK\n")
