# ============================================================
# Multiome concordance panel (RNA vs ATAC composition) — for MAIN figure
# Self-contained: needs obj (RNA) and atac (ATAC) in memory, plus theme_nat/BASE/FONT/OUT.
# If run standalone, it redefines the minimal helpers below.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(patchwork); library(dplyr); library(tidyr)
  library(ggrepel); library(scales)
})

# ---- minimal env (only defined if not already present) ----
if (!exists("OUT"))  OUT  <- "~/brain/HIAC_v2_output/REBUILD/F1"
if (!exists("FONT")) FONT <- "sans"
if (!exists("BASE")) BASE <- 7
if (!exists("theme_nat")) {
  theme_nat <- function(base = BASE) theme_classic(base_size = base, base_family = FONT) +
    theme(axis.line = element_line(linewidth = .4), axis.ticks = element_line(linewidth = .4),
          axis.text = element_text(colour = "black", size = base - 1),
          axis.title = element_text(size = base), legend.title = element_text(size = base - 1),
          legend.text = element_text(size = base - 1.5), legend.key.size = unit(2.6, "mm"),
          panel.grid = element_blank(), plot.margin = margin(3,3,3,3))
}
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
if (!exists("obj"))  obj  <- readRDS("~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds")
if (!exists("atac")) atac <- readRDS("~/brain/HIAC_v2_output/05_scATAC/44G_atac_with_links.rds")

# ---- coarse maps to a common label space ----
rna_cell  <- as.character(obj@meta.data$final_celltype)
rna_common <- dplyr::recode(rna_cell,
  "T cells"="T cells","CD4 Effector Memory T cells"="T cells","NKT cells"="T cells",
  "NK cells"="NK cells","Classical monocytes"="Monocytes","Non-classical monocytes"="Monocytes",
  "Myeloid dendritic cells"="Dendritic cells","Plasmacytoid dendritic cells"="Dendritic cells",
  "B cells"="B cells","Plasmablasts"="B cells","Neutrophils"="Granulocytes","Platelets"="Other")

atac_pred <- as.character(atac$predicted.id)
atac_common <- dplyr::case_when(
  grepl("monocyte", atac_pred, ignore.case=TRUE)             ~ "Monocytes",
  grepl("dendritic", atac_pred, ignore.case=TRUE)            ~ "Dendritic cells",
  grepl("killer", atac_pred, ignore.case=TRUE)               ~ "NK cells",
  grepl("B cells|Plasmablast", atac_pred, ignore.case=TRUE)  ~ "B cells",
  grepl("neutrophil|basophil", atac_pred, ignore.case=TRUE)  ~ "Granulocytes",
  grepl("CD8|CD4|Th1|Th2|Th17|regulatory|Follicular|helper|MAIT|gd T|T cells", atac_pred, ignore.case=TRUE) ~ "T cells",
  TRUE ~ "Other")

common_lev <- c("T cells","NK cells","B cells","Monocytes","Dendritic cells","Granulocytes","Other")
pal_common <- c("T cells"="#3C77AF","NK cells"="#00A087","B cells"="#E64B35","Monocytes"="#E8802A",
                "Dendritic cells"="#F5C26B","Granulocytes"="#C9C9C9","Other"="#8A8A8A")

rna_comp  <- as.data.frame(prop.table(table(factor(rna_common,  common_lev))))
atac_comp <- as.data.frame(prop.table(table(factor(atac_common, common_lev))))
names(rna_comp) <- c("type","scRNA"); names(atac_comp) <- c("type","scATAC")
conc <- left_join(rna_comp, atac_comp, by = "type")

# ---- statistics ----
# Lin's concordance correlation coefficient
lin_ccc <- function(x, y) {
  mx <- mean(x); my <- mean(y); vx <- var(x)*(length(x)-1)/length(x); vy <- var(y)*(length(y)-1)/length(y)
  sxy <- mean((x-mx)*(y-my))
  2*sxy / (vx + vy + (mx-my)^2)
}
ccc <- lin_ccc(conc$scRNA, conc$scATAC)
sp  <- suppressWarnings(cor(conc$scRNA, conc$scATAC, method = "spearman"))
cat(sprintf("\nCCC = %.3f | Spearman rho = %.3f\n", ccc, sp))
write.csv(conc, file.path(OUT, "SourceData_F1_multiome_concordance.csv"), row.names = FALSE)

# ---- panel a: side-by-side composition ----
mm <- bind_rows(transform(rna_comp,  modality="scRNA",  frac=scRNA)[,c("type","modality","frac")],
                transform(atac_comp, modality="scATAC", frac=scATAC)[,c("type","modality","frac")]) %>%
  mutate(type = factor(type, common_lev), modality = factor(modality, c("scRNA","scATAC")))
pM1 <- ggplot(mm, aes(modality, frac, fill = type)) +
  geom_col(width = .62, linewidth = 0) +
  scale_fill_manual(values = pal_common, name = NULL) +
  scale_y_continuous(expand = c(0,0), labels = percent_format(1)) +
  labs(x = NULL, y = "Fraction of cells") +
  guides(fill = guide_legend(ncol = 1, keyheight = unit(2.4,"mm"))) +
  theme_nat() + theme(legend.position = "right", legend.text = element_text(size = 5.5))

# ---- panel b: concordance on log-log axes with CCC + Spearman ----
lim <- range(c(conc$scRNA, conc$scATAC)); lim[1] <- max(lim[1], 3e-3)
sub <- sprintf("Lin's CCC = %.2f | Spearman ρ = %.2f", ccc, sp)
pM2 <- ggplot(conc, aes(scRNA, scATAC)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = .35) +
  geom_point(aes(colour = type), size = 2) +
  geom_text_repel(aes(label = type), size = 1.9, family = FONT, max.overlaps = 20,
                  min.segment.length = .2, segment.size = .18) +
  scale_colour_manual(values = pal_common, guide = "none") +
  scale_x_log10(labels = percent_format(1), limits = lim) +
  scale_y_log10(labels = percent_format(1), limits = lim) +
  annotation_logticks(sides = "bl", size = .25, short = unit(.4,"mm"),
                      mid = unit(.7,"mm"), long = unit(1,"mm")) +
  labs(x = "scRNA fraction (log)", y = "scATAC fraction (log)", subtitle = sub) +
  theme_nat() + theme(plot.subtitle = element_text(size = BASE - 1.5))

multi <- (pM1 | pM2) + plot_layout(widths = c(1, 1.15)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))
grDevices::cairo_pdf(file.path(OUT,"F1_multiome.pdf"), width=183/25.4, height=72/25.4); print(multi); dev.off()
png(file.path(OUT,"F1_multiome.png"), width=183/25.4, height=72/25.4, units="in", res=300); print(multi); dev.off()
if (requireNamespace("svglite", quietly=TRUE)) { svglite::svglite(file.path(OUT,"F1_multiome.svg"), width=183/25.4, height=72/25.4); print(multi); dev.off() }
cat("multiome concordance ->", file.path(OUT,"F1_multiome.pdf"), "\n")
