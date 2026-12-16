# 4_annotate.R - Donor metadata, SingleR labels and the v9 manual labels; cell and donor tables.
# Reproduces add_metadata.R and add_singleR.R (-> HIGH_vs_LOW_celltypenew_with_meta_singleR.rds).
# donor_label_source "v9" uses the v9 donor labels, "sample_sheet" the labels in samples.tsv; the two agree since
# samples.tsv took the v9 library assignment of LOW2 and LOW3 (2026-12-16; the clinical Sample-ID column swaps them).
# Depth batch: k-means (k = 2) of log10 median genes per cell per donor.
# Panels: Fig. 1a-e (design; age, BMI, sex; mGFR; UMAP; lineage markers); Supplementary Fig. 1a-c (QC of the
#         cells kept, the 29 SingleR labels); Supplementary Fig. 2a-c (depth batch: partition, depth vs mGFR,
#         depth by group; 2d is drawn in step 7). Supplementary Table 1 (cell counts and donor-level QC).
# In : processed/scrna/3_integrate/scrna_integrated.rds; inputs$donor_clinical; inputs$v9_cells;
#      results/scrna/2_qc/qc_summary.csv
# Out: processed/scrna/4_annotate/scrna_annotated.rds;
#      results/scrna/4_annotate/{cells.csv.gz, donors.csv, marker_expression.csv}; results/tables/SuppTable1_cells_qc.csv;
#      results/panels/{Fig1a-e, FigS1a-c, FigS2a-c}
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); p <- cfg$params$scrna
d <- hiac_step(cfg, "4_annotate"); out_rds <- file.path(d[["proc"]], "scrna_annotated.rds")
f_cells <- file.path(d[["res"]], "cells.csv.gz"); f_don <- file.path(d[["res"]], "donors.csv")
f_mk <- file.path(d[["res"]], "marker_expression.csv")

if (!panels_only()) {
  suppressPackageStartupMessages({ library(Seurat); library(SingleR); library(BiocParallel) })
  unlink(out_rds)
  obj <- readRDS(file.path(hiac_out(cfg, "processed", "scrna"), "3_integrate", "scrna_integrated.rds"))
  fz <- read.delim(hiac_path(cfg, "inputs", "v9_cells"))

  # Donor label and clinical data
  obj$library <- as.character(obj$orig.ident)
  map <- unique(fz[, c("library", "v9_label")])
  obj$donor <- if (identical(p$donor_label_source, "v9")) map$v9_label[match(obj$library, map$library)] else obj$library
  clin <- read.delim(hiac_path(cfg, "inputs", "donor_clinical"))
  m <- clin[match(obj$donor, clin$donor_label), ]
  stopifnot(!anyNA(m$donor_label))
  obj$group <- sub("[0-9]+$", "", obj$donor)
  for (v in c("mGFR", "age", "sex", "height_cm", "weight_kg", "bmi")) obj[[v]] <- m[[v]]

  # v9 manual labels, matched by library and barcode
  i <- match(paste(obj$library, core_bc(colnames(obj))), paste(fz$library, fz$barcode))
  if (mean(is.na(i)) > 0.001) stop("cells do not match inputs$v9_cells by library and barcode: samples.tsv changed ",
                                   "after step 2 was run; rerun from step 2")
  for (v in c("final_celltype", "customclassif", "v9_cluster")) obj[[v]] <- fz[[v]][i]

  # SingleR as in add_singleR.R: log-normalized RNA, Monaco fine labels
  ref <- celldex::MonacoImmuneData()
  pred <- SingleR(LayerData(obj, assay = "RNA", layer = "data"), ref, labels = ref$label.fine, assay.type.test = 1,
                  BPPARAM = MulticoreParam(max(1, min(4, parallel::detectCores() - 1)), RNGseed = 42))
  obj$singleR_label <- pred$labels; obj$singleR_pruned <- pred$pruned.labels
  saveRDS(obj, out_rds)

  # Cell and donor tables (inputs of the downstream steps) and lineage-marker expression
  md <- obj@meta.data
  cells <- data.frame(cell = colnames(obj), md[, c("library", "donor", "group", "singleR_label", "singleR_pruned",
                      "final_celltype", "seurat_clusters", "nFeature_RNA", "nCount_RNA")], percent_mt = md$percent.MT,
                      Embeddings(obj, "umap"))
  write.csv(cells, gzfile(f_cells), row.names = FALSE)
  don <- unique(md[, c("donor", "library", "group", "mGFR", "age", "sex", "bmi")])
  don <- don[order(don$donor), ]; rownames(don) <- NULL
  don$n_cells <- as.vector(table(md$donor)[don$donor])
  don$median_genes <- as.vector(tapply(md$nFeature_RNA, md$donor, median)[don$donor])
  set.seed(1); km <- kmeans(log10(don$median_genes), 2, nstart = 25)
  don$batch <- ifelse(km$cluster == which.max(km$centers), "Deep", "Shallow")
  stopifnot(nrow(don) == length(unique(md$donor)))
  write.csv(don, f_don, row.names = FALSE)
  write.csv(marker_summary(obj, FIG1_MARKERS), f_mk, row.names = FALSE)
  print(don, row.names = FALSE)
  message("pruned (low confidence): ", sum(is.na(obj$singleR_pruned)), " of ", ncol(obj))
  rm(obj); invisible(gc())
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
cells <- read.csv(f_cells); don <- read.csv(f_don); don$group <- factor(don$group, c("HIGH", "LOW"))
if (!file.exists(f_mk) || !"percent_mt" %in% names(cells)) {   # tables of an earlier run: take what is missing from the object
  obj <- readRDS(out_rds)
  if (!file.exists(f_mk)) write.csv(marker_summary(obj, FIG1_MARKERS), f_mk, row.names = FALSE)
  cells$percent_mt <- obj$percent.MT[match(cells$cell, colnames(obj))]; rm(obj); invisible(gc())
}
hl <- scale_x_discrete(labels = c(HIGH = "High", LOW = "Low"))

# Supplementary Table 1  Cell counts and donor-level QC: library QC (step 2), cells analysed, median genes, UMIs and
# mitochondrial reads per cell, and cells per major population. The library column shows the v9 donor-library pairing.
qcs <- read.csv(file.path(hiac_out(cfg, "results", "scrna"), "2_qc", "qc_summary.csv"))
st1 <- data.frame(don[, c("donor", "group", "library", "batch")],
                  qcs[match(don$library, qcs$library), c("platform", "cells_min_features", "cells_after_qc")],
                  cells_analysed = don$n_cells, median_genes = don$median_genes,
                  median_umis = as.vector(tapply(cells$nCount_RNA, cells$donor, median)[don$donor]),
                  median_pct_mt = round(as.vector(tapply(cells$percent_mt, cells$donor, median)[don$donor]), 2))
names(st1)[names(st1) == "cells_min_features"] <- "cells_200_genes"
pop <- as.data.frame.matrix(table(factor(cells$donor, don$donor), cells$final_celltype))
st1 <- data.frame(st1, setNames(pop, paste0("n_", names(pop))), row.names = NULL, check.names = FALSE)
save_table(cfg, st1, "SuppTable1_cells_qc")

# Fig. 1a  Study design
box <- data.frame(x = c(.03, .03, .53, .03, .03, .52), y = c(.74, .46, .46, .22, .02, .02),
                  w = c(.94, .44, .44, .94, .45, .45), h = c(.20, .18, .18, .16, .14, .14),
                  fill = c("grey95", COL_GROUP, "grey95", "grey88", "grey88"),
                  lab = c(sprintf("%d older adults\nmeasured GFR (iohexol clearance)", nrow(don)),
                          sprintf("High mGFR (n = %d)", sum(don$group == "HIGH")), sprintf("Low mGFR (n = %d)", sum(don$group == "LOW")),
                          "matched for age, BMI, sex", "scRNA-seq (PBMC)", "scATAC-seq (PBMC)"))
pA <- ggplot(box) +
  geom_rect(aes(xmin = x, xmax = x + w, ymin = y, ymax = y + h, fill = I(fill)), colour = "grey35", linewidth = .3) +
  geom_text(aes(x + w / 2, y + h / 2, label = lab), size = 1.85, family = FONT, lineheight = .95) +
  annotate("segment", x = .5, xend = .5, y = c(.74, .46, .22), yend = c(.65, .39, .17), linewidth = .3,
           colour = "grey35", arrow = arrow(length = unit(1.1, "mm"), type = "closed")) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, .96), expand = FALSE) + theme_void()
save_panel(cfg, pA, "Fig1a", 64, 58)

# Fig. 1b  Age and BMI (mean, SD, donors; exact permutation rank-sum P) and sex
clin <- rbind(data.frame(donor = don$donor, group = don$group, var = "Age (y)", val = don$age),
              data.frame(donor = don$donor, group = don$group, var = "BMI (kg m⁻²)", val = don$bmi))
clin$var <- factor(clin$var, unique(clin$var))
bars <- do.call(data.frame, aggregate(val ~ var + group, clin, function(v) c(m = mean(v), s = sd(v))))
stat <- do.call(rbind, lapply(split(clin, clin$var), function(x)
  data.frame(var = x$var[1], P = perm_p(x$val, x$group), y = max(x$val) * 1.08)))
pB <- ggplot() +
  geom_col(data = bars, aes(group, val.m, fill = group), width = .62, alpha = .85) +
  geom_errorbar(data = bars, aes(group, ymin = pmax(val.m - val.s, 0), ymax = val.m + val.s), width = .18, linewidth = .35, colour = "grey25") +
  geom_point(data = clin, aes(group, val), position = position_jitter(width = .11, height = 0, seed = 1),
             size = .7, shape = 21, fill = "white", stroke = .3) +
  geom_segment(data = stat, aes(x = 1, xend = 2, y = y, yend = y), linewidth = .3, colour = "grey25") +
  geom_text(data = stat, aes(1.5, y * 1.05, label = fmt_p(P)), size = 1.7, family = FONT, vjust = 0) +
  facet_wrap(~ var, scales = "free_y") + scale_fill_manual(values = COL_GROUP) + hl +
  scale_y_continuous(expand = expansion(mult = c(0, .26))) + labs(x = NULL, y = NULL) + theme(legend.position = "none")
sx <- as.data.frame(table(group = don$group, sex = don$sex)); sx$f <- sx$Freq / ave(sx$Freq, sx$group, FUN = sum)
pBs <- ggplot(sx[sx$Freq > 0, ], aes(group, f, fill = sex)) + geom_col(width = .62) +
  geom_text(aes(label = paste(sex, Freq)), position = position_stack(vjust = .5), size = 1.7, family = FONT, colour = "white") +
  scale_fill_manual(values = COL_SEX) + hl + scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, .04))) +
  facet_wrap(~ "Sex") + labs(x = NULL, y = NULL) + theme(legend.position = "none")
save_panel(cfg, pB + pBs + plot_layout(widths = c(3, 1.05)), "Fig1b", 115, 58, clin)
save_source(cfg, sx, "Fig1b_sex")

# Fig. 1c  Measured GFR on the KDIGO GFR categories
cc <- don[order(don$mGFR), ]; cc$y <- seq_len(nrow(cc)); top <- nrow(cc)
thr <- mean(c(max(don$mGFR[don$group == "LOW"]), min(don$mGFR[don$group == "HIGH"])))
kd <- data.frame(xmin = c(0, 15, 30, 45, 60, 90), xmax = c(15, 30, 45, 60, 90, 105), lab = c("G5", "G4", "G3b", "G3a", "G2", "G1"),
                 fill = c("#f2dede", "#f7e7d9", "#fbf3e2", "#eef3e6", "#e6eef2", "#e9f1f6"))
pC <- ggplot(cc) +
  geom_rect(data = kd, aes(xmin = xmin, xmax = xmax, ymin = .3, ymax = top + 1.9, fill = I(fill)), inherit.aes = FALSE) +
  geom_text(data = kd, aes((xmin + xmax) / 2, top + 1.35, label = lab), size = 1.7, family = FONT, colour = "grey40", vjust = 1, inherit.aes = FALSE) +
  geom_segment(aes(x = 0, xend = mGFR, y = y, yend = y, colour = group), linewidth = .5) +
  geom_point(aes(mGFR, y, colour = group), size = 1.9) +
  geom_vline(xintercept = thr, linetype = "dashed", linewidth = .35, colour = "grey35") +
  annotate("text", x = 104, y = 1, label = "bands: KDIGO GFR category", size = 1.6, family = FONT, colour = "grey45", hjust = 1) +
  scale_colour_manual(values = COL_GROUP, labels = c(HIGH = "High", LOW = "Low"), name = NULL) +
  scale_x_continuous(limits = c(0, 105), expand = c(0, 0), breaks = c(0, 15, 30, 45, 60, 90)) +
  scale_y_continuous(breaks = cc$y, labels = cc$donor, expand = expansion(mult = c(.02, .10))) +
  labs(x = "Measured GFR, iohexol clearance (mL min⁻¹ 1.73 m⁻²)", y = NULL) + theme(axis.text.y = element_text(size = 5))
save_panel(cfg, pC, "Fig1c", 183, 42, cc[, c("donor", "group", "mGFR")])

# Fig. 1d  UMAP coloured by the 12 major populations
uc <- grep("^umap", names(cells), ignore.case = TRUE, value = TRUE)[1:2]
um <- data.frame(u1 = cells[[uc[1]]], u2 = cells[[uc[2]]], celltype = cells$final_celltype)
lab <- aggregate(cbind(u1, u2) ~ celltype, um, median)
pD <- ggplot(um, aes(u1, u2, colour = celltype)) + geom_point(size = .16, alpha = .6, stroke = 0, shape = 16) +
  geom_text_repel(data = lab, aes(label = celltype), size = 2, family = FONT, colour = "black", box.padding = .12, point.padding = 0,
                  min.segment.length = .2, segment.size = .18, max.overlaps = 40, seed = 1) +
  annotate("text", x = -Inf, y = Inf, label = sprintf("%s cells | %d donors", format(nrow(um), big.mark = ","), nrow(don)),
           hjust = -.06, vjust = 1.4, size = 1.9, family = FONT, colour = "grey35") +
  scale_colour_manual(values = PAL_CT) + labs(x = "UMAP 1", y = "UMAP 2") +
  coord_cartesian(xlim = quantile(um$u1, c(.006, .994)), ylim = quantile(um$u2, c(.006, .994))) +
  theme(legend.position = "none", axis.text = element_blank(), axis.ticks = element_blank())
save_panel(cfg, pD, "Fig1d", 100, 78, um)

# Fig. 1e  Lineage markers: scaled mean expression and percentage of expressing cells (as Seurat DotPlot)
dot <- read.csv(f_mk)
dot$scaled <- ave(dot$avg, dot$gene, FUN = function(v) pmin(pmax(as.numeric(scale(v)), -2.5), 2.5))
dot$gene <- factor(dot$gene, intersect(FIG1_MARKERS, dot$gene)); dot$celltype <- factor(dot$celltype, rev(names(PAL_CT)))
pE <- ggplot(dot, aes(gene, celltype)) + geom_point(aes(size = pct, colour = scaled)) +
  scale_colour_gradient2(low = "#3C5488", mid = "grey93", high = "#E64B35", midpoint = 0, name = "Scaled\nexpr.") +
  scale_size(range = c(0, 3.2), name = "% cells") + labs(x = NULL, y = NULL) +
  guides(colour = guide_colourbar(barwidth = unit(2, "mm"), barheight = unit(12, "mm"), order = 1), size = guide_legend(order = 2)) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 5), axis.text.y = element_text(size = 5.4))
save_panel(cfg, pE, "Fig1e", 83, 78, dot)

# Supplementary Fig. 1a  QC metrics of the cells kept, per donor
lev <- don$donor[order(don$group, don$donor)]
qcl <- rbind(data.frame(donor = cells$donor, group = cells$group, metric = "Genes per cell", value = cells$nFeature_RNA),
             data.frame(donor = cells$donor, group = cells$group, metric = "UMIs per cell (log10)", value = log10(cells$nCount_RNA)),
             data.frame(donor = cells$donor, group = cells$group, metric = "Mitochondrial reads (%)", value = cells$percent_mt))
qcl$donor <- factor(qcl$donor, lev); qcl$metric <- factor(qcl$metric, unique(qcl$metric))
s1a <- ggplot(qcl, aes(donor, value, fill = group)) + geom_violin(scale = "width", linewidth = .2, colour = "grey30") +
  facet_wrap(~ metric, ncol = 1, scales = "free_y", strip.position = "left") + scale_fill_manual(values = COL_GROUP, guide = "none") +
  labs(x = NULL, y = NULL) + theme(strip.placement = "outside", axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5))
save_panel(cfg, s1a, "FigS1a", 90, 100, qcl)

# Supplementary Fig. 1b, c  UMAP by the 29 SingleR (Monaco) labels; cells per label and group
fam <- list("Blues 3" = CD8_LABELS, "Greens 3" = CD4_LABELS, "Purples 3" = LINEAGES$T[13:15], "Reds 3" = LINEAGES$B,
            "Teal" = LINEAGES$NK, "Oranges" = LINEAGES$Myeloid, "Grays" = LINEAGES$Progenitor)   # one hue family per lineage
pal29 <- unlist(unname(Map(function(p, l) setNames(grDevices::hcl.colors(length(l) + 2, p)[seq_along(l)], l), names(fam), fam)))
lab29 <- intersect(names(pal29), cells$singleR_label)
um$label <- factor(cells$singleR_label, lab29)
s1b <- ggplot(um, aes(u1, u2, colour = label)) + geom_point(size = .12, alpha = .6, stroke = 0, shape = 16) +
  scale_colour_manual(values = pal29, name = NULL) + labs(x = "UMAP 1", y = "UMAP 2") +
  coord_cartesian(xlim = quantile(um$u1, c(.006, .994)), ylim = quantile(um$u2, c(.006, .994))) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.6, alpha = 1))) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), legend.text = element_text(size = 4.6), legend.key.size = unit(2.2, "mm"))
save_panel(cfg, s1b, "FigS1b", 120, 95)
n29 <- as.data.frame(table(label = factor(cells$singleR_label, rev(names(sort(table(cells$singleR_label), decreasing = TRUE)))),
                           group = cells$group))
s1c <- ggplot(n29[n29$Freq > 0, ], aes(Freq, label, fill = group)) + geom_col(position = position_dodge(width = .8), width = .75) +
  scale_x_log10() + scale_fill_manual(values = COL_GROUP, labels = GROUP_LAB, name = NULL) +
  labs(x = "Cells", y = NULL) + theme(axis.text.y = element_text(size = 5), legend.position = "top")
save_panel(cfg, s1c, "FigS1c", 63, 95, n29)

# Supplementary Fig. 2  Sequencing depth: two depth batches, unrelated to group and mGFR
qs <- don[order(don$median_genes), ]; qs$donor <- factor(qs$donor, qs$donor)
s2a <- ggplot(qs, aes(donor, median_genes, fill = batch)) + geom_col(width = .74) +
  scale_fill_manual(values = COL_BATCH, name = NULL) + scale_y_continuous(expand = expansion(mult = c(0, .1))) +
  labs(x = NULL, y = "Median genes per cell") + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5), legend.position = "top")
sp <- spearman(don$mGFR, don$median_genes); fi <- fisher.test(table(don$batch, don$group))$p.value
s2b <- ggplot(don, aes(mGFR, median_genes)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "grey55", fill = "grey92", linewidth = .4, linetype = "dashed") +
  geom_point(aes(colour = group, shape = batch), size = 1.6) +
  scale_colour_manual(values = COL_GROUP, labels = GROUP_LAB, name = NULL) + scale_shape_manual(values = c(Deep = 17, Shallow = 16), name = NULL) +
  labs(x = MGFR_LAB, y = "Median genes per cell",
       subtitle = sprintf("Spearman ρ = %.2f, %s; batch × group: Fisher %s", sp[["rho"]], fmt_p(sp[["P"]]), fmt_p(fi)))
s2c <- ggplot(don, aes(group, median_genes, colour = group, shape = batch)) +
  stat_summary(aes(group = group), fun = median, fun.min = median, fun.max = median, geom = "crossbar", width = .45, colour = "grey40", linewidth = .3) +
  geom_point(position = position_jitter(width = .1, height = 0, seed = 1), size = 1.8) +
  scale_colour_manual(values = COL_GROUP, guide = "none") + scale_shape_manual(values = c(Deep = 17, Shallow = 16), name = NULL) +
  scale_x_discrete(labels = c(HIGH = "High", LOW = "Low")) +
  labs(x = NULL, y = "Median genes per cell", subtitle = sprintf("Exact permutation %s", fmt_p(perm_p(don$median_genes, don$group))))
save_panel(cfg, s2a, "FigS2a", 90, 60, don[, c("donor", "group", "batch", "median_genes", "n_cells", "mGFR")])
save_panel(cfg, s2b, "FigS2b", 90, 60)
save_panel(cfg, s2c, "FigS2c", 90, 60)
print(stat[, c("var", "P")], row.names = FALSE)
