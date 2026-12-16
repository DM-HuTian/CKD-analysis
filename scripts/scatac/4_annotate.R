# scatac/4_annotate.R - Gene activity and label transfer from the scRNA-seq reference.
# Gene activity (Signac GeneActivity, gene body plus 2 kb upstream) normalized with LogNormalize at the median count per
# cell (as in v9). Labels: the 29 SingleR labels of the scRNA-seq object (step scrna/4), transferred with Seurat
# FindTransferAnchors (2,000 variable genes of the full reference, RNA vs gene activity, CCA) and TransferData weighted by
# LSI 2-30 (Signac vignette). For memory (CCA forms a reference x query matrix), the reference is limited to at most 1,000
# cells per label, drawn at random (seed 42); smaller labels are kept whole. The v9 transfer parameters were not kept, so
# the labels are compared with v9 cell by cell. Gene activity and the transferred labels are cached in processed/.
# Fig. 1g-j and Supplementary Fig. 6c use the label set in params$scatac$figure_labels (v9 or transferred); the tables
# hold both (column `labels`).
# Panels: Fig. 1g (UMAP by broad type), 1h (gene activity of lineage markers), 1i (composition, scRNA vs scATAC),
#         1j (scATAC vs scRNA fractions, Lin's CCC and Spearman); Supplementary Fig. 6c (prediction scores).
# In : processed/scatac/3_integrate/scatac_integrated.rds; processed/scrna/4_annotate/scrna_annotated.rds;
#      results/scrna/4_annotate/cells.csv.gz; inputs$scatac_v9_cells
# Out: processed/scatac/4_annotate/scatac_annotated.rds;
#      results/scatac/4_annotate/{cells.csv.gz, labels_vs_v9.csv, gene_activity_markers.csv, composition.csv};
#      results/panels/{Fig1g, Fig1h, Fig1i, Fig1j, FigS6c}
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scatac_utils.R"))
cfg <- hiac_config(repo); sp <- cfg$params$scatac; lt <- sp$label_transfer
d <- hiac_step(cfg, "4_annotate", "scatac"); rf <- function(f) file.path(d[["res"]], f)
GA_MARKERS <- c("CD3D", "CD8A", "IL7R", "NKG7", "GNLY", "CD14", "LYZ", "FCGR3A", "MS4A1", "CD79A", "FCER1A")   # as in v9

if (!panels_only()) {
  suppressPackageStartupMessages({ library(Signac); library(Seurat) })
  a <- readRDS(file.path(hiac_out(cfg, "processed", "scatac"), "3_integrate", "scatac_integrated.rds"))
  DefaultAssay(a) <- "ATAC"
  f_ga <- file.path(d[["proc"]], "gene_activity.rds")   # cached: GeneActivity reads all fragment files
  if (!file.exists(f_ga)) saveRDS(GeneActivity(a, process_n = 500, verbose = FALSE), f_ga)   # 500 genes per read (default 2,000): memory
  a[["GA"]] <- CreateAssayObject(counts = readRDS(f_ga))
  a <- NormalizeData(a, assay = "GA", normalization.method = "LogNormalize", scale.factor = median(a$nCount_GA), verbose = FALSE)

  f_lt <- file.path(d[["proc"]], "label_transfer.csv.gz")
  if (!file.exists(f_lt) && file.exists(rf("cells.csv.gz"))) {   # transfer of an earlier run of this step
    x <- read.csv(rf("cells.csv.gz"))
    if (setequal(x$cell, colnames(a))) write.csv(data.frame(cell = x$cell, predicted.id = x$label, prediction.score.max = x$score), gzfile(f_lt), row.names = FALSE)
  }
  if (!file.exists(f_lt)) {
  rna <- readRDS(file.path(hiac_out(cfg, "processed", "scrna"), "4_annotate", "scrna_annotated.rds"))
  DefaultAssay(rna) <- "RNA"
  rna <- DietSeurat(rna, assays = "RNA", layers = c("counts", "data")); invisible(gc())
  rna <- FindVariableFeatures(rna, nfeatures = lt$n_features, verbose = FALSE)
  set.seed(sp$seed)
  ref <- unlist(lapply(split(colnames(rna), rna@meta.data[[lt$reference_labels]]),
                       function(x) if (length(x) > lt$max_cells_per_label) sample(x, lt$max_cells_per_label) else x), use.names = FALSE)
  vf <- VariableFeatures(rna); rna <- subset(rna, cells = ref); VariableFeatures(rna) <- vf; invisible(gc())
  message(ncol(rna), " reference cells for the label transfer")
  DefaultAssay(a) <- "GA"
  anc <- FindTransferAnchors(reference = rna, query = a, features = intersect(VariableFeatures(rna), rownames(a[["GA"]])),
                             reference.assay = "RNA", query.assay = "GA", reduction = "cca", verbose = FALSE)
  pr <- TransferData(anchorset = anc, refdata = rna@meta.data[[lt$reference_labels]], weight.reduction = a[["lsi"]],
                     dims = lt$dims[1]:lt$dims[2], verbose = FALSE)
  rm(rna, anc); invisible(gc())
  write.csv(data.frame(cell = colnames(a), predicted.id = pr$predicted.id, prediction.score.max = pr$prediction.score.max), gzfile(f_lt), row.names = FALSE)
  }
  pr <- read.csv(f_lt); pr <- pr[match(colnames(a), pr$cell), ]
  a$predicted.id <- pr$predicted.id; a$prediction.score.max <- pr$prediction.score.max
  DefaultAssay(a) <- "ATAC"
  saveRDS(a, file.path(d[["proc"]], "scatac_annotated.rds"))

  # Cell table and agreement with v9
  md <- a@meta.data; v9 <- read.delim(hiac_path(cfg, "inputs", "scatac_v9_cells"))
  k <- match(paste(md$donor, md$barcode), paste(v9$donor, v9$barcode))
  cells <- data.frame(cell = colnames(a), donor = md$donor, group = md$group, barcode = md$barcode,
                      md[, c("nCount_ATAC", "TSS.enrichment", "nucleosome_signal", "pct_reads_in_peaks", "seurat_clusters")],
                      label = md$predicted.id, score = md$prediction.score.max, coarse = atac_coarse(md$predicted.id),
                      v9_label = v9$v9_label[k], v9_score = v9$v9_score[k],
                      Embeddings(a, "umap.harmony"), Embeddings(a, "umap.lsi"), row.names = NULL)
  write.csv(cells, gzfile(rf("cells.csv.gz")), row.names = FALSE)
  sh <- !is.na(cells$v9_label)
  cmp <- data.frame(comparison = c("cells", "cells shared with v9", "same label", "same broad type", "score correlation",
                                   "score >= 0.30", "score >= 0.30 (v9)", "CD8, score >= 0.30", "CD8, score >= 0.30 (v9)",
                                   "classical monocytes, score >= 0.30", "classical monocytes, score >= 0.30 (v9)"),
                    value = c(nrow(cells), sum(sh), mean(cells$label[sh] == cells$v9_label[sh]),
                              mean(cells$coarse[sh] == atac_coarse(cells$v9_label[sh])), cor(cells$score[sh], cells$v9_score[sh]),
                              sum(cells$score >= sp$min_prediction_score), sum(v9$v9_score >= sp$min_prediction_score),
                              sum(grepl("CD8", cells$label) & cells$score >= sp$min_prediction_score),
                              sum(grepl("CD8", v9$v9_label) & v9$v9_score >= sp$min_prediction_score),
                              sum(cells$label == "Classical monocytes" & cells$score >= sp$min_prediction_score),
                              sum(v9$v9_label == "Classical monocytes" & v9$v9_score >= sp$min_prediction_score)))
  write.csv(cmp, rf("labels_vs_v9.csv"), row.names = FALSE); print(cmp, row.names = FALSE, digits = 3)

  # Gene activity of the lineage markers by broad type (mean of the scaled activity, % of cells), and composition of all
  # scRNA cells (12 donors) vs all scATAC cells (4 donors) in the broad types shared by both (as in v9); both label sets
  LABS <- list(transferred = cells$label, v9 = cells$v9_label)
  ga <- GetAssayData(a, assay = "GA", layer = "data")[intersect(GA_MARKERS, rownames(a[["GA"]])), ]
  gm <- do.call(rbind, lapply(names(LABS), function(ls_) { ty <- atac_coarse(LABS[[ls_]])
    do.call(rbind, lapply(split(seq_along(ty), ty), function(i) data.frame(labels = ls_, type = ty[i[1]], gene = rownames(ga),
            avg = log1p(Matrix::rowMeans(expm1(ga[, i, drop = FALSE]))), pct = 100 * Matrix::rowMeans(ga[, i, drop = FALSE] > 0)))) }))
  write.csv(gm, rf("gene_activity_markers.csv"), row.names = FALSE)
  rc <- read.csv(file.path(hiac_out(cfg, "results", "scrna"), "4_annotate", "cells.csv.gz"))
  comp <- do.call(rbind, lapply(names(LABS), function(ls_) data.frame(labels = ls_, type = factor(COMMON_LEVELS, COMMON_LEVELS),
                     scRNA = as.vector(prop.table(table(factor(RNA_COMMON[rc$final_celltype], COMMON_LEVELS)))),
                     scATAC = as.vector(prop.table(table(factor(ATAC_COMMON[atac_coarse(LABS[[ls_]])], COMMON_LEVELS)))))))
  write.csv(comp, rf("composition.csv"), row.names = FALSE)
  for (ls_ in names(LABS)) { x <- comp[comp$labels == ls_, ]
    cat(sprintf("Composition, %s labels: Lin's CCC %.2f, Spearman %.2f (v9: 0.95, 0.93)\n", ls_, lin_ccc(x$scRNA, x$scATAC),
                cor(x$scRNA, x$scATAC, method = "spearman"))) }
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
LS <- sp$figure_labels
cells <- read.csv(rf("cells.csv.gz")); gm <- read.csv(rf("gene_activity_markers.csv")); comp <- read.csv(rf("composition.csv"))
if (LS == "v9") { cells$label <- cells$v9_label; cells$score <- cells$v9_score; cells$coarse <- atac_coarse(cells$label) }
gm <- gm[gm$labels == LS, ]; comp <- comp[comp$labels == LS, ]; comp$type <- factor(comp$type, COMMON_LEVELS)

# Fig. 1g  scATAC UMAP (Harmony) by broad transferred type
lab <- aggregate(cbind(umapharmony_1, umapharmony_2) ~ coarse, cells, median)
p1g <- ggplot(cells, aes(umapharmony_1, umapharmony_2, colour = coarse)) + geom_point(size = .18, alpha = .6, stroke = 0, shape = 16) +
  geom_text_repel(data = lab, aes(label = coarse), size = 1.9, colour = "black", segment.size = .18, min.segment.length = .2, seed = 1) +
  scale_colour_manual(values = ATAC_COARSE_COL, guide = "none") +
  annotate("text", x = -Inf, y = Inf, hjust = -.06, vjust = 1.4, size = 1.85, colour = "grey35",
           label = sprintf("%s cells | %d donors (2 vs 2)", format(nrow(cells), big.mark = ","), length(unique(cells$donor)))) +
  coord_cartesian(xlim = quantile(cells$umapharmony_1, c(.006, .994)), ylim = quantile(cells$umapharmony_2, c(.006, .994))) +
  labs(x = "ATAC UMAP 1", y = "ATAC UMAP 2") + theme(axis.text = element_blank(), axis.ticks = element_blank())
save_panel(cfg, p1g, "Fig1g", 80, 70, cells[, c("donor", "group", "label", "score", "coarse", "umapharmony_1", "umapharmony_2")])

# Fig. 1h  Gene activity of lineage markers by broad type (colour: scaled mean activity; size: % of cells)
gm$z <- ave(gm$avg, gm$gene, FUN = function(v) as.numeric(scale(v)))
gm$type <- factor(gm$type, rev(intersect(names(ATAC_COARSE_COL), gm$type))); gm$gene <- factor(gm$gene, GA_MARKERS)
p1h <- ggplot(gm, aes(gene, type)) + geom_point(aes(size = pct, colour = z)) +
  scale_colour_gradient2(low = "#3C5488", mid = "grey93", high = "#E64B35", name = "Gene\nactivity") +
  scale_size(range = c(0, 3.2), name = "% cells") + labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, face = "italic"))
save_panel(cfg, p1h, "Fig1h", 80, 62, gm)

# Fig. 1i, j  Broad-type composition, scRNA vs scATAC; agreement on log scales
ml <- rbind(data.frame(type = comp$type, modality = "scRNA", frac = comp$scRNA), data.frame(type = comp$type, modality = "scATAC", frac = comp$scATAC))
ml$modality <- factor(ml$modality, c("scRNA", "scATAC"))
p1i <- ggplot(ml, aes(modality, frac, fill = type)) + geom_col(width = .62) +
  scale_fill_manual(values = PAL_COMMON, name = NULL) + scale_y_continuous(expand = c(0, 0), labels = scales::percent_format(1)) +
  labs(x = NULL, y = "Fraction of cells")
save_panel(cfg, p1i, "Fig1i", 50, 62, ml)
lim <- range(c(comp$scRNA, comp$scATAC)); lim[1] <- max(lim[1], 3e-3)
BR <- c("0.3%" = .003, "1%" = .01, "3%" = .03, "10%" = .1, "30%" = .3)
p1j <- ggplot(comp, aes(scRNA, scATAC)) + geom_abline(linetype = "dashed", colour = "grey60", linewidth = .35) +
  geom_point(aes(colour = type), size = 2) +
  geom_text_repel(aes(label = type, colour = type), size = 1.9, min.segment.length = 0, segment.size = .2, seed = 1, show.legend = FALSE) +
  scale_colour_manual(values = PAL_COMMON, guide = "none") +
  scale_x_log10(breaks = BR, labels = names(BR), limits = lim) + scale_y_log10(breaks = BR, labels = names(BR), limits = lim) +
  labs(x = "scRNA fraction (log)", y = "scATAC fraction (log)",
       subtitle = sprintf("Lin's CCC = %.2f | Spearman ρ = %.2f", lin_ccc(comp$scRNA, comp$scATAC), cor(comp$scRNA, comp$scATAC, method = "spearman")))
save_panel(cfg, p1j, "Fig1j", 62, 62, comp)

# Supplementary Fig. 6c  Prediction scores of the label transfer per donor (dashed: threshold of the population analyses)
s6c <- ggplot(cells, aes(score, colour = donor)) + geom_density(linewidth = .4) +
  geom_vline(xintercept = cfg$params$scatac$min_prediction_score, linetype = "dashed", linewidth = .3) +
  scale_colour_manual(values = setNames(c("#4DBBD5", "#3C5488", "#E64B35", "#F39B7F"), sort(unique(cells$donor))), name = NULL) +
  labs(x = "Maximum prediction score", y = "Density",
       subtitle = sprintf("%.0f%% of cells >= %.2f", 100 * mean(cells$score >= cfg$params$scatac$min_prediction_score),
                          cfg$params$scatac$min_prediction_score)) + theme(legend.position = "top")
save_panel(cfg, s6c, "FigS6c", 70, 60, cells[, c("donor", "group", "score")])
