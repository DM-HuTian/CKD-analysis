# scatac/6_da_peaks.R - Differential accessibility, motif enrichment and overlap with expression (Fig. 4a-d;
# Supplementary Tables 6 and 7). As in v9 (F4_DAR_motif.R, extended to both populations):
# CD8 T cells (transferred label containing "CD8") and classical monocytes with prediction score >= 0.30; peak counts
# summed per donor, CPM; peaks with CPM >= 1 in all four donors; log2FC = log2(mean CPM LOW + 1) - log2(mean CPM HIGH + 1).
# The 2,000 peaks with the largest increase (opening) and decrease (closing), kept only where both LOW donors change in
# the same direction. Motif enrichment (Signac FindMotifs, hypergeometric) against all retained peaks of the population
# (as in v9; the background is all retained peaks, not a GC-matched subset). Nearest gene (ClosestFeature); overlap of
# nearest genes with the genes at P < 0.01 in the pseudobulk analysis of the same population (scrna step 7: pooled CD8,
# classical monocytes; main design), hypergeometric with all tested genes as background.
# Two donors per group: P values are across peaks or genes and describe enrichment, not donor differences.
# Run twice: with the labels transferred in step 4 and with the v9 labels (which reproduce the v9 source data exactly);
# column `labels` in every table. The figure uses params$scatac$figure_labels.
# Panels: Fig. 4a (UMAP, populations analysed), 4b (MA plots), 4c (motif families), 4d (overlap, classical monocytes).
# In : processed/scatac/5_motifs/scatac_motifs.rds; results/scatac/4_annotate/cells.csv.gz;
#      results/scrna/7_pseudobulk_de/de_results.csv.gz; inputs$v9_outputs (Fig. 4 source data, for the check)
# Out: results/scatac/6_da_peaks/{dar.csv.gz, motifs.csv, nearest_genes.csv, overlap.csv, summary.csv};
#      results/panels/{Fig4a, Fig4b, Fig4c, Fig4d}
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scatac_utils.R"))
cfg <- hiac_config(repo); ap <- cfg$params$accessibility; msc <- cfg$params$scatac$min_prediction_score
d <- hiac_step(cfg, "6_da_peaks", "scatac"); rf <- function(f) file.path(d[["res"]], f)
DE_POP <- c("CD8 T cells" = "CD8 pooled", "Classical monocytes" = "Classical monocytes")

if (!panels_only()) {
  suppressPackageStartupMessages({ library(Signac); library(Seurat); library(Matrix) })
  a <- readRDS(file.path(hiac_out(cfg, "processed", "scatac"), "5_motifs", "scatac_motifs.rds"))
  DefaultAssay(a) <- "ATAC"
  md <- a@meta.data; pk <- GetAssayData(a, assay = "ATAC", layer = "counts")
  grp <- tapply(md$group, md$donor, `[`, 1); hi <- names(grp)[grp == "HIGH"]; lo <- names(grp)[grp == "LOW"]; donors <- c(hi, lo)
  de <- read.csv(file.path(hiac_out(cfg, "results", "scrna"), "7_pseudobulk_de", "de_results.csv.gz"))
  de <- de[de$set == "main" & !is.na(de$pvalue), ]
  pp <- cfg$params$pseudobulk$nominal_p

  ce <- read.csv(file.path(hiac_out(cfg, "results", "scatac"), "4_annotate", "cells.csv.gz"))
  ce <- ce[match(colnames(a), ce$cell), ]
  LAB <- list(transferred = list(lab = md$predicted.id, score = md$prediction.score.max),
              v9 = list(lab = ifelse(is.na(ce$v9_label), "", ce$v9_label), score = ifelse(is.na(ce$v9_score), 0, ce$v9_score)))
  jobs <- expand.grid(pop = names(ATAC_POPS), labels = names(LAB), stringsAsFactors = FALSE)
  out <- lapply(seq_len(nrow(jobs)), function(j) {
    pop <- jobs$pop[j]; ls_ <- jobs$labels[j]
    sel <- ATAC_POPS[[pop]](LAB[[ls_]]$lab) & LAB[[ls_]]$score >= msc
    f <- factor(md$donor[sel], donors)
    pb <- as.matrix(pk[, sel] %*% t(fac2sparse(f, drop.unused.levels = FALSE)))
    cpm <- t(t(pb) / colSums(pb)) * 1e6
    cpm <- cpm[rowSums(cpm >= ap$min_cpm_all_donors) == ncol(cpm), , drop = FALSE]
    base <- log2(rowMeans(cpm[, hi, drop = FALSE]) + 1)
    lfc <- log2(rowMeans(cpm[, lo, drop = FALSE]) + 1) - base
    l1 <- log2(cpm[, lo[1]] + 1) - base; l2 <- log2(cpm[, lo[2]] + 1) - base
    ord <- order(lfc, decreasing = TRUE)
    op <- rownames(cpm)[head(ord, ap$top_n_peaks)]; cl <- rownames(cpm)[tail(ord, ap$top_n_peaks)]
    op <- op[l1[op] > 0 & l2[op] > 0]; cl <- cl[l1[cl] < 0 & l2[cl] < 0]
    dar <- data.frame(pop = pop, peak = rownames(cpm), A = log2(rowMeans(cpm) + 1), M = lfc, M_low1 = l1, M_low2 = l2,
                      set = ifelse(rownames(cpm) %in% op, "Opening", ifelse(rownames(cpm) %in% cl, "Closing", "Unchanged")), row.names = NULL)
    fm <- rbind(data.frame(FindMotifs(a, features = op, background = rownames(cpm), assay = "ATAC", verbose = FALSE), pop = pop, set = "Opening"),
                data.frame(FindMotifs(a, features = cl, background = rownames(cpm), assay = "ATAC", verbose = FALSE), pop = pop, set = "Closing"))
    cf <- ClosestFeature(a, regions = c(op, cl))
    cf$dir <- ifelse(cf$query_region %in% op, "opening", "closing"); cf$pop <- pop
    dg <- de[de$population == DE_POP[[pop]], ]; univ <- unique(dg$gene)
    sig <- list(Up = dg$gene[dg$pvalue < pp & dg$log2FoldChange > 0], Down = dg$gene[dg$pvalue < pp & dg$log2FoldChange < 0])
    near <- list(Open = unique(cf$gene_name[cf$dir == "opening"]), Close = unique(cf$gene_name[cf$dir == "closing"]))
    ov <- do.call(rbind, lapply(list(c("Open", "Up"), c("Close", "Down"), c("Open", "Down"), c("Close", "Up")), function(x) {
      g <- intersect(near[[x[1]]], univ); s <- intersect(sig[[x[2]]], univ); k <- length(intersect(g, s))
      data.frame(pop = pop, cmp = paste(x, collapse = "\n"), pair = ifelse(paste(x, collapse = "") %in% c("OpenUp", "CloseDown"), "Concordant", "Crossed"),
                 observed = k, expected = length(g) * length(s) / length(univ), P = phyper(k - 1, length(s), length(univ) - length(s), length(g), lower.tail = FALSE),
                 genes = paste(sort(intersect(g, s)), collapse = "/"))
    }))
    ov$ratio <- ov$observed / ov$expected
    sm <- data.frame(pop = pop, cells = sum(sel), cells_per_donor = paste(table(f), collapse = "/"), peaks_tested = nrow(cpm),
                     opening = length(op), closing = length(cl), rho_low_donors = cor(l1, l2, method = "spearman"))
    lapply(list(dar = dar, fm = fm, cf = as.data.frame(cf), ov = ov, sm = sm), function(x) data.frame(labels = ls_, x))
  })
  get_ <- function(k) do.call(rbind, lapply(out, `[[`, k))
  write.csv(get_("dar"), gzfile(rf("dar.csv.gz")), row.names = FALSE)
  write.csv(get_("fm"), rf("motifs.csv"), row.names = FALSE)
  write.csv(as.data.frame(get_("cf")), rf("nearest_genes.csv"), row.names = FALSE)
  write.csv(get_("ov"), rf("overlap.csv"), row.names = FALSE)
  sm <- get_("sm"); write.csv(sm, rf("summary.csv"), row.names = FALSE)
  cat("\nPeaks and sets by label set (v9: CD8 826 cells, 62,182 peaks, 1,779 opening, 2,000 closing; classical monocytes 1,068 cells, 92,392 peaks, 1,950 / 2,000):\n")
  print(sm, row.names = FALSE, digits = 3)

  # Check against the v9 source data (reference/v9_outputs), if present
  v9d <- hiac_path(cfg, "inputs", "v9_outputs"); key <- unlist(MOTIF_FAMILIES)
  for (ls_ in names(LAB)) {
  cat("\n==== Labels:", ls_, "====")
  fm <- get_("fm"); fm <- fm[fm$labels == ls_, ]; ov <- get_("ov"); ov <- ov[ov$labels == ls_, ]
  if (file.exists(file.path(v9d, "SourceData_Fig4c_motifs.csv"))) {
    v9 <- read.csv(file.path(v9d, "SourceData_Fig4c_motifs.csv"))
    m <- merge(fm[fm$motif.name %in% key, c("pop", "set", "motif.name", "fold.enrichment", "pvalue")],
               v9[v9$motif.name %in% key, c("pop", "set", "motif.name", "fold.enrichment", "pvalue")], by = c("pop", "set", "motif.name"), suffixes = c("", "_v9"))
    cat(sprintf("\nFamily motifs vs v9: %d rows; fold correlation %.2f; P < 0.05 in both %d, here only %d, v9 only %d\n", nrow(m),
                cor(m$fold.enrichment, m$fold.enrichment_v9), sum(m$pvalue < .05 & m$pvalue_v9 < .05), sum(m$pvalue < .05 & m$pvalue_v9 >= .05),
                sum(m$pvalue >= .05 & m$pvalue_v9 < .05)))
    print(m[order(m$pop, m$set, m$pvalue), ], row.names = FALSE, digits = 3)
  }
  if (file.exists(file.path(v9d, "SourceData_Fig4d_overlap.csv"))) {
    v9 <- read.csv(file.path(v9d, "SourceData_Fig4d_overlap.csv"))
    cat("\nOverlap with expression (v9 in brackets):\n")
    print(data.frame(pop = ov$pop, cmp = sub("\n", "/", ov$cmp), observed = sprintf("%d [%d]", ov$observed, v9$observed),
                     expected = sprintf("%.1f [%.1f]", ov$expected, v9$expected), P = sprintf("%.3g [%.3g]", ov$P, v9$P)), row.names = FALSE)
  }
  }
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
cells <- read.csv(file.path(hiac_out(cfg, "results", "scatac"), "4_annotate", "cells.csv.gz"))
LS <- cfg$params$scatac$figure_labels   # label set of the figure (v9 or transferred)
dar <- read.csv(rf("dar.csv.gz")); fm <- read.csv(rf("motifs.csv")); ov <- read.csv(rf("overlap.csv"))
dar <- dar[dar$labels == LS, ]; fm <- fm[fm$labels == LS, ]; ov <- ov[ov$labels == LS, ]
COL_SET <- c(Opening = "#B2182B", Closing = "#2166AC", Unchanged = "grey85")

# Fig. 4a  UMAP; the two populations analysed
if (LS == "v9") { cells$label <- cells$v9_label; cells$score <- cells$v9_score }
cells$class <- factor(fig4_class(cells$label), names(FIG4_COL))
set.seed(1); cu <- cells[sample(nrow(cells)), ]
p4a <- ggplot(cu, aes(umapharmony_1, umapharmony_2, colour = class)) + geom_point(size = .12, alpha = .7, stroke = 0, shape = 16) +
  scale_colour_manual(values = FIG4_COL, name = NULL) + labs(x = "UMAP 1", y = "UMAP 2") +
  guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1))) +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
save_panel(cfg, p4a, "Fig4a", 80, 65, cells[, c("donor", "label", "score", "umapharmony_1", "umapharmony_2")])

# Fig. 4b  Mean accessibility vs log2FC per peak, opening and closing sets marked
dar$set <- factor(dar$set, c("Opening", "Closing", "Unchanged"))
nn <- aggregate(peak ~ pop + set, dar[dar$set != "Unchanged", ], length)
p4b <- ggplot(dar, aes(A, M)) + geom_point(data = dar[dar$set == "Unchanged", ], colour = "grey85", size = .15, stroke = 0) +
  geom_point(data = dar[dar$set != "Unchanged", ], aes(colour = set), size = .25, stroke = 0) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = .3) +
  geom_text(data = nn, aes(x = Inf, y = ifelse(set == "Opening", Inf, -Inf), label = peak, colour = set),
            hjust = 1.1, vjust = ifelse(nn$set == "Opening", 1.5, -.6), size = 1.9) +
  facet_wrap(~ pop, scales = "free") + scale_colour_manual(values = COL_SET, name = NULL, breaks = c("Opening", "Closing")) +
  labs(x = "Mean accessibility, log2 CPM", y = "log2FC, LOW vs HIGH") +
  guides(colour = guide_legend(override.aes = list(size = 1.5))) + theme(legend.position = "top")
save_panel(cfg, p4b, "Fig4b", 105, 65, dar)

# Fig. 4c  Motif enrichment (log2 fold vs all retained peaks) for six motif families; * P < 0.05
fam <- data.frame(motif.name = unlist(MOTIF_FAMILIES), family = rep(names(MOTIF_FAMILIES), lengths(MOTIF_FAMILIES)))
mc <- merge(fm, fam, by = "motif.name"); mc <- mc[!duplicated(mc[, c("pop", "set", "motif.name")]), ]
mc$motif.name <- factor(mc$motif.name, rev(unlist(MOTIF_FAMILIES))); mc$family <- factor(mc$family, names(MOTIF_FAMILIES))
mc$set <- factor(mc$set, c("Opening", "Closing")); mc$l2 <- log2(mc$fold.enrichment)
p4c <- ggplot(mc, aes(l2, motif.name, fill = set)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) +
  geom_col(position = position_dodge(width = .8), width = .75) +
  geom_text(aes(x = l2 + sign(l2) * .06, label = ifelse(pvalue < 0.05, "*", "")), position = position_dodge(width = .8), size = 2.2, vjust = .75) +
  facet_grid(family ~ pop, scales = "free_y", space = "free_y") + scale_fill_manual(values = COL_SET[1:2], name = NULL) +
  labs(x = "Motif enrichment, log2 fold vs all peaks", y = NULL) +
  theme(legend.position = "top", strip.text.y = element_text(angle = 0, hjust = 0), panel.spacing.y = unit(1, "mm"))
save_panel(cfg, p4c, "Fig4c", 105, 100, mc[, c("pop", "set", "family", "motif.name", "motif", "fold.enrichment", "pvalue", "p.adjust")])

# Fig. 4d  Nearest genes of opening / closing peaks vs genes up / down at P < 0.01 (classical monocytes); grey = crossed controls
od <- ov[ov$pop == "Classical monocytes", ]; od$cmp <- factor(od$cmp, od$cmp)
p4d <- ggplot(od, aes(cmp, ratio, fill = pair)) + geom_col(width = .7) + geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50", linewidth = .3) +
  geom_text(aes(label = sprintf("%d / %.1f\n%s", observed, expected, fmt_p(P))), vjust = -.25, size = 1.8, lineheight = .9) +
  scale_fill_manual(values = c(Concordant = "#B2182B", Crossed = "grey75"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, .22))) +
  labs(x = "Peaks / genes", y = "Observed / expected genes", subtitle = "Classical monocytes") + theme(legend.position = "top")
save_panel(cfg, p4d, "Fig4d", 70, 70, ov)
