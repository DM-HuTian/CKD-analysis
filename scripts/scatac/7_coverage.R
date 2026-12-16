# scatac/7_coverage.R - Coverage tracks (Fig. 4e; Supplementary Fig. 8).
# Normalized Tn5 insertion coverage (Signac CoveragePlot) in the cells of the population (score >= 0.30) around the
# closing peak nearest to BACH2 in CD8 T cells and the opening peak nearest to IL1B in classical monocytes (step 6; among
# equally near peaks, the one with the largest change);
# peak shaded, 10 kb on either side; by group (Fig. 4e) and by donor (Supplementary Fig. 8); cells and peaks of the label
# set in params$scatac$figure_labels.
# Drawing needs the fragment files, so this step reads the object also when only the panels are redrawn.
# In : processed/scatac/4_annotate/scatac_annotated.rds; results/scatac/6_da_peaks/nearest_genes.csv
# Out: results/scatac/7_coverage/loci.csv; results/panels/{Fig4e_BACH2, Fig4e_IL1B, FigS8a, FigS8b}
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scatac_utils.R"))
cfg <- hiac_config(repo); msc <- cfg$params$scatac$min_prediction_score
d <- hiac_step(cfg, "7_coverage", "scatac"); rf <- function(f) file.path(d[["res"]], f)
LOCI <- data.frame(gene = c("BACH2", "IL1B"), pop = c("CD8 T cells", "Classical monocytes"), dir = c("closing", "opening"))
FLANK <- 10000

suppressPackageStartupMessages({ library(Signac); library(Seurat) })
source(file.path(repo, "R", "plot_utils.R"))
a <- readRDS(file.path(hiac_out(cfg, "processed", "scatac"), "4_annotate", "scatac_annotated.rds"))
DefaultAssay(a) <- "ATAC"
a$grp <- factor(unname(c(HIGH = "High", LOW = "Low")[a$group]), c("High", "Low"))
cf <- read.csv(file.path(hiac_out(cfg, "results", "scatac"), "6_da_peaks", "nearest_genes.csv"))
LS <- cfg$params$scatac$figure_labels; cf <- cf[cf$labels == LS, ]
ce <- read.csv(file.path(hiac_out(cfg, "results", "scatac"), "4_annotate", "cells.csv.gz")); ce <- ce[match(colnames(a), ce$cell), ]
lab <- if (LS == "v9") ce$v9_label else ce$label; sco <- if (LS == "v9") ce$v9_score else ce$score
lab[is.na(lab)] <- ""; sco[is.na(sco)] <- 0
dar <- read.csv(file.path(hiac_out(cfg, "results", "scatac"), "6_da_peaks", "dar.csv.gz")); dar <- dar[dar$labels == LS & dar$set != "Unchanged", ]
COL_HL <- c(High = COL_GROUP[["HIGH"]], Low = COL_GROUP[["LOW"]])
COL_DON <- setNames(c("#4DBBD5", "#3C5488", "#E64B35", "#F39B7F"), sort(unique(a$donor)))

loci <- do.call(rbind, lapply(seq_len(nrow(LOCI)), function(i) {
  x <- cf[cf$gene_name == LOCI$gene[i] & cf$pop == LOCI$pop[i] & cf$dir == LOCI$dir[i], ]
  if (!nrow(x)) return(data.frame(LOCI[i, ], peak = NA, distance = NA, region = NA))
  x$M <- dar$M[match(paste(x$pop, x$query_region), paste(dar$pop, dar$peak))]
  x <- x[order(abs(x$distance), -abs(x$M)), ][1, ]; p <- as.numeric(strsplit(x$query_region, "-")[[1]][2:3])
  chr <- strsplit(x$query_region, "-")[[1]][1]
  data.frame(LOCI[i, ], peak = x$query_region, distance = x$distance, region = sprintf("%s-%d-%d", chr, p[1] - FLANK, p[2] + FLANK))
}))
write.csv(loci, rf("loci.csv"), row.names = FALSE); print(loci, row.names = FALSE)

for (i in seq_len(nrow(loci))) {
  if (is.na(loci$peak[i])) { message("no ", loci$dir[i], " peak near ", loci$gene[i], " in ", loci$pop[i]); next }
  cells <- colnames(a)[ATAC_POPS[[loci$pop[i]]](lab) & sco >= msc]
  s <- subset(a, cells = cells); hl <- StringToGRanges(loci$peak[i])
  trk <- function(by, cols) CoveragePlot(s, region = loci$region[i], group.by = by, region.highlight = hl,
                                         annotation = TRUE, peaks = TRUE, links = FALSE) & scale_fill_manual(values = cols) &
    theme(text = element_text(size = BASE), axis.text = element_text(size = BASE - 1))
  save_panel(cfg, trk("grp", COL_HL), paste0("Fig4e_", loci$gene[i]), 88, 70,
             data.frame(loci[i, ], cells_high = sum(s$grp == "High"), cells_low = sum(s$grp == "Low")))
  save_panel(cfg, trk("donor", COL_DON), c(BACH2 = "FigS8a", IL1B = "FigS8b")[[loci$gene[i]]], 88, 95,
             data.frame(loci[i, ], as.data.frame(table(donor = s$donor))))
}
