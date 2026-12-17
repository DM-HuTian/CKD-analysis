# scatac/5_motifs.R - Motif annotation and chromVAR deviations (as in v9 44B.R / 44BC.R).
# JASPAR2020 CORE motifs of human (species 9606; 633 matrices in v9), scanned in all peaks with motifmatchr (AddMotifs,
# BSgenome.Hsapiens.UCSC.hg38, which also adds the GC content used by FindMotifs); chromVAR deviations computed with
# chromVAR directly as Signac's former RunChromVAR did (GC bias, background peaks with seed 42, expectations; serial), on
# peaks of chr1-22, X and Y with at least one count (as v9 44BC.R). chromVAR is used only as a diagnostic: the high-mGFR libraries were sequenced more deeply, and per-cell
# deviations track depth, so motif activity is not compared between groups.
# Panel: Supplementary Fig. 6d (mean chromVAR deviation per cell vs fragments in peaks).
# In : processed/scatac/4_annotate/scatac_annotated.rds; inputs$v9_scatac_dir/v9_scatac_motifs.tsv
# Out: processed/scatac/5_motifs/scatac_motifs.rds; results/scatac/5_motifs/{motifs.csv, chromvar_depth.csv.gz, chromvar_depth_motifs.csv};
#      results/panels/FigS6d
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scatac_utils.R"))
cfg <- hiac_config(repo); mp <- cfg$params$scatac$motifs
d <- hiac_step(cfg, "5_motifs", "scatac"); rf <- function(f) file.path(d[["res"]], f)

if (!panels_only()) {
  suppressPackageStartupMessages({ library(Signac); library(Seurat) })
  hg38 <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38; f_obj <- file.path(d[["proc"]], "scatac_motifs.rds")
  if (file.exists(f_obj)) a <- readRDS(f_obj) else {   # motif scan saved before chromVAR, so a rerun skips it
    a <- readRDS(file.path(hiac_out(cfg, "processed", "scatac"), "4_annotate", "scatac_annotated.rds"))
    DefaultAssay(a) <- "ATAC"
    suppressPackageStartupMessages(library(mp$database, character.only = TRUE))
    pfm <- TFBSTools::getMatrixSet(get(mp$database), opts = list(species = mp$species, collection = mp$collection))
    a <- AddMotifs(a, genome = hg38, pfm = pfm)
    saveRDS(a, f_obj)
  }
  if (!"chromvar" %in% SeuratObject::Assays(a)) {
    BiocParallel::register(BiocParallel::SerialParam())
    pk <- granges(a[["ATAC"]]); cnt <- GetAssayData(a, assay = "ATAC", layer = "counts")
    keep <- as.character(GenomicRanges::seqnames(pk)) %in% paste0("chr", c(1:22, "X", "Y")) & Matrix::rowSums(cnt) > 0
    se <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = cnt[keep, ]), rowRanges = pk[keep])
    se <- chromVAR::addGCBias(se, genome = hg38)
    rd <- SummarizedExperiment::rowData(se); rd$bias[is.na(rd$bias)] <- 0; SummarizedExperiment::rowData(se) <- rd
    set.seed(cfg$params$scatac$seed); bg <- chromVAR::getBackgroundPeaks(se)
    mm <- Motifs(a[["ATAC"]])@data[rownames(cnt)[keep], ]
    dev <- chromVAR::computeDeviations(object = se, annotations = mm, background_peaks = bg, expectation = chromVAR::computeExpectations(se))
    z <- SummarizedExperiment::assays(dev)[["z"]]; dimnames(z) <- list(colnames(mm), colnames(a))
    a[["chromvar"]] <- CreateAssayObject(data = z); rm(se, dev, cnt); invisible(gc())
    DefaultAssay(a) <- "ATAC"
    saveRDS(a, f_obj)
  }

  mn <- unlist(Motifs(a[["ATAC"]])@motif.names); v9m <- read.delim(file.path(hiac_path(cfg, "inputs", "v9_scatac_dir"), "v9_scatac_motifs.tsv"))
  write.csv(data.frame(id = names(mn), name = mn, in_v9 = names(mn) %in% v9m$id), rf("motifs.csv"), row.names = FALSE)
  cat(sprintf("Motifs: %d (v9 %d, shared %d)\n", length(mn), nrow(v9m), sum(names(mn) %in% v9m$id)))

  # Depth dependence of the deviations
  z <- GetAssayData(a, assay = "chromvar", layer = "data"); ld <- log10(a$nCount_ATAC)
  write.csv(data.frame(donor = a$donor, group = a$group, log10_fragments = ld, mean_deviation = Matrix::colMeans(z)),
            gzfile(rf("chromvar_depth.csv.gz")), row.names = FALSE)
  rho <- apply(as.matrix(z), 1, function(v) suppressWarnings(cor(v, ld, method = "spearman", use = "complete.obs")))
  write.csv(data.frame(id = rownames(z), name = mn[rownames(z)], rho_depth = rho), rf("chromvar_depth_motifs.csv"), row.names = FALSE)
  cat(sprintf("Per-motif Spearman with log10 fragments: median |rho| %.2f; |rho| > 0.2 in %d of %d motifs\n",
              median(abs(rho), na.rm = TRUE), sum(abs(rho) > 0.2, na.rm = TRUE), length(rho)))
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
cz <- read.csv(rf("chromvar_depth.csv.gz")); mr <- read.csv(rf("chromvar_depth_motifs.csv"))
s6d <- ggplot(cz, aes(log10_fragments, mean_deviation, colour = group)) +
  geom_point(size = .15, alpha = .25, stroke = 0) + geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = .6) +
  scale_colour_manual(values = COL_GROUP, labels = GROUP_LAB, name = NULL) +
  labs(x = "Fragments in peaks per cell (log10)", y = "Mean chromVAR deviation (z)",
       subtitle = sprintf("Per-motif Spearman with depth: median |ρ| = %.2f", median(abs(mr$rho_depth), na.rm = TRUE))) +
  guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1))) + theme(legend.position = "top")
save_panel(cfg, s6d, "FigS6d", 75, 62)
