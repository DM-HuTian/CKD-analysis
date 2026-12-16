# scatac/1_v9_reference.R - Records the v9 scATAC object as a reference for the checks of the later steps.
# The v9 object (Signac, 14,521 cells, 4 libraries) was exported on the analysis server with its cell metadata,
# peak set and motif list (reference/v9_scatac). Its label transfer and peak-gene links were run interactively and
# their scripts were not kept; the labels are re-derived here (step 4) and only compared with v9.
# In : inputs$v9_scatac_dir/{v9_scatac_cells.csv.gz, v9_scatac_peaks.bed.gz, v9_scatac_motifs.tsv}; inputs$sample_sheet
# Out: inputs$scatac_v9_cells (protected: donor label, barcode, v9 label, score, cluster and QC per cell);
#      results/scatac/1_v9_reference/summary.csv
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scatac_utils.R"))
cfg <- hiac_config(repo)
d <- hiac_step(cfg, "1_v9_reference", "scatac"); vdir <- hiac_path(cfg, "inputs", "v9_scatac_dir")
lib <- atac_libraries(cfg)

v <- read.csv(gzfile(file.path(vdir, "v9_scatac_cells.csv.gz")), check.names = FALSE)
v$donor <- lib$donor[match(v$sample, lib$library)]
if (anyNA(v$donor)) stop("v9 cells from a library that is not in samples.tsv (scatac_library_id)")
out <- data.frame(donor = v$donor, group = v$group, barcode = atac_bc(v$cell), v9_label = v$predicted.id,
                  v9_score = v$prediction.score.max, v9_cluster = v$seurat_clusters, v[, c("nCount_ATAC", "nFeature_ATAC",
                  "TSS.enrichment", "nucleosome_signal", "pct_reads_in_peaks", "blacklist_ratio")], check.names = FALSE)
stopifnot(!anyDuplicated(paste(out$donor, out$barcode)))
write.table(out, gzfile(hiac_path(cfg, "inputs", "scatac_v9_cells")), sep = "\t", quote = FALSE, row.names = FALSE)

pk <- read.delim(gzfile(file.path(vdir, "v9_scatac_peaks.bed.gz")), header = FALSE)
mo <- read.delim(file.path(vdir, "v9_scatac_motifs.tsv"))
sm <- do.call(rbind, lapply(split(out, out$donor), function(x) data.frame(donor = x$donor[1], group = x$group[1],
        cells = nrow(x), median_fragments_in_peaks = median(x$nCount_ATAC), median_tss = median(x$TSS.enrichment),
        score_0.30 = sum(x$v9_score >= 0.30),
        cd8_0.30 = sum(grepl("CD8", x$v9_label) & x$v9_score >= 0.30),
        cmono_0.30 = sum(x$v9_label == "Classical monocytes" & x$v9_score >= 0.30))))
write.csv(sm, file.path(d[["res"]], "summary.csv"), row.names = FALSE)
print(sm, row.names = FALSE)
cat(sprintf("v9: %d cells, %d peaks, %d motifs (first %s)\n", nrow(out), nrow(pk), nrow(mo), mo$id[1]))
hiac_session(d)
