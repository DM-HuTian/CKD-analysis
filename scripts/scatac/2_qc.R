# scatac/2_qc.R - Per-library Signac objects and cell QC (as in v9 scATACQC.R).
# Cell Ranger ATAC 2.1.0 output per library: filtered_peak_bc_matrix.h5, singlecell.csv and fragments.tsv.gz.
# Peaks detected in >= 10 cells, cells with >= 200 peaks; gene annotation EnsDb.Hsapiens.v86 with "chr" prefixes (hg38).
# Nucleosome signal; TSS enrichment; fraction of fragments in peaks (FRiP, %); blacklist ratio.
# Cells kept: 3,000-100,000 fragments in peaks, TSS enrichment > 2, nucleosome signal < 4, FRiP > 15%, blacklist ratio < 0.05.
# Panel: Supplementary Fig. 6a (QC metrics per donor with the thresholds).
# In : inputs$scatac_dir (via samples.tsv); inputs$scatac_v9_cells (step 1)
# Out: processed/scatac/2_qc/atac_qc.rds (list of filtered objects, one per donor);
#      results/scatac/2_qc/{qc_cells.csv.gz, qc_summary.csv}; results/panels/FigS6a
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scatac_utils.R"))
cfg <- hiac_config(repo); qp <- cfg$params$scatac$qc
d <- hiac_step(cfg, "2_qc", "scatac"); rf <- function(f) file.path(d[["res"]], f)

if (!panels_only()) {
  suppressPackageStartupMessages({ library(Signac); library(Seurat) })
  lib <- atac_libraries(cfg)
  ann <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86)
  GenomeInfoDb::seqlevels(ann) <- paste0("chr", GenomeInfoDb::seqlevels(ann)); GenomeInfoDb::genome(ann) <- "hg38"
  objs <- list(); qcc <- list()
  for (i in seq_len(nrow(lib))) {
    message(lib$donor[i])
    counts <- Read10X_h5(file.path(lib$dir[i], "filtered_peak_bc_matrix.h5"))
    meta <- read.csv(file.path(lib$dir[i], "singlecell.csv"), header = TRUE, row.names = 1)
    sh <- intersect(colnames(counts), rownames(meta)); counts <- counts[, sh]; meta <- meta[sh, ]
    ca <- CreateChromatinAssay(counts = counts, sep = c(":", "-"), genome = "hg38", annotation = ann,
                               fragments = file.path(lib$dir[i], "fragments.tsv.gz"),
                               min.cells = qp$min_cells, min.features = qp$min_features)
    o <- CreateSeuratObject(counts = ca, assay = "ATAC", meta.data = meta)
    o$donor <- lib$donor[i]; o$group <- lib$group[i]
    o <- NucleosomeSignal(o)
    o <- if ("fast" %in% names(formals(TSSEnrichment))) TSSEnrichment(o, fast = TRUE) else TSSEnrichment(o)
    o$pct_reads_in_peaks <- o$peak_region_fragments / o$passed_filters * 100
    o$blacklist_ratio <- o$blacklist_region_fragments / o$peak_region_fragments
    md <- o@meta.data
    pass <- with(md, nCount_ATAC > qp$min_fragments & nCount_ATAC < qp$max_fragments & TSS.enrichment > qp$min_tss &
                     nucleosome_signal < qp$max_nucleosome & pct_reads_in_peaks > qp$min_frip & blacklist_ratio < qp$max_blacklist)
    pass[is.na(pass)] <- FALSE
    qcc[[i]] <- data.frame(donor = lib$donor[i], group = lib$group[i], barcode = colnames(o),
                           md[, c("nCount_ATAC", "TSS.enrichment", "nucleosome_signal", "pct_reads_in_peaks", "blacklist_ratio")],
                           pass = pass, row.names = NULL)
    objs[[lib$donor[i]]] <- subset(o, cells = colnames(o)[pass])
  }
  saveRDS(objs, file.path(d[["proc"]], "atac_qc.rds"))
  qcc <- do.call(rbind, qcc)
  write.csv(qcc, gzfile(rf("qc_cells.csv.gz")), row.names = FALSE)

  # Summary and agreement with the v9 cell set
  v9 <- read.delim(hiac_path(cfg, "inputs", "scatac_v9_cells"))
  sm <- do.call(rbind, lapply(split(qcc, qcc$donor), function(x) { k <- x$barcode[x$pass]; v <- v9$barcode[v9$donor == x$donor[1]]
    data.frame(donor = x$donor[1], group = x$group[1], cells_called = nrow(x), cells_qc = length(k), cells_v9 = length(v),
               v9_kept = sum(v %in% k), qc_not_in_v9 = sum(!k %in% v),
               median_fragments_in_peaks = median(x$nCount_ATAC[x$pass]), median_tss = median(x$TSS.enrichment[x$pass]),
               median_frip = median(x$pct_reads_in_peaks[x$pass])) }))
  write.csv(sm, rf("qc_summary.csv"), row.names = FALSE)
  print(sm, row.names = FALSE, digits = 4)
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
qcc <- read.csv(rf("qc_cells.csv.gz"))
lev <- unique(qcc$donor[order(qcc$group, qcc$donor)])
TH <- data.frame(metric = c("Fragments in peaks (log10)", "Fragments in peaks (log10)", "TSS enrichment", "Nucleosome signal",
                            "Fragments in peaks (%)"),
                 y = c(log10(qp$min_fragments), log10(qp$max_fragments), qp$min_tss, qp$max_nucleosome, qp$min_frip))
ql <- rbind(data.frame(donor = qcc$donor, group = qcc$group, metric = "Fragments in peaks (log10)", value = log10(qcc$nCount_ATAC)),
            data.frame(donor = qcc$donor, group = qcc$group, metric = "TSS enrichment", value = pmin(qcc$TSS.enrichment, 20)),
            data.frame(donor = qcc$donor, group = qcc$group, metric = "Nucleosome signal", value = qcc$nucleosome_signal),
            data.frame(donor = qcc$donor, group = qcc$group, metric = "Fragments in peaks (%)", value = qcc$pct_reads_in_peaks))
ql$donor <- factor(ql$donor, lev); ql$metric <- factor(ql$metric, unique(ql$metric)); TH$metric <- factor(TH$metric, levels(ql$metric))
s6a <- ggplot(ql[is.finite(ql$value), ], aes(donor, value, fill = group)) +
  geom_violin(scale = "width", linewidth = .2, colour = "grey30") +
  geom_hline(data = TH, aes(yintercept = y), linetype = "dashed", linewidth = .3, colour = "grey40") +
  facet_wrap(~ metric, nrow = 1, scales = "free_y") + scale_fill_manual(values = COL_GROUP, labels = GROUP_LAB, name = NULL) +
  coord_cartesian(clip = "on") + labs(x = NULL, y = NULL, subtitle = "All called cells; dashed lines: QC thresholds; TSS enrichment above 20 shown at 20") +
  theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1))
save_panel(cfg, s6a, "FigS6a", 150, 60, ql)
