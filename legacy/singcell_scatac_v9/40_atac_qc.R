suppressPackageStartupMessages({
  library(Signac)
  library(Seurat)
  library(SeuratObject)
  library(EnsDb.Hsapiens.v86)
  library(GenomeInfoDb)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

candidates <- c("~/brain/scATAC_data",
                "~/scATAC_data",
                "/home/rstudio/scATAC_data",
                "/home/rstudio/brain/scATAC_data")
ATAC_DIR <- NULL
for (p in candidates) {
  if (dir.exists(path.expand(p))) {
    ATAC_DIR <- p
    break
  }
}
if (is.null(ATAC_DIR)) stop("找不到 scATAC_data")
ATAC_DIR <- path.expand(ATAC_DIR)
cat("✓ ATAC_DIR: ", ATAC_DIR, "\n", sep="")
cat("  内容: ", paste(list.files(ATAC_DIR), collapse=", "), "\n", sep="")

OUT_ATAC <- "~/brain/HIAC_v2_output/05_scATAC"
dir.create(OUT_ATAC, showWarnings = FALSE, recursive = TRUE)

SAMPLE_MAP <- data.frame(
  folder      = c("LOW6","HIGH5","LOW7","HIGH6"),
  scRNA_label = c("LOW6",   "HIGH5",  NA,       "HIGH6"),
  group       = c("LOW",    "HIGH",   "LOW",    "HIGH"),
  mGFR        = c(31.19,    93.9,     NA,       94.5),
  age         = c(76,       73,       NA,       77),
  sex         = c("W",      "W",      NA,       "W"),
  stringsAsFactors = FALSE)
print(SAMPLE_MAP)

cat("\n[40] 加载 hg38 annotation from EnsDb\n")
annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotation) <- paste0("chr", seqlevels(annotation))
genome(annotation) <- "hg38"
cat("  annotation: ", length(annotation), " features\n", sep="")

atac_objs <- list()

for (i in seq_len(nrow(SAMPLE_MAP))) {
  s <- SAMPLE_MAP$folder[i]
  cat("\n========== ", s, " (", SAMPLE_MAP$group[i], ") ==========\n", sep="")
  t0 <- Sys.time()
  
  s_dir <- file.path(ATAC_DIR, s)
  h5_path <- file.path(s_dir, "filtered_peak_bc_matrix.h5")
  frag_path <- file.path(s_dir, "fragments.tsv.gz")
  meta_path <- file.path(s_dir, "singlecell.csv")
  
  cat("  files: ",
      ifelse(file.exists(h5_path), "h5 ✓", "h5 ✗"), " | ",
      ifelse(file.exists(frag_path), "frag ✓", "frag ✗"), " | ",
      ifelse(file.exists(meta_path), "meta ✓", "meta ✗"),
      "\n", sep="")
  if (!file.exists(frag_path)) {
    cat("  [skip] no fragments\n")
    next
  }
  
  counts <- Read10X_h5(h5_path)
  meta <- read.csv(meta_path, header = TRUE, row.names = 1)
  cat("  cells in h5: ", ncol(counts),
      "  meta rows: ", nrow(meta), "\n", sep="")
  
  shared <- intersect(colnames(counts), rownames(meta))
  counts <- counts[, shared]
  meta <- meta[shared, ]
  cat("  shared: ", length(shared), "\n", sep="")
  
  chrom_assay <- CreateChromatinAssay(
    counts = counts,
    sep = c(":", "-"),
    genome = "hg38",
    fragments = frag_path,
    annotation = annotation,
    min.cells = 10,
    min.features = 200)
  
  atac <- CreateSeuratObject(
    counts = chrom_assay,
    assay = "ATAC",
    meta.data = meta)
  atac$sample <- s
  atac$scRNA_label <- SAMPLE_MAP$scRNA_label[i]
  atac$group <- SAMPLE_MAP$group[i]
  atac$mGFR <- SAMPLE_MAP$mGFR[i]
  atac$age <- SAMPLE_MAP$age[i]
  atac$sex <- SAMPLE_MAP$sex[i]
  
  cat("  NucleosomeSignal ... ")
  ts <- Sys.time()
  atac <- NucleosomeSignal(atac)
  cat(round(as.numeric(Sys.time() - ts, units="secs"), 0), "s\n")
  
  cat("  TSSEnrichment ... ")
  ts <- Sys.time()
  atac <- TSSEnrichment(atac, fast = TRUE)
  cat(round(as.numeric(Sys.time() - ts, units="secs"), 0), "s\n")
  
  atac$pct_reads_in_peaks <- atac$peak_region_fragments / atac$passed_filters * 100
  atac$blacklist_ratio <- atac$blacklist_region_fragments / atac$peak_region_fragments
  
  atac_objs[[s]] <- atac
  
  cat("  final cells: ", ncol(atac),
      " | TSS med: ", round(median(atac$TSS.enrichment), 2),
      " | nucleo med: ", round(median(atac$nucleosome_signal, na.rm=TRUE), 2),
      " | FRiP med: ", round(median(atac$pct_reads_in_peaks, na.rm=TRUE), 1), "%\n", sep="")
  cat("  耗时: ", round(as.numeric(Sys.time() - t0, units="mins"), 1), " min\n", sep="")
}

saveRDS(atac_objs, file.path(OUT_ATAC, "40_atac_objs_preQC.rds"))

cat("\n[40] QC violin\n")

qc_df <- do.call(rbind, lapply(atac_objs, function(o) {
  data.frame(
    sample = o$sample[1],
    group = o$group[1],
    barcode = colnames(o),
    nCount_ATAC = o$nCount_ATAC,
    TSS = o$TSS.enrichment,
    nucleosome = o$nucleosome_signal,
    FRiP = o$pct_reads_in_peaks,
    blacklist = o$blacklist_ratio,
    stringsAsFactors = FALSE)
}))
qc_df$sample <- factor(qc_df$sample,
                       levels = c("HIGH5","HIGH6","LOW6","LOW7"))

p_qc <- patchwork::wrap_plots(
  lapply(c("nCount_ATAC","TSS","nucleosome","FRiP","blacklist"),
         function(m) {
           ggplot(qc_df, aes(sample, .data[[m]], fill = group)) +
             geom_violin(color = NA, alpha = 0.7) +
             geom_boxplot(width = 0.18, outlier.shape = NA,
                          alpha = 0.85, color = "grey20", linewidth = 0.3) +
             scale_fill_manual(values = c(HIGH="#4DBBD5", LOW="#E64B35"),
                               guide = "none") +
             {if (m %in% c("nCount_ATAC","FRiP")) scale_y_log10(labels = scales::comma)} +
             theme_classic(base_size = 9) +
             theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8)) +
             labs(y = m, x = NULL)
         }), nrow = 1)

cairo_pdf(file.path(OUT_ATAC, "40_QC_violin.pdf"), width = 14, height = 3.5)
print(p_qc)
dev.off()

cat("\n[40] QC filter\n")
atac_objs_qc <- list()
for (s in names(atac_objs)) {
  o <- atac_objs[[s]]
  o_qc <- subset(o,
                 subset = nCount_ATAC > 3000 &
                   nCount_ATAC < 100000 &
                   TSS.enrichment > 2 &
                   nucleosome_signal < 4 &
                   pct_reads_in_peaks > 15 &
                   blacklist_ratio < 0.05)
  atac_objs_qc[[s]] <- o_qc
  cat("  ", s, " (",
      SAMPLE_MAP$group[match(s, SAMPLE_MAP$folder)], "): ",
      ncol(o), " → ", ncol(o_qc),
      " (kept ", round(100*ncol(o_qc)/ncol(o), 1), "%)\n", sep="")
}

saveRDS(atac_objs_qc, file.path(OUT_ATAC, "40_atac_objs_QCfiltered.rds"))

cat("\n[40] 完成\n")
print(list.files(OUT_ATAC, pattern = "^40_"))
