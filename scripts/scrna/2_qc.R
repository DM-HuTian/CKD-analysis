# 2_qc.R - Per-library QC with the rules of the original per-sample script:
# CreateSeuratObject(min.cells = 3, min.features = 200); 200-6000 genes; percent.MT <= 12.
# 10x Flex input is the library-level raw matrix, so min.features also calls cells (as in v9).
# In : metadata/samples.tsv; raw/scrna; inputs$v9_cells
# Out: processed/scrna/2_qc/<library>.rds; results/scrna/2_qc/{qc_summary.csv, qc_violin.pdf}
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); p <- cfg$params$scrna
suppressPackageStartupMessages(library(Seurat))
d <- hiac_step(cfg, "2_qc")
samples <- read.delim(hiac_path(cfg, "inputs", "sample_sheet"), colClasses = "character")
samples <- samples[samples$scrna_library_id != "", ]
fz <- read.delim(hiac_path(cfg, "inputs", "v9_cells"))

qc <- list()
pdf(file.path(d[["res"]], "qc_violin.pdf"), width = 9, height = 3.5)
for (i in seq_len(nrow(samples))) {
  lib <- samples$donor_label[i]
  counts <- Read10X(file.path(hiac_path(cfg, "inputs", "scrna_dir"), sub(" .*$", "", samples$scrna_filtered_input[i])))
  o <- CreateSeuratObject(counts, project = lib, min.cells = p$qc_min_cells, min.features = p$qc_min_features)
  o$orig.ident <- factor(lib); Idents(o) <- "orig.ident"   # Singleron barcodes contain "_"
  o$percent.MT <- PercentageFeatureSet(o, pattern = p$qc_mt_pattern)
  print(VlnPlot(o, c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3, pt.size = 0, layer = "counts") +
          patchwork::plot_annotation(lib))
  n0 <- ncol(o)
  o <- subset(o, subset = nFeature_RNA >= p$qc_min_features & nFeature_RNA <= p$qc_max_features &
                          percent.MT <= p$qc_max_percent_mt)
  saveRDS(o, file.path(d[["proc"]], paste0(lib, ".rds")))
  bc <- core_bc(colnames(o)); v9 <- fz$barcode[fz$library == lib]
  qc[[lib]] <- data.frame(library = lib, platform = samples$scrna_platform[i], cells_min_features = n0,
                          cells_after_qc = ncol(o), genes = nrow(o), median_genes = median(o$nFeature_RNA),
                          cells_v9 = length(v9), v9_cells_kept = sum(v9 %in% bc), qc_cells_not_in_v9 = sum(!bc %in% v9))
}
dev.off()
qc <- do.call(rbind, qc)
write.csv(qc, file.path(d[["res"]], "qc_summary.csv"), row.names = FALSE)
print(qc, row.names = FALSE)
hiac_session(d)
