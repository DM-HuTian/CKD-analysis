# scatac/3_integrate.R - Common peak set, LSI, Harmony and UMAP (as in v9 42-1.R and 42.R).
# Peaks of the four libraries are merged (GenomicRanges::reduce); peaks 20-10,000 bp wide are kept and every library is
# re-counted on them (FeatureMatrix). TF-IDF; top features q5; SVD (LSI); UMAP on LSI 2-30 for reference. Harmony on
# LSI 2-30 by donor (matrix interface, seed 42); UMAP on the 29 Harmony dimensions with uwot (30 neighbours, min_dist 0.3,
# cosine, seed 42); neighbours on Harmony 1-29 and SLM clustering at resolution 0.5.
# The peak set is compared with the v9 peak set (identical ranges and overlap).
# Panel: Supplementary Fig. 6b (correlation of each LSI component with sequencing depth).
# In : processed/scatac/2_qc/atac_qc.rds; inputs$v9_scatac_dir/v9_scatac_peaks.bed.gz
# Out: processed/scatac/3_integrate/scatac_integrated.rds; results/scatac/3_integrate/{peaks_vs_v9.csv, depth_cor.csv};
#      results/panels/FigS6b
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scatac_utils.R"))
cfg <- hiac_config(repo); sp <- cfg$params$scatac
d <- hiac_step(cfg, "3_integrate", "scatac"); rf <- function(f) file.path(d[["res"]], f)

if (!panels_only()) {
  suppressPackageStartupMessages({ library(Signac); library(Seurat); library(GenomicRanges) })
  objs <- readRDS(file.path(hiac_out(cfg, "processed", "scatac"), "2_qc", "atac_qc.rds"))

  # Common peaks, re-counted per library
  peaks <- GenomicRanges::reduce(unlist(GRangesList(lapply(objs, function(o) granges(o[["ATAC"]])))))
  w <- GenomicRanges::width(peaks); peaks <- peaks[w > sp$peak_width[1] & w < sp$peak_width[2]]
  message(length(peaks), " common peaks")
  re <- lapply(objs, function(o) {
    fr <- Fragments(o[["ATAC"]])
    m <- FeatureMatrix(fragments = fr, features = peaks, cells = colnames(o))
    ca <- CreateChromatinAssay(counts = m, fragments = fr, annotation = Annotation(o[["ATAC"]]), min.cells = -1, min.features = -1)
    CreateSeuratObject(counts = ca, assay = "ATAC", meta.data = o@meta.data)
  })
  rm(objs); invisible(gc())
  a <- merge(re[[1]], re[-1], add.cell.ids = names(re)); rm(re); invisible(gc())
  a$barcode <- atac_bc(colnames(a))

  # LSI, Harmony, UMAP, clusters
  DefaultAssay(a) <- "ATAC"
  a <- RunSVD(FindTopFeatures(RunTFIDF(a), min.cutoff = sp$top_features))
  dims <- sp$lsi_dims[1]:sp$lsi_dims[2]
  dc <- DepthCor(a, n = max(dims))$data
  a <- RunUMAP(a, reduction = "lsi", dims = dims, reduction.name = "umap.lsi", verbose = FALSE)
  lsi <- Embeddings(a, "lsi")[, dims]; md <- data.frame(donor = a$donor, row.names = colnames(a))
  set.seed(sp$seed)
  h <- tryCatch(harmony::RunHarmony(data_mat = lsi, meta_data = md, vars_use = "donor", verbose = FALSE),
                error = function(e) harmony::HarmonyMatrix(data_mat = lsi, meta_data = md, vars_use = "donor", do_pca = FALSE, verbose = FALSE))
  rownames(h) <- colnames(a); colnames(h) <- paste0("harmony_", seq_len(ncol(h)))
  a[["harmony"]] <- CreateDimReducObject(embeddings = h, key = "harmony_", assay = "ATAC")
  set.seed(sp$seed)
  u <- uwot::umap(h, n_neighbors = sp$umap_neighbors, n_components = 2, min_dist = sp$umap_min_dist, metric = "cosine")
  dimnames(u) <- list(colnames(a), c("umapharmony_1", "umapharmony_2"))
  a[["umap.harmony"]] <- CreateDimReducObject(embeddings = u, key = "umapharmony_", assay = "ATAC")
  a <- FindNeighbors(a, reduction = "harmony", dims = seq_len(ncol(h)), verbose = FALSE)
  a <- FindClusters(a, resolution = sp$cluster_resolution, algorithm = sp$cluster_algorithm, random.seed = 0, verbose = FALSE)
  saveRDS(a, file.path(d[["proc"]], "scatac_integrated.rds"))

  # Peak set and cell set vs v9
  v9p <- read.delim(gzfile(file.path(hiac_path(cfg, "inputs", "v9_scatac_dir"), "v9_scatac_peaks.bed.gz")), header = FALSE)
  v9p <- GRanges(v9p$V1, IRanges(v9p$V2 + 1, v9p$V3))
  pk <- granges(a[["ATAC"]]); same <- sum(paste(pk) %in% paste(v9p))
  ov <- sum(countOverlaps(pk, v9p) > 0)
  v9 <- read.delim(hiac_path(cfg, "inputs", "scatac_v9_cells"))
  pv <- data.frame(peaks = length(pk), peaks_v9 = length(v9p), identical = same, overlapping_v9 = ov,
                   cells = ncol(a), cells_v9 = nrow(v9), cells_shared = sum(paste(a$donor, a$barcode) %in% paste(v9$donor, v9$barcode)),
                   clusters = nlevels(a$seurat_clusters))
  write.csv(pv, rf("peaks_vs_v9.csv"), row.names = FALSE); print(pv, row.names = FALSE)
  write.csv(dc, rf("depth_cor.csv"), row.names = FALSE)
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
dc <- read.csv(rf("depth_cor.csv"))
s6b <- ggplot(dc, aes(Component, counts)) + geom_hline(yintercept = 0, colour = "grey70", linewidth = .3) +
  geom_point(aes(colour = Component == 1), size = 1.2) +
  scale_colour_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey30"), guide = "none") +
  scale_y_continuous(limits = c(-1, 1)) +
  labs(x = "LSI component", y = "Correlation with fragments per cell", subtitle = "Component 1 tracks depth and is not used")
save_panel(cfg, s6b, "FigS6b", 70, 55, dc)
