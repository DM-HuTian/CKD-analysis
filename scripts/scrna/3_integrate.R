# 3_integrate.R - Merge, normalize and integrate with the parameters recorded in the v9 object:
# SCTransform v1 (one model, 3,000 variable genes), PCA 50 (seed 42), Harmony by donor,
# neighbours and UMAP on Harmony 1-30 (k 20; uwot/cosine, 30 neighbours, min.dist 0.3, seed 42),
# Louvain clusters at resolution 0.5. v9 integrated 70,461 cells before dropping 936 in three
# clusters; those cells are lost, so cell_set "v9" runs on the 69,525 v9 cells.
# conserve.memory computes residuals for the variable genes only (same model, fits in 24 GB).
# In : processed/scrna/2_qc/<library>.rds; inputs$v9_cells
# Out: processed/scrna/3_integrate/scrna_integrated.rds
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); p <- cfg$params$scrna; ip <- p$integration_params
suppressPackageStartupMessages({ library(Seurat); library(harmony) })
future::plan("sequential"); options(future.globals.maxSize = 16 * 1024^3)   # no parallel copies of the data
set.seed(cfg$params$seed)
d <- hiac_step(cfg, "3_integrate"); out_rds <- file.path(d[["proc"]], "scrna_integrated.rds"); unlink(out_rds)

libs <- sub("\\.rds$", "", list.files(file.path(hiac_out(cfg, "processed", "scrna"), "2_qc"), "\\.rds$"))
fz <- read.delim(hiac_path(cfg, "inputs", "v9_cells"))
objs <- lapply(libs, function(lib) {
  o <- readRDS(file.path(hiac_out(cfg, "processed", "scrna"), "2_qc", paste0(lib, ".rds")))
  if (identical(p$cell_set, "v9")) o <- subset(o, cells = colnames(o)[core_bc(colnames(o)) %in% fz$barcode[fz$library == lib]])
  message(sprintf("%-6s %6d cells", lib, ncol(o)))
  o
})
obj <- JoinLayers(merge(objs[[1]], objs[-1], add.cell.ids = libs))   # one count matrix, as in Seurat 4
rm(objs); invisible(gc())
message("merged: ", ncol(obj), " cells, ", nrow(obj), " genes")

obj <- NormalizeData(obj, verbose = FALSE)   # LogNormalize, used by SingleR (step 4)
obj <- SCTransform(obj, vst.flavor = ip$sct_vst_flavor, variable.features.n = ip$sct_variable_features,
                   conserve.memory = isTRUE(ip$sct_conserve_memory), verbose = FALSE)
obj <- RunPCA(obj, npcs = ip$npcs, seed.use = ip$pca_seed, verbose = FALSE)
obj <- RunHarmony(obj, group.by.vars = ip$harmony_group_by, verbose = FALSE)
dims <- seq_len(ip$dims)
obj <- FindNeighbors(obj, reduction = "harmony", dims = dims, k.param = ip$k_param, verbose = FALSE)
obj <- FindClusters(obj, resolution = ip$cluster_resolution, random.seed = ip$cluster_seed, verbose = FALSE)
obj <- RunUMAP(obj, reduction = "harmony", dims = dims, metric = ip$umap_metric, n.neighbors = ip$umap_n_neighbors,
               min.dist = ip$umap_min_dist, seed.use = ip$umap_seed, verbose = FALSE)
saveRDS(obj, out_rds)
print(table(obj$orig.ident)); message("clusters: ", nlevels(obj$seurat_clusters))
hiac_session(d)
