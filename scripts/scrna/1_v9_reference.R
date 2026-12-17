# 1_v9_reference.R - Record how the manuscript-v9 object was built; freeze its cells and labels.
# Doublet removal (scDblFinder) and the removal of three clusters (936 cells) cannot be re-run
# exactly, and final_celltype came from a lost script. For each v9 cell this step stores its
# library (matched by barcode), v9 donor label, v9 cluster and manual labels. Run once.
# In : inputs$v9_scrna_object; raw/scrna barcodes
# Out: results/scrna/1_v9_reference/{object_report.txt, v9_cells.csv.gz, v9_label_to_library.csv}
#      inputs$v9_cells (protected metadata)
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo)
suppressPackageStartupMessages(library(Seurat))
d <- hiac_step(cfg, "1_v9_reference")
fmt <- function(v) tryCatch(paste(format(v), collapse = ","), error = function(e) class(v)[1])

obj <- readRDS(hiac_path(cfg, "inputs", "v9_scrna_object"))
md <- obj@meta.data[, tolower(colnames(obj@meta.data)) != "birth"]   # never export birth dates

# Processing record
sink(file.path(d[["res"]], "object_report.txt"), split = TRUE)
cat("SeuratObject", as.character(obj@version), "|", ncol(obj), "cells |", nrow(obj), "genes | assays:",
    paste(SeuratObject::Assays(obj), collapse = ", "), "\n")
for (cm in obj@commands) {
  cat("\n--", cm@name, format(cm@time.stamp), "\n")
  for (n in names(cm@params)) if (length(cm@params[[n]]) %in% 1:15) cat("   ", n, "=", fmt(cm@params[[n]]), "\n")
}
cat("\nCells per donor\n"); print(table(md$orig.ident))
cat("\ncustomclassif x final_celltype\n"); print(table(md$customclassif, md$final_celltype))
sink()

v9 <- data.frame(cell = colnames(obj), md, Embeddings(obj, "umap"), check.names = FALSE)
write.csv(v9, gzfile(file.path(d[["res"]], "v9_cells.csv.gz")), row.names = FALSE)
rm(obj); invisible(gc())

# Library of each v9 donor label, by barcode overlap with the raw matrices
samples <- read.delim(hiac_path(cfg, "inputs", "sample_sheet"), colClasses = "character")
samples <- samples[samples$scrna_library_id != "", ]
read_bc <- function(spec) {
  f <- file.path(hiac_path(cfg, "inputs", "scrna_dir"), sub(" .*$", "", spec))
  core_bc(readLines(list.files(f, "^barcodes\\.tsv(\\.gz)?$", full.names = TRUE)[1]))
}
lib_bc <- lapply(setNames(samples$scrna_filtered_input, samples$donor_label), read_bc)
v9$barcode <- core_bc(v9$cell)
map <- do.call(rbind, lapply(sort(unique(v9$orig.ident)), function(l) {
  ov <- sapply(lib_bc, function(b) sum(v9$barcode[v9$orig.ident == l] %in% b))
  data.frame(v9_label = l, library = names(which.max(ov)), cells = sum(v9$orig.ident == l), found = max(ov))
}))
stopifnot(!anyDuplicated(map$library), all(map$found == map$cells))
write.csv(map, file.path(d[["res"]], "v9_label_to_library.csv"), row.names = FALSE)
cat("\nv9 labels that differ from samples.tsv:\n"); print(map[map$v9_label != map$library, ], row.names = FALSE)

fz <- data.frame(library = map$library[match(v9$orig.ident, map$v9_label)], barcode = v9$barcode,
                 v9_label = v9$orig.ident, v9_cluster = v9$seurat_clusters,
                 final_celltype = v9$final_celltype, customclassif = v9$customclassif)
write.table(fz, gzfile(hiac_path(cfg, "inputs", "v9_cells")), sep = "\t", quote = FALSE, row.names = FALSE)
hiac_session(d)
