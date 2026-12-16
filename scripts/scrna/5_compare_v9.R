# 5_compare_v9.R - Cell-by-cell comparison of the reproduced object with the v9 object.
# Cells are matched by library and barcode. Per library: cells in each object, SingleR label
# agreement, naive CD8 fraction of CD8 T cells; overall: adjusted Rand index of the clusters.
# In : results/scrna/1_v9_reference/v9_cells.csv.gz; inputs$v9_cells; results/scrna/4_annotate/cells.csv.gz
# Out: results/scrna/5_compare_v9/{compare_per_library.csv, singleR_confusion.csv, cluster_crosstab.csv}
# Skipped with a message where step 1 was not run here (its output comes with the data: results/scrna/1_v9_reference).
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo)
d <- hiac_step(cfg, "5_compare_v9"); res <- hiac_out(cfg, "results", "scrna")
f9 <- file.path(res, "1_v9_reference", "v9_cells.csv.gz")
if (!file.exists(f9)) message("5_compare_v9: ", f9, " not found (output of step 1); comparison with v9 skipped") else {
  v9  <- read.csv(f9, check.names = FALSE)
  fz  <- read.delim(hiac_path(cfg, "inputs", "v9_cells"))
  new <- read.csv(file.path(res, "4_annotate", "cells.csv.gz"))
  v9$library <- fz$library[match(paste(v9$orig.ident, core_bc(v9$cell)), paste(fz$v9_label, fz$barcode))]
  v9$key <- paste(v9$library, core_bc(v9$cell)); new$key <- paste(new$library, core_bc(new$cell))
  both <- merge(v9[, c("key", "library", "singleR_label", "seurat_clusters")],
                new[, c("key", "singleR_label", "seurat_clusters")], by = "key", suffixes = c("_v9", "_new"))

  naive_frac <- function(l) sum(monaco_naive_cd8(l)) / sum(monaco_cd8(l))
  ari <- function(a, b) { t <- table(a, b); s <- function(x) sum(choose(x, 2)); sa <- s(rowSums(t)); sb <- s(colSums(t))
    e <- sa * sb / choose(sum(t), 2); (s(t) - e) / ((sa + sb) / 2 - e) }
  cmp <- do.call(rbind, lapply(sort(unique(new$library)), function(l) {
    a <- v9[v9$library == l, ]; b <- new[new$library == l, ]; s <- both[both$library == l, ]
    data.frame(library = l, v9_label = paste(unique(a$orig.ident), collapse = ","), cells_v9 = nrow(a),
               cells_new = nrow(b), cells_in_both = nrow(s),
               label_agreement = round(mean(s$singleR_label_v9 == s$singleR_label_new), 4),
               naive_cd8_v9 = round(naive_frac(a$singleR_label), 4), naive_cd8_new = round(naive_frac(b$singleR_label), 4))
  }))
  write.csv(cmp, file.path(d[["res"]], "compare_per_library.csv"), row.names = FALSE)
  write.csv(as.data.frame.matrix(table(both$singleR_label_v9, both$singleR_label_new)), file.path(d[["res"]], "singleR_confusion.csv"))
  write.csv(as.data.frame.matrix(table(both$seurat_clusters_v9, both$seurat_clusters_new)), file.path(d[["res"]], "cluster_crosstab.csv"))
  print(cmp, row.names = FALSE)
  cat(sprintf("\nAll: %d v9 cells, %d reproduced, %d in both; SingleR agreement %.2f%%; cluster ARI %.3f\n",
              nrow(v9), nrow(new), nrow(both), 100 * mean(both$singleR_label_v9 == both$singleR_label_new),
              ari(both$seurat_clusters_v9, both$seurat_clusters_new)))
}
