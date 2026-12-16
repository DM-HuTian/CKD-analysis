# ============================================================
# F6 step 0, part 1 — export CD8 cells for Geneformer
#
# Writes raw counts as .mtx plus gene/cell tables. Deliberately avoids
# SeuratDisk: the mtx route has no version-fragile dependencies and the
# AnnData is assembled on the Python side instead.
#
# Cells are capped per donor so that the HIGH/LOW embedding centroid cannot
# be driven by whichever donor happens to contribute the most cells.
# Self-contained. Paste whole file into R.
# ============================================================
cat("\n>>> F6 step 0 — export CD8 for Geneformer <<<\n")
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F6/export"
CAP <- 400                                   # max cells per donor
dir.create(path.expand(OUT), recursive = TRUE, showWarnings = FALSE)

if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident)
m$.sr    <- as.character(m$singleR_label)

is_cd8 <- grepl("CD8 T cells", m$.sr)
cat(sprintf("CD8 cells total: %d  (naive %d)\n",
            sum(is_cd8), sum(m$.sr == "Naive CD8 T cells")))
cat("per donor before cap:\n"); print(table(m$.donor[is_cd8]))

set.seed(1)
idx <- unlist(lapply(sort(unique(m$.donor)), function(d) {
  i <- which(is_cd8 & m$.donor == d)
  if (length(i) > CAP) sample(i, CAP) else i
}))
cat(sprintf("\nafter cap at %d/donor: %d cells\n", CAP, length(idx)))
cat("per donor after cap:\n"); print(table(m$.donor[idx]))

cnt <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
cnt <- cnt[, idx, drop = FALSE]
cnt <- cnt[Matrix::rowSums(cnt) > 0, , drop = FALSE]
cat(sprintf("genes with any count: %d\n", nrow(cnt)))

md <- data.frame(
  cell     = colnames(cnt),
  donor    = m$.donor[idx],
  mGFR     = as.numeric(m$mGFR[idx]),
  sr       = m$.sr[idx],
  naive    = as.integer(m$.sr[idx] == "Naive CD8 T cells"),
  n_counts = as.numeric(Matrix::colSums(cnt)),
  n_genes  = as.numeric(Matrix::colSums(cnt > 0)),
  stringsAsFactors = FALSE)
md$grp <- ifelse(md$mGFR >= 50, "HIGH", "LOW")

stopifnot(!any(is.na(md$mGFR)))
stopifnot(length(unique(md$donor)) == 12)
cat("\ndonors:", length(unique(md$donor)),
    "| HIGH", sum(md$grp == "HIGH"), "cells /", length(unique(md$donor[md$grp == "HIGH"])), "donors",
    "| LOW",  sum(md$grp == "LOW"),  "cells /", length(unique(md$donor[md$grp == "LOW"])),  "donors\n")
cat("median genes/cell by group:  HIGH",
    median(md$n_genes[md$grp == "HIGH"]), " LOW", median(md$n_genes[md$grp == "LOW"]), "\n")
cat("  ^ if these differ a lot, gate 1 in the Python step is the one to watch\n")

Matrix::writeMM(cnt, file.path(path.expand(OUT), "counts.mtx"))   # genes x cells
write.table(rownames(cnt), file.path(path.expand(OUT), "genes.tsv"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)
write.csv(md, file.path(path.expand(OUT), "meta.csv"), row.names = FALSE)

cat("\nwritten to", OUT, ":\n"); print(list.files(path.expand(OUT)))
cat("\nnext: run F6_step0_gate.py\n")
