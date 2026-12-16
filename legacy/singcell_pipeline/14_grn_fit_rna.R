# Fit GRN coefficients on scRNA CD8: ridge regression of each gene on its ATAC-derived regulators.
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(Matrix); library(RANN) })

PROJ_ROOT  <- "~/brain"
SEURAT_RDS <- file.path(PROJ_ROOT, "HIGH_vs_LOW_celltypenew_with_meta_singleR.rds")
OUT_ATAC   <- file.path(PROJ_ROOT, "HIAC_v2_output/05_scATAC")
COL_CT     <- "singleR_label"
COL_SAMPLE <- "orig.ident"
N_HVG <- 3000; K_NN <- 30; LAMBDA <- 1
NAIVE_GENES <- c("TCF7","LEF1","SELL","CCR7","BACH2","IL7R","KLF2")

get_mat <- function(o, assay, layer) {
  a <- o[[assay]]
  if (inherits(a, "Assay5")) SeuratObject::LayerData(SeuratObject::JoinLayers(o, assay = assay), assay = assay, layer = layer)
  else SeuratObject::GetAssayData(o, assay = assay, layer = layer)
}

base_GRN <- readRDS(file.path(OUT_ATAC, "13_base_GRN.rds"))

rna <- readRDS(SEURAT_RDS); DefaultAssay(rna) <- "RNA"
cd8 <- grep("CD8", unique(rna@meta.data[[COL_CT]]), value = TRUE)
sub <- subset(rna, cells = rownames(rna@meta.data)[rna@meta.data[[COL_CT]] %in% cd8])
rm(rna); gc()
cat("CD8 cells:", ncol(sub), "\n")

sub  <- FindVariableFeatures(sub, nfeatures = N_HVG, verbose = FALSE)
keep <- union(VariableFeatures(sub), intersect(c(rownames(base_GRN), NAIVE_GENES), rownames(sub)))
sub  <- ScaleData(sub, features = VariableFeatures(sub), verbose = FALSE)
sub  <- RunPCA(sub, features = VariableFeatures(sub), npcs = 30, verbose = FALSE)

pca <- Embeddings(sub, "pca")[, 1:30]
nn  <- RANN::nn2(pca, k = K_NN)$nn.idx
A   <- sparseMatrix(i = as.vector(nn), j = rep(seq_len(nrow(nn)), K_NN), x = 1 / K_NN,
                    dims = c(ncol(sub), ncol(sub)))
E    <- get_mat(sub, "RNA", "data")[keep, , drop = FALSE]
Eimp <- as.matrix(E %*% A); colnames(Eimp) <- colnames(sub)
cat("imputed matrix:", nrow(Eimp), "genes x", ncol(Eimp), "cells\n")

tfs   <- intersect(rownames(base_GRN), rownames(Eimp))
targs <- intersect(colnames(base_GRN), rownames(Eimp))
G     <- base_GRN[tfs, targs, drop = FALSE]

coefs <- lapply(targs, function(g) {
  regs <- setdiff(tfs[which(G[, g] > 0)], g)
  if (length(regs) < 1) return(NULL)
  X <- scale(t(Eimp[regs, , drop = FALSE])); y <- scale(Eimp[g, ])
  X[is.na(X)] <- 0
  b <- tryCatch(solve(crossprod(X) + LAMBDA * diag(ncol(X)), crossprod(X, y))[, 1], error = function(e) NULL)
  if (is.null(b)) NULL else data.frame(tf = regs, gene = g, coef = as.numeric(b))
})
coefs <- do.call(rbind, coefs)
coefs <- coefs[is.finite(coefs$coef) & abs(coefs$coef) > 1e-4, ]

gu <- union(coefs$tf, coefs$gene)
W  <- sparseMatrix(i = match(coefs$tf, gu), j = match(coefs$gene, gu), x = coefs$coef,
                   dims = c(length(gu), length(gu)), dimnames = list(gu, gu))

saveRDS(list(W = W, Eimp = Eimp[intersect(gu, rownames(Eimp)), , drop = FALSE],
             meta = sub@meta.data[, c(COL_CT, COL_SAMPLE, "group")]),
        file.path(OUT_ATAC, "14_grn_fit.rds"))
cat("fitted GRN:", nrow(W), "genes;", length(W@x), "edges\n")
