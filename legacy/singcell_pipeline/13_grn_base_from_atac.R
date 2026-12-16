# Base GRN from scATAC: TF motif in peak x peak-gene link -> TF -> target gene.
suppressPackageStartupMessages({ library(Signac); library(Seurat); library(SeuratObject); library(Matrix); library(GenomicRanges) })

PROJ_ROOT <- "~/brain"
OUT_ATAC  <- file.path(PROJ_ROOT, "HIAC_v2_output/05_scATAC")
ATAC_OBJ_PATH <- file.path(OUT_ATAC, "44G_atac_with_links.rds")

obj <- readRDS(ATAC_OBJ_PATH)
DefaultAssay(obj) <- "ATAC"

mm      <- Signac::Motifs(obj[["ATAC"]])@motif.names
id2name <- setNames(toupper(unlist(mm)), names(mm))
M <- tryCatch(GetMotifData(obj, assay = "ATAC", layer = "data"),
              error = function(e) GetMotifData(obj, assay = "ATAC", slot = "data"))   # peaks x motifs

cf   <- ClosestFeature(obj, regions = rownames(M))
prom <- cf[!is.na(cf$distance) & cf$distance <= 2000, c("query_region","gene_name")]
colnames(prom) <- c("peak","gene")
lk   <- as.data.frame(Links(obj[["ATAC"]]))[, c("peak","gene")]
p2g  <- unique(rbind(prom, lk))
p2g  <- p2g[p2g$peak %in% rownames(M) & !is.na(p2g$gene) & p2g$gene != "", ]

genes <- unique(p2g$gene)
P <- sparseMatrix(i = match(p2g$peak, rownames(M)), j = match(p2g$gene, genes), x = 1,
                  dims = c(nrow(M), length(genes)), dimnames = list(rownames(M), genes))

TG <- Matrix::t(M) %*% P
rownames(TG) <- unname(id2name[rownames(TG)])
TG <- TG[!is.na(rownames(TG)) & rownames(TG) != "", , drop = FALSE]

TG   <- as(TG, "dgCMatrix")
tf_u <- unique(rownames(TG))
S <- sparseMatrix(i = match(rownames(TG), tf_u), j = seq_len(nrow(TG)), x = 1,
                  dims = c(length(tf_u), nrow(TG)))
base_GRN <- S %*% TG
rownames(base_GRN) <- tf_u
base_GRN@x[base_GRN@x > 0] <- 1

saveRDS(base_GRN, file.path(OUT_ATAC, "13_base_GRN.rds"))
cat("base GRN:", nrow(base_GRN), "TFs x", ncol(base_GRN), "genes;", length(base_GRN@x), "edges\n")
rm(obj); gc()
