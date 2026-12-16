# Naive CD8 donor-pseudobulk DEG (LOW vs HIGH), edgeR QL.
source("00_config.R")

rna   <- readRDS(SEURAT_RDS)
cells <- rownames(rna@meta.data)[rna@meta.data[[COL_CT]] == FOCUS_CT]
pb    <- round(donor_pb(rna, cells, "RNA", "counts", fun = Matrix::rowSums))
donors <- colnames(pb)
dm <- rna@meta.data[match(donors, rna@meta.data[[COL_SAMPLE]]), c("group","age","sex")]
rownames(dm) <- donors; dm$group <- factor(dm$group, levels = c("HIGH","LOW"))

pb <- pb[rowSums(pb >= 10) >= max(2, floor(0.3 * ncol(pb))), , drop = FALSE]
covs <- c(if (length(unique(na.omit(dm$age))) > 1) "age",
          if (length(unique(na.omit(dm$sex))) > 1) "sex")
des  <- model.matrix(as.formula(paste("~", paste(c(covs, "group"), collapse = " + "))), data = dm)

y  <- edgeR::estimateDisp(edgeR::calcNormFactors(edgeR::DGEList(pb)), des)
ql <- edgeR::glmQLFTest(edgeR::glmQLFit(y, des), coef = tail(colnames(des), 1))
tt <- edgeR::topTags(ql, n = Inf)$table
res <- data.frame(gene = rownames(tt), log2FC_LOW_vs_HIGH = tt$logFC, p = tt$PValue, FDR = tt$FDR)
res <- res[order(res$FDR, res$p), ]
write.csv(res, file.path(OUT, "01_rna_DEG_naiveCD8.csv"), row.names = FALSE)
