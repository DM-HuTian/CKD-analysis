# ============================================================
# 61_RNA_DEG_pseudobulk.R
#   Naive CD8 的 donor-aware DEG (供 62 链路验证用).
#   每 donor pseudobulk (sum counts) -> edgeR QL (优先) 或 DESeq2.
#   LOW vs HIGH, 可选 age/sex 协变量. 不用 cell-level Wilcoxon.
#
#   输出 (OUT):
#     61_RNA_DEG_NaiveCD8_pseudobulk.csv   gene, log2FC(LOW/HIGH), p, FDR
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
if (!exists("SEURAT_RDS")) SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
if (!exists("OUT"))       OUT <- "~/brain/HIAC_v2_output/05_scATAC"
if (!exists("COL_CT"))    COL_CT <- "singleR_label"
if (!exists("COL_SAMPLE"))COL_SAMPLE <- "orig.ident"
if (!exists("ATAC_FOCUS_CT")) ATAC_FOCUS_CT <- "Naive CD8 T cells"
cat("\n===== [61] RNA donor pseudobulk DEG =====\n")

rna <- readRDS(SEURAT_RDS)
md  <- rna@meta.data
cells <- rownames(md)[md[[COL_CT]]==ATAC_FOCUS_CT]
cnt <- if (inherits(rna[["RNA"]],"Assay5")) {
  SeuratObject::LayerData(SeuratObject::JoinLayers(rna,assay="RNA"),assay="RNA",layer="counts")
} else SeuratObject::GetAssayData(rna,assay="RNA",layer="counts")
meta_c <- md[cells,]
donors <- unique(meta_c[[COL_SAMPLE]])
MINC <- 20
donors <- donors[sapply(donors, function(s) sum(meta_c[[COL_SAMPLE]]==s) >= MINC)]
pb <- sapply(donors, function(s)
  Matrix::rowSums(cnt[, cells[meta_c[[COL_SAMPLE]]==s], drop=FALSE]))
pb <- round(as.matrix(pb))
dm <- meta_c[match(donors, meta_c[[COL_SAMPLE]]), c("group","age","sex")]
rownames(dm) <- donors
dm$group <- factor(dm$group, levels=c("HIGH","LOW"))
cat("[61] donor: HIGH=",sum(dm$group=="HIGH")," LOW=",sum(dm$group=="LOW"),"\n",sep="")

# 过滤低表达基因
keep <- rowSums(pb >= 10) >= max(2, floor(0.3*ncol(pb)))
pb <- pb[keep,,drop=FALSE]; cat("[61] genes 进检验: ", nrow(pb), "\n", sep="")

# 动态协变量 (>1 水平才加)
covs <- c()
if (length(unique(na.omit(dm$age)))>1) covs <- c(covs,"age")
if (length(unique(na.omit(dm$sex)))>1) covs <- c(covs,"sex")
form <- as.formula(paste("~", paste(c(covs,"group"), collapse=" + ")))
cat("[61] design: ", deparse(form), "\n", sep="")
des <- model.matrix(form, data=dm)

res <- NULL
if (requireNamespace("edgeR", quietly=TRUE)) {
  cat("[61] edgeR QL\n")
  y <- edgeR::DGEList(counts=pb)
  y <- edgeR::calcNormFactors(y)
  y <- edgeR::estimateDisp(y, des)
  fit <- edgeR::glmQLFit(y, des)
  coef_name <- tail(colnames(des),1)   # groupLOW
  ql <- edgeR::glmQLFTest(fit, coef=coef_name)
  tt <- edgeR::topTags(ql, n=Inf)$table
  res <- data.frame(gene=rownames(tt), log2FC_LOW_vs_HIGH=tt$logFC,
                    p=tt$PValue, FDR=tt$FDR)
} else if (requireNamespace("DESeq2", quietly=TRUE)) {
  cat("[61] DESeq2\n")
  dds <- DESeq2::DESeqDataSetFromMatrix(pb, colData=dm, design=form)
  dds <- DESeq2::DESeq(dds, quiet=TRUE)
  r <- as.data.frame(DESeq2::results(dds, contrast=c("group","LOW","HIGH")))
  res <- data.frame(gene=rownames(r), log2FC_LOW_vs_HIGH=r$log2FoldChange,
                    p=r$pvalue, FDR=r$padj)
} else stop("需要 edgeR 或 DESeq2")

res <- res[order(res$FDR, res$p),]
write.csv(res, file.path(OUT,"61_RNA_DEG_NaiveCD8_pseudobulk.csv"), row.names=FALSE)
cat("[61] sig (FDR<0.05): ", sum(res$FDR<0.05, na.rm=TRUE),
    " (down ", sum(res$FDR<0.05 & res$log2FC_LOW_vs_HIGH<0, na.rm=TRUE), ")\n", sep="")
cat("[61] done.\n")
