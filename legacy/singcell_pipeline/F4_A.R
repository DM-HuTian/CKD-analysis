# ============================================================
# F4_A — scATAC mechanism, part 1: DAR + motif enrichment + chromVAR volcano
# Standard Signac workflow (LR test with fragment-count covariate, per the
# Signac vignette), as used by comparable HD/ESRD scRNA+scATAC papers.
# Donor-level robustness goes to Supplementary, not here.
# Needs: aobj (44G_atac_with_links.rds) in memory, else loads it.
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Signac); library(dplyr); library(ggplot2)
})
OUT <- path.expand("~/brain/HIAC_v2_output/REBUILD/F4"); dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
ATAC_RDS <- "~/brain/HIAC_v2_output/05_scATAC/44G_atac_with_links.rds"
if (!exists("aobj") || !inherits(aobj,"Seurat")) aobj <- readRDS(path.expand(ATAC_RDS))

md <- aobj@meta.data
md$.donor <- as.character(md$sample); md$.lab <- as.character(md$predicted.id)
aobj$.donor <- md$.donor; aobj$.lab <- md$.lab
cd8_cells <- colnames(aobj)[grepl("CD8", md$.lab) & md$prediction.score.max >= 0.30]
cat(sprintf("CD8 cells used: %d\n", length(cd8_cells)))
sub <- subset(aobj, cells=cd8_cells)
DefaultAssay(sub) <- "ATAC"
Idents(sub) <- factor(as.character(sub$group), levels=c("LOW","HIGH"))
print(table(Idents(sub), sub$.donor))

# ============================================================
# a — DAR: LOW vs HIGH in CD8 (LR test, fragment covariate)
# ============================================================
cat("\n########## DAR (LOW vs HIGH, CD8) ##########\n")
t0 <- Sys.time()
dar <- FindMarkers(sub, ident.1="LOW", ident.2="HIGH", test.use="LR",
                   latent.vars="nCount_ATAC", min.pct=0.05, logfc.threshold=0.10)
cat(sprintf("  done in %.1f min | peaks tested: %d\n",
            as.numeric(difftime(Sys.time(),t0,units="mins")), nrow(dar)))
dar$peak <- rownames(dar)
dar$sig  <- dar$p_val_adj < 0.05 & abs(dar$avg_log2FC) > 0.25
cat(sprintf("  significant DARs (padj<0.05, |log2FC|>0.25): %d  (up in LOW %d / up in HIGH %d)\n",
            sum(dar$sig), sum(dar$sig & dar$avg_log2FC>0), sum(dar$sig & dar$avg_log2FC<0)))
# annotate nearest gene via ClosestFeature
cf <- tryCatch(ClosestFeature(sub, regions=rownames(dar)), error=function(e) NULL)
if (!is.null(cf)) dar$gene <- cf$gene_name[match(rownames(dar), cf$query_region)]
write.csv(dar, file.path(OUT,"F4_DAR_CD8.csv"), row.names=FALSE)
cat("  top 15 by padj:\n")
print(head(dar[order(dar$p_val_adj), c("gene","avg_log2FC","p_val_adj","pct.1","pct.2")], 15))

# are F3 genes among DAR neighbours?
F3G <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
         "FOXP1","BCL11B","SATB1","TXK","NOSIP",
         "CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1","EOMES",
         "TBX21","S100A4","GNLY","CTSW","CST7")
if (!is.null(cf)) {
  hit <- dar[dar$gene %in% F3G & dar$p_val < 0.05, c("gene","avg_log2FC","p_val","p_val_adj")]
  cat(sprintf("\n  DARs near F3 signature genes (p<0.05): %d\n", nrow(hit)))
  if (nrow(hit)) print(hit[order(hit$p_val), ], row.names=TRUE)
}

# ============================================================
# b — motif enrichment in the two DAR directions
# ============================================================
cat("\n########## motif enrichment on DARs ##########\n")
up_low  <- rownames(dar)[dar$p_val < 0.005 & dar$avg_log2FC >  0.10]
up_high <- rownames(dar)[dar$p_val < 0.005 & dar$avg_log2FC < -0.10]
cat(sprintf("  peaks up in LOW: %d | up in HIGH: %d\n", length(up_low), length(up_high)))
bg <- rownames(dar)                                   # tested peaks as background
enr <- function(pk