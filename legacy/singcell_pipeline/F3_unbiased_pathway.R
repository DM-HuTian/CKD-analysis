# ============================================================
# F3 — UNBIASED pathway discovery in cell-abundant populations
# Lesson from 5 failed attempts: gene-level analyses collapse when the cell
# population is small or genes are low-expressed (depth batch). So here:
#   * only cell types with MANY cells (monocytes, all T, all CD8)
#   * only WELL-EXPRESSED genes (filter first)
#   * NO pre-set mechanism — let pathways emerge
#   * run ALL-12 and SHALLOW separately; keep only what appears in BOTH
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(dplyr); library(Matrix); library(tidyr)
})

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.cell <- as.character(m$final_celltype); m$.sr <- as.character(m$singleR_label)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"), error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% group_by(.donor) %>% summarise(mGFR=first(mGFR), med=median(nFeature_RNA), .groups="drop")
set.seed(1); km<-kmeans(log10(qc$med),2,25); qc$batch<-ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]

POPS <- list(
  Monocytes = which(m$.cell %in% c("Classical monocytes","Non-classical monocytes")),
  All_T     = which(grepl("T cells", m$.sr)),
  All_CD8   = which(grepl("CD8 T cells", m$.sr))
)
cat("\n########## population sizes ##########\n")
for (nm in names(POPS)) {
  idx <- POPS[[nm]]; per <- table(m$.donor[idx])
  cat(sprintf("%-10s total=%6d  per-donor min=%4d median=%5.0f\n", nm, length(idx), min(per), median(per)))
}

# ---- per-population: pseudobulk, filter well-expressed, correlate each gene with mGFR ----
gene_scan <- function(idx, min_expr=0.25, min_cells=30) {
  cells <- rownames(m)[idx]; don <- m$.donor[idx]
  ds <- sort(unique(don)); ds <- ds[sapply(ds, function(d) sum(don==d) >= min_cells)]
  if (length(ds) < 8) return(NULL)
  pb <- sapply(ds, function(d) Matrix::rowMeans(ex[, cells[don==d], drop=FALSE]))
  keep <- rowMeans(pb) >= min_expr & apply(pb,1,function(v) sd(v)>0)   # WELL-EXPRESSED only
  pb <- pb[keep, , drop=FALSE]
  mg <- qc$mGFR[match(ds, qc$.donor)]; ish <- ds %in% shallow
  rho_all <- apply(pb, 1, function(v) suppressWarnings(cor(mg, v, method="spearman")))
  p_all   <- apply(pb, 1, function(v) suppressWarnings(cor.test(mg, v, method="spearman", exact=FALSE)$p.value))
  rho_sh  <- if (sum(ish)>=6) apply(pb[,ish,drop=FALSE], 1, function(v) suppressWarnings(cor(mg[ish], v, method="spearman"))) else NA
  data.frame(gene=rownames(pb), meanExpr=round(rowMeans(pb),2),
             rho_all=rho_all, P_all=p_all, rho_shallow=rho_sh,
             n_all=length(ds), n_sh=sum(ish)) %>%
    mutate(padj=p.adjust(P_all,"BH"),
           concordant = !is.na(rho_shallow) & sign(rho_all)==sign(rho_shallow))
}

allres <- list()
for (nm in names(POPS)) {
  cat("\n==========", nm, "==========\n")
  r <- gene_scan(POPS[[nm]])
  if (is.null(r)) { cat("  too few donors\n"); next }
  cat(sprintf("  well-expressed genes tested: %d (donors n=%d, shallow n=%d)\n", nrow(r), r$n_all[1], r$n_sh[1]))
  cat(sprintf("  genes with BH padj<0.1        : %d\n", sum(r$padj<0.1, na.rm=TRUE)))
  cat(sprintf("  genes P<0.05 AND batch-concordant: %d\n", sum(r$P_all<0.05 & r$concordant, na.rm=TRUE)))
  top <- r %>% filter(P_all<0.05, concordant) %>% arrange(P_all) %>% head(25)
  if (nrow(top)>0) {
    cat("  -- top batch-concordant genes --\n")
    print(top %>% select(gene, meanExpr, rho_all, P_all, rho_shallow, padj) %>%
            mutate(across(where(is.numeric), ~round(.,3))) %>% as.data.frame(), row.names=FALSE)
  } else cat("  (no batch-concordant significant gene)\n")
  r$pop <- nm; allres[[nm]] <- r
  write.csv(r %>% arrange(P_all), file.path(OUT, paste0("F3_unbiased_", nm, ".csv")), row.names=FALSE)
}

# ---- quick pathway hint via MSigDB hallmark overlap (if msigdbr available) ----
if (requireNamespace("msigdbr", quietly=TRUE) && length(allres)>0) {
  library(msigdbr)
  hm <- msigdbr(species="Homo sapiens", collection="H")
  cat("\n########## HALLMARK enrichment of batch-concordant genes (hypergeometric) ##########\n")
  for (nm in names(allres)) {
    r <- allres[[nm]]
    sig <- r$gene[r$P_all<0.05 & r$concordant]
    univ <- r$gene
    if (length(sig) < 8) { cat(sprintf("%-10s: too few concordant genes (%d)\n", nm, length(sig))); next }
    res <- hm %>% filter(gene_symbol %in% univ) %>% group_by(gs_name) %>%
      summarise(k=sum(gene_symbol %in% sig), K=n(), .groups="drop") %>%
      filter(K>=5, k>=3) %>%
      mutate(p=phyper(k-1, length(sig), length(univ)-length(sig), K, lower.tail=FALSE)) %>%
      arrange(p) %>% head(8)
    cat(sprintf("\n-- %s (n concordant genes = %d) --\n", nm, length(sig)))
    if (nrow(res)) print(as.data.frame(res %>% mutate(p=round(p,4))), row.names=FALSE) else cat("  none\n")
  }
} else cat("\n[hint] install.packages('msigdbr') for pathway enrichment\n")

cat("\n########## VERDICT ##########\n")
cat("A real mechanism lead = genes/pathways that are (a) well-expressed, (b) P<0.05,\n")
cat("(c) SAME DIRECTION in the shallow batch. Anything failing (c) is a batch artefact.\n")
cat("saved ->", OUT, "\n")
