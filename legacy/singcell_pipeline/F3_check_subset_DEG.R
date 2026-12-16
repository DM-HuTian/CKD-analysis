# ============================================================
# F3 CHECK — is the CD8 DEG/GSEA result composition-driven?
#
# The screen showed the module-score signal concentrates in naive CD8, and
# SenMayo turned out to be a composition artefact (pooled significant, neither
# stratum significant). The same worry applies to panels c and d: if the pooled
# CD8 pseudobulk DEG is mostly a naive->memory shift, the enrichment in d is too.
#
# Decisive test: run the identical pseudobulk DEG + GSEA WITHIN naive CD8 and
# WITHIN memory CD8. Composition is fixed inside a subset, so anything that
# survives is a per-cell change.
#
#   1. feasibility: donors and HIGH/LOW split per stratum
#   2. DEG in pooled / naive / memory
#   3. concordance of log2FC across strata
#   4. GSEA in each stratum, restricted to the eight figure pathways
#   5. verdict
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(dplyr); library(Matrix)
  library(DESeq2); library(fgsea); library(msigdbr)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)
MINCELL <- 20

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)
DefaultAssay(obj) <- "RNA"
cnt <- tryCatch(GetAssayData(obj,assay="RNA",layer="counts"),
                error=function(e) GetAssayData(obj,assay="RNA",slot="counts"))
qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), .groups="drop")
qc$grp <- factor(ifelse(qc$mGFR>=50,"HIGH","LOW"), levels=c("HIGH","LOW"))

STRATA <- list(
  `pooled CD8` = grepl("CD8 T cells", m$.sr),
  `naive CD8`  = m$.sr == "Naive CD8 T cells",
  `memory CD8` = grepl("CD8 T cells", m$.sr) & m$.sr != "Naive CD8 T cells")

# ============================================================
# 1. feasibility
# ============================================================
cat("\n########## 1. feasibility per stratum ##########\n")
cat(sprintf("  %-11s %8s %6s %6s %8s\n","stratum","donors","HIGH","LOW","cells"))
feas <- list()
for (nm in names(STRATA)) {
  idx <- which(STRATA[[nm]]); dd <- m$.donor[idx]
  dl <- sort(unique(dd)); dl <- dl[sapply(dl, function(d) sum(dd==d) >= MINCELL)]
  g  <- qc$grp[match(dl, qc$.donor)]
  cat(sprintf("  %-11s %8d %6d %6d %8d\n", nm, length(dl), sum(g=="HIGH"), sum(g=="LOW"), length(idx)))
  feas[[nm]] <- list(dl=dl, grp=g)
}
cat("  -> DESeq2 needs >=3 per group; strata failing that are skipped\n")

# ============================================================
# 2. pseudobulk DEG per stratum
# ============================================================
cat("\n########## 2. pseudobulk DEG per stratum ##########\n")
run_deg <- function(nm) {
  idx <- which(STRATA[[nm]]); cells <- rownames(m)[idx]; dd <- m$.donor[idx]
  dl <- feas[[nm]]$dl; g <- feas[[nm]]$grp
  if (sum(g=="HIGH") < 3 || sum(g=="LOW") < 3) { cat(sprintf("  %-11s skipped (group too small)\n", nm)); return(NULL) }
  pb <- sapply(dl, function(d) Matrix::rowSums(cnt[, cells[dd==d], drop=FALSE]))
  pb <- pb[Matrix::rowSums(pb > 0) >= length(dl)*0.5, ]
  cd <- data.frame(row.names=dl, group=g)
  dds <- suppressMessages(DESeqDataSetFromMatrix(round(pb), colData=cd, design=~group))
  dds <- suppressMessages(DESeq(dds, quiet=TRUE))
  r <- as.data.frame(results(dds, contrast=c("group","LOW","HIGH")))
  r$gene <- rownames(r); r <- r[!is.na(r$pvalue) & !is.na(r$log2FoldChange), ]
  cat(sprintf("  %-11s %5d genes | P<0.01: %4d | padj<0.1: %3d | n = %d donors\n",
              nm, nrow(r), sum(r$pvalue<0.01), sum(r$padj<0.1, na.rm=TRUE), length(dl)))
  r
}
DEG <- lapply(names(STRATA), run_deg); names(DEG) <- names(STRATA)
DEG <- DEG[!sapply(DEG, is.null)]

# ============================================================
# 3. concordance of effect sizes across strata
# ============================================================
cat("\n########## 3. log2FC concordance across strata ##########\n")
if (length(DEG) >= 2) {
  key <- Reduce(intersect, lapply(DEG, function(d) d$gene))
  cat(sprintf("  genes shared by all strata: %d\n", length(key)))
  cm <- sapply(DEG, function(d) d$log2FoldChange[match(key, d$gene)])
  prs <- combn(colnames(cm), 2, simplify=FALSE)
  for (p in prs) {
    r_all <- cor(cm[,p[1]], cm[,p[2]], method="spearman", use="complete.obs")
    # restrict to genes that moved in the pooled analysis
    top <- key %in% DEG[["pooled CD8"]]$gene[DEG[["pooled CD8"]]$pvalue < 0.01]
    r_top <- cor(cm[top,p[1]], cm[top,p[2]], method="spearman", use="complete.obs")
    cat(sprintf("  %-11s vs %-11s  all genes rho = %+.2f | pooled-DEG genes rho = %+.2f (n=%d)\n",
                p[1], p[2], r_all, r_top, sum(top)))
  }
  cat("  -> high concordance between pooled and naive means the pooled result is not\n")
  cat("     merely a composition effect; low concordance means it is\n")
}

# ============================================================
# 4. GSEA per stratum, restricted to the figure pathways
# ============================================================
cat("\n########## 4. GSEA per stratum, figure pathways ##########\n")
gsets <- function(coll, sub=NULL) {
  d <- if (is.null(sub)) msigdbr(species="Homo sapiens", collection=coll)
       else msigdbr(species="Homo sapiens", collection=coll, subcollection=sub)
  split(d$gene_symbol, d$gs_name)
}
HALL <- gsets("H"); REAC <- gsets("C2","CP:REACTOME"); CGP <- gsets("C2","CGP")
CGP <- CGP[grepl("SAUL_SEN_MAYO|AGING|SENESCEN|FRIDMAN", names(CGP), ignore.case=TRUE)]
ALLSETS <- c(HALL, CGP, REAC[sapply(REAC,length) >= 15])
WANT <- c("REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP",
          "SAUL_SEN_MAYO",
          "REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE",
          "MA_RAT_AGING_UP",
          "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
          "REACTOME_RESPONSE_OF_EIF2AK4_GCN2_TO_AMINO_ACID_DEFICIENCY",
          "REACTOME_CELLULAR_RESPONSE_TO_CHEMICAL_STRESS",
          "REACTOME_P53_DEPENDENT_G1_DNA_DAMAGE_RESPONSE")
gse <- list()
for (nm in names(DEG)) {
  d <- DEG[[nm]]; rk <- d$log2FoldChange; names(rk) <- d$gene
  rk <- sort(rk[is.finite(rk)], decreasing=TRUE)
  st <- ALLSETS[sapply(ALLSETS, function(s) length(intersect(s, names(rk))) >= 10)]
  set.seed(1)
  f <- suppressWarnings(fgsea(st, rk, minSize=10, maxSize=500, nPermSimple=10000, eps=0))
  gse[[nm]] <- as.data.frame(f)
}
cat(sprintf("\n  %-42s %s\n", "pathway",
            paste(sprintf("%-22s", names(gse)), collapse="")))
for (w in WANT) {
  row <- sapply(names(gse), function(nm){
    r <- gse[[nm]][gse[[nm]]$pathway == w, ]
    if (!nrow(r)) return("        --           ")
    sprintf("NES %+5.2f p %-7.3g", r$NES[1], r$padj[1]) })
  cat(sprintf("  %-42s %s\n", substr(gsub("^(REACTOME_|HALLMARK_)","",w),1,42),
              paste(sprintf("%-22s", row), collapse="")))
}

# ============================================================
# 5. verdict
# ============================================================
cat("\n########## 5. verdict ##########\n")
if ("naive CD8" %in% names(gse)) {
  nv <- gse[["naive CD8"]]
  keep <- sapply(WANT, function(w){ r <- nv[nv$pathway==w, ]
    if (!nrow(r)) return(NA) ; r$NES[1] > 0 & r$pval[1] < 0.05 })
  cat(sprintf("  figure pathways reproduced inside naive CD8 (same direction, p<0.05): %d / %d\n",
              sum(keep, na.rm=TRUE), length(WANT)))
  cat("  >=5/8 reproduced -> panels c and d are NOT composition artefacts; keep pooled CD8\n")
  cat("     as the discovery analysis and report the within-naive replication in Supplementary\n")
  cat("  <=2/8 reproduced -> the pooled DEG is largely compositional; panel c must be\n")
  cat("     restricted to a stratum or reframed as a compartment-level (not cell-level) claim\n")
} else cat("  naive CD8 stratum could not be tested; see feasibility above\n")

for (nm in names(DEG))
  write.csv(DEG[[nm]], file.path(path.expand(OUT),
            sprintf("CHECK_DEG_%s.csv", gsub(" ","_",nm))), row.names=FALSE)
for (nm in names(gse)) { x <- gse[[nm]]; x$leadingEdge <- sapply(x$leadingEdge, paste, collapse=";")
  write.csv(x, file.path(path.expand(OUT), sprintf("CHECK_GSEA_%s.csv", gsub(" ","_",nm))), row.names=FALSE) }
cat("\nsaved ->", OUT, "\n")
