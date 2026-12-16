# ============================================================
# F4 — differential accessibility (DAR) and motif enrichment in CD8 T cells
#
# Why this rather than chromVAR: chromVAR asks whether a motif family is
# globally more accessible, which is highly sensitive to the depth difference
# between groups (HIGH donors are 1.29x deeper here). DAR-based motif
# enrichment asks which motifs are over-represented *within the regions that
# changed*, using all peaks as background, so a global depth offset largely
# cancels. This is also the standard scATAC workflow.
#
#   1. pseudobulk peak counts per donor in CD8
#   2. rank peaks by fold change; define opening / closing sets
#   3. motif enrichment in each set (Signac FindMotifs, background = all peaks)
#   4. annotate DAR to nearest gene; overlap with the Fig 3 DEGs
#   5. loci worth showing as coverage tracks
#
# 2 vs 2: no donor-level P value is reported. Motif enrichment P values are
# across PEAKS, which is the standard and is stated as such in the legend.
# Self-contained. Paste whole file into R.
# ============================================================
cat("\n>>> F4 DAR + motif enrichment <<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Signac); library(dplyr); library(Matrix)
})
ATAC_RDS <- "~/brain/HIAC_v2_output/05_scATAC/44G_atac_with_links.rds"
F3DIR <- "~/brain/HIAC_v2_output/REBUILD/F3"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F4"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)
SCORE_MIN <- 0.30
NTOP <- 2000            # peaks per direction for motif enrichment

if (!exists("aobj") || !inherits(aobj,"Seurat")) aobj <- readRDS(path.expand(ATAC_RDS))
md <- aobj@meta.data; md$.donor <- as.character(md$sample); md$.lab <- as.character(md$predicted.id)
info <- md %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), group=dplyr::first(as.character(group)), .groups="drop")
hi <- info$.donor[info$group=="HIGH"]; lo <- info$.donor[info$group=="LOW"]
sel <- which(grepl("CD8", md$.lab) & md$prediction.score.max >= SCORE_MIN)
dn <- md$.donor[sel]; cn <- colnames(aobj)[sel]
cat(sprintf("CD8 cells: %d | per donor: %s\n", length(sel), paste(table(dn), collapse=" ")))

DefaultAssay(aobj) <- "ATAC"
pk <- GetAssayData(aobj, assay="ATAC", layer="counts")
if (!nrow(pk)) pk <- GetAssayData(aobj, assay="ATAC", slot="counts")
cat(sprintf("peaks: %d\n", nrow(pk)))

# ============================================================
# 1. pseudobulk per donor, CPM-normalised so depth is removed at this step
# ============================================================
cat("\n########## 1. pseudobulk peak counts ##########\n")
pb <- sapply(info$.donor, function(d) Matrix::rowSums(pk[, cn[dn==d], drop=FALSE]))
colnames(pb) <- info$.donor
cat(sprintf("  total fragments in peaks per donor: %s\n",
            paste(format(colSums(pb), big.mark=","), collapse=" ")))
cpm <- t(t(pb) / colSums(pb) * 1e6)                 # library-size normalised
keep <- rowSums(cpm >= 1) == ncol(cpm)              # detected in every donor
cpm <- cpm[keep, , drop=FALSE]
cat(sprintf("  peaks retained (CPM >= 1 in all 4 donors): %d\n", nrow(cpm)))

lfc <- log2(rowMeans(cpm[, lo, drop=FALSE]) + 1) - log2(rowMeans(cpm[, hi, drop=FALSE]) + 1)
cat(sprintf("  log2FC (LOW/HIGH): median %+0.3f, %.0f%% positive\n",
            median(lfc), 100*mean(lfc > 0)))
cat("  -> a median near zero means CPM normalisation removed the global depth shift\n")
# consistency: does each LOW donor agree with the other?
lfc_a <- log2(cpm[, lo[1]] + 1) - log2(rowMeans(cpm[, hi, drop=FALSE]) + 1)
lfc_b <- log2(cpm[, lo[2]] + 1) - log2(rowMeans(cpm[, hi, drop=FALSE]) + 1)
cat(sprintf("  agreement between the two LOW donors: rho = %+.2f\n",
            cor(lfc_a, lfc_b, method="spearman")))
cat("  (this is the closest thing to replication available at 2 v 2)\n")

# ============================================================
# 2. opening / closing peak sets
# ============================================================
cat("\n########## 2. DAR sets ##########\n")
ord <- order(lfc, decreasing=TRUE)
open_pk  <- rownames(cpm)[head(ord, NTOP)]                 # more accessible at LOW mGFR
close_pk <- rownames(cpm)[tail(ord, NTOP)]                 # less accessible at LOW mGFR
cat(sprintf("  opening at low mGFR: %d peaks, log2FC %.2f to %.2f\n",
            length(open_pk), min(lfc[open_pk]), max(lfc[open_pk])))
cat(sprintf("  closing at low mGFR: %d peaks, log2FC %.2f to %.2f\n",
            length(close_pk), min(lfc[close_pk]), max(lfc[close_pk])))
# require the two LOW donors to agree on direction, as a consistency filter
agree_open  <- open_pk[lfc_a[open_pk] > 0 & lfc_b[open_pk] > 0]
agree_close <- close_pk[lfc_a[close_pk] < 0 & lfc_b[close_pk] < 0]
cat(sprintf("  both LOW donors agree: opening %d (%.0f%%), closing %d (%.0f%%)\n",
            length(agree_open), 100*length(agree_open)/NTOP,
            length(agree_close), 100*length(agree_close)/NTOP))

# ============================================================
# 3. motif enrichment, background = all tested peaks
# ============================================================
cat("\n########## 3. motif enrichment in DAR ##########\n")
mo <- tryCatch(Signac::Motifs(aobj[["ATAC"]]), error=function(e) NULL)
if (is.null(mo)) stop("no Motifs slot in the ATAC assay")
bg <- rownames(cpm)
run_fm <- function(pks, tag) {
  r <- tryCatch(FindMotifs(aobj, features=pks, background=bg, assay="ATAC"),
                error=function(e) { cat("  FindMotifs failed:", conditionMessage(e), "\n"); NULL })
  if (is.null(r) || !nrow(r)) return(NULL)
  r <- r %>% dplyr::arrange(pvalue)
  cat(sprintf("\n  -- %s (n = %d peaks) --\n", tag, length(pks)))
  print(head(r %>% dplyr::mutate(fold=round(fold.enrichment,2), p=signif(pvalue,3)) %>%
               dplyr::select(motif.name, fold, p, percent.observed, percent.background), 15),
        row.names=FALSE)
  r$set <- tag; r
}
fm_open  <- run_fm(agree_open,  "OPENING at low mGFR")
fm_close <- run_fm(agree_close, "CLOSING at low mGFR")
fm <- dplyr::bind_rows(fm_open, fm_close)
if (nrow(fm)) write.csv(fm, file.path(path.expand(OUT),"F4_DAR_motif_enrichment.csv"), row.names=FALSE)

# families of interest, in both directions
if (!is.null(fm_open)) {
  cat("\n  -- families of interest, OPENING set --\n")
  q <- c("NFKB","REL","FOS","JUN","BATF","TCF7","LEF1","ATF","CEBP","TBX21","EOMES","RUNX")
  sub <- fm_open[grepl(paste(q, collapse="|"), toupper(fm_open$motif.name)), ]
  if (nrow(sub)) print(head(sub %>% dplyr::mutate(fold=round(fold.enrichment,2), p=signif(pvalue,3)) %>%
        dplyr::select(motif.name, fold, p), 15), row.names=FALSE) else cat("   none\n")
}

# ============================================================
# 4. DAR genes vs the Fig 3 DEGs
# ============================================================
cat("\n########## 4. do DAR sit near the Fig 3 DEGs? ##########\n")
cf <- tryCatch(Signac::ClosestFeature(aobj, regions=c(agree_open, agree_close)),
               error=function(e) NULL)
if (!is.null(cf)) {
  cf$dir <- ifelse(cf$query_region %in% agree_open, "opening", "closing")
  deg <- read.csv(file.path(path.expand(F3DIR),"F3_CD8_DEG_DESeq2.csv"), stringsAsFactors=FALSE)
  up <- deg$gene[deg$pvalue < 0.01 & deg$log2FoldChange > 0]     # up in LOW
  dn_g <- deg$gene[deg$pvalue < 0.01 & deg$log2FoldChange < 0]
  univ <- unique(deg$gene)
  hyper <- function(genes, sig, tag){
    genes <- unique(intersect(genes, univ)); sig <- intersect(sig, univ)
    k <- length(intersect(genes, sig))
    p <- phyper(k-1, length(sig), length(univ)-length(sig), length(genes), lower.tail=FALSE)
    cat(sprintf("  %-34s %3d of %4d DAR genes | expected %.1f | P = %.3g\n",
                tag, k, length(genes), length(genes)*length(sig)/length(univ), p))
    intersect(genes, sig)
  }
  og <- unique(cf$gene_name[cf$dir=="opening"]); cg <- unique(cf$gene_name[cf$dir=="closing"])
  cat(sprintf("  nearest genes: opening %d, closing %d\n", length(og), length(cg)))
  h1 <- hyper(og, up,   "opening DAR  vs RNA-up genes")
  h2 <- hyper(og, dn_g, "opening DAR  vs RNA-down genes")
  h3 <- hyper(cg, dn_g, "closing DAR  vs RNA-down genes")
  h4 <- hyper(cg, up,   "closing DAR  vs RNA-up genes")
  cat("  -> concordant if opening/up and closing/down beat the crossed comparisons\n")
  if (length(h1)) cat(sprintf("\n  opening DAR near RNA-up genes: %s\n",
                              paste(head(h1, 25), collapse=", ")))
  if (length(h3)) cat(sprintf("  closing DAR near RNA-down genes: %s\n",
                              paste(head(h3, 25), collapse=", ")))
  write.csv(cf, file.path(path.expand(OUT),"F4_DAR_nearest_genes.csv"), row.names=FALSE)
} else cat("  ClosestFeature unavailable (annotation missing from the object)\n")

# ============================================================
# 5. candidate loci for coverage tracks
# ============================================================
cat("\n########## 5. candidate loci for coverage tracks ##########\n")
WANT <- c("CDKN1A","CDKN2A","IL6","CXCL8","IL1B","TNF","PPP1R15A","GADD45B",
          "TCF7","LEF1","SELL","CCR7","IL7R","FOS","JUN")
if (exists("cf") && !is.null(cf)) {
  for (g in WANT) {
    r <- cf[cf$gene_name == g, ]
    if (!nrow(r)) next
    cat(sprintf("  %-10s %d DAR nearby (%s) | distances: %s\n", g, nrow(r),
                paste(unique(r$dir), collapse="/"),
                paste(head(r$distance, 4), collapse=", ")))
  }
}
cat("\n  pick 2-3 of these for Signac::CoveragePlot in the figure script\n")
cat("\nsaved ->", OUT, "\n")
