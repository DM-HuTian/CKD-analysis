# ============================================================
# Figure 4 — chromatin accessibility supports the Figure 3 programme
#
# Core conclusion: peaks that open as measured GFR falls are enriched for
# NF-kB, ATF4 and effector-lineage motifs, and sit near the genes that rise in
# the transcriptome; peaks that close sit near the genes that fall.
#
#   a  ATAC UMAP with transferred labels
#   b  peak log2FC, LOW vs HIGH, with the DAR sets marked
#   c  motif enrichment in opening and closing peaks
#   d  DAR-DEG concordance, with the crossed comparisons as controls
#   e  coverage tracks at selected loci
#
# 2 vs 2 donors: no donor-level P value anywhere. Motif and overlap P values
# are computed across peaks and genes, which is stated in the legend.
# Requires F4_DAR_motif.R to have been run once (uses the same computation).
# Self-contained. Paste whole file into R. Runtime ~10 min.
# ============================================================
F4_VERSION <- "v1  DAR and motif enrichment"
cat("\n>>> Figure 4", F4_VERSION, "<<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Signac); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork); library(Matrix); library(ggrepel)
})
ATAC_RDS <- "~/brain/HIAC_v2_output/05_scATAC/44G_atac_with_links.rds"
F3DIR <- "~/brain/HIAC_v2_output/REBUILD/F3"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F4"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)
SCORE_MIN <- 0.30; NTOP <- 2000

COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
C_OPEN <- "#B2182B"; C_CLOSE <- "#2166AC"
FONT <- "sans"; BASE <- 7
theme_nat <- function(base=BASE) theme_classic(base_size=base, base_family=FONT) +
  theme(axis.line=element_line(linewidth=.4), axis.ticks=element_line(linewidth=.4),
        axis.text=element_text(colour="black", size=base-1.4), axis.title=element_text(size=base-0.6),
        legend.title=element_text(size=base-1.4), legend.text=element_text(size=base-1.6),
        legend.key.size=unit(2.4,"mm"), panel.grid=element_blank(),
        strip.background=element_blank(), strip.text=element_text(size=base-1, face="bold"),
        plot.margin=margin(8,3,3,3))
theme_set(theme_nat())

if (!exists("aobj") || !inherits(aobj,"Seurat")) aobj <- readRDS(path.expand(ATAC_RDS))
md <- aobj@meta.data; md$.donor <- as.character(md$sample); md$.lab <- as.character(md$predicted.id)
info <- md %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), group=dplyr::first(as.character(group)), .groups="drop")
hi <- info$.donor[info$group=="HIGH"]; lo <- info$.donor[info$group=="LOW"]
sel <- which(grepl("CD8", md$.lab) & md$prediction.score.max >= SCORE_MIN)
dn <- md$.donor[sel]; cn <- colnames(aobj)[sel]
cat(sprintf("CD8 cells: %d | per donor: %s\n", length(sel), paste(table(dn), collapse=" ")))

# ============================================================
# a — UMAP with transferred labels
# ============================================================
cat("reductions in the object:", paste(names(aobj@reductions), collapse=", "), "\n")
red <- grep("umap", names(aobj@reductions), ignore.case=TRUE, value=TRUE)
if (!length(red)) {                       # build one from the existing LSI/harmony space
  dr <- grep("harmony|lsi|integrated", names(aobj@reductions), ignore.case=TRUE, value=TRUE)
  if (length(dr)) {
    nd <- ncol(Embeddings(aobj, dr[1]))
    dims <- 2:min(30, nd)                 # LSI component 1 tracks depth, always dropped
    cat(sprintf("  computing UMAP from '%s', dims %d-%d\n", dr[1], min(dims), max(dims)))
    aobj <- suppressWarnings(RunUMAP(aobj, reduction=dr[1], dims=dims,
                                     reduction.name="umap_f4", verbose=FALSE))
    red <- "umap_f4"
  }
}
if (length(red)) {
  emb <- Embeddings(aobj, red[1])
  ud <- data.frame(x=emb[,1], y=emb[,2], lab=md$.lab, score=md$prediction.score.max)
  # collapse to broad classes so the legend is readable
  ud$broad <- dplyr::case_when(
    grepl("CD8", ud$lab) ~ "CD8 T", grepl("CD4|Th1|Th2|Th17|Follicular", ud$lab) ~ "CD4 T",
    grepl("regulatory", ud$lab) ~ "Treg", grepl("killer", ud$lab) ~ "NK",
    grepl("B cells|Plasmablast", ud$lab) ~ "B",
    grepl("monocyte", ud$lab, ignore.case=TRUE) ~ "Monocytes",
    grepl("dendritic", ud$lab, ignore.case=TRUE) ~ "DC", TRUE ~ "other")
  set.seed(1); ud <- ud[sample(nrow(ud)), ]
  pal <- c(`CD8 T`=C_OPEN, `CD4 T`="#F4A582", `Treg`="#D6604D", `NK`="#92C5DE",
           `B`="#4393C3", `Monocytes`="#B8B8B8", `DC`="#878787", `other`="#E0E0E0")
  pA <- ggplot(ud, aes(x, y, colour=broad)) +
    geom_point(size=.12, alpha=.7) +
    scale_colour_manual(values=pal, name=NULL,
                        guide=guide_legend(override.aes=list(size=1.4, alpha=1), ncol=2)) +
    labs(x="UMAP 1", y="UMAP 2") +
    theme(axis.text=element_blank(), axis.ticks=element_blank(),
          legend.position=c(.99,.02), legend.justification=c(1,0),
          legend.background=element_blank(), legend.text=element_text(size=4.6),
          legend.key.size=unit(1.8,"mm"))
  cat(sprintf("a: UMAP from reduction '%s', %d cells\n", red[1], nrow(ud)))
} else {
  pA <- ggplot() + theme_void() + labs(subtitle="no UMAP reduction in the object")
  cat("a: no UMAP found\n")
}

# ============================================================
# recompute the DAR sets (same as F4_DAR_motif.R)
# ============================================================
DefaultAssay(aobj) <- "ATAC"
pk <- GetAssayData(aobj, assay="ATAC", layer="counts")
if (!nrow(pk)) pk <- GetAssayData(aobj, assay="ATAC", slot="counts")
pb <- sapply(info$.donor, function(d) Matrix::rowSums(pk[, cn[dn==d], drop=FALSE]))
colnames(pb) <- info$.donor
cpm <- t(t(pb) / colSums(pb) * 1e6)
cpm <- cpm[rowSums(cpm >= 1) == ncol(cpm), , drop=FALSE]
lfc <- log2(rowMeans(cpm[, lo, drop=FALSE]) + 1) - log2(rowMeans(cpm[, hi, drop=FALSE]) + 1)
lfc_a <- log2(cpm[, lo[1]] + 1) - log2(rowMeans(cpm[, hi, drop=FALSE]) + 1)
lfc_b <- log2(cpm[, lo[2]] + 1) - log2(rowMeans(cpm[, hi, drop=FALSE]) + 1)
ord <- order(lfc, decreasing=TRUE)
open_pk  <- rownames(cpm)[head(ord, NTOP)]; close_pk <- rownames(cpm)[tail(ord, NTOP)]
agree_open  <- open_pk[lfc_a[open_pk] > 0 & lfc_b[open_pk] > 0]
agree_close <- close_pk[lfc_a[close_pk] < 0 & lfc_b[close_pk] < 0]
cat(sprintf("peaks tested %d | opening %d | closing %d | LOW-donor agreement %.0f%% / %.0f%%\n",
            nrow(cpm), length(agree_open), length(agree_close),
            100*length(agree_open)/NTOP, 100*length(agree_close)/NTOP))

# ============================================================
# b — MA plot of peak accessibility
# ============================================================
ab <- data.frame(peak=rownames(cpm),
                 A=log2(rowMeans(cpm) + 1), M=as.numeric(lfc))
ab$set <- dplyr::case_when(ab$peak %in% agree_open ~ "opening at low mGFR",
                           ab$peak %in% agree_close ~ "closing at low mGFR",
                           TRUE ~ "unchanged")
ab$set <- factor(ab$set, c("opening at low mGFR","closing at low mGFR","unchanged"))
set.seed(1); ab <- ab[sample(nrow(ab)), ]
pB <- ggplot(ab, aes(A, M, colour=set)) +
  geom_hline(yintercept=0, colour="grey80", linewidth=.3) +
  geom_point(data=subset(ab, set=="unchanged"), size=.16, alpha=.35, colour="grey82") +
  geom_point(data=subset(ab, set!="unchanged"), size=.30, alpha=.8) +
  annotate("text", x=Inf, y=Inf, hjust=1.05, vjust=1.4, size=1.9, colour=C_OPEN,
           label=sprintf("%d opening", length(agree_open))) +
  annotate("text", x=Inf, y=-Inf, hjust=1.05, vjust=-0.9, size=1.9, colour=C_CLOSE,
           label=sprintf("%d closing", length(agree_close))) +
  scale_colour_manual(values=c(`opening at low mGFR`=C_OPEN,
                               `closing at low mGFR`=C_CLOSE, `unchanged`="grey82"),
                      name=NULL, guide=guide_legend(override.aes=list(size=1.4, alpha=1))) +
  labs(x="mean accessibility, log2 CPM", y="log2 fold change (low / high mGFR)") +
  theme(legend.position="bottom", legend.margin=margin(t=-4), legend.text=element_text(size=4.8))

# ============================================================
# c — motif enrichment in both directions
# ============================================================
bg <- rownames(cpm)
fm <- function(pks, tag) {
  r <- tryCatch(FindMotifs(aobj, features=pks, background=bg, assay="ATAC"),
                error=function(e) NULL)
  if (is.null(r) || !nrow(r)) return(NULL)
  r$set <- tag; r
}
mo_open  <- fm(agree_open,  "opening")
mo_close <- fm(agree_close, "closing")
FOCUS <- c("NFKB1","NFKB2","REL","RELA","ATF4","TBX21","RUNX3","EOMES",
           "TCF7","LEF1","TCF7L1","FOS","JUN","BATF","CEBPA")
mm <- dplyr::bind_rows(mo_open, mo_close)
if (!is.null(mm) && nrow(mm)) {
  ms <- mm %>% dplyr::filter(toupper(motif.name) %in% FOCUS) %>%
    dplyr::group_by(motif.name, set) %>% dplyr::slice_min(pvalue, n=1) %>% dplyr::ungroup()
  wide <- ms %>% dplyr::select(motif.name, set, fold.enrichment, pvalue) %>%
    tidyr::pivot_wider(names_from=set, values_from=c(fold.enrichment, pvalue))
  ord2 <- ms %>% dplyr::filter(set=="opening") %>% dplyr::arrange(dplyr::desc(fold.enrichment)) %>%
    dplyr::pull(motif.name)
  ms$motif.name <- factor(ms$motif.name, rev(unique(c(ord2, ms$motif.name))))
  ms$set <- factor(ms$set, c("opening","closing"))
  # log2 scale: AP-1 reaches 2.3-fold and would otherwise flatten the 1.1-1.3
  # range where the NF-kB and ATF4 differences sit
  ms$l2 <- log2(ms$fold.enrichment)
  pC <- ggplot(ms, aes(l2, motif.name, fill=set)) +
    geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
    geom_col(position=position_dodge(.7), width=.62) +
    geom_text(data=subset(ms, pvalue < 0.05),
              aes(label="*", hjust=ifelse(l2 > 0, -0.3, 1.3)),
              position=position_dodge(.7), size=2.4) +
    scale_fill_manual(values=c(opening=C_OPEN, closing=C_CLOSE), name=NULL) +
    scale_x_continuous(expand=expansion(mult=c(.10,.16))) +
    labs(x="motif enrichment vs all peaks, log2 fold", y=NULL) +
    theme(axis.text.y=element_text(size=5, face="italic"), legend.position="bottom",
          legend.margin=margin(t=-4), legend.text=element_text(size=5))
  write.csv(mm, file.path(path.expand(OUT),"SourceData_F4c_motifs.csv"), row.names=FALSE)
  cat("c: motif enrichment\n")
  print(as.data.frame(ms %>% dplyr::mutate(fold=round(fold.enrichment,2), p=signif(pvalue,3)) %>%
        dplyr::select(motif.name, set, fold, p) %>% dplyr::arrange(set, p)), row.names=FALSE)
} else {
  pC <- ggplot() + theme_void() + labs(subtitle="FindMotifs failed")
}

# ============================================================
# d — DAR / DEG concordance with crossed controls
# ============================================================
cf <- tryCatch(suppressWarnings(Signac::ClosestFeature(aobj, regions=c(agree_open, agree_close))),
               error=function(e) NULL)
if (!is.null(cf)) {
  cf$dir <- ifelse(cf$query_region %in% agree_open, "opening", "closing")
  deg <- read.csv(file.path(path.expand(F3DIR),"F3_CD8_DEG_DESeq2.csv"), stringsAsFactors=FALSE)
  up <- deg$gene[deg$pvalue < 0.01 & deg$log2FoldChange > 0]
  dng <- deg$gene[deg$pvalue < 0.01 & deg$log2FoldChange < 0]
  univ <- unique(deg$gene)
  og <- unique(cf$gene_name[cf$dir=="opening"]); cg <- unique(cf$gene_name[cf$dir=="closing"])
  hyp <- function(genes, sig){
    genes <- unique(intersect(genes, univ)); sig <- intersect(sig, univ)
    k <- length(intersect(genes, sig)); e <- length(genes)*length(sig)/length(univ)
    data.frame(observed=k, expected=e, ratio=k/e,
               P=phyper(k-1, length(sig), length(univ)-length(sig), length(genes), lower.tail=FALSE))
  }
  cc4 <- dplyr::bind_rows(
    cbind(comparison="opening DAR\nRNA up",   pair="concordant", hyp(og, up)),
    cbind(comparison="closing DAR\nRNA down", pair="concordant", hyp(cg, dng)),
    cbind(comparison="opening DAR\nRNA down", pair="crossed",    hyp(og, dng)),
    cbind(comparison="closing DAR\nRNA up",   pair="crossed",    hyp(cg, up)))
  cc4$comparison <- factor(cc4$comparison, cc4$comparison)
  cc4$lab <- sprintf("%d obs / %.1f exp\nP = %.3f", cc4$observed, cc4$expected, cc4$P)
  pD <- ggplot(cc4, aes(comparison, ratio, fill=pair)) +
    geom_hline(yintercept=1, colour="grey70", linetype="22", linewidth=.35) +
    geom_col(width=.62) +
    geom_text(aes(label=lab), vjust=-0.25, size=1.7, lineheight=.95, colour="grey20") +
    scale_fill_manual(values=c(concordant=C_OPEN, crossed="grey70"), name=NULL) +
    scale_y_continuous(expand=expansion(mult=c(0,.30))) +
    labs(x=NULL, y="observed / expected overlap") +
    theme(axis.text.x=element_text(size=4.8, lineheight=.95),
          legend.position="bottom", legend.margin=margin(t=-4), legend.text=element_text(size=5))
  write.csv(cf, file.path(path.expand(OUT),"SourceData_F4d_nearest.csv"), row.names=FALSE)
  cat("d: DAR-DEG concordance\n"); print(cc4[,c("comparison","observed","expected","P")], row.names=FALSE)
} else {
  pD <- ggplot() + theme_void() + labs(subtitle="ClosestFeature unavailable"); cf <- NULL
}

# ============================================================
# e — coverage tracks
# ============================================================
cat("e: coverage tracks\n")
aobj$grp <- factor(ifelse(md$.donor %in% lo, "Low", "High"), levels=c("High","Low"))
sub8 <- subset(aobj, cells = cn)
Idents(sub8) <- sub8$grp
LOCI <- c("TNF","FOS","LEF1")
tracks <- list()
for (g in LOCI) {
  p <- tryCatch(
    CoveragePlot(sub8, region=g, extend.upstream=2000, extend.downstream=2000,
                 annotation=TRUE, peaks=TRUE, links=FALSE) &
      scale_fill_manual(values=c(High=COL_HIGH, Low=COL_LOW)) &
      theme(axis.title.y=element_blank(),          # the stacked y titles collide
            axis.text.x=element_text(size=4.2),
            axis.title.x=element_text(size=5),
            plot.title=element_text(size=6, face="bold", hjust=.5)),
    error=function(e){ cat(sprintf("   %s FAILED: %s\n", g, conditionMessage(e))); NULL })
  if (!is.null(p)) {
    # a CoveragePlot is itself a patchwork of signal/gene/peak tracks; wrapping it
    # makes patchwork treat the whole thing as ONE panel, otherwise tag_levels
    # numbers every sub-track (e, f, g, h ...)
    tracks[[g]] <- patchwork::wrap_elements(full = p + plot_annotation(title=g))
    cat(sprintf("   %s ok\n", g))
  }
}
pE <- if (length(tracks)) patchwork::wrap_plots(tracks, nrow=1) else
  (ggplot() + theme_void() + labs(subtitle="coverage tracks unavailable"))

# ============================================================
fig4 <- (pA + pB) / (pC + pD) / patchwork::wrap_elements(full = pE) +
  plot_layout(heights=c(1, 1, .95)) +
  plot_annotation(tag_levels="a", theme=theme(plot.margin=margin(3,2,2,2))) &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT), plot.tag.position=c(0,1))
W <- 183/25.4; H <- 200/25.4
grDevices::cairo_pdf(file.path(path.expand(OUT),"Figure4.pdf"), width=W, height=H); print(fig4); dev.off()
png(file.path(path.expand(OUT),"Figure4.png"), width=W, height=H, units="in", res=400); print(fig4); dev.off()
if (requireNamespace("svglite", quietly=TRUE)) {
  svglite::svglite(file.path(path.expand(OUT),"Figure4.svg"), width=W, height=H); print(fig4); dev.off() }
write.csv(data.frame(peak=rownames(cpm), lfc=as.numeric(lfc),
                     set=ifelse(rownames(cpm) %in% agree_open, "opening",
                         ifelse(rownames(cpm) %in% agree_close, "closing","unchanged"))),
          file.path(path.expand(OUT),"SourceData_F4b_peaks.csv"), row.names=FALSE)
cat("\nFigure 4", F4_VERSION, "->", OUT, "\n")
cat("legend must state: 2 vs 2 donors; motif and overlap P values are computed\n")
cat("across peaks and genes, not across donors; no donor-level test is reported.\n")
