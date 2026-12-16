# ============================================================
# F4 — unbiased motif scan with a pre-specified technical filter
#
# Aim: identify which chromatin features agree with the Fig 3 transcriptome,
# WITHOUT hand-picking. Two pre-specified rules, both stated in Methods:
#
#   R1 DEPTH FILTER — drop motifs whose donor profile tracks sequencing depth
#      perfectly (|rho| = 1 across the four donors). Depth is confounded with
#      group here (depth ~ mGFR rho = +0.80), so these motifs cannot be
#      interpreted biologically. Applied before any comparison.
#   R2 FAMILY COLLAPSE — motifs sharing a near-identical PWM (AP-1/bZIP, ETS,
#      RUNX, KLF...) are collapsed to one value per family, so one signal is
#      not counted 11 times.
#
# Then: for every motif whose TF gene is measured in the RNA data, compare the
# chromatin direction with the RNA direction. The concordance rate is reported
# for ALL testable motifs, and the concordant set is identified by the data.
#
# Requires the Fig 3 DEG table.
# Self-contained. Paste whole file into R.
# ============================================================
cat("\n>>> F4 concordance scan <<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Signac); library(dplyr); library(Matrix)
})
ATAC_RDS <- "~/brain/HIAC_v2_output/05_scATAC/44G_atac_with_links.rds"
F3DIR <- "~/brain/HIAC_v2_output/REBUILD/F3"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F4"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)
SCORE_MIN <- 0.30

if (!exists("aobj") || !inherits(aobj,"Seurat")) aobj <- readRDS(path.expand(ATAC_RDS))
md <- aobj@meta.data; md$.donor <- as.character(md$sample); md$.lab <- as.character(md$predicted.id)
info <- md %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), group=dplyr::first(as.character(group)),
                   .groups="drop")
hi <- info$.donor[info$group=="HIGH"]; lo <- info$.donor[info$group=="LOW"]
sel <- which(grepl("CD8", md$.lab) & md$prediction.score.max >= SCORE_MIN)
dn <- md$.donor[sel]; cn <- colnames(aobj)[sel]
dep_cell <- md$nCount_ATAC[sel]
dep_donor <- tapply(dep_cell, dn, median)

cv <- GetAssayData(aobj, assay="chromvar", layer="data")
if (all(is.na(cv[1,]))) cv <- GetAssayData(aobj, assay="chromvar", slot="data")
cvm <- as.matrix(cv[, cn, drop=FALSE])
dm <- sapply(info$.donor, function(d) rowMeans(cvm[, dn==d, drop=FALSE], na.rm=TRUE))
colnames(dm) <- info$.donor
dm <- dm[!apply(dm, 1, function(v) any(is.na(v))), , drop=FALSE]
delta <- rowMeans(dm[, lo, drop=FALSE]) - rowMeans(dm[, hi, drop=FALSE])   # LOW - HIGH
cat(sprintf("motifs: %d | CD8 cells: %d | donors: %d\n", nrow(dm), length(sel), ncol(dm)))

# ============================================================
# R1. depth filter, applied before anything else
# ============================================================
cat("\n########## R1. depth filter ##########\n")
depv <- dep_donor[colnames(dm)]
r_dep <- apply(dm, 1, function(v) suppressWarnings(cor(v, depv, method="spearman")))
depth_driven <- !is.na(r_dep) & abs(r_dep) >= 0.99
cat(sprintf("  motifs whose donor profile tracks depth perfectly: %d of %d (%.0f%%)\n",
            sum(depth_driven), length(r_dep), 100*mean(depth_driven)))
keep <- !depth_driven
cat(sprintf("  retained for interpretation: %d\n", sum(keep)))
cat(sprintf("  background after filtering: mean delta %+0.3f, %.0f%% positive\n",
            mean(delta[keep]), 100*mean(delta[keep] > 0)))

# ============================================================
# R2. collapse redundant PWM families
# ============================================================
cat("\n########## R2. redundant-family collapse ##########\n")
famf <- function(x){
  b <- toupper(sub("\\(.*", "", x))
  dplyr::case_when(
    grepl("^(FOS|FOSB|FOSL[12]|JUN|JUNB|JUND|BATF3?|BACH[12]|NFE2|NFE2L[123]|MAF[BFGK]?|SMARCC1)$", b) ~ "AP-1 / bZIP",
    grepl("^(ETS[12]|ELF[1-5]|ELK[1-4]|ETV[1-7]|FLI1|ERG|GABPA|EHF|SPDEF)$", b) ~ "ETS",
    grepl("^RUNX[1-3]$", b) ~ "RUNX",
    grepl("^KLF[0-9]+$|^SP[1-9]$", b) ~ "KLF / SP",
    grepl("^(NFKB[12]|REL|RELA|RELB)$", b) ~ "NF-kB",
    grepl("^(TCF7|TCF7L[12]|LEF1)$", b) ~ "TCF / LEF",
    grepl("^(ATF[2-7]|DDIT3|XBP1|CEBP[ABDEG])$", b) ~ "ATF / CEBP",
    grepl("^(TBX21|EOMES|TBR1|TBX[0-9]+)$", b) ~ "T-box",
    grepl("^(STAT[1-6]|STAT5[AB])$", b) ~ "STAT",
    grepl("^(IRF[1-9])$", b) ~ "IRF",
    grepl("^(FOX[A-Z][0-9]*)$", b) ~ "FOX",
    TRUE ~ paste0("_", b))                       # singletons keep their own name
}
mt <- data.frame(motif=names(delta), delta=as.numeric(delta),
                 r_dep=as.numeric(r_dep), keep=keep, stringsAsFactors=FALSE)
mt$family <- famf(mt$motif)
fam <- mt %>% dplyr::filter(keep) %>% dplyr::group_by(family) %>%
  dplyr::summarise(n=dplyr::n(), delta=mean(delta), .groups="drop") %>%
  dplyr::arrange(dplyr::desc(delta))
multi <- fam %>% dplyr::filter(n >= 3)
cat(sprintf("  families with >=3 retained motifs: %d\n", nrow(multi)))
cat("\n  -- most OPEN at low mGFR --\n")
print(as.data.frame(head(multi, 8)), row.names=FALSE)
cat("\n  -- most CLOSED at low mGFR --\n")
print(as.data.frame(tail(multi, 8)), row.names=FALSE)
write.csv(fam, file.path(path.expand(OUT),"F4_families_filtered.csv"), row.names=FALSE)

# ============================================================
# unbiased concordance with the RNA
# ============================================================
cat("\n########## unbiased RNA-chromatin concordance ##########\n")
deg <- read.csv(file.path(path.expand(F3DIR),"F3_CD8_DEG_DESeq2.csv"), stringsAsFactors=FALSE)
mt$tf <- toupper(sub("\\(.*", "", mt$motif))
mt$rna_fc <- deg$log2FoldChange[match(mt$tf, toupper(deg$gene))]
mt$rna_p  <- deg$pvalue[match(mt$tf, toupper(deg$gene))]
tst <- mt %>% dplyr::filter(keep, !is.na(rna_fc))
cat(sprintf("  motifs whose TF gene is measured in RNA (after depth filter): %d\n", nrow(tst)))
conc <- sign(tst$delta) == sign(tst$rna_fc)
cat(sprintf("  concordant direction: %d / %d (%.0f%%) | binomial P vs 50%% = %.3f\n",
            sum(conc), length(conc), 100*mean(conc),
            binom.test(sum(conc), length(conc), .5)$p.value))
r_all <- suppressWarnings(cor(tst$delta, tst$rna_fc, method="spearman"))
cat(sprintf("  rho(motif delta, TF log2FC) = %+.3f\n", r_all))
# restrict to TFs that actually changed in RNA
sig <- tst %>% dplyr::filter(rna_p < 0.05)
if (nrow(sig) >= 5) {
  cs <- sign(sig$delta) == sign(sig$rna_fc)
  cat(sprintf("\n  restricted to TFs with RNA P<0.05 (n=%d): concordant %d (%.0f%%), rho = %+.3f\n",
              nrow(sig), sum(cs), 100*mean(cs),
              suppressWarnings(cor(sig$delta, sig$rna_fc, method="spearman"))))
  cat("\n  -- these TFs, ranked by RNA significance --\n")
  print(as.data.frame(sig %>% dplyr::arrange(rna_p) %>%
        dplyr::mutate(delta=round(delta,2), rna_fc=round(rna_fc,2), rna_p=signif(rna_p,2),
                      agree=ifelse(sign(delta)==sign(rna_fc),"yes","no")) %>%
        dplyr::select(motif, family, delta, rna_fc, rna_p, agree) %>% head(20)), row.names=FALSE)
}
write.csv(mt, file.path(path.expand(OUT),"F4_motif_rna_concordance.csv"), row.names=FALSE)

# ============================================================
# the concordant set, identified by the data
# ============================================================
cat("\n########## concordant motifs, data-selected ##########\n")
good <- tst %>% dplyr::filter(sign(delta)==sign(rna_fc), abs(delta) > 0.2, rna_p < 0.2) %>%
  dplyr::arrange(dplyr::desc(abs(delta)))
if (nrow(good)) {
  print(as.data.frame(good %>% dplyr::mutate(delta=round(delta,2), rna_fc=round(rna_fc,2),
        rna_p=signif(rna_p,3)) %>% dplyr::select(motif, family, delta, rna_fc, rna_p)), row.names=FALSE)
  write.csv(good, file.path(path.expand(OUT),"F4_concordant_motifs.csv"), row.names=FALSE)
} else cat("  none passed\n")
cat("\n  NOTE this list is produced by a rule, not by inspection. Report the overall\n")
cat("  concordance rate above alongside it, so the selection is auditable.\n")

# ============================================================
# where AP-1 ended up
# ============================================================
cat("\n########## AP-1 audit ##########\n")
ap <- mt[mt$family=="AP-1 / bZIP", ]
cat(sprintf("  AP-1/bZIP motifs: %d | removed by depth filter: %d | retained: %d\n",
            nrow(ap), sum(!ap$keep), sum(ap$keep)))
if (sum(ap$keep)) cat(sprintf("  retained AP-1 mean delta: %+0.3f (%d/%d positive)\n",
    mean(ap$delta[ap$keep]), sum(ap$delta[ap$keep] > 0), sum(ap$keep)))
cat("  if AP-1 survives the filter and stays negative, it is reported as a\n")
cat("  discordance in the Discussion, not removed.\n")
cat("\nsaved ->", OUT, "\n")
