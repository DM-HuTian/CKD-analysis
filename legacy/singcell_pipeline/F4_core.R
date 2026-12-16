# ============================================================
# F4 CORE — chromatin validation of the F3 phenotype
#
# Design mirrors F3 exactly, because that is what makes the two figures
# interlock and what protects against global offsets:
#   F3: aging-down vs aging-up GENES  -> separation of the two arms
#   F4: naive-maintaining vs effector-driving MOTIFS -> separation
# Sign tests run ACROSS MOTIFS, never across donors. With 2 vs 2 the minimum
# donor-level permutation P is 1/6, so no donor-level P value is ever reported.
#
# Built-in controls (the F3 lessons):
#   - background: all 633 motifs give the global HIGH-LOW offset; our two
#     classes must be displaced from THAT, not from zero
#   - label-transfer score filter, since median score is only ~0.34
#   - per-donor cell counts printed before anything is interpreted
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Signac); library(dplyr)
})
OUT <- "~/brain/HIAC_v2_output/REBUILD/F4"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)
ATAC_RDS <- "~/brain/HIAC_v2_output/05_scATAC/44G_atac_with_links.rds"
SCORE_MIN <- 0.30      # label-transfer floor; sensitivity re-run at 0.50 below

if (!exists("aobj") || !inherits(aobj,"Seurat")) aobj <- readRDS(path.expand(ATAC_RDS))
md <- aobj@meta.data
md$.donor <- as.character(md$sample)          # orig.ident is constant; sample is the donor
md$.lab   <- as.character(md$predicted.id)

cat("\n########## donors ##########\n")
info <- md %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(cells=dplyr::n(), mGFR=dplyr::first(mGFR), age=dplyr::first(age),
                   group=dplyr::first(as.character(group)),
                   medFrag=stats::median(nCount_ATAC), .groups="drop")
print(as.data.frame(info), row.names=FALSE)

cat("\n########## CD8 cells per donor (feasibility) ##########\n")
is_cd8  <- grepl("CD8", md$.lab)
is_good <- md$prediction.score.max >= SCORE_MIN
cat(sprintf("  label-transfer score: median %.2f | >=%.2f keeps %.0f%% of cells\n",
            median(md$prediction.score.max), SCORE_MIN, 100*mean(is_good)))
print(table(donor=md$.donor[is_cd8 & is_good]))
cat("\n  naive CD8 only:\n"); print(table(donor=md$.donor[md$.lab=="Naive CD8 T cells" & is_good]))
cat("  -> F4 uses ALL CD8 (F3 showed subset-level analyses are underpowered here)\n")

# ---------- motif selection: chromVAR rownames ARE the TF names here ----------
cv <- GetAssayData(aobj, assay="chromvar", layer="data")
if (all(is.na(cv[1,]))) cv <- GetAssayData(aobj, assay="chromvar", slot="data")
rn <- rownames(cv); RN <- toupper(rn)
cat(sprintf("\n  chromVAR motifs available: %d (rownames are TF names, e.g. %s)\n",
            length(rn), paste(head(rn,3), collapse=", ")))

# TF classes, mirroring the F3 arms. FOXO1 has no JASPAR core motif -> absent by design.
TF_NAIVE <- c("TCF7","TCF7L1","TCF7L2","LEF1","KLF2","KLF3","ETS1","ELF1","MYB","SOX4",
              "BACH2","FOXP1","BCL11B","IKZF1","STAT5A","NFKB1","FOXO1")
TF_EFF   <- c("TBX21","EOMES","PRDM1","RUNX3","RUNX2","ZEB1","ZEB2","BATF","BATF3",
              "IRF4","ID2","BHLHE40","NFATC1","STAT4","FOSL2","RELA")
# exact name, optionally with a JASPAR (var.N) suffix; dimers (A::B) excluded
pick <- function(v) rn[RN %in% toupper(v) |
                       RN %in% toupper(paste0(rep(v, each=3), c("(VAR.2)","(VAR.3)","(VAR.4)")))]
id_naive <- pick(TF_NAIVE); id_eff <- pick(TF_EFF)
cat(sprintf("  matched motifs: %d naive-maintaining, %d effector-driving\n",
            length(id_naive), length(id_eff)))
cat("  naive-maintaining:", paste(sort(id_naive), collapse=" "), "\n")
cat("  effector-driving :", paste(sort(id_eff), collapse=" "), "\n")
cat("  requested but absent:",
    paste(setdiff(toupper(c(TF_NAIVE,TF_EFF)), toupper(c(id_naive,id_eff))), collapse=" "), "\n")
stopifnot(length(id_naive) >= 4, length(id_eff) >= 4)

# ---------- donor-level motif accessibility in CD8 ----------
sel <- which(is_cd8 & is_good)
dn  <- md$.donor[sel]; dl <- sort(unique(dn))
dl  <- dl[sapply(dl, function(d) sum(dn==d) >= 100)]
stopifnot(length(dl) >= 4)
mg  <- info$mGFR[match(dl, info$.donor)]; gp <- info$group[match(dl, info$.donor)]
cat(sprintf("\n  donors used: %s\n  mGFR: %s\n  group: %s\n",
            paste(dl, collapse=" "), paste(mg, collapse=" "), paste(gp, collapse=" ")))

cvm <- as.matrix(cv[, colnames(aobj)[sel], drop=FALSE])
dmean <- sapply(dl, function(d) rowMeans(cvm[, dn==d, drop=FALSE], na.rm=TRUE))
colnames(dmean) <- dl
dmean <- dmean[!apply(dmean,1,function(v) any(is.na(v))), , drop=FALSE]
cat(sprintf("  motifs with complete donor means: %d\n", nrow(dmean)))

# HIGH - LOW difference per motif (no donor-level P: 2v2)
hi <- dl[gp=="HIGH"]; lo <- dl[gp=="LOW"]
delta <- rowMeans(dmean[, hi, drop=FALSE]) - rowMeans(dmean[, lo, drop=FALSE])

# ---------- BACKGROUND first (the F3 lesson) ----------
cat("\n########## background across all motifs ##########\n")
cat(sprintf("  all %d motifs: mean delta %+0.3f | %.0f%% positive\n",
            length(delta), mean(delta), 100*mean(delta>0)))
cat("  -> a large global offset means the two classes must be judged against THIS,\n")
cat("     not against zero (exactly the trap that inflated the RNA analysis)\n")

summ <- function(ids, tag){
  d <- delta[names(delta) %in% ids]; if (!length(d)) return(NULL)
  pos <- sum(d>0); n <- length(d)
  bgp <- mean(delta>0)
  bt  <- binom.test(pos, n, bgp)
  cat(sprintf("  %-24s n=%2d | mean delta %+0.3f | %d/%d positive (background %.0f%%) | vs background P = %.3f\n",
              tag, n, mean(d), pos, n, 100*bgp, bt$p.value))
  data.frame(class=tag, n=n, mean_delta=mean(d), pos=pos, bg_rate=bgp, P_vs_bg=bt$p.value)
}
cat("\n########## the two motif classes ##########\n")
cat("  positive delta = MORE accessible in HIGH mGFR = lost as kidney worsens\n")
r1 <- summ(id_naive, "naive-maintaining")
r2 <- summ(id_eff,   "effector-driving")
sepA <- mean(delta[names(delta) %in% id_naive]) - mean(delta[names(delta) %in% id_eff])
wA <- suppressWarnings(wilcox.test(delta[names(delta) %in% id_naive],
                                   delta[names(delta) %in% id_eff])$p.value)
cat(sprintf("\n  SEPARATION (naive - effector) = %+0.3f | across-motif Wilcoxon P = %.4f\n", sepA, wA))
cat("  compare with the RNA separation in Fig 3 (+0.76): same sign = cross-modality agreement\n")

# ---------- per-motif table ----------
tab <- data.frame(motif=names(delta), delta=as.numeric(delta), stringsAsFactors=FALSE)
tab$class <- ifelse(tab$motif %in% id_naive, "naive-maintaining",
             ifelse(tab$motif %in% id_eff,  "effector-driving", "other"))
tab <- tab[order(-tab$delta), ]
cat("\n########## motifs of interest, ranked ##########\n")
print(tab[tab$class!="other", ], row.names=FALSE)
write.csv(tab, file.path(path.expand(OUT),"F4_motif_delta.csv"), row.names=FALSE)
write.csv(as.data.frame(dmean) %>% dplyr::mutate(motif=rownames(dmean)),
          file.path(path.expand(OUT),"F4_donor_motif_means.csv"), row.names=FALSE)

# ---------- sensitivity: stricter label-transfer floor ----------
cat("\n########## sensitivity: label-transfer floor 0.50 ##########\n")
sel2 <- which(is_cd8 & md$prediction.score.max >= 0.50)
dn2 <- md$.donor[sel2]
if (all(table(factor(dn2, levels=dl)) >= 50)) {
  cvm2 <- as.matrix(cv[, colnames(aobj)[sel2], drop=FALSE])
  dm2 <- sapply(dl, function(d) rowMeans(cvm2[, dn2==d, drop=FALSE], na.rm=TRUE))
  colnames(dm2) <- dl; dm2 <- dm2[rownames(dmean), , drop=FALSE]
  d2 <- rowMeans(dm2[, hi, drop=FALSE]) - rowMeans(dm2[, lo, drop=FALSE])
  s2 <- mean(d2[names(d2) %in% id_naive]) - mean(d2[names(d2) %in% id_eff])
  cat(sprintf("  cells kept per donor: %s\n", paste(table(factor(dn2, levels=dl)), collapse=" ")))
  cat(sprintf("  separation at score>=0.50: %+0.3f  (vs %+0.3f at >=%.2f)\n", s2, sepA, SCORE_MIN))
  cat("  -> same sign = the result does not depend on label-transfer threshold\n")
} else cat("  too few high-confidence cells in at least one donor; skipped\n")

cat("\n########## VERDICT ##########\n")
cat("  SUPPORTED if separation is positive and survives the 0.50 floor, i.e. chromatin\n")
cat("  agrees in direction with the RNA phenotype. Report direction only, never a\n")
cat("  donor-level P value (2 vs 2). Motif-level tests describe coherence, not replication.\n")
cat("\nsaved ->", OUT, "\n")
