# ============================================================
# F3 RECALIBRATION — shallow batch as the PRIMARY analysis
#
# Why: the multi-signature scan showed a global positive bias in the all-donor
# analysis (every gene set positive vs mGFR) and 8/9 sets flip sign in the
# shallow batch. Deep-sequenced donors are the top-mGFR donors, so all-donor
# correlations are depth-inflated. The shallow batch (n=8, mGFR 9-88, no depth
# confound) is the honest estimate; all-12 becomes secondary.
#
# Three questions:
#  Q1 what is the background batch-concordance rate genome-wide?
#     (needed to judge whether 15/15 for the aging-down arm is exceptional)
#  Q2 within the shallow batch only, is the aging-down arm still coordinated,
#     and is it CD8-specific relative to CD4 / Mono / NK / B?
#  Q3 does the WNT-TCF/LEF axis (F3 panel e) survive shallow-only?
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(dplyr); library(Matrix)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)
m$.cell <- as.character(m$final_celltype)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"),
               error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), med=stats::median(nFeature_RNA), .groups="drop")
stopifnot(nrow(qc) == length(unique(m$.donor)))
set.seed(1); km <- kmeans(log10(qc$med),2,25)
qc$batch <- ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
fmtP <- function(p) ifelse(p<1e-4, sprintf("%.0e",p), sprintf("%.4f",p))

cat(sprintf("shallow donors: %s\n", paste(sort(shallow), collapse=" ")))
cat(sprintf("shallow mGFR range: %.1f - %.1f\n",
            min(qc$mGFR[qc$batch=="Shallow"]), max(qc$mGFR[qc$batch=="Shallow"])))

AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
AGING_UP <- c("CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1","EOMES",
              "TBX21","S100A4","GNLY","CTSW","CST7")
WNT <- c("LEF1","TCF7","TCF7L2","DVL2","TLE4","CTNNB1","GSK3B","AXIN1","APC",
         "TLE3","DVL1","CSNK1A1","TLE1")

cd8 <- rownames(m)[grepl("CD8 T cells", m$.sr)]; don8 <- m$.donor[match(cd8, rownames(m))]
ds  <- sort(unique(don8)); ds <- ds[sapply(ds,function(d) sum(don8==d)>=30)]
mg  <- qc$mGFR[match(ds,qc$.donor)]; ish <- ds %in% shallow
pbulk <- function(g) sapply(ds, function(d) mean(ex[g, cd8[don8==d]]))

# ============================================================
# Q1 — genome-wide background concordance rate
# ============================================================
cat("\n########## Q1: background batch-concordance, genome-wide ##########\n")
keepg <- rownames(ex)[Matrix::rowMeans(ex) >= 0.1]
set.seed(7); samp <- sample(keepg, min(3000, length(keepg)))
pb_all <- t(sapply(samp, function(g) pbulk(g)))
r_all  <- apply(pb_all, 1, function(v) sp(mg, v)[1])
r_sh   <- apply(pb_all, 1, function(v) sp(mg[ish], v[ish])[1])
ok     <- !is.na(r_all) & !is.na(r_sh)
bg     <- mean(sign(r_all[ok]) == sign(r_sh[ok]))
cat(sprintf("  genes tested: %d\n", sum(ok)))
cat(sprintf("  mean rho (all donors): %+.3f   <- if >> 0, global depth bias confirmed\n",
            mean(r_all[ok])))
cat(sprintf("  mean rho (shallow)   : %+.3f\n", mean(r_sh[ok])))
cat(sprintf("  BACKGROUND concordance rate: %.1f%%\n", 100*bg))

score_set <- function(genes, tag) {
  g <- intersect(genes, rownames(ex)); g <- g[Matrix::rowMeans(ex[g,,drop=FALSE])>=0.1]
  r  <- sapply(g, function(gg) sp(mg, pbulk(gg))[1])
  rs <- sapply(g, function(gg) sp(mg[ish], pbulk(gg)[ish])[1])
  conc <- sum(sign(r)==sign(rs), na.rm=TRUE); n <- sum(!is.na(r)&!is.na(rs))
  bt <- binom.test(conc, n, bg, alternative="greater")
  cat(sprintf("  %-18s %2d/%2d concordant (%.0f%%) vs background %.0f%%  -> P = %s\n",
              tag, conc, n, 100*conc/n, 100*bg, fmtP(bt$p.value)))
  invisible(c(conc=conc, n=n, P=bt$p.value))
}
cat("\n  concordance vs background:\n")
score_set(AGING_DN, "aging-down arm")
score_set(AGING_UP, "aging-up arm")
score_set(WNT,      "WNT-TCF/LEF")

# ============================================================
# Q2 — shallow-only compartment scan (PRIMARY analysis)
# ============================================================
cat("\n########## Q2: shallow batch only (n=8), compartment scan ##########\n")
POPS <- list(`CD8 T`=grepl("CD8 T cells",m$.sr),
             `CD4 T`=grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular",m$.sr),
             `Monocytes`=m$.cell %in% c("Classical monocytes","Non-classical monocytes"),
             `NK cells`=grepl("killer",m$.sr), `B cells`=grepl("B cells|Plasmablast",m$.sr))
cat(sprintf("  %-11s %9s %9s | %9s %9s | %s\n",
            "compartment","score_rho","P","gene_mean","pos/n","sign_P"))
q2 <- lapply(names(POPS), function(nm){
  cells <- rownames(m)[POPS[[nm]]]; dd <- m$.donor[match(cells, rownames(m))]
  dl <- sort(unique(dd)); dl <- dl[sapply(dl,function(d) sum(dd==d)>=30)]
  dl <- dl[dl %in% shallow]                       # SHALLOW ONLY
  if (length(dl) < 6) { cat(sprintf("  %-11s too few shallow donors (%d)\n", nm, length(dl))); return(NULL) }
  mgx <- qc$mGFR[match(dl,qc$.donor)]
  pb  <- function(g) sapply(dl, function(d) mean(ex[g, cells[dd==d]]))
  g <- intersect(AGING_DN, rownames(ex)); g <- g[Matrix::rowMeans(ex[g,,drop=FALSE])>=0.1]
  s  <- sapply(dl, function(d) mean(Matrix::colMeans(ex[g, cells[dd==d], drop=FALSE])))
  a  <- sp(mgx, s)
  r  <- sapply(g, function(gg) sp(mgx, pb(gg))[1])
  pos <- sum(r>0, na.rm=TRUE); n <- sum(!is.na(r))
  bt <- binom.test(max(pos,n-pos), n, .5)$p.value
  cat(sprintf("  %-11s %+9.2f %9.4f | %+9.2f %6d/%-2d | %s\n",
              nm, a[1], a[2], mean(r,na.rm=TRUE), pos, n, fmtP(bt)))
  data.frame(pop=nm, score_rho=a[1], P=a[2], gene_mean=mean(r,na.rm=TRUE),
             pos=pos, n=n, sign_P=bt, n_donors=length(dl))
}) %>% dplyr::bind_rows()
write.csv(q2, file.path(OUT,"F3_shallow_primary_compartments.csv"), row.names=FALSE)
cat("\n  -> CD8-specific ONLY IF CD8 clearly exceeds CD4 here, not just in all-12.\n")

# also the two arms within CD8, shallow only
cat("\n  two arms in CD8, shallow only:\n")
dsh <- ds[ish]; mgs <- mg[ish]
pbs <- function(g) sapply(dsh, function(d) mean(ex[g, cd8[don8==d]]))
for (nm in c("AGING_DN","AGING_UP")) {
  g <- intersect(get(nm), rownames(ex)); g <- g[Matrix::rowMeans(ex[g,,drop=FALSE])>=0.1]
  r <- sapply(g, function(gg) sp(mgs, pbs(gg))[1])
  pos <- sum(r>0,na.rm=TRUE); n <- sum(!is.na(r))
  cat(sprintf("    %-10s mean rho=%+.2f | %d/%d positive | sign P = %s\n",
              nm, mean(r,na.rm=TRUE), pos, n, fmtP(binom.test(max(pos,n-pos),n,.5)$p.value)))
}

# ============================================================
# Q3 — WNT axis, shallow only
# ============================================================
cat("\n########## Q3: WNT-TCF/LEF axis, shallow only ##########\n")
wg <- intersect(WNT, rownames(ex)); wg <- wg[Matrix::rowMeans(ex[wg,,drop=FALSE])>=0.05]
wt <- lapply(wg, function(g){
  v <- pbs(g); a <- sp(mgs, v)
  data.frame(gene=g, rho_shallow=round(a[1],3), P=round(a[2],4))}) %>%
  dplyr::bind_rows() %>% arrange(desc(rho_shallow))
print(wt, row.names=FALSE)
pos <- sum(wt$rho_shallow>0); n <- nrow(wt)
cat(sprintf("\n  %d/%d positive | sign P = %s\n", pos, n,
            fmtP(binom.test(max(pos,n-pos), n, .5)$p.value)))
write.csv(wt, file.path(OUT,"F3_shallow_primary_wnt.csv"), row.names=FALSE)

cat("\n########## VERDICT GUIDE ##########\n")
cat("  Q1: aging-down concordance must beat background by a wide margin.\n")
cat("  Q2: CD8 must clearly exceed CD4 in the shallow-only scan for the\n")
cat("      'CD8-specific' claim to survive; otherwise soften to 'strongest in CD8'.\n")
cat("  Q3: if WNT collapses shallow-only, the pathway name must be dropped from\n")
cat("      the main claim and kept only as an exploratory observation.\n")
cat("\nsaved ->", OUT, "\n")
