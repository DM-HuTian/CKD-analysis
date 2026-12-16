# ============================================================
# F3 COMPLETION — finish the specificity check and gather design-advantage data
#
# A. up-arm across all 5 compartments, shallow only (the missing half of
#    the specificity test; down-arm was done in F3_shallow_primary.R)
# B. bidirectional contrast per compartment: down-arm minus up-arm
# C. probe metadata for clinical variables available for the design panels
#    (creatinine / eGFR / dialysis status / iohexol) and quantify the
#    age-vs-mGFR decoupling that the matched design achieved
# D. depth-bias summary numbers needed for the methods panel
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
  dplyr::summarise(mGFR=dplyr::first(mGFR), age=dplyr::first(age),
                   med=stats::median(nFeature_RNA), .groups="drop")
stopifnot(nrow(qc) == length(unique(m$.donor)))
set.seed(1); km <- kmeans(log10(qc$med),2,25)
qc$batch <- ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
fmtP <- function(p) ifelse(p<1e-4, sprintf("%.0e",p), sprintf("%.4f",p))

AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
AGING_UP <- c("CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1","EOMES",
              "TBX21","S100A4","GNLY","CTSW","CST7")
POPS <- list(`CD8 T`=grepl("CD8 T cells",m$.sr),
             `CD4 T`=grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular",m$.sr),
             `Monocytes`=m$.cell %in% c("Classical monocytes","Non-classical monocytes"),
             `NK cells`=grepl("killer",m$.sr), `B cells`=grepl("B cells|Plasmablast",m$.sr))

# ============================================================
# A + B — both arms, all compartments, SHALLOW ONLY
# ============================================================
cat("\n########## A/B: both arms x 5 compartments, shallow batch only ##########\n")
cat("  down-arm positive = lost as kidney worsens | up-arm negative = gained as kidney worsens\n")
cat("  SEPARATION = mean(down) - mean(up); large = full bidirectional aging phenotype\n\n")
cat(sprintf("  %-11s %18s %18s %10s %s\n",
            "compartment","down-arm rho(pos/n)","up-arm rho(pos/n)","separation","Wilcoxon"))
arm_tab <- lapply(names(POPS), function(nm){
  cells <- rownames(m)[POPS[[nm]]]; dd <- m$.donor[match(cells, rownames(m))]
  dl <- sort(unique(dd)); dl <- dl[sapply(dl,function(d) sum(dd==d)>=30)]
  dl <- dl[dl %in% shallow]
  if (length(dl) < 6) { cat(sprintf("  %-11s too few shallow donors\n", nm)); return(NULL) }
  mgx <- qc$mGFR[match(dl,qc$.donor)]
  pb  <- function(g) sapply(dl, function(d) mean(ex[g, cells[dd==d]]))
  gd <- intersect(AGING_DN, rownames(ex)); gd <- gd[Matrix::rowMeans(ex[gd,,drop=FALSE])>=0.1]
  gu <- intersect(AGING_UP, rownames(ex)); gu <- gu[Matrix::rowMeans(ex[gu,,drop=FALSE])>=0.1]
  rd <- sapply(gd, function(g) sp(mgx, pb(g))[1]); ru <- sapply(gu, function(g) sp(mgx, pb(g))[1])
  w  <- suppressWarnings(wilcox.test(rd, ru)$p.value)
  cat(sprintf("  %-11s %+8.2f (%2d/%-2d) %+13.2f (%2d/%-2d) %+10.2f %s\n",
      nm, mean(rd,na.rm=TRUE), sum(rd>0,na.rm=TRUE), length(gd),
      mean(ru,na.rm=TRUE), sum(ru>0,na.rm=TRUE), length(gu),
      mean(rd,na.rm=TRUE)-mean(ru,na.rm=TRUE), fmtP(w)))
  data.frame(pop=nm, n_donors=length(dl),
             down_mean=mean(rd,na.rm=TRUE), down_pos=sum(rd>0,na.rm=TRUE), down_n=length(gd),
             up_mean=mean(ru,na.rm=TRUE),   up_pos=sum(ru>0,na.rm=TRUE),   up_n=length(gu),
             separation=mean(rd,na.rm=TRUE)-mean(ru,na.rm=TRUE), wilcox_P=w)
}) %>% dplyr::bind_rows()
write.csv(arm_tab, file.path(OUT,"F3_arms_by_compartment_shallow.csv"), row.names=FALSE)
cat("\n  -> CD8 should show the largest separation for the phenotype to be CD8-led.\n")

# per-gene table for CD8, both arms (source data for the new figure)
dsh <- qc$.donor[qc$batch=="Shallow"]
cd8 <- rownames(m)[grepl("CD8 T cells", m$.sr)]; don8 <- m$.donor[match(cd8, rownames(m))]
dl8 <- sort(unique(don8)); dl8 <- dl8[sapply(dl8,function(d) sum(don8==d)>=30)]
dl8 <- dl8[dl8 %in% dsh]; mgs <- qc$mGFR[match(dl8,qc$.donor)]
pbs <- function(g) sapply(dl8, function(d) mean(ex[g, cd8[don8==d]]))
gene_tab <- dplyr::bind_rows(
  lapply(intersect(AGING_DN, rownames(ex)), function(g)
    data.frame(gene=g, arm="declines with age", rho=sp(mgs, pbs(g))[1], P=sp(mgs, pbs(g))[2])),
  lapply(intersect(AGING_UP, rownames(ex)), function(g)
    data.frame(gene=g, arm="rises with age",   rho=sp(mgs, pbs(g))[1], P=sp(mgs, pbs(g))[2])))
write.csv(gene_tab, file.path(OUT,"F3_CD8_arms_shallow_pergene.csv"), row.names=FALSE)
cat(sprintf("  per-gene CD8 table written (n=%d donors, %d genes)\n", length(dl8), nrow(gene_tab)))

# ============================================================
# C — what clinical variables exist? (for the design-advantage panels)
# ============================================================
cat("\n########## C: available metadata columns ##########\n")
cand <- grep("gfr|creat|scr|cysc|cystatin|iohex|dialy|urea|bun|acr|protein|album|diab|hba1c|ckd|stage|sex|gender|age|bmi|weight|height|cmv|smok|hyper|bp",
             colnames(m), ignore.case=TRUE, value=TRUE)
cat("  candidate clinical columns:\n")
for (cc in cand) {
  v <- m[[cc]][!duplicated(m$.donor)]
  cat(sprintf("    %-24s  %s\n", cc,
      paste(head(as.character(v), 6), collapse=", ")))
}
cat("\n  (if creatinine exists we can compute CKD-EPI eGFR and show mGFR-vs-eGFR discordance,\n")
cat("   which is the single strongest design-advantage panel: eGFR contains an age term)\n")

# ============================================================
# D — design-advantage numbers: age is decoupled from kidney function
# ============================================================
cat("\n########## D: design-advantage quantification ##########\n")
a1 <- sp(qc$age, qc$mGFR)
cat(sprintf("  age ~ mGFR across the cohort : rho = %+.2f, P = %s  (n = %d)\n",
            a1[1], fmtP(a1[2]), nrow(qc)))
cat("    -> near zero = the matched design successfully decoupled age from kidney function,\n")
cat("       which is NOT true of unselected CKD cohorts (age and GFR are strongly correlated)\n")
grp <- ifelse(qc$mGFR>=50,"HIGH","LOW")
cat(sprintf("  age  HIGH %.1f +/- %.1f  vs LOW %.1f +/- %.1f\n",
    mean(qc$age[grp=="HIGH"]), sd(qc$age[grp=="HIGH"]),
    mean(qc$age[grp=="LOW"]),  sd(qc$age[grp=="LOW"])))
cat(sprintf("  mGFR HIGH %.1f - %.1f     vs LOW %.1f - %.1f   (extreme-group sampling)\n",
    min(qc$mGFR[grp=="HIGH"]), max(qc$mGFR[grp=="HIGH"]),
    min(qc$mGFR[grp=="LOW"]),  max(qc$mGFR[grp=="LOW"])))
cat(sprintf("  depth ~ mGFR : rho = %+.2f  | depth ~ age : rho = %+.2f\n",
    sp(qc$med, qc$mGFR)[1], sp(qc$med, qc$age)[1]))
cat(sprintf("  shallow-batch mGFR span: %.1f - %.1f  (n = %d) <- covers the full range without depth confound\n",
    min(qc$mGFR[qc$batch=="Shallow"]), max(qc$mGFR[qc$batch=="Shallow"]),
    sum(qc$batch=="Shallow")))
write.csv(qc, file.path(OUT,"F3_donor_design_table.csv"), row.names=FALSE)
cat("\nsaved ->", OUT, "\n")
