# ============================================================
# F3 CHECK — does averaging within a compartment mask real effects?
#
# Concern: a donor-level MEAN can cancel out opposing shifts in different
# subsets, or miss a change confined to a small subpopulation. That would
# make the positive findings conservative but the NULL findings unreliable,
# which matters for the "only CD8" claim in panel b.
#
# Three more sensitive readouts, run on the same donor-level footing:
#   1. FRACTION of cells above a global high-score threshold ("senescent
#      fraction") — the standard approach in the senescence literature,
#      sensitive to a shifted subpopulation that barely moves the mean
#   2. WITHIN-SUBSET analysis inside CD8 (naive / cm / em / temra) —
#      detects opposing directions that cancel in the pooled mean
#   3. CELL-LEVEL mixed model with donor as random effect — uses every cell
#      but keeps the donor as the unit of inference
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(dplyr); library(Matrix)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
DefaultAssay(obj) <- "RNA"
qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), .groups="drop")
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
fmtP <- function(p) ifelse(is.na(p),"NA", sprintf("%.3f", p))

COMP <- list(`CD8 T`=grepl("CD8 T cells", m$.sr),
             `CD4 T`=grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular", m$.sr),
             `NK`=grepl("killer", m$.sr),
             `B`=grepl("B cells|Plasmablast", m$.sr),
             `Monocytes`=m$.cell %in% c("Classical monocytes","Non-classical monocytes"),
             `DC`=grepl("dendritic", m$.sr, ignore.case=TRUE))

AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
SETS <- list(`naive/stemness`=AGING_DN)
if (requireNamespace("msigdbr", quietly=TRUE)) {
  suppressPackageStartupMessages(library(msigdbr))
  cg <- msigdbr(species="Homo sapiens", collection="C2", subcollection="CGP")
  sm <- unique(cg$gene_symbol[cg$gs_name=="SAUL_SEN_MAYO"])
  if (length(sm)) SETS[["SenMayo"]] <- sm
  re <- msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:REACTOME")
  ss <- unique(re$gene_symbol[re$gs_name=="REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP"])
  if (length(ss)) SETS[["SASP"]] <- ss
}
for (i in seq_along(SETS)) {
  g <- intersect(SETS[[i]], rownames(obj)); if (length(g) < 5) next
  obj <- AddModuleScore(obj, features=list(g), name=paste0(".chk", i), seed=1)
}
scn <- grep("^\\.chk", colnames(obj@meta.data), value=TRUE)
names(scn) <- names(SETS)[seq_along(scn)]
cat("scored:", paste(names(scn), collapse=" | "), "\n")

# ============================================================
# 1. MEAN vs FRACTION-ABOVE-THRESHOLD, per compartment
# ============================================================
cat("\n########## 1. mean vs high-score fraction ##########\n")
cat("  threshold = 80th percentile of the score across ALL cells of that compartment\n")
cat("  if the fraction is significant where the mean is not, averaging was masking it\n\n")
res1 <- list()
for (sn in names(scn)) {
  v <- obj@meta.data[[scn[[sn]]]]
  cat(sprintf("-- %s --\n", sn))
  cat(sprintf("  %-11s %9s %8s | %9s %8s | %s\n",
              "compartment","rho_mean","P","rho_frac","P","verdict"))
  for (cp in names(COMP)) {
    idx <- which(COMP[[cp]]); if (length(idx) < 200) next
    dd <- m$.donor[idx]; vv <- v[idx]
    dl <- sort(unique(dd)); dl <- dl[sapply(dl, function(d) sum(dd==d) >= 20)]
    if (length(dl) < 6) next
    thr <- quantile(vv, 0.80, na.rm=TRUE)
    mn  <- sapply(dl, function(d) mean(vv[dd==d], na.rm=TRUE))
    fr  <- sapply(dl, function(d) mean(vv[dd==d] > thr, na.rm=TRUE))
    mgx <- qc$mGFR[match(dl, qc$.donor)]
    a <- sp(mgx, mn); b <- sp(mgx, fr)
    vd <- if (!is.na(a[2]) && !is.na(b[2])) {
            if (a[2] >= 0.05 && b[2] < 0.05) "** masked by mean **"
            else if (a[2] < 0.05 && b[2] < 0.05) "both"
            else if (a[2] < 0.05) "mean only"
            else "neither" } else "-"
    cat(sprintf("  %-11s %+9.2f %8s | %+9.2f %8s | %s\n",
                cp, a[1], fmtP(a[2]), b[1], fmtP(b[2]), vd))
    res1[[length(res1)+1]] <- data.frame(set=sn, compartment=cp,
      rho_mean=a[1], P_mean=a[2], rho_frac=b[1], P_frac=b[2], verdict=vd, n=length(dl))
  }
  cat("\n")
}
r1 <- dplyr::bind_rows(res1)
write.csv(r1, file.path(path.expand(OUT),"CHECK_mean_vs_fraction.csv"), row.names=FALSE)
cat(sprintf("  compartments where the fraction finds something the mean missed: %d\n",
            sum(r1$verdict == "** masked by mean **", na.rm=TRUE)))

# ============================================================
# 2. WITHIN CD8 SUBSETS — do subsets move in opposite directions?
# ============================================================
cat("\n########## 2. within CD8 subsets (do they cancel?) ##########\n")
SUBS <- c("Naive CD8 T cells","Central memory CD8 T cells",
          "Effector memory CD8 T cells","Terminal effector CD8 T cells")
for (sn in names(scn)) {
  v <- obj@meta.data[[scn[[sn]]]]
  cat(sprintf("\n-- %s --\n", sn))
  cat(sprintf("  %-30s %6s %9s %8s\n","subset","n_don","rho","P"))
  dirs <- c()
  for (lab in SUBS) {
    idx <- which(m$.sr == lab); if (!length(idx)) next
    dd <- m$.donor[idx]; dl <- sort(unique(dd))
    dl <- dl[sapply(dl, function(d) sum(dd==d) >= 20)]
    if (length(dl) < 6) { cat(sprintf("  %-30s %6d  (too few donors)\n", lab, length(dl))); next }
    s <- sapply(dl, function(d) mean(v[idx[dd==d]], na.rm=TRUE))
    a <- sp(qc$mGFR[match(dl,qc$.donor)], s)
    cat(sprintf("  %-30s %6d %+9.2f %8s\n", lab, length(dl), a[1], fmtP(a[2])))
    dirs <- c(dirs, sign(a[1]))
  }
  if (length(dirs) >= 2)
    cat(sprintf("   -> subset directions: %s  %s\n",
        paste(ifelse(dirs>0,"+","-"), collapse=" "),
        ifelse(length(unique(dirs))==1, "ALL SAME (no cancellation)",
               "** MIXED — pooled mean is diluted **")))
}

# ============================================================
# 3. CELL-LEVEL MIXED MODEL (donor as random effect)
# ============================================================
cat("\n########## 3. cell-level mixed model, donor random effect ##########\n")
if (requireNamespace("lme4", quietly=TRUE) && requireNamespace("lmerTest", quietly=TRUE)) {
  suppressPackageStartupMessages({ library(lme4); library(lmerTest) })
  for (sn in names(scn)) {
    v <- obj@meta.data[[scn[[sn]]]]
    cat(sprintf("\n-- %s --\n", sn))
    for (cp in names(COMP)) {
      idx <- which(COMP[[cp]]); if (length(idx) < 200) next
      d <- data.frame(y=v[idx], donor=m$.donor[idx])
      d$mGFR <- qc$mGFR[match(d$donor, qc$.donor)]
      d <- d[complete.cases(d), ]
      if (length(unique(d$donor)) < 6) next
      fit <- try(lmerTest::lmer(y ~ scale(mGFR) + (1|donor), data=d), silent=TRUE)
      if (inherits(fit,"try-error")) { cat(sprintf("  %-11s model failed\n", cp)); next }
      co <- summary(fit)$coefficients
      cat(sprintf("  %-11s beta = %+7.4f | P = %s | cells = %d, donors = %d\n",
                  cp, co[2,1], fmtP(co[2,5]), nrow(d), length(unique(d$donor))))
    }
  }
  cat("\n  (mixed model uses every cell but keeps donor as the inferential unit;\n")
  cat("   agreement with the donor-mean result means averaging lost nothing)\n")
} else {
  cat("  lme4/lmerTest not installed -> install.packages(c('lme4','lmerTest'))\n")
}
cat("\nsaved ->", OUT, "\n")
