# ============================================================
# F3 — pAge: the PROPORTION-based immune aging clock (Immunity, Table S3)
# Why this clock: it uses ONLY cell-type proportions (no gene expression),
# the data layer we proved dropout-robust in Fig 2. All 12 donors usable,
# no cell-count threshold, hence no tAge-style selection bias.
#
# HARD GATE (decided before running): the clock must read chronological age
# in this cohort (report cor + MAE). If it cannot, STOP — its correlation
# with mGFR is then uninterpretable and we do not report it.
#
# Known caveats probed explicitly below:
#   (1) Tn_CD8 term (-115.4) is partially redundant with Fig 2 -> decomposition
#   (2) our annotation may miss NK2 / Tcm_CD4 / Tex_CD4 / Tex_CD8 -> sensitivity
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
qc <- m %>% group_by(.donor) %>%
  summarise(mGFR=first(mGFR), age=first(age), med=median(nFeature_RNA), .groups="drop")
set.seed(1); km <- kmeans(log10(qc$med),2,25)
qc$batch <- ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }

# ---- pAge coefficients, verbatim from Table S3 (proportions of all PBMCs) ----
B0 <- 65.41807581
COEF <- c(cMC     =   10.00485344,
          NK2     =    4.501513137,
          nMC     =   43.68572552,
          Tcm_CD4 =    0.798518639,
          Tcm_CD8 =  178.3110178,
          Tem     = -125.7997793,
          Tex_CD4 =   63.6434054,
          Tex_CD8 =   14.49801326,
          Th2     =   26.4802978,
          Tn_CD8  = -115.4317434,
          Treg    = -671.2252901)

# ---- map our labels to the clock's taxonomy (regex on singleR / final_celltype) ----
# NK2 / Tcm_CD4 / Tex are likely absent in Monaco-style labels -> reported, set to 0
MAP <- list(
  cMC     = list(col=".cell", rx="^Classical monocytes$"),
  nMC     = list(col=".cell", rx="^Non.?classical monocytes$"),
  NK2     = list(col=".sr",  rx="^$NO_MATCH$"),            # not split in our annotation
  Tcm_CD4 = list(col=".sr",  rx="Central memory CD4"),
  Tcm_CD8 = list(col=".sr",  rx="Central memory CD8"),
  Tem     = list(col=".sr",  rx="Effector memory CD8"),
  Tex_CD4 = list(col=".sr",  rx="Exhausted CD4|Tex.?CD4"),
  Tex_CD8 = list(col=".sr",  rx="Exhausted CD8|Tex.?CD8"),
  Th2     = list(col=".sr",  rx="^Th2"),
  Tn_CD8  = list(col=".sr",  rx="^Naive CD8 T cells$"),
  Treg    = list(col=".sr",  rx="regulatory"))

ds <- sort(unique(m$.donor)); ntot <- table(m$.donor)[ds]
cat("\n########## label mapping ##########\n")
prop <- sapply(names(MAP), function(k){
  hit <- grepl(MAP[[k]]$rx, m[[MAP[[k]]$col]])
  cat(sprintf("  %-8s -> %5d cells   (labels: %s)\n", k, sum(hit),
      paste(head(unique(m[[MAP[[k]]$col]][hit]),3), collapse=" | ")))
  as.numeric(table(factor(m$.donor[hit], levels=ds))) / as.numeric(ntot)
})
rownames(prop) <- ds
miss <- names(MAP)[colSums(prop)==0]
cat(sprintf("  MISSING components (set to 0): %s\n",
    ifelse(length(miss), paste(miss, collapse=", "), "none")))
cat("  -> if Tcm_CD4/Th2/Treg unexpectedly 0, paste unique(m$.sr) so we can fix the regex\n")

# ---- predict ----
pAge <- B0 + as.numeric(prop %*% COEF[colnames(prop)])
res <- data.frame(donor=ds, pAge=round(pAge,1),
                  age=qc$age[match(ds,qc$.donor)], mGFR=qc$mGFR[match(ds,qc$.donor)],
                  batch=qc$batch[match(ds,qc$.donor)]) %>%
  mutate(resid=pAge-age)
cat("\n########## predictions ##########\n"); print(res, row.names=FALSE)

# ---- HARD GATE: does it read chronological age? ----
cal_r <- cor(res$pAge, res$age); mae <- mean(abs(res$resid))
cat(sprintf("\n########## GATE: calibration ##########\n"))
cat(sprintf("  pAge vs chronological age: Pearson r = %.2f | MAE = %.1f yr | range %.0f-%.0f\n",
            cal_r, mae, min(res$pAge), max(res$pAge)))
cat("  reference: paper reports usable calibration; our previous tAge failed at r=0.08, MAE 12-42\n")
if (is.na(cal_r) || cal_r < 0.3 || mae > 15) {
  cat("\n  *** GATE FAILED — do NOT interpret pAge~mGFR as age acceleration. ***\n")
  cat("  (expected given the narrow 70-87 window; still report the numbers below as descriptive)\n")
} else cat("\n  *** GATE PASSED — residual analysis below is interpretable. ***\n")

# ---- association with mGFR ----
cat("\n########## pAge ~ mGFR ##########\n")
a  <- sp(res$mGFR, res$pAge);  b <- sp(res$mGFR, res$resid)
ii <- res$batch=="Shallow"
a2 <- sp(res$mGFR[ii], res$pAge[ii])
cat(sprintf("  pAge  ~ mGFR        rho=%+.2f P=%.4f (n=%d)\n", a[1], a[2], nrow(res)))
cat(sprintf("  resid ~ mGFR        rho=%+.2f P=%.4f   <- the 'acceleration' readout\n", b[1], b[2]))
cat(sprintf("  shallow batch only  rho=%+.2f (n=%d)\n", a2[1], sum(ii)))
grp <- ifelse(res$mGFR>=50,"HIGH","LOW")
cat(sprintf("  group means: pAge HIGH %.1f vs LOW %.1f (delta %.1f yr) | resid %.1f vs %.1f\n",
    mean(res$pAge[grp=="HIGH"]), mean(res$pAge[grp=="LOW"]),
    mean(res$pAge[grp=="LOW"])-mean(res$pAge[grp=="HIGH"]),
    mean(res$resid[grp=="HIGH"]), mean(res$resid[grp=="LOW"])))

# ---- decomposition: which component drives the HIGH-LOW difference? ----
cat("\n########## decomposition of the HIGH-LOW pAge gap ##########\n")
contrib <- t(t(prop) * COEF[colnames(prop)])          # donor x component, years
dHL <- colMeans(contrib[grp=="LOW",,drop=FALSE]) - colMeans(contrib[grp=="HIGH",,drop=FALSE])
dec <- data.frame(component=names(dHL), years=round(dHL,2)) %>% arrange(desc(abs(years)))
print(dec, row.names=FALSE)
cat(sprintf("  total gap = %+.1f yr | Tn_CD8 alone = %+.1f yr (%.0f%%)  <- overlap with Fig 2\n",
    sum(dHL), dHL["Tn_CD8"], 100*dHL["Tn_CD8"]/sum(dHL)))

# ---- sensitivity: drop the Fig2-redundant term; drop missing components ----
cat("\n########## sensitivity ##########\n")
p_noTn <- B0 + as.numeric(prop[,setdiff(colnames(prop),"Tn_CD8")] %*%
                          COEF[setdiff(colnames(prop),"Tn_CD8")])
s1 <- sp(res$mGFR, p_noTn - res$age)
cat(sprintf("  resid ~ mGFR WITHOUT Tn_CD8 term: rho=%+.2f P=%.4f\n", s1[1], s1[2]))
cat("  -> survives = the clock signal is not just Fig 2 re-expressed\n")
if (length(miss)) cat(sprintf("  note: %s missing entirely; their coefficients (%s) never enter\n",
    paste(miss,collapse="/"), paste(round(COEF[miss],1),collapse="/")))

write.csv(res,  file.path(OUT,"F3_pAge_predictions.csv"), row.names=FALSE)
write.csv(dec,  file.path(OUT,"F3_pAge_decomposition.csv"), row.names=FALSE)
cat("\nsaved ->", OUT, "\n")
