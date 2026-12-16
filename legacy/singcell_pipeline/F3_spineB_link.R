# ============================================================
# Spine B test — is monocyte aging LINKED to naive CD8 loss beyond shared mGFR?
# Also completes the monocyte foundation check (depth robustness, n=11, CD8T gap).
# Self-contained. Paste whole file into R.
# KEY TEST: partial correlation (mono age ~ naive CD8 | mGFR).
#   survives  -> coupling beyond kidney axis (Spine B)
#   vanishes  -> parallel readouts of mGFR    (Spine A)
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
SCIMMU_CSV <- "~/brain/HIAC_v2_output/02_clock/F3_scImmuAging_age_acceleration.csv"

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)

# ---- donor-level covariates + naive CD8 ----
qc <- m %>% group_by(.donor) %>%
  summarise(mGFR=first(mGFR), age=first(age), med_nFeat=median(nFeature_RNA), .groups="drop")
n8 <- data.frame(donor=m$.donor, lab=m$.sr) %>% filter(!is.na(lab)) %>% group_by(donor) %>%
  summarise(nT=sum(grepl("T cells",lab)), nCD8=sum(grepl("CD8 T cells",lab)),
            nN8=sum(lab=="Naive CD8 T cells"), .groups="drop") %>%
  mutate(pN8_CD8=nN8/nCD8, pN8_T=nN8/nT)

# ---- monocyte age acceleration (scImmuAging) ----
sa <- read.csv(path.expand(SCIMMU_CSV), check.names=FALSE); sa$lineage <- as.character(sa$lineage)
cat("== lineages in scImmuAging ==\n"); print(sort(unique(sa$lineage)))
cat("== MONO donors present (n, and who is missing) ==\n")
mono_donors <- sort(sa$sample[sa$lineage=="MONO"]); print(mono_donors)
cat("missing from MONO:", setdiff(sort(unique(sa$sample)), mono_donors), "\n")
cat("== CD8T present? ==", ("CD8T" %in% sa$lineage), "\n\n")

mono <- sa %>% filter(lineage=="MONO") %>%
  select(donor=sample, mono_ageaccel=age_accel_resid) %>%
  left_join(qc, by=c("donor"=".donor")) %>% left_join(n8, by="donor")

sp  <- function(x,y){ ct<-suppressWarnings(cor.test(x,y,method="spearman",exact=FALSE)); sprintf("rho=%+.3f P=%.4f (n=%d)", ct$estimate, ct$p.value, sum(!is.na(x)&!is.na(y))) }
pcor<- function(x,y,z){ ok<-complete.cases(x,y,z); x<-x[ok];y<-y[ok];z<-z[ok]
  rxy<-cor(x,y,method="s"); rxz<-cor(x,z,method="s"); ryz<-cor(y,z,method="s")
  r<-(rxy-rxz*ryz)/sqrt((1-rxz^2)*(1-ryz^2)); n<-length(x); tt<-r*sqrt((n-3)/(1-r^2))
  sprintf("rho=%+.3f P=%.4f (n=%d)", r, 2*pt(-abs(tt),n-3), n) }

# ============================================================
# PART 1 — monocyte foundation check (depth robustness)
# ============================================================
cat("########## MONOCYTE FOUNDATION CHECK ##########\n")
cat("mono age accel ~ DEPTH  (want ~0):        ", sp(mono$med_nFeat, mono$mono_ageaccel), "\n")
sh <- mono %>% filter(med_nFeat < 1500)
cat("mono age accel ~ mGFR, shallow only:      ", sp(sh$mGFR, sh$mono_ageaccel), "\n")
cat("mono age accel ~ mGFR, partial | depth:   ", pcor(mono$mGFR, mono$mono_ageaccel, mono$med_nFeat), "\n\n")

# ============================================================
# PART 2 — SPINE B: monocyte aging <-> naive CD8, controlling mGFR
# ============================================================
cat("########## SPINE B LINK TEST ##########\n")
cat("-- raw association (expected negative: older mono <-> fewer naive CD8) --\n")
cat("  mono age accel ~ naiveCD8/CD8 :         ", sp(mono$mono_ageaccel, mono$pN8_CD8), "\n")
cat("  mono age accel ~ naiveCD8/T   :         ", sp(mono$mono_ageaccel, mono$pN8_T), "\n\n")

cat("-- KEY TEST: controlling mGFR (survives=Spine B, vanishes=Spine A) --\n")
cat("  mono~naiveCD8/CD8 | mGFR :              ", pcor(mono$mono_ageaccel, mono$pN8_CD8, mono$mGFR), "\n")
cat("  mono~naiveCD8/T   | mGFR :              ", pcor(mono$mono_ageaccel, mono$pN8_T,   mono$mGFR), "\n\n")

cat("-- also controlling age --\n")
cat("  mono~naiveCD8/CD8 | age  :              ", pcor(mono$mono_ageaccel, mono$pN8_CD8, mono$age), "\n\n")

cat("########## VERDICT GUIDE ##########\n")
cat("Foundation: mono~depth near 0 AND shallow-only still negative AND partial|depth negative -> monocyte finding holds.\n")
cat("Spine B   : raw negative AND partial|mGFR still clearly negative & sig-ish -> LINK beyond kidney (Spine B).\n")
cat("            raw negative BUT partial|mGFR ~0/ns -> parallel readouts of mGFR (Spine A, not a direct link).\n")

OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
write.csv(mono, file.path(OUT,"F3_spineB_donor_table.csv"), row.names=FALSE)
cat("\nsaved:", file.path(OUT,"F3_spineB_donor_table.csv"), "\n")
