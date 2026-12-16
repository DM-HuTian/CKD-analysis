# ============================================================
# F2 FOUNDATION TEST — is "naive CD8 proportion ~ mGFR" real, or a depth artefact?
# naive CD8 labels come from SingleR, which relies on CCR7/SELL/TCF7 — genes that
# drop out at shallow depth. This must PASS before Figure 2 is drawn.
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident)
m$.grp   <- as.character(m$group)
m$.sr    <- as.character(m$singleR_label)
m$.srp   <- as.character(m$singleR_pruned)

# donor-level covariates + depth batch
qc <- m %>% group_by(.donor) %>%
  summarise(med_nFeat=median(nFeature_RNA), grp=first(.grp), mGFR=first(mGFR),
            age=first(age), .groups="drop")
set.seed(1); km <- kmeans(log10(qc$med_nFeat), 2, nstart=25)
qc$batch <- ifelse(km$cluster==which.max(km$centers), "Deep", "Shallow")

# proportions from a label column, three denominators
props <- function(col) {
  d <- data.frame(donor=m$.donor, lab=m[[col]]); d <- d[!is.na(d$lab), ]
  d %>% group_by(donor) %>%
    summarise(nAll=n(), nT=sum(grepl("T cells", lab)),
              nCD8=sum(grepl("CD8 T cells", lab)),
              nN8=sum(lab=="Naive CD8 T cells"),
              nN4=sum(lab=="Naive CD4 T cells"), .groups="drop") %>%
    mutate(pN8_all=nN8/nAll, pN8_T=nN8/nT, pN8_CD8=nN8/nCD8, pN4_T=nN4/nT)
}
P  <- props(".sr")   # singleR_label
Pp <- props(".srp")  # singleR_pruned
dat <- qc %>% left_join(P, by=c(".donor"="donor"))

cat("\n########## DONOR TABLE (singleR_label) ##########\n")
print(as.data.frame(dat %>% select(.donor, grp, mGFR, batch, med_nFeat,
                                   nT, nCD8, nN8, pN8_T, pN8_CD8)), digits=3)

sp <- function(x,y){ ct<-suppressWarnings(cor.test(x,y,method="spearman",exact=FALSE)); c(rho=unname(ct$estimate), P=ct$p.value) }

# ---- TEST 1 (killer): naive CD8 % ~ sequencing depth ----
cat("\n########## TEST 1  naive CD8 % ~ DEPTH  (rho ~ 0 = good) ##########\n")
for (v in c("pN8_all","pN8_T","pN8_CD8")) { r<-sp(dat$med_nFeat, dat[[v]]); cat(sprintf("  %-8s vs depth: rho=%+.3f  P=%.4f\n", v, r["rho"], r["P"])) }

# ---- TEST 2: naive CD8 % ~ mGFR, all 12 vs shallow-only ----
cat("\n########## TEST 2  naive CD8 % ~ mGFR ##########\n")
sh <- dat %>% filter(batch=="Shallow")
for (v in c("pN8_all","pN8_T","pN8_CD8")) {
  a<-sp(dat$mGFR, dat[[v]]); b<-sp(sh$mGFR, sh[[v]])
  cat(sprintf("  %-8s all12: rho=%+.3f P=%.4f | shallow(n=%d): rho=%+.3f P=%.4f\n",
              v, a["rho"], a["P"], nrow(sh), b["rho"], b["P"])) }

# ---- TEST 3: partial correlation naive% ~ mGFR | depth ----
cat("\n########## TEST 3  partial corr naive% ~ mGFR | depth ##########\n")
pcor <- function(x,y,z){ rxy<-cor(x,y,"pairwise","spearman"); rxz<-cor(x,z,"p","spearman"); ryz<-cor(y,z,"p","spearman")
  r<-(rxy-rxz*ryz)/sqrt((1-rxz^2)*(1-ryz^2)); n<-length(x); tt<-r*sqrt((n-3)/(1-r^2)); c(rho=r, P=2*pt(-abs(tt),n-3)) }
for (v in c("pN8_T","pN8_CD8")) { r<-pcor(dat$mGFR, dat[[v]], dat$med_nFeat); cat(sprintf("  %-8s naive%% ~ mGFR | depth: rho=%+.3f P=%.4f\n", v, r["rho"], r["P"])) }

# ---- TEST 4: singleR_label vs singleR_pruned (confidence filter) ----
cat("\n########## TEST 4  label vs pruned (should agree) ##########\n")
cmp <- P %>% select(donor, lab=pN8_T) %>% left_join(Pp %>% select(donor, prn=pN8_T), by="donor") %>%
  left_join(qc %>% select(.donor, mGFR), by=c("donor"=".donor"))
a<-sp(cmp$mGFR, cmp$lab); b<-sp(cmp$mGFR, cmp$prn)
cat(sprintf("  label : rho=%+.3f P=%.4f\n  pruned: rho=%+.3f P=%.4f\n", a["rho"],a["P"], b["rho"],b["P"]))

# ---- TEST 5 (specificity): naive CD4 should NOT track mGFR (and not depth) ----
cat("\n########## TEST 5  specificity: naive CD4 ##########\n")
c4<-sp(dat$mGFR, dat$pN4_T); c4d<-sp(dat$med_nFeat, dat$pN4_T)
cat(sprintf("  naive CD4/T ~ mGFR : rho=%+.3f P=%.4f\n", c4["rho"], c4["P"]))
cat(sprintf("  naive CD4/T ~ depth: rho=%+.3f P=%.4f\n", c4d["rho"], c4d["P"]))

write.csv(dat, file.path(OUT, "F2_foundation_donor_table.csv"), row.names=FALSE)
cat("\n########## VERDICT GUIDE ##########\n")
cat("PASS if: TEST1 rho near 0 (not sig);  TEST2 shallow still positive & sig-ish;\n")
cat("         TEST3 partial still positive; TEST4 label≈pruned; TEST5 CD4 ns.\n")
cat("FAIL if: TEST1 rho>0.6 & sig  -> naive CD8 is a depth readout, Fig 2 claim must change.\n")
cat("saved:", file.path(OUT,"F2_foundation_donor_table.csv"), "\n")
