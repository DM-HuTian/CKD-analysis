# ============================================================
# F3 diagnostic — why n=8 for naive CD8 clock? is rho=-0.83 stable & real?
# 1) naive CD8 cells per donor (who got dropped, at what mGFR)
# 2) does naive CD8 transcriptomic age track ACTUAL age? (if not, rho~mGFR suspect)
# 3) leave-one-out rho for Tx_age ~ mGFR
# Self-contained. Needs res (from F3_rerun_clock.R) OR reads its csv. Paste whole file.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
RERUN_CSV  <- "~/brain/HIAC_v2_output/REBUILD/F3/F3_rerun_scImmuAging_per_ct.csv"
if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)

# ---- 1) naive CD8 cell counts per donor ----
cat("\n########## 1) naive CD8 cells per donor (threshold was >=20) ##########\n")
cnt <- m %>% filter(.sr=="Naive CD8 T cells") %>% count(.donor, name="n_naiveCD8")
alld <- m %>% distinct(.donor, mGFR, age, group) %>% left_join(cnt, by=".donor") %>%
  mutate(n_naiveCD8=ifelse(is.na(n_naiveCD8),0,n_naiveCD8),
         used=ifelse(n_naiveCD8>=20,"USED","dropped")) %>% arrange(mGFR)
print(as.data.frame(alld), row.names=FALSE)
cat("\n dropped donors (n<20 naive CD8):\n")
print(alld %>% filter(used=="dropped") %>% select(.donor, mGFR, n_naiveCD8) %>% as.data.frame(), row.names=FALSE)
cat(sprintf("\n mGFR of USED (n=%d): %s\n", sum(alld$used=="USED"),
            paste(round(sort(alld$mGFR[alld$used=="USED"]),1), collapse=", ")))
cat(sprintf(" mGFR of DROPPED: %s  <-- are the dropped ones at the low-mGFR end?\n",
            paste(round(sort(alld$mGFR[alld$used=="dropped"]),1), collapse=", ")))

# ---- 2 & 3) load clock predictions for naive CD8 ----
res <- read.csv(RERUN_CSV)
n8 <- res %>% filter(model_ct=="Tn_CD8") %>% arrange(mGFR)
cat("\n########## 2) naive CD8 Tx_age vs ACTUAL age (does the clock even track age?) ##########\n")
print(n8 %>% select(donor, mGFR, age, Tx_age, n_cells) %>% mutate(Tx_age=round(Tx_age,1)), row.names=FALSE)
r_age <- suppressWarnings(cor.test(n8$age, n8$Tx_age, method="spearman", exact=FALSE))
cat(sprintf("\n Tx_age ~ actual age: rho=%+.2f, P=%.3f   MAE=%.1f yr\n",
            r_age$estimate, r_age$p.value, mean(abs(n8$Tx_age-n8$age))))
cat(" -> if rho with actual age is ~0/negative, the clock is NOT reading age here;\n")
cat("    then Tx_age~mGFR reflects some mGFR-linked gene shift mislabelled as 'age'.\n")

# ---- 3) LOO for Tx_age ~ mGFR ----
cat("\n########## 3) leave-one-out rho (Tx_age ~ mGFR) ##########\n")
full <- suppressWarnings(cor(n8$mGFR, n8$Tx_age, method="spearman"))
loo <- sapply(1:nrow(n8), function(i) suppressWarnings(cor(n8$mGFR[-i], n8$Tx_age[-i], method="spearman")))
names(loo) <- n8$donor
cat(sprintf(" full rho = %+.2f (n=%d)\n", full, nrow(n8)))
cat(" LOO (drop each donor):\n"); print(round(sort(loo),2))
cat(sprintf(" LOO range: %+.2f to %+.2f\n", min(loo), max(loo)))
cat(" -> if any single drop collapses rho toward 0, the result rests on that donor.\n")
