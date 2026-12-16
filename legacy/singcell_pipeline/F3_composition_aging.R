# ============================================================
# F3 diagnostic — compositional immune aging (naive down / memory-effector up) vs mGFR
# NO clock, NO gene scores. Donor-level cell-type proportions (robust to dropout).
# Tests the canonical definition of immune aging against measured GFR.
# all-12 vs shallow-batch control. Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr); library(tidyr) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)

qc <- m %>% group_by(.donor) %>% summarise(mGFR=first(mGFR), age=first(age), med=median(nFeature_RNA), .groups="drop")
set.seed(1); km<-kmeans(log10(qc$med),2,25); qc$batch<-ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
sp <- function(x,y){ ok<-!is.na(x)&!is.na(y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }

# ---- classify singleR fine labels into aging-relevant compartments ----
lab <- m$.sr
naive_lab <- c("Naive CD8 T cells","Naive CD4 T cells")
mem_eff_lab <- c("Central memory CD8 T cells","Effector memory CD8 T cells",
                 "Terminal effector CD8 T cells","Terminal effector CD4 T cells")
isT   <- grepl("T cells", lab)
isNv  <- lab %in% naive_lab
isME  <- lab %in% mem_eff_lab
isNv8 <- lab == "Naive CD8 T cells"
isTE8 <- lab == "Terminal effector CD8 T cells"

comp <- data.frame(donor=m$.donor, isT, isNv, isME, isNv8, isTE8) %>%
  group_by(donor) %>%
  summarise(nT=sum(isT), naive=sum(isNv), memeff=sum(isME),
            naive8=sum(isNv8), te8=sum(isTE8), .groups="drop") %>%
  mutate(p_naive   = naive/nT,          # naive fraction of T (down = aging)
         p_memeff  = memeff/nT,         # memory+effector fraction of T (up = aging)
         naive_me_ratio = naive/pmax(memeff,1),   # naive:memory ratio (down = aging)
         p_naive8  = naive8/nT,
         p_te8     = te8/nT) %>%
  left_join(qc, by=c("donor"=".donor"))

cat("\n########## per-donor T-cell composition ##########\n")
print(comp %>% arrange(mGFR) %>%
      select(donor, mGFR, batch, nT, p_naive, p_memeff, naive_me_ratio) %>%
      mutate(across(where(is.numeric), ~round(.,3))) %>% as.data.frame(), row.names=FALSE)

# ---- correlations: aging-composition metrics vs mGFR, all-12 vs shallow ----
metrics <- c(
  "naive fraction of T (expect + : low GFR -> fewer naive)"      = "p_naive",
  "memory+effector fraction of T (expect - : low GFR -> more)"   = "p_memeff",
  "naive:memory ratio (expect + : low GFR -> lower ratio)"       = "naive_me_ratio",
  "naive CD8 fraction of T (expect +)"                           = "p_naive8",
  "terminal-effector CD8 fraction (expect -)"                    = "p_te8")
cat("\n########## composition ~ mGFR : ALL-12 vs SHALLOW ##########\n")
res <- lapply(names(metrics), function(nm){
  v <- metrics[[nm]]; ish <- comp$donor %in% shallow
  a <- sp(comp$mGFR, comp[[v]]); b <- sp(comp$mGFR[ish], comp[[v]][ish])
  data.frame(metric=nm, rho_all=round(a[1],2), P_all=round(a[2],3),
             rho_shallow=round(b[1],2), P_shallow=round(b[2],3))
}) %>% bind_rows()
print(res, row.names=FALSE)

# ---- also: does the naive:memory shift survive controlling age & depth? ----
pcor <- function(x,y,z){ ok<-complete.cases(x,y,z); x<-x[ok];y<-y[ok];z<-z[ok]
  rxy<-cor(x,y,m="s"); rxz<-cor(x,z,m="s"); ryz<-cor(y,z,m="s"); (rxy-rxz*ryz)/sqrt((1-rxz^2)*(1-ryz^2)) }
cat("\n########## naive:memory ratio ~ mGFR, partial correlations ##########\n")
cat(sprintf("  raw            rho = %+.2f\n", sp(comp$mGFR, comp$naive_me_ratio)[1]))
cat(sprintf("  | age          rho = %+.2f\n", pcor(comp$mGFR, comp$naive_me_ratio, comp$age)))
cat(sprintf("  | depth        rho = %+.2f\n", pcor(comp$mGFR, comp$naive_me_ratio, comp$med)))

cat("\n>>> If naive metrics are POSITIVE and mem/eff NEGATIVE, and hold in shallow,\n")
cat(">>> then 'worse kidney = more aged immune composition' is supported (batch-robust).\n")
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
write.csv(comp, file.path(OUT,"F3_composition_aging.csv"), row.names=FALSE)
write.csv(res, file.path(OUT,"F3_composition_aging_stats.csv"), row.names=FALSE)
cat("saved ->", OUT, "\n")
