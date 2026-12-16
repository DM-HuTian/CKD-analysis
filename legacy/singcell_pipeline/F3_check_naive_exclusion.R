# ============================================================
# F3 CHECK — who gets excluded from the naive CD8 analysis, and does it matter?
#
# Naive CD8 cell number is itself the phenotype under study (Fig 2). A minimum
# cell-count threshold therefore risks excluding exactly the most affected
# donors: informative missingness, not random missingness. The naive CD8 clock
# analysis died of this earlier (graveyard #7), so it must be checked before
# any naive-CD8 result enters the figure.
#
#   1. per-donor naive CD8 counts against mGFR — who is dropped at each threshold
#   2. is the drop correlated with mGFR?
#   3. how the estimate moves as the threshold is relaxed
#   4. leave-one-donor-out at the chosen threshold
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr); library(Matrix) })
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)
DefaultAssay(obj) <- "RNA"
qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), .groups="drop")
qc$grp <- ifelse(qc$mGFR>=50,"HIGH","LOW")
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<4) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }

nv  <- which(m$.sr == "Naive CD8 T cells")
cd8 <- which(grepl("CD8 T cells", m$.sr))
tab <- qc %>% dplyr::rowwise() %>%
  dplyr::mutate(n_naive = sum(m$.donor[nv]  == .donor),
                n_cd8   = sum(m$.donor[cd8] == .donor)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(pct_naive = round(100*n_naive/pmax(n_cd8,1),1)) %>%
  dplyr::arrange(mGFR)

cat("\n########## 1. per-donor naive CD8 counts (sorted by mGFR) ##########\n")
print(as.data.frame(tab), row.names=FALSE)
for (thr in c(10,20,30,50)) {
  keep <- tab$n_naive >= thr
  cat(sprintf("\n  threshold >=%2d cells: keeps %2d donors (HIGH %d, LOW %d)\n",
              thr, sum(keep), sum(keep & tab$grp=="HIGH"), sum(keep & tab$grp=="LOW")))
  cat(sprintf("     dropped: %s\n", paste(sprintf("%s(mGFR %.0f, n=%d)",
      tab$.donor[!keep], tab$mGFR[!keep], tab$n_naive[!keep]), collapse=", ")))
}

cat("\n########## 2. is exclusion related to mGFR? ##########\n")
a <- sp(tab$mGFR, tab$n_naive)
cat(sprintf("  naive CD8 count ~ mGFR : rho = %+.2f, P = %.4f\n", a[1], a[2]))
b <- sp(tab$mGFR, tab$pct_naive)
cat(sprintf("  naive CD8 %% of CD8 ~ mGFR: rho = %+.2f, P = %.4f   <- this is the Fig 2 result\n", b[1], b[2]))
cat("  -> if positive, low-mGFR donors have fewer naive cells and are preferentially\n")
cat("     dropped by any cell-count threshold: informative, not random, missingness\n")
dropped20 <- tab$mGFR[tab$n_naive < 20]
if (length(dropped20))
  cat(sprintf("  mGFR of donors dropped at >=20: %s (cohort median %.1f)\n",
              paste(sprintf("%.0f", dropped20), collapse=", "), median(tab$mGFR)))

# ============================================================
# 3. how does the naive-CD8 estimate move with the threshold?
# ============================================================
cat("\n########## 3. threshold sensitivity of the naive CD8 estimate ##########\n")
AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
SETS <- list(`naive/stemness`=AGING_DN)
if (requireNamespace("msigdbr", quietly=TRUE)) {
  suppressPackageStartupMessages(library(msigdbr))
  re <- msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:REACTOME")
  ss <- unique(re$gene_symbol[re$gs_name=="REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP"])
  if (length(ss)) SETS[["SASP"]] <- ss
}
for (i in seq_along(SETS)) {
  g <- intersect(SETS[[i]], rownames(obj)); if (length(g) < 5) next
  obj <- AddModuleScore(obj, features=list(g), name=paste0(".nv", i), seed=1)
}
scn <- grep("^\\.nv", colnames(obj@meta.data), value=TRUE)
names(scn) <- names(SETS)[seq_along(scn)]

cat(sprintf("  %-15s %6s %6s %9s %8s %14s\n","set","thr","n_don","rho","P","mGFR range"))
sens <- list()
for (sn in names(scn)) {
  v <- obj@meta.data[[scn[[sn]]]]
  for (thr in c(5,10,15,20,30)) {
    dl <- tab$.donor[tab$n_naive >= thr]
    if (length(dl) < 5) next
    s  <- sapply(dl, function(d) mean(v[nv[m$.donor[nv]==d]], na.rm=TRUE))
    mg <- qc$mGFR[match(dl, qc$.donor)]
    r  <- sp(mg, s)
    cat(sprintf("  %-15s %6d %6d %+9.2f %8.4f %6.0f - %-6.0f\n",
                sn, thr, length(dl), r[1], r[2], min(mg), max(mg)))
    sens[[length(sens)+1]] <- data.frame(set=sn, thr=thr, n=length(dl),
      rho=as.numeric(r[1]), P=as.numeric(r[2]), mgfr_min=min(mg), mgfr_max=max(mg))
  }
  cat("\n")
}
write.csv(dplyr::bind_rows(sens), file.path(path.expand(OUT),"CHECK_naive_threshold_sensitivity.csv"), row.names=FALSE)
cat("  -> a stable rho across thresholds argues the estimate is not an artefact of\n")
cat("     the cut-off; a rho that appears only at strict thresholds is a warning\n")

# ============================================================
# 4. leave-one-donor-out at the threshold used in the figure
# ============================================================
cat("\n########## 4. leave-one-donor-out at >=20 cells ##########\n")
for (sn in names(scn)) {
  v <- obj@meta.data[[scn[[sn]]]]
  dl <- tab$.donor[tab$n_naive >= 20]
  s  <- sapply(dl, function(d) mean(v[nv[m$.donor[nv]==d]], na.rm=TRUE))
  mg <- qc$mGFR[match(dl, qc$.donor)]
  full <- sp(mg, s)
  loo <- sapply(seq_along(dl), function(i) sp(mg[-i], s[-i])[1])
  cat(sprintf("  %-15s full rho = %+.2f | LOO range %+.2f to %+.2f | all same sign: %s\n",
              sn, full[1], min(loo), max(loo), ifelse(all(sign(loo)==sign(full[1])),"yes","NO")))
}
cat("\n########## verdict ##########\n")
cat("  usable if: exclusion is NOT strongly related to mGFR, rho is stable across\n")
cat("  thresholds, and LOO keeps the sign. Otherwise report naive CD8 as exploratory\n")
cat("  and keep the pooled CD8 analysis as the primary result.\n")
cat("\nsaved ->", OUT, "\n")
