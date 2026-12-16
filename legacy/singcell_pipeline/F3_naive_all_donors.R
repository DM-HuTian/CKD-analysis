# ============================================================
# F3 — naive CD8 analysis with ALL donors, no cell-count exclusion
#
# Rationale: naive CD8 cell number is itself the phenotype (Fig 2), so any
# minimum-cell threshold preferentially drops the most affected donors —
# informative missingness. Excluding no one removes that bias, at the cost of
# noisier per-donor means for donors with few cells. Noise is random and can be
# modelled; selection bias cannot. We therefore keep every donor and report
# three estimators that handle unequal precision differently:
#
#   (1) unweighted donor-mean Spearman   — every donor counts equally
#   (2) cell-count-weighted correlation  — donors with more cells count more
#   (3) cell-level linear mixed model    — uses every cell, donor as random
#                                          intercept, no donor excluded
# Agreement across the three is the evidence; disagreement flags fragility.
# The old >=20-cell result is shown alongside for comparison only.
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
# weighted Pearson plus a weighted-least-squares P value
wcor <- function(x,y,w){
  ok <- complete.cases(x,y,w); x<-x[ok]; y<-y[ok]; w<-w[ok]
  mx <- sum(w*x)/sum(w); my <- sum(w*y)/sum(w)
  r  <- (sum(w*(x-mx)*(y-my))/sum(w)) /
        (sqrt(sum(w*(x-mx)^2)/sum(w)) * sqrt(sum(w*(y-my)^2)/sum(w)))
  p  <- tryCatch(summary(lm(y ~ x, weights=w))$coefficients[2,4], error=function(e) NA)
  c(r, p)
}

STRATA <- list(`naive CD8`  = m$.sr == "Naive CD8 T cells",
               `memory CD8` = grepl("CD8 T cells", m$.sr) & m$.sr != "Naive CD8 T cells",
               `pooled CD8` = grepl("CD8 T cells", m$.sr))

# ---- gene sets ----
AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
SETS <- list(`naive/stemness`=AGING_DN)
if (requireNamespace("msigdbr", quietly=TRUE)) {
  suppressPackageStartupMessages(library(msigdbr))
  re <- msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:REACTOME")
  ss <- unique(re$gene_symbol[re$gs_name=="REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP"])
  if (length(ss)) SETS[["SASP"]] <- ss
  cg <- msigdbr(species="Homo sapiens", collection="C2", subcollection="CGP")
  sm <- unique(cg$gene_symbol[cg$gs_name=="SAUL_SEN_MAYO"])
  if (length(sm)) SETS[["SenMayo"]] <- sm
}
for (i in seq_along(SETS)) {
  g <- intersect(SETS[[i]], rownames(obj)); if (length(g) < 5) next
  obj <- AddModuleScore(obj, features=list(g), name=paste0(".na", i), seed=1)
}
scn <- grep("^\\.na", colnames(obj@meta.data), value=TRUE)
names(scn) <- names(SETS)[seq_along(scn)]
cat("scored:", paste(names(scn), collapse=" | "), "\n")

# ============================================================
# 1. cell counts, every donor kept
# ============================================================
cat("\n########## 1. cells per donor, no exclusion ##########\n")
cnt_tab <- qc
for (nm in names(STRATA)) {
  idx <- which(STRATA[[nm]])
  cnt_tab[[nm]] <- sapply(cnt_tab$.donor, function(d) sum(m$.donor[idx] == d))
}
cnt_tab <- cnt_tab %>% dplyr::arrange(mGFR)
print(as.data.frame(cnt_tab), row.names=FALSE)
a <- sp(cnt_tab$mGFR, cnt_tab$`naive CD8`)
cat(sprintf("\n  naive CD8 count ~ mGFR: rho = %+.2f, P = %.4f\n", a[1], a[2]))
cat(sprintf("  donors with <20 naive CD8: %s\n",
    paste(sprintf("%s (mGFR %.0f, n=%d)", cnt_tab$.donor[cnt_tab$`naive CD8`<20],
                  cnt_tab$mGFR[cnt_tab$`naive CD8`<20],
                  cnt_tab$`naive CD8`[cnt_tab$`naive CD8`<20]), collapse=", ")))
cat("  -> these are kept in everything below\n")
write.csv(cnt_tab, file.path(path.expand(OUT),"F3_naive_cellcounts_all_donors.csv"), row.names=FALSE)

# ============================================================
# 2. three estimators, all donors
# ============================================================
cat("\n########## 2. three estimators, ALL donors kept ##########\n")
have_lmer <- requireNamespace("lme4", quietly=TRUE) && requireNamespace("lmerTest", quietly=TRUE)
if (have_lmer) suppressPackageStartupMessages({ library(lme4); library(lmerTest) })
res <- list()
for (sn in names(scn)) {
  v <- obj@meta.data[[scn[[sn]]]]
  cat(sprintf("\n-- %s --\n", sn))
  cat(sprintf("  %-11s %5s | %8s %8s | %8s %8s | %9s %8s | %8s\n",
              "stratum","n","rho_unw","P","r_wtd","P","lmm_beta","P","rho>=20"))
  for (st in names(STRATA)) {
    idx <- which(STRATA[[st]]); dd <- m$.donor[idx]
    dl  <- qc$.donor                                   # every donor, no filter
    nc  <- sapply(dl, function(d) sum(dd == d))
    s   <- sapply(dl, function(d) if (nc[match(d,dl)] > 0) mean(v[idx[dd==d]], na.rm=TRUE) else NA)
    mg  <- qc$mGFR[match(dl, qc$.donor)]
    u <- sp(mg, s)                                     # (1) unweighted
    w <- wcor(mg, s, nc)                               # (2) weighted by cell count
    lb <- lp <- NA                                     # (3) mixed model
    if (have_lmer) {
      d3 <- data.frame(y=v[idx], donor=dd)
      d3$mGFR <- qc$mGFR[match(d3$donor, qc$.donor)]
      d3 <- d3[complete.cases(d3), ]
      if (length(unique(d3$donor)) >= 6) {
        f <- try(lmerTest::lmer(y ~ scale(mGFR) + (1|donor), data=d3), silent=TRUE)
        if (!inherits(f,"try-error")) { co <- summary(f)$coefficients; lb <- co[2,1]; lp <- co[2,5] }
      }
    }
    keep20 <- nc >= 20
    o <- if (sum(keep20) >= 5) sp(mg[keep20], s[keep20])[1] else NA
    cat(sprintf("  %-11s %5d | %+8.2f %8.4f | %+8.2f %8.4f | %+9.4f %8.4f | %+8.2f\n",
                st, sum(!is.na(s)), u[1], u[2], w[1], w[2], lb, lp, o))
    res[[length(res)+1]] <- data.frame(set=sn, stratum=st, n_donors=sum(!is.na(s)),
      rho_unweighted=u[1], P_unweighted=u[2], r_weighted=w[1], P_weighted=w[2],
      lmm_beta=lb, lmm_P=lp, rho_thr20=o)
  }
}
r <- dplyr::bind_rows(res)
write.csv(r, file.path(path.expand(OUT),"F3_naive_all_donors_estimators.csv"), row.names=FALSE)

# ============================================================
# 3. leave-one-donor-out, all donors
# ============================================================
cat("\n########## 3. leave-one-donor-out (all donors) ##########\n")
for (sn in names(scn)) {
  v <- obj@meta.data[[scn[[sn]]]]
  for (st in names(STRATA)) {
    idx <- which(STRATA[[st]]); dd <- m$.donor[idx]
    dl <- qc$.donor
    s  <- sapply(dl, function(d) if (sum(dd==d)>0) mean(v[idx[dd==d]], na.rm=TRUE) else NA)
    mg <- qc$mGFR; ok <- !is.na(s)
    if (sum(ok) < 6) next
    full <- sp(mg[ok], s[ok])
    loo <- sapply(which(ok), function(i){ k <- ok; k[i] <- FALSE; sp(mg[k], s[k])[1] })
    cat(sprintf("  %-15s %-11s full %+.2f | LOO %+.2f .. %+.2f | same sign: %s\n",
                sn, st, full[1], min(loo), max(loo),
                ifelse(all(sign(loo)==sign(full[1])), "yes", "NO")))
  }
}

cat("\n########## how to read this ##########\n")
cat("  All three estimators agreeing in sign and roughly in magnitude means the\n")
cat("  result does not depend on how unequal precision is handled, and no donor\n")
cat("  was excluded, so there is no selection bias to argue about.\n")
cat("  The rho>=20 column is shown only to document what the old threshold did.\n")
cat("\nsaved ->", OUT, "\n")
