# ============================================================
# scImmuAging RERUN — correct application of the clock's NATIVE cell-type models
# Previous run aggregated to 5 lineages + gave garbage ages (MONO MAE=42yr).
# Here: apply each fine model to its matching cell type, linear predictor from
# the coefficient table (Tx_age = intercept + sum(coef * mean log-norm expr)).
# FIRST diagnostic = are predicted ages plausible? Then age-tracking, then mGFR.
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr); library(Matrix) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
COEF_CSV   <- "~/brain/tAge_coefficients_TableS3.csv"   # <-- set to coefficient table path on server
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)

# log-normalized expression (ensure it exists)
DefaultAssay(obj) <- "RNA"
expr <- tryCatch(GetAssayData(obj, assay="RNA", layer="data"),
                 error=function(e) GetAssayData(obj, assay="RNA", slot="data"))
if (max(expr[,1]) > 50) { cat("[norm] data layer looks like counts; running NormalizeData\n")
  obj <- NormalizeData(obj, verbose=FALSE)
  expr <- GetAssayData(obj, assay="RNA", layer="data") }

# ---- map scImmuAging model cell types -> our singleR labels ----
MAP <- list(
  Tn_CD8   = "Naive CD8 T cells",         Tn_CD4  = "Naive CD4 T cells",
  Tcm_CD8  = "Central memory CD8 T cells", Tem     = "Effector memory CD8 T cells",
  CTL      = "Terminal effector CD8 T cells",
  Treg     = "T regulatory cells",         Th1     = "Th1 cells",
  Th17     = "Th17 cells",                 Th2     = "Th2 cells",
  cMC      = "Classical monocytes",        nMC     = "Non classical monocytes",
  cDC      = "Myeloid dendritic cells",    pDC     = "Plasmacytoid dendritic cells",
  NK1      = "Natural killer cells",       NK2     = "Natural killer cells",
  Bn       = "Naive B cells",              Bm      = "Non-switched memory B cells",
  Pla      = "Plasmablasts",               γδT     = c("Vd2 gd T cells","Non-Vd2 gd T cells"),
  HSPC     = "Progenitor cells")
LINEAGE <- c(Tn_CD8="CD8T", Tcm_CD8="CD8T", Tem="CD8T", CTL="CD8T",
             Tn_CD4="CD4T", Treg="CD4T", Th1="CD4T", Th17="CD4T", Th2="CD4T",
             cMC="MONO", nMC="MONO", cDC="DC", pDC="DC", NK1="NK", NK2="NK",
             Bn="B", Bm="B", Pla="B", γδT="gdT", HSPC="HSPC")

# ---- coefficients ----
co <- read.csv(COEF_CSV, check.names=FALSE)  # celltype, feature, coefficient
donors <- sort(unique(m$.donor))
donor_age  <- sapply(donors, function(d) m$age[m$.donor==d][1])
donor_mgfr <- sapply(donors, function(d) m$mGFR[m$.donor==d][1])

# ---- linear predictor: Tx_age = intercept + sum(coef * pb_expr) ----
predict_ct <- function(model_ct, our_labels) {
  cf <- co[co$celltype==model_ct, ]
  b0 <- cf$coefficient[cf$feature=="(Intercept)"]
  cf <- cf[cf$feature!="(Intercept)", ]
  genes <- intersect(cf$feature, rownames(expr))
  if (length(genes) < 50) return(NULL)
  wv <- setNames(cf$coefficient[match(genes, cf$feature)], genes)
  cells <- rownames(m)[m$.sr %in% our_labels]
  out <- lapply(donors, function(d) {
    ci <- cells[m$.donor[match(cells, rownames(m))]==d]
    if (length(ci) < 20) return(c(Tx=NA, n=length(ci)))
    pb <- Matrix::rowMeans(expr[genes, ci, drop=FALSE])
    c(Tx = as.numeric(b0 + sum(wv * pb)), n = length(ci))
  })
  data.frame(model_ct=model_ct, lineage=LINEAGE[model_ct], donor=donors,
             Tx_age=sapply(out,`[`,1), n_cells=sapply(out,`[`,2),
             age=donor_age, mGFR=donor_mgfr, n_genes=length(genes),
             row.names=NULL)
}
res <- bind_rows(lapply(names(MAP), function(k) predict_ct(k, MAP[[k]])))
res <- res[!is.na(res$Tx_age), ]
write.csv(res, file.path(OUT,"F3_rerun_scImmuAging_per_ct.csv"), row.names=FALSE)

sp <- function(x,y){ ok<-!is.na(x)&!is.na(y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }

# ============================================================
# DIAGNOSTIC 1 — are predicted ages plausible? (actual age 70-87)
# ============================================================
cat("\n########## DIAGNOSTIC 1: predicted-age plausibility ##########\n")
cat("actual age range: 70-87\n")
cat(sprintf("%-28s %8s %8s %8s %6s\n","cell type (model)","median","MAE","cor~age","n"))
diag <- res %>% group_by(model_ct) %>%
  summarise(med=median(Tx_age), MAE=mean(abs(Tx_age-age)),
            cor_age=sp(age,Tx_age)[1], n=n(), .groups="drop") %>% arrange(MAE)
for (i in 1:nrow(diag)) cat(sprintf("%-28s %8.1f %8.1f %8.2f %6d\n",
    diag$model_ct[i], diag$med[i], diag$MAE[i], diag$cor_age[i], diag$n[i]))
cat("\n-> trustworthy cell types: predicted ages in plausible range (~60-95) & MAE small.\n")
cat("   If MAE huge / ages implausible -> clock not applicable to that cell type here.\n")

# ============================================================
# DIAGNOSTIC 2 — Tx_age & age-acceleration ~ mGFR (fine level)
# ============================================================
cat("\n########## Tx_age ~ mGFR (FINE cell-type level) ##########\n")
fine <- res %>% group_by(model_ct) %>%
  summarise(rho_TxmGFR=sp(mGFR,Tx_age)[1], P=sp(mGFR,Tx_age)[2],
            # age acceleration = residual of Tx_age ~ age
            rho_accel=sp(mGFR, resid(lm(Tx_age~age)))[1] , n=n(), .groups="drop") %>%
  arrange(rho_TxmGFR)
print(as.data.frame(fine), digits=3)

# ============================================================
# LINEAGE level — cell-count-weighted mean Tx_age per lineage
# ============================================================
cat("\n########## Tx_age ~ mGFR (LINEAGE level, cell-weighted) ##########\n")
lin <- res %>% group_by(lineage, donor) %>%
  summarise(Tx=weighted.mean(Tx_age, n_cells), age=first(age), mGFR=first(mGFR), .groups="drop") %>%
  group_by(lineage) %>%
  summarise(rho_TxmGFR=sp(mGFR,Tx)[1], P=sp(mGFR,Tx)[2],
            cor_age=sp(age,Tx)[1], MAE=mean(abs(Tx-age)), n=n(), .groups="drop") %>%
  arrange(rho_TxmGFR)
print(as.data.frame(lin), digits=3)

cat("\nsaved:", file.path(OUT,"F3_rerun_scImmuAging_per_ct.csv"), "\n")
cat("\n>>> READ DIAGNOSTIC 1 FIRST: only trust cell types where predicted age is plausible. <<<\n")
