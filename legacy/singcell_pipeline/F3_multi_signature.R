# ============================================================
# F3 — CONVERGENCE across independent published aging gene sets
# Claim under test: uremic immune aging is SELECTIVE — it engages the
# naive/stemness-loss arm but not the effector/cytotoxic arm.
# One signature (Aging Atlas) is not enough; test whether independently
# curated aging/senescence sets show the SAME asymmetry in CD8.
#
# All gene sets are pulled programmatically from MSigDB (reproducible,
# no hand-picked lists) plus the Aging Atlas arms already used in F3.
# Donor-level, well-expressed genes only, all-12 vs shallow batch.
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(dplyr); library(Matrix)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"),
               error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), med=stats::median(nFeature_RNA), .groups="drop")
stopifnot(nrow(qc) == length(unique(m$.donor)))
set.seed(1); km <- kmeans(log10(qc$med),2,25)
qc$batch <- ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
fmtP <- function(p) ifelse(p<1e-4, sprintf("%.0e",p), sprintf("%.4f",p))

cd8 <- rownames(m)[grepl("CD8 T cells", m$.sr)]; don8 <- m$.donor[match(cd8, rownames(m))]
ds <- sort(unique(don8)); ds <- ds[sapply(ds,function(d) sum(don8==d)>=30)]
mg <- qc$mGFR[match(ds,qc$.donor)]; ish <- ds %in% shallow
pbulk <- function(g) sapply(ds, function(d) mean(ex[g, cd8[don8==d]]))
cat(sprintf("CD8 donors: %d (shallow %d)\n", length(ds), sum(ish)))

# ---- reference arms already used in F3 (Aging Atlas, Ma 2020) ----
SETS <- list(
  `AgingAtlas: declines with age` = c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2",
                                      "MAL","BACH2","FOXP1","BCL11B","SATB1","TXK","NOSIP"),
  `AgingAtlas: rises with age`    = c("CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1",
                                      "EOMES","TBX21","S100A4","GNLY","CTSW","CST7")
)

# ---- add independent MSigDB sets, pulled programmatically ----
if (requireNamespace("msigdbr", quietly=TRUE)) {
  library(msigdbr)
  grab <- function(coll, subcoll=NULL, pattern) {
    df <- if (is.null(subcoll)) msigdbr(species="Homo sapiens", collection=coll)
          else msigdbr(species="Homo sapiens", collection=coll, subcollection=subcoll)
    nm <- grep(pattern, unique(df$gs_name), value=TRUE, ignore.case=TRUE)
    setNames(lapply(nm, function(x) unique(df$gene_symbol[df$gs_name==x])), nm)
  }
  add <- c(
    grab("H", NULL, "SENESCENCE|INFLAMMATORY_RESPONSE|WNT_BETA_CATENIN"),
    grab("C5", "GO:BP", "^GOBP_(CELL_AGING|AGING|REPLICATIVE_SENESCENCE|CELLULAR_SENESCENCE|T_CELL_DIFFERENTIATION|STEM_CELL_MAINTENANCE)$"),
    grab("C2", "CP:REACTOME", "^REACTOME_(CELLULAR_SENESCENCE|SENESCENCE_ASSOCIATED_SECRETORY|TCF_DEPENDENT_SIGNALING)")
  )
  add <- add[sapply(add, length) >= 8]
  SETS <- c(SETS, add)
  cat(sprintf("gene sets loaded: %d (2 Aging Atlas arms + %d MSigDB)\n", length(SETS), length(add)))
} else cat("msigdbr not installed -> only Aging Atlas arms.\n  install.packages('msigdbr')\n")

# ---- test each set: coordination of per-gene rho vs mGFR ----
test_set <- function(genes, tag) {
  g <- intersect(genes, rownames(ex))
  g <- g[Matrix::rowMeans(ex[g,,drop=FALSE]) >= 0.1]          # well-expressed only
  if (length(g) < 6) return(NULL)
  r  <- sapply(g, function(gg) sp(mg, pbulk(gg))[1])
  rs <- sapply(g, function(gg) sp(mg[ish], pbulk(gg)[ish])[1])
  pos <- sum(r > 0, na.rm=TRUE); n <- sum(!is.na(r))
  data.frame(set=tag, n_genes=n, mean_rho=round(mean(r, na.rm=TRUE),3),
             pos=pos, neg=n-pos,
             sign_P=binom.test(max(pos,n-pos), n, .5)$p.value,
             concordant=sum(sign(r)==sign(rs), na.rm=TRUE),
             mean_rho_shallow=round(mean(rs, na.rm=TRUE),3))
}
cat("\n########## coordination of each aging set with mGFR in CD8 ##########\n")
cat("(mean_rho > 0 = set is HIGHER when kidney is better = LOST as kidney declines)\n\n")
res <- lapply(names(SETS), function(nm) test_set(SETS[[nm]], nm)) %>%
  dplyr::bind_rows() %>% arrange(desc(mean_rho))
res$sign_P_fmt <- fmtP(res$sign_P)
print(res %>% select(set, n_genes, mean_rho, pos, neg, sign_P_fmt, concordant, mean_rho_shallow),
      row.names=FALSE)
write.csv(res, file.path(OUT,"F3_multi_signature.csv"), row.names=FALSE)

# ---- the key readout: naive/stemness-type sets vs effector/senescence-type sets ----
cat("\n########## ASYMMETRY READOUT ##########\n")
stemlike <- grepl("declines with age|STEM_CELL_MAINTENANCE|TCF_DEPENDENT|WNT_BETA_CATENIN|T_CELL_DIFFERENTIATION",
                  res$set, ignore.case=TRUE)
efflike  <- grepl("rises with age|SENESCENCE|INFLAMMATORY_RESPONSE|SECRETORY",
                  res$set, ignore.case=TRUE)
cat(sprintf("  naive/stemness-type sets  (n=%d): mean rho = %+.3f | %d/%d with sign P<0.05\n",
    sum(stemlike), mean(res$mean_rho[stemlike]), sum(res$sign_P[stemlike]<0.05), sum(stemlike)))
cat(sprintf("  senescence/effector sets  (n=%d): mean rho = %+.3f | %d/%d with sign P<0.05\n",
    sum(efflike), mean(res$mean_rho[efflike]), sum(res$sign_P[efflike]<0.05), sum(efflike)))
if (sum(stemlike)>=2 && sum(efflike)>=2) {
  w <- wilcox.test(res$mean_rho[stemlike], res$mean_rho[efflike])
  cat(sprintf("  between-class Wilcoxon P = %s\n", fmtP(w$p.value)))
}
cat("\n  SUPPORTED if stemness-type sets are coordinately positive AND\n")
cat("  senescence/effector sets are not -> aging phenocopy is SELECTIVE, not global.\n")

# ---- same test in the four control compartments (specificity of the asymmetry) ----
cat("\n########## is the asymmetry CD8-specific? ##########\n")
POPS <- list(`CD4 T`=grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular",m$.sr),
             `Monocytes`=m$.sr %in% c("Classical monocytes","Non-classical monocytes") |
                         grepl("monocyte", m$.sr, ignore.case=TRUE),
             `NK cells`=grepl("killer",m$.sr), `B cells`=grepl("B cells|Plasmablast",m$.sr))
for (nm in names(POPS)) {
  cells <- rownames(m)[POPS[[nm]]]; dd <- m$.donor[match(cells, rownames(m))]
  dl <- sort(unique(dd)); dl <- dl[sapply(dl,function(d) sum(dd==d)>=30)]
  if (length(dl) < 7) { cat(sprintf("  %-11s too few donors\n", nm)); next }
  pb <- function(g) sapply(dl, function(d) mean(ex[g, cells[dd==d]]))
  mgx <- qc$mGFR[match(dl,qc$.donor)]
  gd <- intersect(SETS[[1]], rownames(ex)); gd <- gd[Matrix::rowMeans(ex[gd,,drop=FALSE])>=0.1]
  gu <- intersect(SETS[[2]], rownames(ex)); gu <- gu[Matrix::rowMeans(ex[gu,,drop=FALSE])>=0.1]
  rd <- sapply(gd, function(g) sp(mgx, pb(g))[1]); ru <- sapply(gu, function(g) sp(mgx, pb(g))[1])
  cat(sprintf("  %-11s down-arm mean rho=%+.2f (%d/%d pos) | up-arm %+.2f (%d/%d pos)\n",
      nm, mean(rd,na.rm=TRUE), sum(rd>0,na.rm=TRUE), length(gd),
      mean(ru,na.rm=TRUE), sum(ru>0,na.rm=TRUE), length(gu)))
}
cat("\n  -> if only CD8 shows the split, the SELECTIVE phenocopy is CD8-specific.\n")
cat("\nsaved ->", OUT, "\n")
