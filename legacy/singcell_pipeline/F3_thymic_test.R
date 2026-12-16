# ============================================================
# F3 MECHANISM TEST — thymic output and homeostatic compensation
#
# Literature-grounded hypothesis (established in CKD/ESRD, never tested against
# measured GFR at single-cell resolution):
#   uraemia -> reduced thymic output -> fewer recent thymic emigrants (RTE)
#   -> peripheral homeostatic proliferation compensates
#   -> CD4 compensates better than CD8 -> CD8-specific naive loss
#
# Why this is worth doing: every marker is tested WITHIN a single naive
# compartment, so composition is held constant. This is the one design that
# can separate a cell-intrinsic effect from the compositional shift of Fig 2.
#
# H1 RTE markers fall with mGFR in naive CD8 AND naive CD4 (thymic output)
# H2 homeostatic/virtual-memory markers rise, more in CD4 than CD8 (compensation)
# FEASIBILITY GATE printed first: donor counts per subset drive everything.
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
  dplyr::summarise(mGFR=dplyr::first(mGFR), age=dplyr::first(age),
                   med=stats::median(nFeature_RNA), .groups="drop")
stopifnot(nrow(qc) == length(unique(m$.donor)))
set.seed(1); km <- kmeans(log10(qc$med),2,25)
qc$batch <- ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
fmtP <- function(p) ifelse(is.na(p),"NA", ifelse(p<1e-4, sprintf("%.0e",p), sprintf("%.3f",p)))

# marker panels
RTE  <- c("PECAM1","PTK7","CD38","SELL","CCR7","TCF7","LEF1","NOSIP","ACTN1")   # RTE / true naive
HOMEO<- c("FAS","IL2RB","CXCR3","KLRG1","EOMES","IL7R","KLF2","S1PR1")          # homeostatic / virtual memory
RTE_CORE   <- c("PECAM1","PTK7","CD38")     # the three specific RTE markers
HOMEO_CORE <- c("FAS","IL2RB","CXCR3")      # the three specific homeostatic markers

SUB <- list(`naive CD8`="Naive CD8 T cells", `naive CD4`="Naive CD4 T cells")

# ============================================================
# FEASIBILITY GATE — how many donors clear each cell-count threshold?
# ============================================================
cat("\n########## FEASIBILITY: donors per subset ##########\n")
cat(sprintf("  %-11s %8s %8s %8s | %8s %8s\n","subset",">=20c",">=30c",">=50c","shallow20","shallow30"))
for (nm in names(SUB)) {
  cells <- rownames(m)[m$.sr == SUB[[nm]]]
  if (!length(cells)) { cat(sprintf("  %-11s LABEL NOT FOUND\n", nm)); next }
  dd <- m$.donor[match(cells, rownames(m))]; tb <- table(dd)
  sh <- tb[names(tb) %in% shallow]
  cat(sprintf("  %-11s %8d %8d %8d | %8d %8d\n", nm,
      sum(tb>=20), sum(tb>=30), sum(tb>=50), sum(sh>=20), sum(sh>=30)))
}
cat("  labels present:", paste(grep("Naive", unique(m$.sr), value=TRUE), collapse=" | "), "\n")
cat("  -> if shallow20 < 6 for naive CD8, run all donors and report depth as a caveat\n")

# ============================================================
# main test — per marker, within each naive subset
# ============================================================
run_subset <- function(lab, tag, min_cells=20, use_shallow=FALSE) {
  cells <- rownames(m)[m$.sr == lab]
  if (!length(cells)) return(NULL)
  dd <- m$.donor[match(cells, rownames(m))]
  dl <- sort(unique(dd)); dl <- dl[sapply(dl, function(d) sum(dd==d) >= min_cells)]
  if (use_shallow) dl <- dl[dl %in% shallow]
  if (length(dl) < 6) { cat(sprintf("\n-- %s (%s): only %d donors, skipped\n",
                                    tag, ifelse(use_shallow,"shallow","all"), length(dl))); return(NULL) }
  mgx <- qc$mGFR[match(dl, qc$.donor)]
  pb  <- function(g) sapply(dl, function(d) mean(ex[g, cells[dd==d]]))
  gg  <- intersect(c(RTE, HOMEO), rownames(ex))
  gg  <- gg[Matrix::rowMeans(ex[gg,,drop=FALSE]) >= 0.05]
  out <- dplyr::bind_rows(lapply(gg, function(g){
    a <- sp(mgx, pb(g))
    data.frame(subset=tag, gene=g,
               panel=ifelse(g %in% RTE, "RTE / true naive", "homeostatic / virtual memory"),
               rho=round(as.numeric(a[1]),3), P=round(as.numeric(a[2]),4),
               meanExpr=round(mean(ex[g,]),3))}))
  cat(sprintf("\n-- %s (%s batch, n = %d donors, >=%d cells) --\n",
              tag, ifelse(use_shallow,"shallow","all"), length(dl), min_cells))
  print(as.data.frame(out %>% dplyr::arrange(panel, dplyr::desc(rho))), row.names=FALSE)
  # directionality summary
  for (pn in unique(out$panel)) {
    r <- out$rho[out$panel==pn]; pos <- sum(r>0); n <- length(r)
    cat(sprintf("   %-30s %d/%d positive | mean rho %+.2f | sign P = %s\n", pn, pos, n,
        mean(r), fmtP(binom.test(max(pos,n-pos), n, .5)$p.value)))
  }
  out$n_donors <- length(dl); out
}

cat("\n########## H1/H2: markers within each naive subset ##########\n")
cat("  RTE markers: POSITIVE rho = fewer recent thymic emigrants as kidney worsens\n")
cat("  homeostatic markers: NEGATIVE rho = more homeostatic conversion as kidney worsens\n")
res <- dplyr::bind_rows(
  run_subset(SUB[["naive CD8"]], "naive CD8", 20, FALSE),
  run_subset(SUB[["naive CD4"]], "naive CD4", 20, FALSE),
  run_subset(SUB[["naive CD8"]], "naive CD8", 20, TRUE),
  run_subset(SUB[["naive CD4"]], "naive CD4", 20, TRUE))
if (!is.null(res) && nrow(res)) write.csv(res, file.path(OUT,"F3_thymic_markers.csv"), row.names=FALSE)

# ============================================================
# core-marker scores: the headline comparison
# ============================================================
cat("\n########## core marker scores (module means) ##########\n")
score_core <- function(lab, tag, genes, min_cells=20){
  cells <- rownames(m)[m$.sr == lab]; if (!length(cells)) return(NULL)
  dd <- m$.donor[match(cells, rownames(m))]
  dl <- sort(unique(dd)); dl <- dl[sapply(dl, function(d) sum(dd==d) >= min_cells)]
  if (length(dl) < 6) return(NULL)
  g <- intersect(genes, rownames(ex)); g <- g[Matrix::rowMeans(ex[g,,drop=FALSE]) >= 0.02]
  if (length(g) < 2) { cat(sprintf("  %-11s %-22s only %d genes detectable\n", tag,
                                   deparse(substitute(genes)), length(g))); return(NULL) }
  s <- sapply(dl, function(d) mean(Matrix::colMeans(ex[g, cells[dd==d], drop=FALSE])))
  mgx <- qc$mGFR[match(dl,qc$.donor)]; ii <- dl %in% shallow
  a <- sp(mgx, s); b <- sp(mgx[ii], s[ii])
  data.frame(subset=tag, module=paste(g, collapse="+"),
             rho=round(as.numeric(a[1]),2), P=round(as.numeric(a[2]),4),
             rho_shallow=round(as.numeric(b[1]),2), n=length(dl))
}
core <- dplyr::bind_rows(
  score_core(SUB[["naive CD8"]], "naive CD8", RTE_CORE)   %>% dplyr::mutate(panel="RTE"),
  score_core(SUB[["naive CD4"]], "naive CD4", RTE_CORE)   %>% dplyr::mutate(panel="RTE"),
  score_core(SUB[["naive CD8"]], "naive CD8", HOMEO_CORE) %>% dplyr::mutate(panel="homeostatic"),
  score_core(SUB[["naive CD4"]], "naive CD4", HOMEO_CORE) %>% dplyr::mutate(panel="homeostatic"))
if (!is.null(core) && nrow(core)) {
  print(as.data.frame(core), row.names=FALSE)
  write.csv(core, file.path(OUT,"F3_thymic_core_scores.csv"), row.names=FALSE)
}

cat("\n########## VERDICT GUIDE ##########\n")
cat("  H1 supported: RTE markers positive in BOTH naive CD8 and naive CD4\n")
cat("     -> thymic output falls with kidney function, lineage-independent\n")
cat("  H2 supported: homeostatic markers negative, and MORE so in CD4 than CD8\n")
cat("     -> CD4 compensates, CD8 does not; explains the CD8-specific loss\n")
cat("  If PTK7/CD38/PECAM1 are undetectable, fall back to PECAM1 alone and say so.\n")
cat("  All of this is WITHIN one subset -> composition held constant -> cell-intrinsic.\n")
cat("\nsaved ->", OUT, "\n")
