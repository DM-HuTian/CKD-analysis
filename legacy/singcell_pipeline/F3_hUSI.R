# ============================================================
# F3 — hUSI (Nature Aging 2025): OCLR senescence index, per cell
# Higher hUSI = more senescent. Expect NEGATIVE rho vs mGFR in CD8
# if kidney decline associates with senescence.
# Rank-based scoring (Spearman vs trained weights) -> different depth
# sensitivity than CytoTRACE2; depth diagnostic included regardless.
# Design = same 5-compartment scan as before.
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(dplyr); library(Matrix)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT  <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
REPO <- path.expand("~/brain/HUSI-main")
MAXC <- 1500

# ---- get the repo (tarball, no GitHub API) ----
if (!dir.exists(REPO)) {
  download.file("https://github.com/WJPina/HUSI/archive/refs/heads/main.tar.gz",
                "~/brain/husi.tar.gz")
  untar("~/brain/husi.tar.gz", exdir=path.expand("~/brain"))
}
stopifnot(file.exists(file.path(REPO,"sc","hUSI.R")))
od <- getwd(); setwd(REPO)                 # script loads 'sc/SenOCLR_features.rdata' from repo root
source("sc/hUSI.R"); setwd(od)
stopifnot(exists("cal_hUSI"))
cat("hUSI functions loaded\n")

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), med=stats::median(nFeature_RNA), .groups="drop")
stopifnot(nrow(qc) == length(unique(m$.donor)))
set.seed(1); km <- kmeans(log10(qc$med),2,25)
qc$batch <- ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }

POPS <- list(`CD8 T`=grepl("CD8 T cells",m$.sr),
             `CD4 T`=grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular",m$.sr),
             `Monocytes`=m$.cell %in% c("Classical monocytes","Non-classical monocytes"),
             `NK cells`=grepl("killer",m$.sr), `B cells`=grepl("B cells|Plasmablast",m$.sr))
set.seed(42)
keep <- unlist(lapply(names(POPS), function(nm){
  idx <- which(POPS[[nm]])
  unlist(lapply(split(idx, m$.donor[idx]), function(i)
    if (length(i)>MAXC) sample(i,MAXC) else i))
}))
keep <- sort(unique(keep)); cells <- rownames(m)[keep]
cat(sprintf("cells to score: %d\n", length(cells)))

ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"),
               error=function(e) GetAssayData(obj,assay="RNA",slot="data"))

# ---- score in blocks (cal_hUSI is per-cell independent; dense full matrix too big) ----
t0 <- Sys.time(); blk <- split(cells, ceiling(seq_along(cells)/4000))
hus <- unlist(lapply(seq_along(blk), function(i){
  v <- cal_hUSI(as.matrix(ex[, blk[[i]], drop=FALSE]))
  if (i %% 3 == 0) cat(sprintf("  block %d/%d  %.1f min\n", i, length(blk),
      as.numeric(difftime(Sys.time(),t0,units="mins"))))
  v
}))
names(hus) <- cells
cat(sprintf("scored %d cells in %.1f min | hUSI range %.3f-%.3f\n",
    length(hus), as.numeric(difftime(Sys.time(),t0,units="mins")), min(hus,na.rm=TRUE), max(hus,na.rm=TRUE)))
saveRDS(hus, file.path(OUT,"F3_hUSI_scores.rds"))

# ---- 5-compartment scan ----
cat("\n########## hUSI: donor-level score ~ mGFR ##########\n")
cat("(senescence index: NEGATIVE rho in CD8 = worse kidney -> more senescent)\n")
tab <- lapply(names(POPS), function(nm){
  cc <- intersect(rownames(m)[POPS[[nm]]], names(hus))
  dd <- m[cc,".donor"]; dl <- sort(unique(dd))
  dl <- dl[sapply(dl,function(d) sum(dd==d)>=30)]
  s  <- sapply(dl, function(d) mean(hus[cc[dd==d]], na.rm=TRUE))
  mg <- qc$mGFR[match(dl,qc$.donor)]; ii <- dl %in% shallow
  a <- sp(mg,s); b <- sp(mg[ii],s[ii])
  data.frame(pop=nm, rho=round(a[1],2), P=round(a[2],4),
             rho_shallow=round(b[1],2), n=length(dl))
}) %>% dplyr::bind_rows()
print(tab, row.names=FALSE)
write.csv(tab, file.path(OUT,"F3_model_hUSI.csv"), row.names=FALSE)

# ---- depth diagnostic (the CytoTRACE2 lesson) ----
cat("\n########## depth diagnostic ##########\n")
scd <- sapply(qc$.donor, function(d){
  cc <- names(hus)[m[names(hus),".donor"]==d]; mean(hus[cc], na.rm=TRUE) })
cat(sprintf("  donor hUSI ~ median nFeature: rho=%+.2f\n", cor(scd, qc$med, method="spearman")))
cat(sprintf("  donor hUSI ~ mGFR           : rho=%+.2f\n", cor(scd, qc$mGFR, method="spearman")))
cat("  |rho vs depth| >> |rho vs mGFR| would mean depth artifact again\n")

# ---- within-CD8 subsets (composition held constant, direction only) ----
cat("\n########## hUSI within CD8 subsets ##########\n")
for (lab in c("Naive CD8 T cells","Central memory CD8 T cells",
              "Effector memory CD8 T cells","Terminal effector CD8 T cells")) {
  cc <- intersect(rownames(m)[m$.sr==lab], names(hus))
  dd <- m[cc,".donor"]; dl <- sort(unique(dd))
  dl <- dl[sapply(dl,function(d) sum(dd==d)>=20)]
  if (length(dl)<6) { cat(sprintf("  %-32s too few donors\n", lab)); next }
  s <- sapply(dl, function(d) mean(hus[cc[dd==d]], na.rm=TRUE))
  a <- sp(qc$mGFR[match(dl,qc$.donor)], s)
  cat(sprintf("  %-32s rho=%+.2f P=%.3f (n=%d)\n", lab, a[1], a[2], length(dl)))
}
cat("\nsaved ->", OUT, "\n")
