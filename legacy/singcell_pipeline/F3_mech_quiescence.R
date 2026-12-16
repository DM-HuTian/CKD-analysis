# ============================================================
# F3 mechanism diagnostic — loss of quiescence in the REMAINING naive CD8
# PRE-SPECIFIED from literature (not a fishing scan):
#   naive CD8 loss with age is driven by failure to maintain quiescence:
#   FOXO1 down -> IL7R down -> homeostatic proliferation -> memory-like drift.
#   Reported as CD8-specific (stronger than CD4).
# Tests: quiescence/naive-maintenance vs activation/memory-like, all-12 vs shallow,
#        CD4 control, and the mechanistic link IL7R ~ naive CD8 frequency.
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr); library(Matrix) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"), error=function(e) GetAssayData(obj,assay="RNA",slot="data"))

qc <- m %>% group_by(.donor) %>% summarise(mGFR=first(mGFR), age=first(age), med=median(nFeature_RNA), .groups="drop")
set.seed(1); km<-kmeans(log10(qc$med),2,25); qc$batch<-ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
sp <- function(x,y){ ok<-!is.na(x)&!is.na(y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }

# ---- PRE-SPECIFIED gene sets (literature-driven) ----
SETS <- list(
  Quiescence_naive = c("FOXO1","IL7R","SELL","CCR7","TCF7","LEF1","KLF2","BACH2","FOXP1"),
  Activation       = c("IL2RA","CD69","MKI67","MYC","NFKB1","REL","RELB","TNFAIP3","JUN","FOS"),
  MemoryLike_drift = c("KLRG1","EOMES","GZMA","GZMK","CD44","S100A4","ITGB1","KLRB1","CX3CR1")
)
CORE <- c("FOXO1","IL7R","TCF7","SELL","CCR7","KLF2")   # the核心 axis, reported individually

cat("\n########## gene expression level (low = batch-fragile) ##########\n")
for (nm in names(SETS)) {
  g <- intersect(SETS[[nm]], rownames(ex))
  me <- sort(round(Matrix::rowMeans(ex[g,,drop=FALSE]),2), decreasing=TRUE)
  cat(sprintf("%-17s: %s\n", nm, paste(names(me), me, sep="=", collapse="  ")))
}

# ---- pseudobulk score per donor for a given cell population ----
score_by_donor <- function(labels, genes, min_cells=20) {
  g <- intersect(genes, rownames(ex))
  cells <- rownames(m)[m$.sr %in% labels]
  don <- m$.donor[match(cells, rownames(m))]
  ds <- sort(unique(don)); ds <- ds[sapply(ds, function(d) sum(don==d) >= min_cells)]
  if (length(ds) < 5) return(NULL)
  s <- sapply(ds, function(d) mean(Matrix::colMeans(ex[g, cells[don==d], drop=FALSE])))
  data.frame(donor=ds, score=as.numeric(s))
}
run <- function(labels, tag) {
  out <- lapply(names(SETS), function(nm){
    d <- score_by_donor(labels, SETS[[nm]]); if (is.null(d)) return(NULL)
    d <- left_join(d, qc, by=c("donor"=".donor")); ish <- d$donor %in% shallow
    a <- sp(d$mGFR, d$score); b <- sp(d$mGFR[ish], d$score[ish])
    data.frame(pop=tag, set=nm, rho_all=round(a[1],2), P_all=round(a[2],3),
               rho_shallow=round(b[1],2), P_shallow=round(b[2],3), n=nrow(d))
  }) %>% bind_rows()
  out
}
cat("\n########## PROGRAM SCORES ~ mGFR (expect: quiescence +, activation/memory -) ##########\n")
res <- bind_rows(
  run("Naive CD8 T cells", "naive CD8"),
  run("Naive CD4 T cells", "naive CD4 (control)")
)
print(as.data.frame(res), row.names=FALSE)

# ---- individual CORE genes in naive CD8 ----
cat("\n########## CORE quiescence genes in naive CD8 (individually) ##########\n")
cells <- rownames(m)[m$.sr=="Naive CD8 T cells"]
don <- m$.donor[match(cells, rownames(m))]
ds <- sort(unique(don)); ds <- ds[sapply(ds,function(d) sum(don==d)>=20)]
ish <- ds %in% shallow; mg <- qc$mGFR[match(ds, qc$.donor)]
core <- intersect(CORE, rownames(ex))
gene_tab <- lapply(core, function(g){
  v <- sapply(ds, function(d) mean(ex[g, cells[don==d]]))
  a <- sp(mg, v); b <- sp(mg[ish], v[ish])
  data.frame(gene=g, meanExpr=round(Matrix::rowMeans(ex[g,,drop=FALSE]),2),
             rho_all=round(a[1],2), P_all=round(a[2],3), rho_shallow=round(b[1],2))
}) %>% bind_rows()
print(as.data.frame(gene_tab), row.names=FALSE)

# ---- MECHANISTIC LINK: IL7R in naive CD8 ~ naive CD8 frequency ----
cat("\n########## mechanistic link: IL7R ~ naive CD8 frequency ##########\n")
pr <- data.frame(donor=m$.donor, lab=m$.sr) %>% group_by(donor) %>%
  summarise(nCD8=sum(grepl("CD8 T cells",lab)), nN8=sum(lab=="Naive CD8 T cells"), .groups="drop") %>%
  mutate(pN8=nN8/pmax(nCD8,1))
if ("IL7R" %in% rownames(ex)) {
  il7 <- sapply(ds, function(d) mean(ex["IL7R", cells[don==d]]))
  frq <- pr$pN8[match(ds, pr$donor)]
  r <- sp(frq, il7)
  cat(sprintf("  IL7R (naive CD8) ~ naive CD8 fraction: rho=%+.2f P=%.3f (n=%d)\n", r[1], r[2], length(ds)))
  cat("  -> positive = IL7R loss tracks naive pool contraction (supports the axis)\n")
}

write.csv(res, file.path(OUT,"F3_mech_program_scores.csv"), row.names=FALSE)
write.csv(gene_tab, file.path(OUT,"F3_mech_core_genes.csv"), row.names=FALSE)
cat("\n########## VERDICT GUIDE ##########\n")
cat("PASS if: quiescence score POSITIVE (all & shallow agree) AND activation/memory NEGATIVE,\n")
cat("         AND effect weaker in naive CD4 (CD8-specific), AND core genes well-expressed.\n")
cat("FAIL if: directions inconsistent between all-12 and shallow, or driven by low-expression genes.\n")
cat("saved ->", OUT, "\n")
