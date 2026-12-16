# ============================================================
# Meyer signature dissection (EXPLORATORY) — what drives "LOW looks older" by Meyer?
# Meyer here = module score of high-coefficient genes from the BiT age paper
# (NOT a trained clock). This unpacks WHICH genes carry the signal & the biology.
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr); library(Matrix) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
# Meyer gene set used previously (edit if your 07_multiclock_benchmark.R used a different list):
BENCH_R <- "~/brain/HIAC_pipeline/downstream/07_multiclock_benchmark.R"  # to grep the exact gene list

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident); m$.cell <- as.character(m$final_celltype)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"), error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% group_by(.donor) %>% summarise(mGFR=first(mGFR), med=median(nFeature_RNA), .groups="drop")
set.seed(1); km<-kmeans(log10(qc$med),2,25); qc$batch<-ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")

# ---- get the Meyer gene set actually used (must match the benchmark) ----
# Try to read it from the benchmark script; else STOP and ask user to paste it.
cat("\n### grep Meyer gene list from benchmark script ###\n")
if (file.exists(path.expand(BENCH_R))) {
  txt <- readLines(path.expand(BENCH_R))
  idx <- grep("Meyer|stochastic|Tarkhov", txt)
  cat(paste(txt[unlist(lapply(idx, function(i) i:(i+6)))], collapse="\n"), "\n")
  cat("\n^^^ CONFIRM the gene vector above. Set MEYER below to exactly that list.\n\n")
}
# PLACEHOLDER — REPLACE with the exact genes from your benchmark (do not invent):
MEYER <- c()  # <<< paste the Meyer gene vector here from the grep output above

if (length(MEYER) < 5) {
  stop("Set MEYER to the exact gene list from the benchmark grep above, then rerun.")
}

sp <- function(x,y){ ok<-!is.na(x)&!is.na(y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }

# focus cell type with strongest Meyer signal — default all T cells; adjust as needed
FOCUS <- "T cells"
g <- intersect(MEYER, rownames(ex))
cat(sprintf("Meyer genes present: %d / %d\n", length(g), length(MEYER)))
cells <- rownames(m)[m$.cell==FOCUS]; don <- m$.donor[match(cells,rownames(m))]
ds <- sort(unique(don)); ds <- ds[sapply(ds,function(d) sum(don==d)>=20)]
mg <- qc$mGFR[match(ds,qc$.donor)]; ish <- ds %in% qc$.donor[qc$batch=="Shallow"]

# per-gene pseudobulk & correlation with mGFR (which genes drive the score)
pb <- sapply(ds, function(d) Matrix::rowMeans(ex[g, cells[don==d], drop=FALSE]))
gene_stat <- data.frame(gene=g,
  meanExpr = round(Matrix::rowMeans(ex[g,,drop=FALSE]),2),
  rho_mGFR = apply(pb,1,function(v) sp(mg,v)[1]),
  P        = apply(pb,1,function(v) sp(mg,v)[2]),
  rho_shallow = apply(pb,1,function(v) sp(mg[ish],v[ish])[1])) %>% arrange(rho_mGFR)

cat("\n### top Meyer genes UP at low mGFR (rho<0 = higher when kidney worse = 'older') ###\n")
print(head(gene_stat, 15), row.names=FALSE, digits=2)
cat("\n### top Meyer genes DOWN at low mGFR (rho>0) ###\n")
print(tail(gene_stat, 12), row.names=FALSE, digits=2)

# score-level: all-12 vs shallow, and how many genes are low-expression (batch-fragile)
score <- Matrix::colMeans(ex[g, cells, drop=FALSE])
sc_d <- sapply(ds, function(d) mean(score[don==d]))
cat(sprintf("\nMeyer score ~ mGFR: all rho=%.2f P=%.3f | shallow rho=%.2f\n",
            sp(mg,sc_d)[1], sp(mg,sc_d)[2], sp(mg[ish],sc_d[ish])[1]))
cat(sprintf("Meyer genes with mean expr < 0.1 (batch-fragile): %d / %d\n",
            sum(gene_stat$meanExpr<0.1), nrow(gene_stat)))
cat("\n>>> the driver genes above tell you what 'aging' means here biologically.\n")
cat(">>> check: are drivers high-expressed & batch-stable, or low-expr noise?\n")

OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
write.csv(gene_stat, file.path(OUT,"F3_meyer_driver_genes.csv"), row.names=FALSE)
