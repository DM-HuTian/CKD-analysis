# ============================================================
# F3 — formal test of the AGING link (no clock needed)
# Hypothesis (literature-grounded, pre-specified):
#   the "declines-with-age" half of published T-cell aging signatures falls with
#   lower mGFR, while the "rises-with-age" half does not.
#   CD27/CD28 loss = canonical immunosenescence marker -> tested individually.
# All donor-level, all-12 vs shallow batch, in ALL CD8 T (cell-abundant).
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
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }

# ---- published T-cell aging signature (Aging Atlas, Ma 2020) as used in this project ----
AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL",
              "LDHB","TXNIP","RPLP1","RPLP2","SOCS3","BACH2")     # decline with age
AGING_UP <- c("CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1","EOMES",
              "TBX21","B2M","S100A4","GNLY","CTSW","CST7")        # rise with age
CANON    <- c("CD27","CD28")                                       # canonical immunosenescence

cells <- rownames(m)[grepl("CD8 T cells", m$.sr)]
don <- m$.donor[match(cells, rownames(m))]
ds <- sort(unique(don)); ds <- ds[sapply(ds, function(d) sum(don==d) >= 30)]
mg <- qc$mGFR[match(ds, qc$.donor)]; ish <- ds %in% shallow
cat(sprintf("all-CD8 donors used: %d (shallow %d); cells: %d\n", length(ds), sum(ish), length(cells)))

pbulk <- function(g) sapply(ds, function(d) mean(ex[g, cells[don==d]]))
gene_stats <- function(genes, tag) {
  g <- intersect(genes, rownames(ex))
  g <- g[Matrix::rowMeans(ex[g,,drop=FALSE]) >= 0.1]     # keep detectable genes
  if (length(g)<3) { cat(sprintf("%s: too few detectable genes\n", tag)); return(NULL) }
  tab <- lapply(g, function(gg){
    v <- pbulk(gg); a <- sp(mg, v); b <- sp(mg[ish], v[ish])
    data.frame(gene=gg, meanExpr=round(mean(ex[gg,]),2), rho=round(a[1],3), P=round(a[2],4),
               rho_shallow=round(b[1],3), conc=sign(a[1])==sign(b[1]))
  }) %>% bind_rows() %>% arrange(desc(rho))
  pos <- sum(tab$rho>0); n <- nrow(tab); bt <- binom.test(max(pos,n-pos), n, .5)
  cat(sprintf("\n########## %s (n=%d detectable) ##########\n", tag, n))
  print(as.data.frame(tab), row.names=FALSE)
  cat(sprintf("  direction: %d positive / %d negative | sign test P = %.5f\n", pos, n-pos, bt$p.value))
  cat(sprintf("  batch-concordant: %d/%d\n", sum(tab$conc, na.rm=TRUE), n))
  tab$set <- tag; tab
}

dn <- gene_stats(AGING_DN, "AGING-DOWN half (declines with age)")
up <- gene_stats(AGING_UP, "AGING-UP half (rises with age)")

# ---- module scores ----
score <- function(genes){ g<-intersect(genes,rownames(ex)); g<-g[Matrix::rowMeans(ex[g,,drop=FALSE])>=0.1]
  sapply(ds, function(d) mean(Matrix::colMeans(ex[g, cells[don==d], drop=FALSE]))) }
cat("\n########## module scores ~ mGFR ##########\n")
for (nm in c("AGING_DN","AGING_UP")) {
  v <- score(get(nm)); a <- sp(mg,v); b <- sp(mg[ish], v[ish])
  cat(sprintf("  %-10s all rho=%+.2f P=%.4f | shallow rho=%+.2f\n", nm, a[1], a[2], b[1]))
}
# composite (up - dn): explains why the published composite score failed
cd <- score(AGING_UP) - score(AGING_DN); a <- sp(mg, cd)
cat(sprintf("  composite (UP - DOWN)  rho=%+.2f P=%.4f   <- diluted by the non-moving UP half\n", a[1], a[2]))

# ---- canonical immunosenescence markers, individually ----
cat("\n########## canonical immunosenescence markers ##########\n")
for (g in intersect(CANON, rownames(ex))) {
  v <- pbulk(g); a <- sp(mg,v); b <- sp(mg[ish],v[ish]); c2 <- sp(qc$age[match(ds,qc$.donor)], v)
  cat(sprintf("  %-6s ~ mGFR rho=%+.2f P=%.4f | shallow %+.2f | ~chronological age rho=%+.2f\n",
              g, a[1], a[2], b[1], c2[1]))
}
cat("\n  (CD28/CD27 loss is the textbook marker of T-cell immunosenescence)\n")

if (!is.null(dn) && !is.null(up)) {
  w <- wilcox.test(dn$rho, up$rho)
  cat(sprintf("\n########## DOWN-half vs UP-half rho: Wilcoxon P = %.5f ##########\n", w$p.value))
  cat(sprintf("  mean rho: DOWN-half %+.2f | UP-half %+.2f\n", mean(dn$rho), mean(up$rho)))
  write.csv(bind_rows(dn,up), file.path(OUT,"F3_aging_signature_genes.csv"), row.names=FALSE)
}
cat("\n########## INTERPRETATION ##########\n")
cat("Supported if: DOWN-half coordinately positive (sign test sig) AND UP-half not,\n")
cat("=> kidney decline engages the naive/stemness-loss ARM of immune aging only.\n")
cat("saved ->", OUT, "\n")
