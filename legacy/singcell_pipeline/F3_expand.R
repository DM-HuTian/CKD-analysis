# ============================================================
# F3 EXPANSION — add real content to the stemness finding
#  (1) SPECIFICITY : is the aging-down/stemness decline CD8-specific?
#                    test the same programme in CD4 T, B, NK, monocytes
#  (2) LANDSCAPE   : full pathway enrichment of batch-concordant genes in CD8,
#                    UP and DOWN directions separately
#  (3) WNT AXIS    : do WNT/TCF-LEF pathway genes move coordinately?
# All donor-level, well-expressed genes only, all-12 vs shallow control.
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr); library(Matrix) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"), error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% group_by(.donor) %>% summarise(mGFR=first(mGFR), med=median(nFeature_RNA), .groups="drop")
set.seed(1); km<-kmeans(log10(qc$med),2,25); qc$batch<-ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }

STEM <- c("LEF1","TCF7","SELL","CCR7","IL7R","CD27","CD28","NELL2","MAL","BACH2",
          "FOXP1","BCL11B","SATB1","TXK","NOSIP")

# ---------- (1) SPECIFICITY across compartments ----------
POPS <- list(
  `CD8 T`     = which(grepl("CD8 T cells", m$.sr)),
  `CD4 T`     = which(grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular", m$.sr)),
  `B cells`   = which(grepl("B cells|Plasmablast", m$.sr)),
  `NK cells`  = which(grepl("killer", m$.sr)),
  `Monocytes` = which(m$.cell %in% c("Classical monocytes","Non-classical monocytes"))
)
score_pop <- function(idx, genes, min_cells=30) {
  g <- intersect(genes, rownames(ex)); g <- g[Matrix::rowMeans(ex[g,,drop=FALSE])>=0.1]
  if (length(g)<4) return(NULL)
  cells <- rownames(m)[idx]; don <- m$.donor[idx]
  ds <- sort(unique(don)); ds <- ds[sapply(ds,function(d) sum(don==d)>=min_cells)]
  if (length(ds)<7) return(NULL)
  s <- sapply(ds, function(d) mean(Matrix::colMeans(ex[g, cells[don==d], drop=FALSE])))
  list(ds=ds, s=as.numeric(s), ngene=length(g))
}
cat("\n########## (1) SPECIFICITY: stemness/aging-down programme by compartment ##########\n")
cat(sprintf("%-11s %8s %8s %10s %6s %6s\n","compartment","rho_all","P_all","rho_shall","n","genes"))
spec <- lapply(names(POPS), function(nm){
  r <- score_pop(POPS[[nm]], STEM); if (is.null(r)) { cat(sprintf("%-11s  (too few)\n", nm)); return(NULL) }
  mg <- qc$mGFR[match(r$ds, qc$.donor)]; ish <- r$ds %in% shallow
  a <- sp(mg, r$s); b <- sp(mg[ish], r$s[ish])
  cat(sprintf("%-11s %+8.2f %8.4f %+10.2f %6d %6d\n", nm, a[1], a[2], b[1], length(r$ds), r$ngene))
  data.frame(pop=nm, rho_all=a[1], P_all=a[2], rho_shallow=b[1], n=length(r$ds))
}) %>% bind_rows()
write.csv(spec, file.path(OUT,"F3_expand_specificity.csv"), row.names=FALSE)
cat("  -> CD8-specific if CD8 is clearly strongest and others are weak/null.\n")

# ---------- (2) LANDSCAPE: pathway enrichment, UP and DOWN separately ----------
cat("\n########## (2) LANDSCAPE: pathways of batch-concordant CD8 genes ##########\n")
f <- file.path(OUT,"F3_unbiased_All_CD8.csv")
if (file.exists(f) && requireNamespace("msigdbr", quietly=TRUE)) {
  library(msigdbr)
  r <- read.csv(f)
  univ <- r$gene
  dn_g <- r$gene[r$P_all<0.05 & r$concordant & r$rho_all>0]   # higher at HIGH mGFR = lost when kidney worse
  up_g <- r$gene[r$P_all<0.05 & r$concordant & r$rho_all<0]   # higher when kidney worse
  cat(sprintf("  genes lost with worse kidney : %d\n  genes gained with worse kidney: %d\n", length(dn_g), length(up_g)))
  hm <- msigdbr(species="Homo sapiens", collection="H")
  enrich <- function(sig, tag){
    if (length(sig)<8) { cat(sprintf("\n-- %s: too few genes\n", tag)); return(NULL) }
    e <- hm %>% filter(gene_symbol %in% univ) %>% group_by(gs_name) %>%
      summarise(k=sum(gene_symbol %in% sig), K=n(), .groups="drop") %>%
      filter(K>=8, k>=3) %>%
      mutate(p=phyper(k-1, length(sig), length(univ)-length(sig), K, lower.tail=FALSE),
             padj=p.adjust(p,"BH")) %>% arrange(p) %>% head(10)
    cat(sprintf("\n-- %s (n=%d) --\n", tag, length(sig)))
    print(as.data.frame(e %>% mutate(across(c(p,padj), ~round(.,4)))), row.names=FALSE); e
  }
  enrich(dn_g, "LOST with worse kidney function")
  enrich(up_g, "GAINED with worse kidney function")
} else cat("  (need F3_unbiased_All_CD8.csv and msigdbr)\n")

# ---------- (3) WNT / TCF-LEF axis ----------
cat("\n########## (3) WNT - TCF/LEF stemness axis in CD8 ##########\n")
WNT <- c("LEF1","TCF7","TCF7L1","TCF7L2","CTNNB1","AXIN1","AXIN2","APC","GSK3B",
         "DVL1","DVL2","FZD1","FZD3","FZD7","WNT3","WNT5A","TLE1","TLE3","TLE4","CSNK1A1")
cells <- rownames(m)[grepl("CD8 T cells", m$.sr)]; don <- m$.donor[match(cells, rownames(m))]
ds <- sort(unique(don)); ds <- ds[sapply(ds,function(d) sum(don==d)>=30)]
mg <- qc$mGFR[match(ds, qc$.donor)]; ish <- ds %in% shallow
wg <- intersect(WNT, rownames(ex)); wg <- wg[Matrix::rowMeans(ex[wg,,drop=FALSE])>=0.05]
if (length(wg)>=4) {
  tab <- lapply(wg, function(g){
    v <- sapply(ds, function(d) mean(ex[g, cells[don==d]]))
    a <- sp(mg,v); b <- sp(mg[ish], v[ish])
    data.frame(gene=g, meanExpr=round(mean(ex[g,]),3), rho=round(a[1],3), P=round(a[2],4),
               rho_shallow=round(b[1],3), conc=sign(a[1])==sign(b[1]))
  }) %>% bind_rows() %>% arrange(desc(rho))
  print(as.data.frame(tab), row.names=FALSE)
  pos<-sum(tab$rho>0); n<-nrow(tab)
  cat(sprintf("\n  direction: %d positive / %d negative | sign test P = %.4f\n",
              pos, n-pos, binom.test(max(pos,n-pos), n, .5)$p.value))
  write.csv(tab, file.path(OUT,"F3_expand_wnt.csv"), row.names=FALSE)
} else cat("  too few WNT genes detectable\n")

cat("\n########## saved ->", OUT, "##########\n")
