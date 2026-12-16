# ============================================================
# F3 diagnostic — does "worse kidney = more inflammatory / worse function"
# hold, and is it ROBUST to the sequencing-depth batch?
# NO clock. Direct donor-level pseudobulk scores vs mGFR, all-12 vs shallow-only.
# Curated CORE gene sets (well-established); expression level printed so we can
# spot low-expression (batch-fragile) genes.
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr); library(Matrix) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident); m$.cell <- as.character(m$final_celltype)
m$.sr <- as.character(m$singleR_label)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj, assay="RNA", layer="data"),
               error=function(e) GetAssayData(obj, assay="RNA", slot="data"))

# donor covariates + depth batch
qc <- m %>% group_by(.donor) %>% summarise(mGFR=first(mGFR), med=median(nFeature_RNA), .groups="drop")
set.seed(1); km <- kmeans(log10(qc$med),2,nstart=25); qc$batch <- ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]

# ---- curated CORE gene sets (well-established, prefer well-expressed) ----
SETS <- list(
  Inflammatory   = c("CXCL8","CCL2","CCL3","CCL4","CXCL2","TNF","IL1B","NFKBIA","NFKB1","TNFAIP3","CXCL3","PTGS2"),
  IFN_response   = c("ISG15","IFI6","MX1","MX2","OAS1","OAS2","IFIT1","IFIT3","STAT1","IRF7","IFITM3"),
  Cytotoxic_func = c("GZMB","GZMK","PRF1","GNLY","NKG7","KLRG1","IFNG","TBX21"),  # effector function
  Naive_stemness = c("TCF7","LEF1","CCR7","SELL","IL7R","BACH2","MYC"),           # stemness/naive (some low-expr!)
  Exhaustion     = c("PDCD1","TOX","LAG3","HAVCR2","TIGIT","CTLA4","ENTPD1")
)

sp <- function(x,y){ ok<-!is.na(x)&!is.na(y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }

# score = mean log-norm expr of set genes present, pseudobulk per donor per cell group
score_vs_mgfr <- function(labels, setname, genes) {
  g <- intersect(genes, rownames(ex))
  cells <- rownames(m)[m$.cell %in% labels | m$.sr %in% labels]
  don <- m$.donor[match(cells, rownames(m))]
  ds <- sort(unique(don)); ds <- ds[sapply(ds,function(d) sum(don==d)>=20)]
  if (length(ds)<6 || length(g)<3) return(NULL)
  sc <- sapply(ds, function(d) mean(Matrix::colMeans(ex[g, cells[don==d], drop=FALSE])))
  mg <- qc$mGFR[match(ds, qc$.donor)]
  ish <- ds %in% shallow
  a <- sp(mg, sc); b <- sp(mg[ish], sc[ish])
  data.frame(group=paste(labels,collapse="+"), set=setname, n_genes=length(g),
             rho_all=a[1], P_all=a[2], n_all=length(ds),
             rho_shallow=b[1], P_shallow=b[2], n_shallow=sum(ish))
}

# mean expression of each gene set (spot low-expression batch-fragile genes)
cat("\n########## gene-set mean expression (low = batch-fragile) ##########\n")
for (nm in names(SETS)) {
  g <- intersect(SETS[[nm]], rownames(ex))
  me <- sort(round(Matrix::rowMeans(ex[g,,drop=FALSE]),2), decreasing=TRUE)
  cat(sprintf("%-15s : %s\n", nm, paste(names(me), me, sep="=", collapse="  ")))
}

# ---- run: monocytes (inflammation) & naive CD8 / CD8 T (function) ----
targets <- list(
  "Monocytes"      = c("Classical monocytes","Non-classical monocytes"),
  "Naive CD8 T"    = "Naive CD8 T cells",
  "All CD8 T"      = c("Naive CD8 T cells","Central memory CD8 T cells","Effector memory CD8 T cells","Terminal effector CD8 T cells"),
  "T cells"        = "T cells"
)
cat("\n########## score ~ mGFR : ALL-12 vs SHALLOW (rho, P) ##########\n")
out <- list()
for (tn in names(targets)) for (sn in names(SETS)) {
  r <- score_vs_mgfr(targets[[tn]], sn, SETS[[sn]]); if (!is.null(r)) { r$target<-tn; out[[paste(tn,sn)]]<-r }
}
res <- bind_rows(out) %>% select(target, set, rho_all, P_all, rho_shallow, P_shallow, n_all, n_shallow, n_genes)
print(as.data.frame(res), digits=2, row.names=FALSE)

cat("\n>>> KEEP only rows where rho_all and rho_shallow AGREE in sign & both reasonably strong.\n")
cat(">>> Those are batch-robust. Inflammation expected NEGATIVE (worse kidney=more inflam).\n")
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
write.csv(res, file.path(OUT,"F3_inflam_function_diag.csv"), row.names=FALSE)
cat("saved:", file.path(OUT,"F3_inflam_function_diag.csv"), "\n")
