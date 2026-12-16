# ============================================================
# F3 DECISIVE TEST — is the CD8 stemness decline cell-intrinsic, or just a
# read-out of the naive-CD8 proportion loss (Fig 2)?
#   composition-driven -> partial correlation vanishes when controlling naive %
#   cell-intrinsic     -> partial correlation survives  => real new mechanism
# Also tests the stemness score WITHIN single subsets (composition held constant).
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr); library(Matrix) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"
if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"), error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% group_by(.donor) %>% summarise(mGFR=first(mGFR), med=median(nFeature_RNA), .groups="drop")
set.seed(1); km<-kmeans(log10(qc$med),2,25); qc$batch<-ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
pcor <- function(x,y,z){ ok<-complete.cases(x,y,z); x<-x[ok];y<-y[ok];z<-z[ok]; n<-length(x)
  rxy<-cor(x,y,method="spearman"); rxz<-cor(x,z,method="spearman"); ryz<-cor(y,z,method="spearman")
  r<-(rxy-rxz*ryz)/sqrt((1-rxz^2)*(1-ryz^2)); tt<-r*sqrt((n-3)/(1-r^2))
  c(rho=r, P=2*pt(-abs(tt), n-3)) }

# the 14 batch-concordant stemness genes from the previous step
STEM <- c("LEF1","TXK","FOXP1","BCL11B","CD27","SATB1","SELL","CD28","TCF7",
          "NELL2","IL7R","CCR7","NOSIP","MAL")
STEM <- intersect(STEM, rownames(ex))
cat("stemness genes used:", length(STEM), "\n")

score_in <- function(labels, min_cells=30) {
  cells <- rownames(m)[m$.sr %in% labels]
  don <- m$.donor[match(cells, rownames(m))]
  ds <- sort(unique(don)); ds <- ds[sapply(ds,function(d) sum(don==d)>=min_cells)]
  if (length(ds)<6) return(NULL)
  s <- sapply(ds, function(d) mean(Matrix::colMeans(ex[STEM, cells[don==d], drop=FALSE])))
  data.frame(donor=ds, stem=as.numeric(s), n=sapply(ds,function(d) sum(don==d)))
}
CD8_LAB <- unique(grep("CD8 T cells", m$.sr, value=TRUE))
allcd8 <- score_in(CD8_LAB) %>% left_join(qc, by=c("donor"=".donor"))
pr <- data.frame(donor=m$.donor, lab=m$.sr) %>% group_by(donor) %>%
  summarise(nCD8=sum(grepl("CD8 T cells",lab)), nN8=sum(lab=="Naive CD8 T cells"), .groups="drop") %>%
  mutate(pN8=nN8/pmax(nCD8,1))
allcd8 <- allcd8 %>% left_join(pr %>% select(donor, pN8), by="donor")

cat("\n########## 1) all-CD8 stemness ~ mGFR (the signal) ##########\n")
r0 <- sp(allcd8$mGFR, allcd8$stem)
cat(sprintf("  raw                          rho=%+.2f P=%.4f (n=%d)\n", r0[1], r0[2], nrow(allcd8)))
ish <- allcd8$donor %in% shallow
rs <- sp(allcd8$mGFR[ish], allcd8$stem[ish])
cat(sprintf("  shallow only                 rho=%+.2f P=%.4f (n=%d)\n", rs[1], rs[2], sum(ish)))

cat("\n########## 2) DECISIVE: control naive-CD8 proportion ##########\n")
pc <- pcor(allcd8$mGFR, allcd8$stem, allcd8$pN8)
cat(sprintf("  stemness ~ mGFR | naive%%      rho=%+.2f P=%.4f\n", pc[1], pc[2]))
cat("  -> vanishes  = composition-driven (molecular read-out of Fig 2)\n")
cat("  -> survives  = CELL-INTRINSIC stemness erosion (new mechanism)\n")
cat(sprintf("\n  [context] naive%% ~ mGFR: rho=%+.2f ; stemness ~ naive%%: rho=%+.2f\n",
            sp(allcd8$mGFR, allcd8$pN8)[1], sp(allcd8$stem, allcd8$pN8)[1]))

cat("\n########## 3) WITHIN single subsets (composition held constant) ##########\n")
for (lab in c("Naive CD8 T cells","Central memory CD8 T cells",
              "Effector memory CD8 T cells","Terminal effector CD8 T cells")) {
  d <- score_in(lab); if (is.null(d)) { cat(sprintf("  %-30s: too few donors\n", lab)); next }
  d <- left_join(d, qc, by=c("donor"=".donor")); ii <- d$donor %in% shallow
  a <- sp(d$mGFR, d$stem); b <- sp(d$mGFR[ii], d$stem[ii])
  cat(sprintf("  %-30s all rho=%+.2f P=%.3f (n=%d) | shallow rho=%+.2f\n",
              lab, a[1], a[2], nrow(d), b[1]))
}
cat("\n  -> if stemness falls WITHIN a subset (esp. memory subsets, which have\n")
cat("     plenty of cells), that is cell-intrinsic and independent of Fig 2.\n")

write.csv(allcd8, file.path(OUT,"F3_stemness_decisive.csv"), row.names=FALSE)
cat("\nsaved ->", file.path(OUT,"F3_stemness_decisive.csv"), "\n")
