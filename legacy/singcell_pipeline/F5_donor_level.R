# ============================================================
# F5 supporting analyses — donor-level validation of the CellChat findings
#
# CellChat pools cells within a group, so the donor is not the unit of analysis
# and its differences are descriptive. Everything below re-tests the same
# findings with the donor as the unit (n = 12), so the claims can enter the
# Results rather than only the figure.
#
#   1. MIF axis: ligand and receptors vs mGFR, per compartment
#   2. adhesion / immune-synapse module (the pathways lost at low mGFR)
#   3. per-donor communication proxy: ligand x receptor products
#   4. CD8 differentiation state: naive -> memory -> effector balance
#   5. TF activity for the Fig 3 programmes, via target-gene modules
# Self-contained. Paste whole file into R.
# ============================================================
cat("\n>>> F5 donor-level analyses <<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(dplyr); library(Matrix); library(tidyr)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F5"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"),
               error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% dplyr::group_by(.donor) %>% dplyr::summarise(mGFR=dplyr::first(mGFR), .groups="drop")
qc$grp <- ifelse(qc$mGFR>=50,"HIGH","LOW")
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
fmt <- function(p) ifelse(is.na(p),"NA", ifelse(p<1e-4, sprintf("%.0e",p), sprintf("%.3f",p)))

CT <- list(`CD8 naive`  = m$.sr == "Naive CD8 T cells",
           `CD8 memory` = grepl("CD8 T cells", m$.sr) & m$.sr != "Naive CD8 T cells",
           `CD4 T`      = grepl("CD4 T cells|Th1|Th2|Th17|Follicular", m$.sr),
           `Treg`       = grepl("regulatory", m$.sr),
           `NK`         = grepl("killer", m$.sr),
           `B`          = grepl("B cells|Plasmablast", m$.sr),
           `cMono`      = m$.cell == "Classical monocytes",
           `ncMono`     = m$.cell == "Non-classical monocytes",
           `DC`         = grepl("dendritic", m$.sr, ignore.case=TRUE),
           `all cells`  = rep(TRUE, nrow(m)))

# donor-level mean of a gene (or gene set) within a compartment; all donors kept
dscore <- function(genes, cp) {
  g <- intersect(genes, rownames(ex)); if (!length(g)) return(NULL)
  idx <- which(CT[[cp]]); dd <- m$.donor[idx]
  dl <- qc$.donor
  s <- sapply(dl, function(d){ cc <- idx[dd==d]
    if (!length(cc)) return(NA_real_)
    mean(Matrix::colMeans(ex[g, cc, drop=FALSE])) })
  data.frame(donor=dl, score=as.numeric(s), n=sapply(dl, function(d) sum(dd==d)),
             mGFR=qc$mGFR, grp=qc$grp)
}
report <- function(genes, cp, tag) {
  d <- dscore(genes, cp); if (is.null(d)) return(NULL)
  a <- sp(d$mGFR, d$score)
  tt <- tryCatch(t.test(d$score[d$grp=="HIGH"], d$score[d$grp=="LOW"])$p.value, error=function(e) NA)
  cat(sprintf("  %-14s %-11s rho=%+.2f P=%-7s | HIGH %.4f LOW %.4f  t P=%s\n",
              tag, cp, a[1], fmt(a[2]),
              mean(d$score[d$grp=="HIGH"], na.rm=TRUE),
              mean(d$score[d$grp=="LOW"],  na.rm=TRUE), fmt(tt)))
  data.frame(feature=tag, compartment=cp, rho=as.numeric(a[1]), P=as.numeric(a[2]),
             HIGH=mean(d$score[d$grp=="HIGH"],na.rm=TRUE),
             LOW=mean(d$score[d$grp=="LOW"],na.rm=TRUE), t_P=tt)
}

# ============================================================
# 1. MIF axis
# ============================================================
cat("\n########## 1. MIF ligand and receptors, donor level ##########\n")
cat("  (negative rho = higher when kidney function is worse)\n\n")
r1 <- dplyr::bind_rows(
  report("MIF",   "all cells",  "MIF"),
  report("MIF",   "CD8 naive",  "MIF"),
  report("MIF",   "CD8 memory", "MIF"),
  report("MIF",   "CD4 T",      "MIF"),
  report("CD74",  "all cells",  "CD74 (receptor)"),
  report("CD74",  "cMono",      "CD74 (receptor)"),
  report("CD74",  "CD8 memory", "CD74 (receptor)"),
  report("CXCR4", "all cells",  "CXCR4 (receptor)"),
  report("CXCR4", "CD8 memory", "CXCR4 (receptor)"),
  report("CXCR2", "all cells",  "CXCR2 (receptor)"),
  report(c("MIF","CD74","CXCR4"), "all cells", "MIF axis module"))
write.csv(r1, file.path(path.expand(OUT),"F5b_MIF_axis.csv"), row.names=FALSE)

# ============================================================
# 2. adhesion / immune-synapse module
# ============================================================
cat("\n########## 2. adhesion / immune-synapse genes ##########\n")
ADH <- c("LGALS1","LGALS3","LGALS9","SELPLG","ITGB2","ITGAL","ICAM1","ICAM2","ICAM3",
         "CD99","PECAM1","PTPRC","CD22","ADGRE5","ANXA1")
cat("  (positive rho = lost when kidney function is worse)\n\n")
r2 <- dplyr::bind_rows(lapply(c("all cells","CD8 memory","CD8 naive","cMono","NK"),
  function(cp) report(ADH, cp, "adhesion module")))
cat("\n  individual genes, all cells:\n")
r2b <- dplyr::bind_rows(lapply(ADH, function(g) report(g, "all cells", g)))
write.csv(dplyr::bind_rows(r2, r2b), file.path(path.expand(OUT),"F5b_adhesion.csv"), row.names=FALSE)

# ============================================================
# 3. per-donor communication proxy
# ============================================================
cat("\n########## 3. per-donor ligand x receptor products ##########\n")
cat("  proxy for interaction strength, computed per donor so n = 12\n\n")
PAIRS <- list(c("MIF","CD74"), c("MIF","CXCR4"), c("CXCL8","CXCR2"), c("CCL3","CCR5"),
              c("CCL5","CCR5"), c("TNF","TNFRSF1A"), c("LGALS9","HAVCR2"),
              c("SELPLG","SELL"), c("ICAM1","ITGAL"), c("IL15","IL2RB"))
r3 <- dplyr::bind_rows(lapply(PAIRS, function(p){
  if (!all(p %in% rownames(ex))) return(NULL)
  L <- dscore(p[1], "all cells"); R <- dscore(p[2], "all cells")
  v <- L$score * R$score
  a <- sp(qc$mGFR, v)
  cat(sprintf("  %-8s -> %-10s rho=%+.2f P=%-7s | HIGH %.5f LOW %.5f\n",
              p[1], p[2], a[1], fmt(a[2]),
              mean(v[qc$grp=="HIGH"]), mean(v[qc$grp=="LOW"])))
  data.frame(ligand=p[1], receptor=p[2], rho=as.numeric(a[1]), P=as.numeric(a[2]),
             HIGH=mean(v[qc$grp=="HIGH"]), LOW=mean(v[qc$grp=="LOW"]))
}))
write.csv(r3, file.path(path.expand(OUT),"F5b_LR_products.csv"), row.names=FALSE)

# ============================================================
# 4. CD8 differentiation state
# ============================================================
cat("\n########## 4. CD8 differentiation balance ##########\n")
sub_n <- c("Naive CD8 T cells","Central memory CD8 T cells",
           "Effector memory CD8 T cells","Terminal effector CD8 T cells")
cnt <- sapply(sub_n, function(s) sapply(qc$.donor, function(d) sum(m$.sr==s & m$.donor==d)))
cnt <- as.data.frame(cnt); cnt$total <- rowSums(cnt)
cat("  proportions within CD8, per donor:\n")
pr <- sweep(as.matrix(cnt[, sub_n]), 1, cnt$total, "/")
for (s in sub_n) {
  a <- sp(qc$mGFR, pr[, s])
  cat(sprintf("  %-30s rho=%+.2f P=%s\n", s, a[1], fmt(a[2])))
}
# a single differentiation index: (naive + cm) / (em + temra)
idx <- (pr[,1] + pr[,2]) / pmax(pr[,3] + pr[,4], 1e-6)
a <- sp(qc$mGFR, log2(idx + 1e-3))
cat(sprintf("\n  differentiation index log2[(naive+cm)/(em+temra)]: rho=%+.2f P=%s\n", a[1], fmt(a[2])))
write.csv(data.frame(donor=qc$.donor, mGFR=qc$mGFR, pr, index=idx),
          file.path(path.expand(OUT),"F5b_CD8_differentiation.csv"), row.names=FALSE)

# ============================================================
# 5. TF activity via target-gene modules
# ============================================================
cat("\n########## 5. TF target-gene modules in CD8 ##########\n")
cat("  a lightweight regulon proxy: mean expression of curated targets\n\n")
REG <- list(
  `NF-kB targets`  = c("NFKBIA","NFKB1","NFKB2","REL","RELB","TNFAIP3","BIRC3","CCL5",
                       "CXCL8","TNF","ICAM1","TRAF1","SOD2","IER3"),
  `ATF4 targets`   = c("DDIT3","TRIB3","ASNS","CHAC1","SESN2","PPP1R15A","ATF3","VEGFA",
                       "SLC7A11","CEBPB"),
  `TCF7 targets`   = c("LEF1","SELL","CCR7","BACH2","MYB","ID3","IL7R","TCF7"),
  `TP53 targets`   = c("CDKN1A","MDM2","BBC3","GADD45A","SESN1","TP53I3","RRM2B","ZMAT3"))
r5 <- dplyr::bind_rows(lapply(names(REG), function(rn)
  dplyr::bind_rows(lapply(c("CD8 naive","CD8 memory","all cells"),
    function(cp) report(REG[[rn]], cp, rn)))))
write.csv(r5, file.path(path.expand(OUT),"F5b_TF_modules.csv"), row.names=FALSE)

cat("\n########## summary of what is donor-level supported ##########\n")
all_r <- dplyr::bind_rows(r1, r2, r3 %>% dplyr::mutate(feature=paste(ligand,receptor,sep="->"),
                          compartment="all cells") %>% dplyr::select(feature, compartment, rho, P), r5)
sig <- all_r %>% dplyr::filter(!is.na(P), P < 0.05) %>% dplyr::arrange(P)
if (nrow(sig)) print(as.data.frame(sig %>% dplyr::mutate(rho=round(rho,2), P=signif(P,3)) %>%
      dplyr::select(feature, compartment, rho, P)), row.names=FALSE) else cat("  none at P<0.05\n")
cat("\nsaved ->", OUT, "\n")
