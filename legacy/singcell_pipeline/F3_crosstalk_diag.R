# ============================================================
# F3 diagnostic — myeloid -> CD8 crosstalk vs mGFR, with an aging angle
# Avoids the previous CD8A-dropout trap: ligand/receptor pairs are FILTERED by
# expression level BEFORE testing. Donor-level, all-12 vs shallow batch control.
# Pre-specified aging-relevant axes (IL15/IL7 homeostasis, inflammaging, MHC).
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject); library(dplyr); library(Matrix) })

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.cell <- as.character(m$final_celltype); m$.sr <- as.character(m$singleR_label)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"), error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% group_by(.donor) %>% summarise(mGFR=first(mGFR), med=median(nFeature_RNA), .groups="drop")
set.seed(1); km<-kmeans(log10(qc$med),2,25); qc$batch<-ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
sp <- function(x,y){ ok<-!is.na(x)&!is.na(y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }

# sender = monocytes (plenty of cells), receiver = CD8 T (all CD8, not just naive)
send_cells <- rownames(m)[m$.cell %in% c("Classical monocytes","Non-classical monocytes")]
recv_cells <- rownames(m)[grepl("CD8 T cells", m$.sr)]
cat(sprintf("sender (monocytes) cells: %d | receiver (CD8 T) cells: %d\n", length(send_cells), length(recv_cells)))

# ---- PRE-SPECIFIED aging-relevant ligand-receptor pairs (myeloid -> CD8) ----
LR <- list(
  # homeostatic maintenance of CD8 / naive pool (aging-relevant)
  c("IL15","IL2RG"), c("IL15","IL2RB"), c("IL7","IL7R"),
  # inflammaging axis
  c("IL1B","IL1R1"), c("TNF","TNFRSF1A"), c("TNF","TNFRSF1B"), c("IL6","IL6R"),
  # chemokine recruitment / effector drive
  c("CXCL16","CXCR6"), c("CCL5","CCR5"), c("CXCL10","CXCR3"),
  # antigen presentation / costimulation
  c("HLA-E","KLRD1"), c("CD86","CD28"), c("CD80","CD28"), c("ICAM1","ITGAL")
)

# ---- expression filter FIRST (avoid the CD8A-dropout trap) ----
expr_in <- function(g, cells) if (g %in% rownames(ex)) mean(ex[g, cells]) else NA_real_
cat("\n########## ligand/receptor expression check (drop if either < 0.05) ##########\n")
lr_tab <- lapply(LR, function(p){
  l <- expr_in(p[1], send_cells); r <- expr_in(p[2], recv_cells)
  data.frame(ligand=p[1], receptor=p[2], L_expr=round(l,3), R_expr=round(r,3),
             usable = !is.na(l) & !is.na(r) & l>=0.05 & r>=0.05)
}) %>% bind_rows()
print(as.data.frame(lr_tab), row.names=FALSE)
use <- lr_tab %>% filter(usable)
cat(sprintf("\nusable pairs: %d / %d\n", nrow(use), nrow(lr_tab)))
if (nrow(use)==0) stop("No usable LR pair — all below expression threshold.")

# ---- donor-level interaction score = mean(ligand in monocytes) * mean(receptor in CD8) ----
donors <- sort(unique(m$.donor))
score_pair <- function(lig, rec) {
  sapply(donors, function(d){
    s <- send_cells[m$.donor[match(send_cells, rownames(m))]==d]
    r <- recv_cells[m$.donor[match(recv_cells, rownames(m))]==d]
    if (length(s)<20 || length(r)<20) return(NA_real_)
    mean(ex[lig, s]) * mean(ex[rec, r])
  })
}
cat("\n########## interaction score ~ mGFR : ALL-12 vs SHALLOW ##########\n")
res <- lapply(seq_len(nrow(use)), function(i){
  v <- score_pair(use$ligand[i], use$receptor[i])
  ok <- !is.na(v); ds <- donors[ok]; mg <- qc$mGFR[match(ds, qc$.donor)]
  ish <- ds %in% shallow
  a <- sp(mg, v[ok]); b <- sp(mg[ish], v[ok][ish])
  data.frame(pair=paste0(use$ligand[i],"->",use$receptor[i]),
             rho_all=round(a[1],2), P_all=round(a[2],3),
             rho_shallow=round(b[1],2), P_shallow=round(b[2],3),
             n_all=sum(ok), n_sh=sum(ish),
             concordant = !is.na(a[1]) && !is.na(b[1]) && sign(a[1])==sign(b[1]))
}) %>% bind_rows() %>% arrange(rho_all)
print(as.data.frame(res), row.names=FALSE)

cat("\n########## AGING LINK: does any concordant pair track naive CD8 fraction too? ##########\n")
pr <- data.frame(donor=m$.donor, lab=m$.sr) %>% group_by(donor) %>%
  summarise(nCD8=sum(grepl("CD8 T cells",lab)), nN8=sum(lab=="Naive CD8 T cells"), .groups="drop") %>%
  mutate(pN8=nN8/pmax(nCD8,1))
conc <- res %>% filter(concordant, !is.na(rho_all))
if (nrow(conc)>0) {
  for (i in seq_len(nrow(conc))) {
    pp <- strsplit(conc$pair[i], "->")[[1]]
    v <- score_pair(pp[1], pp[2]); ok <- !is.na(v)
    f <- pr$pN8[match(donors[ok], pr$donor)]
    r <- sp(f, v[ok])
    cat(sprintf("  %-22s ~ naive CD8 fraction: rho=%+.2f P=%.3f\n", conc$pair[i], r[1], r[2]))
  }
} else cat("  (no batch-concordant pair to test)\n")

write.csv(res, file.path(OUT,"F3_crosstalk_diag.csv"), row.names=FALSE)
cat("\n########## VERDICT ##########\n")
cat("KEEP a pair only if: rho_all and rho_shallow SAME SIGN and both reasonably strong.\n")
cat("Aging link is supported if such a pair ALSO correlates with naive CD8 fraction.\n")
cat("saved ->", OUT, "\n")
