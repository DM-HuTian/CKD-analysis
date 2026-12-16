# ============================================================
# F4 DEPTH CONTROL — is the RNA/chromatin discordance technical?
#
# The chromatin analysis disagreed with Fig 3 on NF-kB/AP-1 (TNFa GSEA
# NES = -1.73, AP-1 motifs 0/11 open at low mGFR), while agreeing on TCF/LEF.
# HIGH donors have deeper ATAC (median 38418/31465 vs 29581/21682) and the
# global background is skewed (mean delta -0.124, only 45% of motifs positive),
# which is exactly what a depth difference produces. AP-1 sits in the most
# accessible chromatin and is the most depth-sensitive motif family.
#
#   1. quantify the depth difference and its correlation with mGFR
#   2. is the per-motif / per-gene delta explained by depth?
#   3. DOWNSAMPLE all donors to equal fragment depth and repeat
#   4. per-cell depth as a covariate in the motif comparison
#   5. verdict: technical or biological
# Self-contained. Paste whole file into R. Runtime ~5 min.
# ============================================================
cat("\n>>> F4 depth control <<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Signac); library(dplyr)
  library(Matrix); library(fgsea); library(msigdbr)
})
ATAC_RDS <- "~/brain/HIAC_v2_output/05_scATAC/44G_atac_with_links.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F4"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)
SCORE_MIN <- 0.30
set.seed(1)

if (!exists("aobj") || !inherits(aobj,"Seurat")) aobj <- readRDS(path.expand(ATAC_RDS))
md <- aobj@meta.data
md$.donor <- as.character(md$sample); md$.lab <- as.character(md$predicted.id)
info <- md %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), group=dplyr::first(as.character(group)),
                   medFrag=stats::median(nCount_ATAC), .groups="drop")
hi <- info$.donor[info$group=="HIGH"]; lo <- info$.donor[info$group=="LOW"]
is_cd8 <- grepl("CD8", md$.lab); is_ok <- md$prediction.score.max >= SCORE_MIN
sel <- which(is_cd8 & is_ok); dn <- md$.donor[sel]; cn <- colnames(aobj)[sel]

# ============================================================
# 1. how big is the depth difference, in the cells actually analysed?
# ============================================================
cat("\n########## 1. depth in the analysed CD8 cells ##########\n")
dep <- data.frame(donor=dn, frag=md$nCount_ATAC[sel])
ds  <- dep %>% dplyr::group_by(donor) %>%
  dplyr::summarise(n=dplyr::n(), med=stats::median(frag), q25=quantile(frag,.25),
                   q75=quantile(frag,.75), .groups="drop") %>%
  dplyr::left_join(info, by=c("donor"=".donor"))
print(as.data.frame(ds), row.names=FALSE)
cat(sprintf("\n  median fragments: HIGH %.0f vs LOW %.0f  (ratio %.2f)\n",
            mean(ds$med[ds$group=="HIGH"]), mean(ds$med[ds$group=="LOW"]),
            mean(ds$med[ds$group=="HIGH"])/mean(ds$med[ds$group=="LOW"])))
cat(sprintf("  depth ~ mGFR across 4 donors: rho = %+.2f (n = 4, descriptive only)\n",
            cor(ds$med, ds$mGFR, method="spearman")))

# ============================================================
# 2. does depth explain the per-motif delta?
# ============================================================
cat("\n########## 2. is the motif delta a depth readout? ##########\n")
cv <- GetAssayData(aobj, assay="chromvar", layer="data")
if (all(is.na(cv[1,]))) cv <- GetAssayData(aobj, assay="chromvar", slot="data")
cvm <- as.matrix(cv[, cn, drop=FALSE])
dm  <- sapply(info$.donor, function(d) rowMeans(cvm[, dn==d, drop=FALSE], na.rm=TRUE))
colnames(dm) <- info$.donor
dm  <- dm[!apply(dm,1,function(v) any(is.na(v))), , drop=FALSE]
delta_raw <- rowMeans(dm[, lo, drop=FALSE]) - rowMeans(dm[, hi, drop=FALSE])
# per-motif correlation with donor depth, across the 4 donors
depvec <- ds$med[match(colnames(dm), ds$donor)]
r_dep  <- apply(dm, 1, function(v) suppressWarnings(cor(v, depvec, method="spearman")))
cat(sprintf("  motifs whose donor profile tracks depth (|rho| = 1 with n=4): %.0f%%\n",
            100*mean(abs(r_dep) >= 0.99, na.rm=TRUE)))
cat(sprintf("  correlation between motif delta and motif-depth association: %+.2f\n",
            cor(delta_raw, r_dep, use="complete.obs", method="spearman")))
cat("  -> strongly negative means the LOW-vs-HIGH delta is largely a depth axis\n")

# ============================================================
# 3. DOWNSAMPLE to equal depth and repeat everything
# ============================================================
cat("\n########## 3. downsample all donors to equal fragment depth ##########\n")
target <- floor(min(ds$med))
cat(sprintf("  target median fragments per cell: %d\n", target))
keep_cells <- unlist(lapply(info$.donor, function(d){
  cc <- cn[dn == d]; fr <- md$nCount_ATAC[match(cc, colnames(aobj))]
  # keep cells whose depth is closest to the target, matching the number of cells
  n_keep <- min(table(dn))
  cc[order(abs(fr - target))][seq_len(min(n_keep, length(cc)))]
}))
kd <- md$.donor[match(keep_cells, colnames(aobj))]
kf <- md$nCount_ATAC[match(keep_cells, colnames(aobj))]
cat(sprintf("  cells kept per donor: %s\n", paste(table(kd), collapse=" ")))
cat(sprintf("  median depth after matching: %s\n",
            paste(round(tapply(kf, kd, median)), collapse=" ")))

cvm2 <- as.matrix(cv[, keep_cells, drop=FALSE])
dm2  <- sapply(info$.donor, function(d) rowMeans(cvm2[, kd==d, drop=FALSE], na.rm=TRUE))
colnames(dm2) <- info$.donor
dm2  <- dm2[rownames(dm), , drop=FALSE]
delta_dm <- rowMeans(dm2[, lo, drop=FALSE]) - rowMeans(dm2[, hi, drop=FALSE])
cat(sprintf("\n  background before: mean %+0.3f, %.0f%% positive\n",
            mean(delta_raw), 100*mean(delta_raw>0)))
cat(sprintf("  background after : mean %+0.3f, %.0f%% positive\n",
            mean(delta_dm), 100*mean(delta_dm>0)))

rn <- rownames(cv); RN <- toupper(rn)
FAM <- list(`NF-kB`=c("NFKB1","NFKB2","REL","RELA","RELB"),
            `AP-1`=c("FOS","FOSB","FOSL1","FOSL2","JUN","JUNB","JUND","BATF","BATF3"),
            `TCF/LEF`=c("TCF7","TCF7L1","TCF7L2","LEF1"),
            `stress/ATF`=c("ATF3","ATF4","ATF2","DDIT3","XBP1","CEBPB","CEBPG"))
pick <- function(v) rn[RN %in% toupper(v) |
                       RN %in% toupper(paste0(rep(v, each=3), c("(VAR.2)","(VAR.3)","(VAR.4)")))]
cat(sprintf("\n  %-12s %5s %20s %20s\n","family","n","raw (mean, pos/n)","depth-matched"))
fam_tab <- dplyr::bind_rows(lapply(names(FAM), function(f){
  ids <- pick(FAM[[f]])
  a <- delta_raw[names(delta_raw) %in% ids]; b <- delta_dm[names(delta_dm) %in% ids]
  if (!length(a)) return(NULL)
  cat(sprintf("  %-12s %5d %+11.3f %4d/%-3d %+11.3f %4d/%-3d\n",
              f, length(a), mean(a), sum(a>0), length(a), mean(b), sum(b>0), length(b)))
  data.frame(family=f, n=length(a), raw_mean=mean(a), raw_pos=sum(a>0),
             dm_mean=mean(b), dm_pos=sum(b>0))
}))
write.csv(fam_tab, file.path(path.expand(OUT),"F4_depth_motif_families.csv"), row.names=FALSE)
cat("  -> a family that flips or collapses after matching was a depth artefact\n")

# ============================================================
# 3b. gene activity and GSEA after depth matching
# ============================================================
cat("\n########## 3b. chromatin GSEA after depth matching ##########\n")
ga <- GetAssayData(aobj, assay="GA", layer="data")
if (all(is.na(ga[1,]))) ga <- GetAssayData(aobj, assay="GA", slot="data")
gam2 <- sapply(info$.donor, function(d) Matrix::rowMeans(ga[, keep_cells[kd==d], drop=FALSE]))
colnames(gam2) <- info$.donor
gk <- Matrix::rowSums(gam2 > 0) == ncol(gam2) & Matrix::rowMeans(gam2) > 0.02
gam2 <- gam2[gk, , drop=FALSE]
fc2 <- rowMeans(gam2[, lo, drop=FALSE]) - rowMeans(gam2[, hi, drop=FALSE])
gsets <- function(coll, sub=NULL){ d <- if (is.null(sub)) msigdbr(species="Homo sapiens", collection=coll)
  else msigdbr(species="Homo sapiens", collection=coll, subcollection=sub); split(d$gene_symbol, d$gs_name) }
HALL <- gsets("H"); REAC <- gsets("C2","CP:REACTOME"); CGP <- gsets("C2","CGP")
CGP <- CGP[grepl("SAUL_SEN_MAYO|AGING|SENESCEN", names(CGP), ignore.case=TRUE)]
allset <- c(HALL, CGP, REAC[sapply(REAC,length)>=15])
rk2 <- sort(fc2[is.finite(fc2)], decreasing=TRUE)
allset <- allset[sapply(allset, function(s) length(intersect(s, names(rk2))) >= 10)]
set.seed(1)
fg2 <- suppressWarnings(fgsea(allset, rk2, minSize=10, maxSize=500, nPermSimple=10000, eps=0))
WANT <- c("REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP","SAUL_SEN_MAYO",
          "HALLMARK_TNFA_SIGNALING_VIA_NFKB","HALLMARK_INFLAMMATORY_RESPONSE",
          "REACTOME_RESPONSE_OF_EIF2AK4_GCN2_TO_AMINO_ACID_DEFICIENCY","MA_RAT_AGING_UP")
w2 <- as.data.frame(fg2[fg2$pathway %in% WANT, c("pathway","NES","pval","padj")])
print(w2[order(w2$pval), ], row.names=FALSE)
fgo <- as.data.frame(fg2); fgo$leadingEdge <- sapply(fg2$leadingEdge, paste, collapse=";")
write.csv(fgo, file.path(path.expand(OUT),"F4_GSEA_chromatin_depthmatched.csv"), row.names=FALSE)

# ============================================================
# 4. per-cell depth as a covariate
# ============================================================
cat("\n########## 4. motif score ~ group + depth, cell level ##########\n")
cat("  (donor is confounded with group at 2 v 2, so this is descriptive:\n")
cat("   it asks whether the group difference survives adjusting for per-cell depth)\n")
cat(sprintf("  %-12s %14s %14s\n","family","beta_group_raw","beta_group_adj"))
for (f in names(FAM)) {
  ids <- intersect(pick(FAM[[f]]), rownames(cvm))
  if (!length(ids)) next
  y <- colMeans(cvm[ids, , drop=FALSE])
  g <- factor(ifelse(dn %in% lo, "LOW","HIGH"), levels=c("HIGH","LOW"))
  d0 <- coef(lm(y ~ g))[2]
  d1 <- coef(lm(y ~ g + log10(md$nCount_ATAC[sel])))[2]
  cat(sprintf("  %-12s %+14.3f %+14.3f\n", f, d0, d1))
}
cat("  -> a coefficient that shrinks toward zero after adjustment was depth-driven\n")

# ============================================================
# 5. verdict
# ============================================================
cat("\n########## 5. verdict ##########\n")
ap <- fam_tab[fam_tab$family=="AP-1", ]
tl <- fam_tab[fam_tab$family=="TCF/LEF", ]
nf <- fam_tab[fam_tab$family=="NF-kB", ]
if (nrow(ap)) cat(sprintf("  AP-1    raw %+0.3f -> matched %+0.3f\n", ap$raw_mean, ap$dm_mean))
if (nrow(tl)) cat(sprintf("  TCF/LEF raw %+0.3f -> matched %+0.3f\n", tl$raw_mean, tl$dm_mean))
if (nrow(nf)) cat(sprintf("  NF-kB   raw %+0.3f -> matched %+0.3f\n", nf$raw_mean, nf$dm_mean))
cat("\n  TECHNICAL if the AP-1/TNFa reversal collapses after depth matching.\n")
cat("  BIOLOGICAL if it persists -> report the discordance honestly in the Discussion\n")
cat("  and restrict F4 to the chromatin features that do agree with Fig 3.\n")
cat("\nsaved ->", OUT, "\n")
