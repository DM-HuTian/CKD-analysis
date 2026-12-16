# ============================================================
# F4 — chromatin support for the Figure 3 senescence programme
#
# Design constraint: 2 HIGH vs 2 LOW donors. Donor-level permutation cannot
# reach significance (minimum P = 1/6), so NO donor-level P value is reported.
# The inferential units used here are GENES and MOTIFS, exactly as in Fig. 3
# panels c-d, which is what makes the two figures comparable.
#
#   1. setup: donors, mGFR, CD8 cells, label-transfer quality
#   2. gene activity (GA) of the Fig. 3 gene sets in CD8
#   3. CROSS-MODALITY: does chromatin move with RNA across all genes?
#      Spearman of RNA log2FC vs ATAC GA log2FC, plus GSEA on the ATAC ranking
#   4. chromVAR motifs: NF-kB, AP-1 and TCF/LEF families
#   5. verdict
#
# Requires the Fig. 3 DEG table (F3_CD8_DEG_DESeq2.csv).
# Self-contained. Paste whole file into R.
# ============================================================
F4_VERSION <- "v2  senescence-aligned"
cat("\n>>> Figure 4", F4_VERSION, "<<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Signac); library(dplyr)
  library(Matrix); library(fgsea); library(msigdbr)
})
ATAC_RDS <- "~/brain/HIAC_v2_output/05_scATAC/44G_atac_with_links.rds"
F3DIR <- "~/brain/HIAC_v2_output/REBUILD/F3"
OUT   <- "~/brain/HIAC_v2_output/REBUILD/F4"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)
SCORE_MIN <- 0.30

if (!exists("aobj") || !inherits(aobj,"Seurat")) aobj <- readRDS(path.expand(ATAC_RDS))
md <- aobj@meta.data
md$.donor <- as.character(md$sample); md$.lab <- as.character(md$predicted.id)

# ============================================================
# 1. setup
# ============================================================
cat("\n########## 1. setup ##########\n")
info <- md %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(cells=dplyr::n(), mGFR=dplyr::first(mGFR),
                   group=dplyr::first(as.character(group)),
                   medFrag=stats::median(nCount_ATAC), .groups="drop")
print(as.data.frame(info), row.names=FALSE)
is_cd8 <- grepl("CD8", md$.lab); is_ok <- md$prediction.score.max >= SCORE_MIN
cat(sprintf("\n  label-transfer score: median %.2f | >=%.2f keeps %.0f%%\n",
            median(md$prediction.score.max), SCORE_MIN, 100*mean(is_ok)))
cat("  CD8 cells per donor:\n"); print(table(md$.donor[is_cd8 & is_ok]))
hi <- info$.donor[info$group=="HIGH"]; lo <- info$.donor[info$group=="LOW"]
cat(sprintf("  HIGH: %s | LOW: %s\n", paste(hi,collapse=" "), paste(lo,collapse=" ")))
cat("  NOTE 2 vs 2 -> no donor-level P values anywhere in this figure\n")

# ============================================================
# 2. gene activity of the Fig 3 gene sets, in CD8
# ============================================================
cat("\n########## 2. Fig 3 gene sets, chromatin gene activity in CD8 ##########\n")
stopifnot("GA" %in% names(aobj@assays))
ga <- GetAssayData(aobj, assay="GA", layer="data")
if (all(is.na(ga[1,]))) ga <- GetAssayData(aobj, assay="GA", slot="data")
sel <- which(is_cd8 & is_ok); dn <- md$.donor[sel]
cat(sprintf("  CD8 cells used: %d | GA features: %d\n", length(sel), nrow(ga)))

AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
ISR_G <- c("PPP1R15A","GADD45B","ERN1","DDIT3","ATF3","ATF4","XBP1","HSPA5","HERPUD1","EIF2AK3")
NFKB_G<- c("FOS","FOSB","JUN","JUNB","EGR1","DUSP1","NR4A1","IER2","NFKBIA","KLF6","ZFP36")
re <- msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:REACTOME")
SASP_G <- unique(re$gene_symbol[re$gs_name=="REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP"])
SETS <- list(`naive/stemness`=AGING_DN, `SASP`=SASP_G,
             `stress (ISR)`=ISR_G, `NF-kB / IEG`=NFKB_G)

gmean <- function(g, cells) mean(Matrix::colMeans(ga[g, cells, drop=FALSE]), na.rm=TRUE)
cat(sprintf("\n  %-16s %6s %9s %9s %10s\n","set","genes","HIGH","LOW","LOW - HIGH"))
gtab <- dplyr::bind_rows(lapply(names(SETS), function(sn){
  g <- intersect(SETS[[sn]], rownames(ga)); if (length(g) < 5) return(NULL)
  dvals <- sapply(info$.donor, function(d) gmean(g, colnames(aobj)[sel][dn==d]))
  h <- mean(dvals[info$group=="HIGH"]); l <- mean(dvals[info$group=="LOW"])
  cat(sprintf("  %-16s %6d %+9.4f %+9.4f %+10.4f\n", sn, length(g), h, l, l-h))
  data.frame(set=sn, n_genes=length(g), HIGH=h, LOW=l, delta=l-h,
             t(setNames(dvals, info$.donor)))
}))
write.csv(gtab, file.path(path.expand(OUT),"F4_GA_setscores.csv"), row.names=FALSE)
cat("  expected if chromatin agrees with RNA: SASP/ISR/NF-kB positive delta,\n")
cat("  naive/stemness negative delta\n")

# ============================================================
# 3. CROSS-MODALITY concordance across all genes
# ============================================================
cat("\n########## 3. cross-modality: RNA log2FC vs chromatin log2FC ##########\n")
degf <- file.path(path.expand(F3DIR),"F3_CD8_DEG_DESeq2.csv")
if (!file.exists(degf)) stop("run F3_figure_v8_complete.R first (needs F3_CD8_DEG_DESeq2.csv)")
deg <- read.csv(degf, stringsAsFactors=FALSE)

# per-donor mean GA, then LOW - HIGH per gene (log scale already)
cells_by_d <- lapply(info$.donor, function(d) colnames(aobj)[sel][dn==d])
names(cells_by_d) <- info$.donor
gam <- sapply(info$.donor, function(d) Matrix::rowMeans(ga[, cells_by_d[[d]], drop=FALSE]))
keep <- Matrix::rowSums(gam > 0) == ncol(gam) & Matrix::rowMeans(gam) > 0.02
gam <- gam[keep, , drop=FALSE]
atac_fc <- rowMeans(gam[, lo, drop=FALSE]) - rowMeans(gam[, hi, drop=FALSE])
cat(sprintf("  genes with usable gene activity: %d\n", length(atac_fc)))

sh <- intersect(names(atac_fc), deg$gene)
r_all <- cor(deg$log2FoldChange[match(sh, deg$gene)], atac_fc[sh], method="spearman")
top   <- sh[sh %in% deg$gene[deg$pvalue < 0.01]]
r_top <- cor(deg$log2FoldChange[match(top, deg$gene)], atac_fc[top], method="spearman")
cat(sprintf("  shared genes: %d | rho(all) = %+.3f | rho(RNA P<0.01 genes, n=%d) = %+.3f\n",
            length(sh), r_all, length(top), r_top))
cat("  positive rho = chromatin moves in the same direction as RNA\n")
ct <- suppressWarnings(cor.test(deg$log2FoldChange[match(sh, deg$gene)], atac_fc[sh], method="spearman"))
cat(sprintf("  across-gene test: rho = %+.3f, P = %.3g  (n = %d genes, NOT donors)\n",
            ct$estimate, ct$p.value, length(sh)))

# GSEA on the ATAC ranking, same gene sets as Fig 3 panel d
cat("\n  -- GSEA on the chromatin ranking (same sets as Fig 3d) --\n")
gsets <- function(coll, sub=NULL){ d <- if (is.null(sub)) msigdbr(species="Homo sapiens", collection=coll)
  else msigdbr(species="Homo sapiens", collection=coll, subcollection=sub); split(d$gene_symbol, d$gs_name) }
HALL <- gsets("H"); REAC <- gsets("C2","CP:REACTOME"); CGP <- gsets("C2","CGP")
CGP <- CGP[grepl("SAUL_SEN_MAYO|AGING|SENESCEN", names(CGP), ignore.case=TRUE)]
allset <- c(HALL, CGP, REAC[sapply(REAC,length)>=15])
rk <- sort(atac_fc[is.finite(atac_fc)], decreasing=TRUE)
allset <- allset[sapply(allset, function(s) length(intersect(s, names(rk))) >= 10)]
set.seed(1)
fg <- suppressWarnings(fgsea(allset, rk, minSize=10, maxSize=500, nPermSimple=10000, eps=0))
WANT <- c("REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP","SAUL_SEN_MAYO",
          "HALLMARK_TNFA_SIGNALING_VIA_NFKB","HALLMARK_INFLAMMATORY_RESPONSE",
          "REACTOME_RESPONSE_OF_EIF2AK4_GCN2_TO_AMINO_ACID_DEFICIENCY","MA_RAT_AGING_UP")
w <- as.data.frame(fg[fg$pathway %in% WANT, c("pathway","NES","pval","padj","size")])
print(w[order(w$pval), ], row.names=FALSE)
cat("  positive NES = the set opens up as kidney function worsens, matching Fig 3\n")
fgo <- as.data.frame(fg); fgo$leadingEdge <- sapply(fg$leadingEdge, paste, collapse=";")
write.csv(fgo, file.path(path.expand(OUT),"F4_GSEA_chromatin.csv"), row.names=FALSE)
write.csv(data.frame(gene=names(atac_fc), atac_fc=as.numeric(atac_fc)),
          file.path(path.expand(OUT),"F4_gene_activity_fc.csv"), row.names=FALSE)

# ============================================================
# 4. chromVAR motifs, families aligned to Fig 3
# ============================================================
cat("\n########## 4. chromVAR motif families ##########\n")
cv <- GetAssayData(aobj, assay="chromvar", layer="data")
if (all(is.na(cv[1,]))) cv <- GetAssayData(aobj, assay="chromvar", slot="data")
rn <- rownames(cv); RN <- toupper(rn)
FAM <- list(
  `NF-kB`      = c("NFKB1","NFKB2","REL","RELA","RELB"),
  `AP-1`       = c("FOS","FOSB","FOSL1","FOSL2","JUN","JUNB","JUND","BATF","BATF3"),
  `TCF/LEF`    = c("TCF7","TCF7L1","TCF7L2","LEF1"),
  `stress/ATF` = c("ATF3","ATF4","ATF2","DDIT3","XBP1","CEBPB","CEBPG"))
pick <- function(v) rn[RN %in% toupper(v) |
                       RN %in% toupper(paste0(rep(v, each=3), c("(VAR.2)","(VAR.3)","(VAR.4)")))]
cvm <- as.matrix(cv[, colnames(aobj)[sel], drop=FALSE])
dm  <- sapply(info$.donor, function(d) rowMeans(cvm[, dn==d, drop=FALSE], na.rm=TRUE))
colnames(dm) <- info$.donor
dm  <- dm[!apply(dm,1,function(v) any(is.na(v))), , drop=FALSE]
delta <- rowMeans(dm[, lo, drop=FALSE]) - rowMeans(dm[, hi, drop=FALSE])   # LOW - HIGH
bgpos <- mean(delta > 0)
cat(sprintf("  background: %d motifs, mean delta %+0.3f, %.0f%% positive\n",
            length(delta), mean(delta), 100*bgpos))
cat(sprintf("\n  %-12s %5s %11s %14s %s\n","family","n","mean delta","pos/n","vs background P"))
mtab <- dplyr::bind_rows(lapply(names(FAM), function(f){
  ids <- pick(FAM[[f]]); d <- delta[names(delta) %in% ids]; if (!length(d)) return(NULL)
  bt <- binom.test(sum(d>0), length(d), bgpos)
  cat(sprintf("  %-12s %5d %+11.3f %8d/%-4d %14.3f\n",
              f, length(d), mean(d), sum(d>0), length(d), bt$p.value))
  data.frame(family=f, n=length(d), mean_delta=mean(d), pos=sum(d>0), P_vs_bg=bt$p.value,
             motifs=paste(sort(ids), collapse=";"))
}))
write.csv(mtab, file.path(path.expand(OUT),"F4_motif_families.csv"), row.names=FALSE)
mall <- data.frame(motif=names(delta), delta=as.numeric(delta))
mall$family <- sapply(mall$motif, function(x){
  f <- names(FAM)[sapply(FAM, function(v) toupper(x) %in% toupper(v) |
        grepl(paste0("^",paste(toupper(v),collapse="$|^"),"$"), toupper(sub("\\(.*","",x))))]
  if (length(f)) f[1] else "other" })
write.csv(mall[order(-mall$delta), ], file.path(path.expand(OUT),"F4_motif_delta_all.csv"), row.names=FALSE)
cat("  positive delta = motif more accessible at LOW mGFR\n")
cat("  expected if chromatin matches Fig 3: NF-kB and AP-1 positive, TCF/LEF negative\n")

# ============================================================
# 5. verdict
# ============================================================
cat("\n########## 5. verdict ##########\n")
cat(sprintf("  cross-modality gene concordance : rho = %+.3f (n = %d genes)\n", r_all, length(sh)))
sasp_row <- w[w$pathway=="REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP", ]
if (nrow(sasp_row))
  cat(sprintf("  SASP in chromatin              : NES %+0.2f, padj %.3g\n",
              sasp_row$NES[1], sasp_row$padj[1]))
cat("  SUPPORTED if the gene-level concordance is positive and the senescence /\n")
cat("  NF-kB sets open at low mGFR. Report direction and gene-level statistics only;\n")
cat("  2 vs 2 donors cannot support a donor-level claim.\n")
cat("\nsaved ->", OUT, "\n")
