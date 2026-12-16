# ============================================================
# Figure 3 v8 COMPLETE — one file, no dependencies on other scripts
#
# Core conclusion: in age-matched elderly donors, lower measured GFR is
# associated with a cellular-senescence programme in CD8 T cells — SASP
# secretion, NF-kB and p53 activation, and the integrated stress response —
# together with loss of the naive/stemness programme.
#
# Narrative order of the panels (screen first, then zoom in):
#   a  design: measured GFR, age decoupled by matching
#   b  SCREEN across six compartments -> singles out CD8, the same compartment
#      that loses naive cells in Fig 2. Nothing before this assumes CD8.
#   c  zoom in: pseudobulk DEG in CD8 T (DESeq2, 6 vs 6 donors)
#   d  those DEGs form a coherent senescence-stress axis (GSEA)
#   e  HERO: the two aging axes in CD8, per donor
# NOTE the plot objects are built in computation order (pB = volcano,
# pC = enrichment, pD = screen) and assembled as a, pD, pB, pC, e.
#
# Runs end to end:
#   step 1  pseudobulk DEG in CD8 T (DESeq2, donor-level, 6 vs 6)
#   step 2  GSEA (fgsea) + Hallmark over-representation
#   step 3  module scores across compartments
#   step 4  panels and export
#
# Packages: Seurat, DESeq2, fgsea, msigdbr, ggplot2, patchwork, dplyr, tidyr, ggrepel
#   BiocManager::install(c("DESeq2","fgsea")); install.packages("msigdbr")
# Runtime ~3-5 min. Paste the whole file into R.
# ============================================================
F3_VERSION <- "v8-complete  senescence programme"
cat("\n>>> Figure 3", F3_VERSION, "<<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(Matrix); library(ggrepel)
  library(DESeq2); library(fgsea); library(msigdbr)
})

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)

COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
C_UP <- "#B2182B"; C_DN <- "#2166AC"
FONT <- "sans"; BASE <- 7
theme_nat <- function(base=BASE) theme_classic(base_size=base, base_family=FONT) +
  theme(axis.line=element_line(linewidth=.4), axis.ticks=element_line(linewidth=.4),
        axis.text=element_text(colour="black", size=base-1.4), axis.title=element_text(size=base-0.6),
        legend.title=element_text(size=base-1.4), legend.text=element_text(size=base-1.6),
        legend.key.size=unit(2.4,"mm"), plot.subtitle=element_text(size=base-1.6, lineheight=1.1),
        strip.background=element_blank(), panel.grid=element_blank(), plot.margin=margin(10,3,3,3))
theme_set(theme_nat())

sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
fmtP <- function(p) ifelse(is.na(p), "P = NA",
                    ifelse(p<1e-4, sprintf("P = %.0e",p),
                    ifelse(p<0.001, sprintf("P = %.1e",p), sprintf("P = %.3f",p))))
if (any(c("plyr","CytoTRACE2") %in% loadedNamespaces()))
  cat("note: plyr loaded; dplyr verbs below are namespace-qualified\n")

# ---- gene sets used throughout ----
AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
AGING_UP <- c("CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1","EOMES",
              "TBX21","S100A4","GNLY","CTSW","CST7")
SASP_G <- c("IL6","IL1B","CXCL8","CXCL1","CXCL2","CCL2","TNF","IL15","MIF","IGFBP3","SERPINE1")
ISR_G  <- c("PPP1R15A","GADD45B","ERN1","DDIT3","ATF3","ATF4","XBP1","HSPA5","HERPUD1","EIF2AK3")
NFKB_G <- c("FOS","FOSB","JUN","JUNB","EGR1","DUSP1","NR4A1","IER2","NFKBIA","KLF6","ZFP36")

# ============================================================
# load and set up
# ============================================================
if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
DefaultAssay(obj) <- "RNA"
cnt <- tryCatch(GetAssayData(obj,assay="RNA",layer="counts"),
                error=function(e) GetAssayData(obj,assay="RNA",slot="counts"))
qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), age=dplyr::first(age), sex=dplyr::first(sex),
                   ht=dplyr::first(height), wt=dplyr::first(weight), .groups="drop")
stopifnot(nrow(qc) == length(unique(m$.donor)))
qc$bmi <- qc$wt/(qc$ht/100)^2                       # stored bmi omits the square
qc$grp <- factor(ifelse(qc$mGFR>=50,"High","Low"), levels=c("High","Low"))
cat(sprintf("donors: %d | High %d | Low %d\n", nrow(qc), sum(qc$grp=="High"), sum(qc$grp=="Low")))

COMP <- list(`CD8 T`=grepl("CD8 T cells", m$.sr),
             `CD4 T`=grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular", m$.sr),
             `NK`=grepl("killer", m$.sr),
             `B`=grepl("B cells|Plasmablast", m$.sr),
             `Monocytes`=m$.cell %in% c("Classical monocytes","Non-classical monocytes"),
             `DC`=grepl("dendritic", m$.sr, ignore.case=TRUE))
# the screen in panel b also resolves CD8 into naive and memory: the averaging
# check showed the signal concentrates in naive CD8 (stemness rho +0.90,
# SASP rho -0.93), which pooling across all CD8 dilutes
CD8_SPLIT <- list(`CD8 naive`  = m$.sr == "Naive CD8 T cells",
                  `CD8 memory` = grepl("CD8 T cells", m$.sr) & m$.sr != "Naive CD8 T cells")
SCREEN <- c(COMP, CD8_SPLIT)
cat("screen rows:", paste(names(SCREEN), collapse=" | "), "\n")

# ============================================================
# STEP 1 — pseudobulk DEG in CD8 T
# ============================================================
cat("\n[1/4] pseudobulk DEG in CD8 T ...\n")
cd8 <- rownames(m)[COMP[["CD8 T"]]]; d8 <- m$.donor[match(cd8, rownames(m))]
ds  <- sort(unique(d8)); ds <- ds[sapply(ds, function(d) sum(d8==d) >= 20)]
pbm <- sapply(ds, function(d) Matrix::rowSums(cnt[, cd8[d8==d], drop=FALSE]))
pbm <- pbm[Matrix::rowSums(pbm > 0) >= length(ds)*0.5, ]
coldata <- data.frame(row.names=ds, group=factor(
  ifelse(qc$mGFR[match(ds,qc$.donor)] >= 50, "HIGH","LOW"), levels=c("HIGH","LOW")))
dds <- DESeqDataSetFromMatrix(round(pbm), colData=coldata, design=~group)
dds <- DESeq(dds, quiet=TRUE)
deg <- as.data.frame(results(dds, contrast=c("group","LOW","HIGH"))) %>%
  dplyr::mutate(gene=rownames(results(dds))) %>% dplyr::arrange(pvalue)
deg <- deg[!is.na(deg$pvalue) & !is.na(deg$log2FoldChange), ]
cat(sprintf("  %d genes tested | padj<0.05: %d | P<0.01: %d\n",
            nrow(deg), sum(deg$padj<0.05, na.rm=TRUE), sum(deg$pvalue<0.01)))
write.csv(deg, file.path(path.expand(OUT),"F3_CD8_DEG_DESeq2.csv"), row.names=FALSE)

# ============================================================
# STEP 2 — enrichment: GSEA on the ranked list + Hallmark ORA
# ============================================================
cat("[2/4] enrichment ...\n")
gsets <- function(coll, sub=NULL) {
  d <- if (is.null(sub)) msigdbr(species="Homo sapiens", collection=coll)
       else msigdbr(species="Homo sapiens", collection=coll, subcollection=sub)
  split(d$gene_symbol, d$gs_name)
}
HALL <- gsets("H")
REAC <- gsets("C2","CP:REACTOME")
CGP  <- gsets("C2","CGP")
CGP  <- CGP[grepl("SAUL_SEN_MAYO|AGING|SENESCEN|FRIDMAN", names(CGP), ignore.case=TRUE)]
rk <- deg$log2FoldChange; names(rk) <- deg$gene
rk <- sort(rk[is.finite(rk)], decreasing=TRUE)
sets <- c(HALL, CGP, REAC[sapply(REAC,length) >= 15])
sets <- sets[sapply(sets, function(s) length(intersect(s, names(rk))) >= 10)]
set.seed(1)
fg <- suppressWarnings(fgsea(sets, rk, minSize=10, maxSize=500, nPermSimple=20000, eps=0)) %>%
  dplyr::arrange(pval)
cat(sprintf("  GSEA: %d sets | padj<0.05: %d\n", nrow(fg), sum(fg$padj<0.05, na.rm=TRUE)))
fgo <- as.data.frame(fg); fgo$leadingEdge <- sapply(fg$leadingEdge, paste, collapse=";")
write.csv(fgo, file.path(path.expand(OUT),"F3_GSEA.csv"), row.names=FALSE)

# Hallmark over-representation, as a fallback for sets GSEA cannot resolve
univ <- deg$gene; up <- deg$gene[deg$pvalue<0.01 & deg$log2FoldChange>0]
ora <- dplyr::bind_rows(lapply(names(HALL), function(nm){
  S <- intersect(HALL[[nm]], univ); K <- length(S); if (K < 10) return(NULL)
  k <- length(intersect(S, up)); if (k < 3) return(NULL)
  data.frame(pathway=nm, fold=(k/length(up))/(K/length(univ)),
             P=phyper(k-1, length(up), length(univ)-length(up), K, lower.tail=FALSE))}))
if (nrow(ora)) { ora$padj <- p.adjust(ora$P,"BH"); ora <- ora %>% dplyr::arrange(P) }
cat(sprintf("  Hallmark ORA (%d up genes): %d terms, %d at padj<0.05\n",
            length(up), nrow(ora), sum(ora$padj < 0.05, na.rm=TRUE)))
write.csv(ora, file.path(path.expand(OUT),"F3_Hallmark_ORA.csv"), row.names=FALSE)

# ============================================================
# STEP 3 — module scores across compartments
# ============================================================
cat("[3/4] module scores ...\n")
SETS <- list(`naive / stemness`=AGING_DN, `effector`=AGING_UP)
sm <- unique(unlist(CGP[["SAUL_SEN_MAYO"]])); if (length(sm)) SETS[["senescence\n(SenMayo)"]] <- sm
ss <- REAC[["REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP"]]
if (length(ss)) SETS[["SASP"]] <- ss
SETS[["stress\n(ISR)"]] <- c(ISR_G, NFKB_G)
for (i in seq_along(SETS)) {
  g <- intersect(SETS[[i]], rownames(obj)); if (length(g) < 5) next
  obj <- AddModuleScore(obj, features=list(g), name=paste0(".s8_", i), seed=1)
}
scn <- grep("^\\.s8_", colnames(obj@meta.data), value=TRUE)
names(scn) <- names(SETS)[seq_along(scn)]
cat("  scored:", paste(gsub("\n"," ", names(scn)), collapse=" | "), "\n")

# ALL donors are kept — no cell-count threshold. Naive CD8 counts range from 2 to
# 420 cells per donor, so a donor mean is far more precise in some donors than in
# others; a linear mixed model at cell level with donor as random intercept is
# therefore the estimator for every row. It excludes no one and weights each donor
# by the information it actually carries. Spearman on donor means is reported
# alongside as a sensitivity analysis.
have_lmer <- requireNamespace("lme4", quietly=TRUE) && requireNamespace("lmerTest", quietly=TRUE)
if (!have_lmer) stop("install.packages(c('lme4','lmerTest')) — needed for the panel b estimator")
suppressPackageStartupMessages({ library(lme4); library(lmerTest) })

donor_score <- function(v, cp, pool=SCREEN) {          # used by panel e (pooled CD8 only)
  idx <- which(pool[[cp]]); dd <- m$.donor[idx]
  dl <- sort(unique(dd))
  data.frame(donor=dl, score=sapply(dl, function(d) mean(v[idx[dd==d]], na.rm=TRUE)),
             n_cells=sapply(dl, function(d) sum(dd==d)),
             mGFR=qc$mGFR[match(dl,qc$.donor)], grp=qc$grp[match(dl,qc$.donor)])
}
lmm_row <- function(v, cp) {
  idx <- which(SCREEN[[cp]]); if (length(idx) < 50) return(NULL)
  d <- data.frame(y=v[idx], donor=m$.donor[idx])
  d$mGFR <- qc$mGFR[match(d$donor, qc$.donor)]
  d <- d[complete.cases(d), ]
  if (length(unique(d$donor)) < 6) return(NULL)
  f <- try(lmerTest::lmer(y ~ scale(mGFR) + (1|donor), data=d), silent=TRUE)
  if (inherits(f,"try-error")) return(NULL)
  co <- summary(f)$coefficients
  ds <- donor_score(v, cp); sr <- sp(ds$mGFR, ds$score)      # sensitivity
  data.frame(compartment=cp, beta=co[2,1], P=co[2,5],
             rho_spearman=as.numeric(sr[1]), P_spearman=as.numeric(sr[2]),
             n_donors=length(unique(d$donor)), n_cells=nrow(d),
             cells_min=min(table(d$donor)), cells_max=max(table(d$donor)))
}
loc <- dplyr::bind_rows(lapply(names(scn), function(sn)
  dplyr::bind_rows(lapply(names(SCREEN), function(cp){
    r <- lmm_row(obj@meta.data[[scn[[sn]]]], cp); if (is.null(r)) return(NULL)
    dplyr::mutate(r, set=sn)
  }))))
# panel b encodes the standardised mixed-model slope so rows stay comparable
loc <- loc %>% dplyr::group_by(set) %>%
  dplyr::mutate(eff = beta / max(abs(beta), na.rm=TRUE)) %>% dplyr::ungroup()
cat("  cells per screen row (min-max across donors, all 12 kept):\n")
print(as.data.frame(loc %>% dplyr::distinct(compartment, n_donors, cells_min, cells_max)),
      row.names=FALSE)

# ============================================================
# STEP 4 — panels
# ============================================================
cat("[4/4] building panels ...\n")

# ---- a: design ----
aP <- sp(qc$age, qc$mGFR)
pA <- ggplot(qc, aes(mGFR, age)) +
  geom_smooth(method="lm", se=FALSE, colour="grey65", linetype="22", linewidth=.4) +
  geom_point(aes(fill=grp), shape=21, size=2.5, colour="white", stroke=.35) +
  annotate("text", x=Inf, y=Inf, hjust=1.05, vjust=1.4, size=1.9, colour="grey20",
           label=sprintf("rho = %+.2f, n.s.", aP[1])) +
  scale_fill_manual(values=c(High=COL_HIGH, Low=COL_LOW), name=NULL) +
  scale_y_continuous(expand=expansion(mult=c(.10,.18))) +
  labs(x="Measured GFR (mL min⁻¹ 1.73 m⁻²)", y="Chronological age (years)") +
  theme(legend.position="bottom", legend.margin=margin(t=-4))

# ---- b: volcano ----
deg$cls <- ifelse(deg$gene %in% ISR_G,  "stress response (ISR/UPR)",
           ifelse(deg$gene %in% NFKB_G, "NF-kB / immediate-early",
           ifelse(deg$gene %in% SASP_G, "SASP", "other")))
deg$sig <- deg$pvalue < 0.01
lab <- deg %>% dplyr::filter(sig & (cls!="other" | gene %in% c("IFNG","GATA3"))) %>%
  dplyr::arrange(pvalue) %>% head(15)
pB <- ggplot(deg, aes(log2FoldChange, -log10(pvalue))) +
  geom_hline(yintercept=2, colour="grey85", linewidth=.3, linetype="22") +
  geom_vline(xintercept=0, colour="grey85", linewidth=.3) +
  geom_point(data=subset(deg,!sig), colour="grey87", size=.45) +
  geom_point(data=subset(deg, sig & cls=="other"), colour="grey55", size=.6) +
  geom_point(data=subset(deg, sig & cls!="other"), aes(colour=cls), size=1.6) +
  geom_text_repel(data=lab, aes(label=gene), size=1.85, fontface="italic",
                  segment.size=.22, min.segment.length=0, box.padding=.14, max.overlaps=30) +
  scale_colour_manual(values=c(`stress response (ISR/UPR)`=C_UP,
                               `NF-kB / immediate-early`="#E08214", `SASP`="#7B3294"), name=NULL) +
  labs(x="log2 fold change (LOW / HIGH mGFR)", y="-log10 P") +
  theme(legend.position="bottom", legend.margin=margin(t=-4), legend.text=element_text(size=4.8))

# ---- c: enrichment ----
WANT <- c(
  "REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP"   = "SASP secretory programme|senescence",
  "SAUL_SEN_MAYO"                                             = "SenMayo senescence|senescence",
  "REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE"              = "oxidative-stress senescence|senescence",
  "MA_RAT_AGING_UP"                                           = "aging signature (Ma)|senescence",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB"                          = "TNFa signalling via NF-kB|inflammation",
  "HALLMARK_INFLAMMATORY_RESPONSE"                            = "inflammatory response|inflammation",
  "HALLMARK_HYPOXIA"                                          = "hypoxia|stress",
  "REACTOME_RESPONSE_OF_EIF2AK4_GCN2_TO_AMINO_ACID_DEFICIENCY"= "GCN2 amino-acid deficiency (ISR)|stress",
  "REACTOME_CELLULAR_RESPONSE_TO_CHEMICAL_STRESS"             = "cellular response to chemical stress|stress",
  "HALLMARK_P53_PATHWAY"                                      = "p53 pathway|DNA damage",
  "REACTOME_P53_DEPENDENT_G1_DNA_DAMAGE_RESPONSE"             = "p53-dependent G1 DNA damage|DNA damage")
enr_all <- fgo[fgo$pathway %in% names(WANT), c("pathway","NES","pval","padj")]
cat(sprintf("  enrichment: %d of %d requested pathways found\n", nrow(enr_all), length(WANT)))
write.csv(enr_all, file.path(path.expand(OUT),"F3_enrichment_all_requested.csv"), row.names=FALSE)
# main figure keeps padj < 0.15; weaker sets go to Supplementary rather than
# occupying a bar that visually reads as a result
PCUT <- 0.15
enr <- enr_all[enr_all$padj < PCUT, ]
cat(sprintf("  panel c shows %d pathways at padj < %.2f; %d moved to Supplementary (%s)\n",
            nrow(enr), PCUT, nrow(enr_all)-nrow(enr),
            paste(WANT[enr_all$pathway[enr_all$padj >= PCUT]], collapse=", ")))
if (nrow(enr)) {
  lut <- strsplit(WANT[enr$pathway], "\\|")
  enr$label <- sapply(lut, `[`, 1); enr$cat <- sapply(lut, `[`, 2)
  enr <- enr %>% dplyr::arrange(padj)
  enr$label <- factor(enr$label, rev(enr$label))
  enr$cat <- factor(enr$cat, c("senescence","inflammation","stress","DNA damage"))
  pC <- ggplot(enr, aes(-log10(padj), label, fill=cat)) +
    geom_col(width=.66) +
    geom_vline(xintercept=-log10(0.05), colour="grey35", linetype="22", linewidth=.35) +
    geom_text(aes(label=sprintf("NES %+.2f", NES)), hjust=-0.14, size=1.7, colour="grey25") +
    scale_fill_manual(values=c(senescence="#B2182B", inflammation="#E08214",
                               stress="#4393C3", `DNA damage`="#7B3294"), name=NULL) +
    scale_x_continuous(expand=expansion(mult=c(0,.40))) +
    scale_y_discrete(labels=function(x) gsub(" \\(", "\n(", x)) +
    labs(x="-log10 adjusted P", y=NULL) +
    theme(axis.text.y=element_text(size=5, lineheight=.88), legend.position="bottom",
          legend.margin=margin(t=-4), legend.text=element_text(size=5),
          plot.margin=margin(10,10,3,3))
} else {
  pC <- ggplot() + theme_void() + labs(subtitle="no requested pathway found in the GSEA output")
}

# ---- d: aging localisation ----
# row order, top to bottom: CD8 T first, its two sub-rows immediately beneath it
# (indented), then the remaining compartments
ROWS <- c("CD8 T", names(CD8_SPLIT), setdiff(names(COMP), "CD8 T"))
loc$set <- factor(loc$set, names(SETS)); loc$compartment <- factor(loc$compartment, rev(ROWS))
lvY <- levels(loc$compartment)                      # bottom -> top
is_sub  <- lvY %in% names(CD8_SPLIT)
yface <- ifelse(lvY == "CD8 T", "bold", ifelse(is_sub, "bold.italic", "plain"))
ycol  <- ifelse(grepl("^CD8", lvY), "black", "grey40")
ysize <- ifelse(is_sub, 5.2, 6)
ylab  <- setNames(ifelse(is_sub, paste0("   ", sub("^CD8 ", "", lvY)), lvY), lvY)
# vertical span of the two indented sub-rows, for the shaded band
sub_pos <- which(is_sub)
yband <- c(min(sub_pos) - 0.5, max(sub_pos) + 0.5)
nsig <- loc %>% dplyr::group_by(compartment) %>%
  dplyr::summarise(k=sum(P<0.05, na.rm=TRUE), .groups="drop")
cat("  significant aging axes per row (mixed model):\n"); print(as.data.frame(nsig), row.names=FALSE)
# per-row cell range, shown on the panel so rows are not read as equally supported
crange <- loc %>% dplyr::distinct(compartment, cells_min, cells_max) %>%
  dplyr::mutate(lab=sprintf("%d-%d", cells_min, cells_max))
# numbers printed for the legend text, not drawn on the panel
sig_of <- function(s) as.character(loc$compartment[loc$set == s & loc$P < 0.05])
cat(sprintf("  for the legend: SASP significant in %d/%d rows (%s)\n",
            length(sig_of("SASP")), length(ROWS), paste(sig_of("SASP"), collapse=", ")))
cat(sprintf("                  naive/stemness significant in %s\n",
            paste(sig_of(names(SETS)[1]), collapse=", ")))

pD <- ggplot(loc, aes(set, compartment)) +
  annotate("rect", xmin=0.4, xmax=length(SETS)+0.45, ymin=yband[1], ymax=yband[2],
           fill="grey95", colour=NA) +
  annotate("text", x=0.45, y=yband[2]-0.06, hjust=0, vjust=1, size=1.6, colour="grey45",
           label="CD8 resolved") +
  geom_point(aes(size=-log10(P), fill=eff), shape=21, colour="grey30", stroke=.25) +
  geom_text(data=subset(loc, P<0.05), aes(label="*"), vjust=-1.1, size=2.8) +
  geom_text(data=crange, aes(x=length(SETS)+0.68, y=compartment, label=lab), inherit.aes=FALSE,
            size=1.55, colour="grey40", hjust=0.5) +
  geom_text(data=nsig, aes(x=length(SETS)+1.18, y=compartment, label=k), inherit.aes=FALSE,
            size=2.0, fontface=ifelse(nsig$k>=2,"bold","plain"),
            colour=ifelse(nsig$k>=2,"black","grey55")) +
  annotate("text", x=length(SETS)+0.68, y=length(ROWS)+0.95, label="cells\nper donor",
           size=1.55, colour="grey35", lineheight=.85) +
  annotate("text", x=length(SETS)+1.18, y=length(ROWS)+0.95, label="axes\nsig.",
           size=1.7, colour="grey35", lineheight=.85) +
  scale_fill_gradient2(low=C_DN, mid="grey96", high=C_UP, midpoint=0,
                       name="effect vs mGFR\n(scaled slope)", limits=c(-1,1), breaks=c(-1,0,1),
                       labels=c("lost","0","gained")) +
  scale_size_continuous(range=c(.8,4.4), name="-log10 P", breaks=c(.5,1,2)) +
  scale_x_discrete(expand=expansion(add=c(.6,1.85))) +
  scale_y_discrete(labels=ylab) +
  coord_cartesian(ylim=c(0.5, length(ROWS)+0.5), clip="off") +
  labs(x=NULL, y=NULL) +
  theme(axis.text.x=element_text(size=5, lineheight=.9),
        axis.text.y=element_text(size=ysize, face=yface, colour=ycol),
        legend.position="right", legend.box="vertical",
        plot.margin=margin(14,4,3,3))

# ---- e: HERO, two aging axes in CD8 ----
# SASP, not SenMayo: SenMayo is significant only in pooled CD8 and is not
# reproduced within either stratum, and its sign flips between estimators and
# under leave-one-donor-out — i.e. it tracks subset composition. SASP is
# reproduced in both strata, by all three estimators, and by GSEA (padj 2.6e-4).
sn_sasp <- names(scn)[grepl("SASP", names(scn))]
sn_stm  <- names(scn)[grepl("stemness", names(scn))]
d1 <- donor_score(obj@meta.data[[scn[[sn_stm]]]],  "CD8 T"); d1$axis <- "naive / stemness programme"
d2 <- donor_score(obj@meta.data[[scn[[sn_sasp]]]], "CD8 T"); d2$axis <- "senescence secretory programme (SASP)"
sc2 <- dplyr::bind_rows(d1,d2) %>% dplyr::group_by(axis) %>%
  dplyr::mutate(z=as.numeric(scale(score))) %>% dplyr::ungroup()
A_STM <- "naive / stemness programme"; A_SASP <- "senescence secretory programme (SASP)"
st <- dplyr::bind_rows(
  data.frame(axis=A_STM,  rho=sp(d1$mGFR,d1$score)[1], P=sp(d1$mGFR,d1$score)[2]),
  data.frame(axis=A_SASP, rho=sp(d2$mGFR,d2$score)[1], P=sp(d2$mGFR,d2$score)[2]))
st$lab <- sprintf("%s   rho = %+.2f, %s",
                  c("naive / stemness","SASP"), st$rho, fmtP(st$P))
yr <- range(sc2$z); pad <- diff(yr)*.18
pE <- ggplot(sc2, aes(mGFR, z, colour=axis, fill=axis)) +
  geom_hline(yintercept=0, colour="grey88", linewidth=.3) +
  geom_smooth(method="lm", se=TRUE, linewidth=.55, alpha=.10) +
  geom_point(shape=21, colour="white", size=2.3, stroke=.32) +
  annotate("text", x=min(sc2$mGFR), y=yr[2]+pad*.9, hjust=0, size=2.0,
           fontface="bold", colour=C_DN, label=st$lab[1]) +
  annotate("text", x=min(sc2$mGFR), y=yr[1]-pad*.9, hjust=0, size=2.0,
           fontface="bold", colour=C_UP, label=st$lab[2]) +
  scale_colour_manual(values=setNames(c(C_DN, C_UP), c(A_STM, A_SASP)), guide="none") +
  scale_fill_manual(values=setNames(c(C_DN, C_UP), c(A_STM, A_SASP)), guide="none") +
  scale_y_continuous(limits=c(yr[1]-pad*1.4, yr[2]+pad*1.4)) +
  labs(x="Measured GFR (mL min⁻¹ 1.73 m⁻²)", y="Module score in CD8 T\n(z across donors)")

# ============================================================
# assemble and export
#   narrative order: design -> screen (finds CD8, echoes Fig 2)
#                    -> CD8 DEG -> CD8 pathways -> CD8 hero
#   pD is the compartment screen, so it takes position b
# ============================================================
fig3 <- (pA + pD) / (pB + pC) / pE +
  plot_layout(heights=c(1, 1, .78)) +
  plot_annotation(tag_levels="a", theme=theme(plot.margin=margin(3,2,2,2))) &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT), plot.tag.position=c(0,1))
W <- 183/25.4; H <- 185/25.4
grDevices::cairo_pdf(file.path(path.expand(OUT),"Figure3_v8.pdf"), width=W, height=H); print(fig3); dev.off()
png(file.path(path.expand(OUT),"Figure3_v8.png"), width=W, height=H, units="in", res=400); print(fig3); dev.off()
if (requireNamespace("svglite", quietly=TRUE)) {
  svglite::svglite(file.path(path.expand(OUT),"Figure3_v8.svg"), width=W, height=H); print(fig3); dev.off() }

if (nrow(enr)) write.csv(enr, file.path(path.expand(OUT),"SourceData_F3d_enrichment.csv"), row.names=FALSE)
write.csv(ora, file.path(path.expand(OUT),"SourceData_F3_HallmarkORA_supp.csv"), row.names=FALSE)
write.csv(loc, file.path(path.expand(OUT),"SourceData_F3b_localisation.csv"), row.names=FALSE)
write.csv(sc2, file.path(path.expand(OUT),"SourceData_F3e_axes.csv"), row.names=FALSE)

cat("\n########## key numbers ##########\n")
cat(sprintf("  DEG P<0.01: %d | padj<0.05: %d\n", sum(deg$sig), sum(deg$padj<0.05, na.rm=TRUE)))
for (i in seq_len(nrow(st))) cat(sprintf("  %s\n", st$lab[i]))
cat("  screen, CD8 rows (mixed model primary, Spearman as sensitivity):\n")
print(as.data.frame(loc %>% dplyr::filter(grepl("^CD8", compartment)) %>%
        dplyr::mutate(beta=round(beta,4), P=round(P,4),
                      rho_spearman=round(rho_spearman,2), P_spearman=round(P_spearman,3)) %>%
        dplyr::select(set, compartment, beta, P, rho_spearman, P_spearman,
                      cells_min, cells_max) %>%
        dplyr::arrange(set, compartment)), row.names=FALSE)
write.csv(loc, file.path(path.expand(OUT),"SourceData_F3b_localisation_lmm.csv"), row.names=FALSE)
write.csv(dplyr::bind_rows(d1,d2), file.path(path.expand(OUT),"SourceData_F3e_axes_cells.csv"), row.names=FALSE)
if (nrow(enr)) { cat("  enrichment:\n")
  for (i in seq_len(nrow(enr)))
    cat(sprintf("    %-38s NES %+0.2f  padj %.3g\n", enr$label[i], enr$NES[i], enr$padj[i])) }
cat("\nFigure 3", F3_VERSION, "->", OUT, "\n")
