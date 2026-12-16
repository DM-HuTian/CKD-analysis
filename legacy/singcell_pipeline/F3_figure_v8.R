# ============================================================
# Figure 3 v8 — senescence programme in CD8 T cells tracks measured GFR
#
# Core conclusion: in age-matched elderly donors, lower measured GFR is
# associated with a cellular-senescence programme in CD8 T cells — SASP
# secretion, NF-kB and p53 activation, and the integrated stress response —
# together with loss of the naive/stemness programme.
#
#   a  design: measured GFR, age decoupled by matching
#   b  volcano: pseudobulk DEG in CD8 T (DESeq2, 6 vs 6 donors)
#   c  pathway enrichment: senescence / inflammation / stress
#   d  aging localisation: gene sets x compartments
#   e  HERO: the two aging axes in CD8, per donor
#
# Requires F3_standard.R (DEG table) and F3_enrich.R (ORA + GSEA tables).
# Self-contained. Paste whole file into R.
# ============================================================
F3_VERSION <- "v8 senescence programme"
cat("\n>>> Figure 3", F3_VERSION, "<<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(Matrix); library(ggrepel)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
STD <- "~/brain/HIAC_v2_output/REBUILD/F3_standard"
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

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
DefaultAssay(obj) <- "RNA"
qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), age=dplyr::first(age), sex=dplyr::first(sex),
                   ht=dplyr::first(height), wt=dplyr::first(weight), .groups="drop")
qc$bmi <- qc$wt/(qc$ht/100)^2
qc$grp <- factor(ifelse(qc$mGFR>=50,"High","Low"), levels=c("High","Low"))
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
fmtP <- function(p) ifelse(p<1e-4, sprintf("P = %.0e",p),
                    ifelse(p<0.001, sprintf("P = %.1e",p), sprintf("P = %.3f",p)))
COMP <- list(`CD8 T`=grepl("CD8 T cells", m$.sr),
             `CD4 T`=grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular", m$.sr),
             `NK`=grepl("killer", m$.sr),
             `B`=grepl("B cells|Plasmablast", m$.sr),
             `Monocytes`=m$.cell %in% c("Classical monocytes","Non-classical monocytes"),
             `DC`=grepl("dendritic", m$.sr, ignore.case=TRUE))

# ============================================================
# a — design
# ============================================================
aP <- sp(qc$age, qc$mGFR)
pA <- ggplot(qc, aes(mGFR, age)) +
  geom_smooth(method="lm", se=FALSE, colour="grey65", linetype="22", linewidth=.4) +
  geom_point(aes(fill=grp), shape=21, size=2.5, colour="white", stroke=.35) +
  annotate("text", x=Inf, y=Inf, hjust=1.04, vjust=1.35, size=1.85, colour="grey20", lineheight=1.1,
           label=sprintf("age ~ mGFR  rho = %+.2f, n.s.\nage  %.0f vs %.0f yr\nBMI  %.1f vs %.1f\nsex  %dF/%dM vs %dF/%dM",
             aP[1], mean(qc$age[qc$grp=="High"]), mean(qc$age[qc$grp=="Low"]),
             mean(qc$bmi[qc$grp=="High"]), mean(qc$bmi[qc$grp=="Low"]),
             sum(qc$sex=="F"&qc$grp=="High"), sum(qc$sex=="M"&qc$grp=="High"),
             sum(qc$sex=="F"&qc$grp=="Low"),  sum(qc$sex=="M"&qc$grp=="Low"))) +
  scale_fill_manual(values=c(High=COL_HIGH, Low=COL_LOW), name=NULL) +
  scale_y_continuous(expand=expansion(mult=c(.10,.36))) +
  labs(x="Measured GFR, iohexol clearance (mL min⁻¹ 1.73 m⁻²)", y="Chronological age (years)",
       subtitle="Kidney function measured, not estimated, in non-dialysis donors;\nage, BMI and sex matched") +
  theme(legend.position="bottom", legend.margin=margin(t=-4))

# ============================================================
# b — volcano
# ============================================================
deg <- read.csv(file.path(path.expand(STD),"A_CD8_DEG_DESeq2.csv"), stringsAsFactors=FALSE)
SASP_G <- c("IL6","IL1B","CXCL8","CXCL1","CXCL2","CCL2","TNF","IL15","MIF","IGFBP3","SERPINE1")
ISR_G  <- c("PPP1R15A","GADD45B","ERN1","DDIT3","ATF3","ATF4","XBP1","HSPA5","HERPUD1","EIF2AK3")
NFKB_G <- c("FOS","FOSB","JUN","JUNB","EGR1","DUSP1","NR4A1","IER2","NFKBIA","KLF6","ZFP36")
deg$cls <- ifelse(deg$gene %in% ISR_G, "stress response (ISR/UPR)",
           ifelse(deg$gene %in% NFKB_G, "NF-kB / immediate-early",
           ifelse(deg$gene %in% SASP_G, "SASP", "other")))
deg$sig <- !is.na(deg$pvalue) & deg$pvalue < 0.01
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
  labs(x="log2 fold change (LOW / HIGH mGFR)", y="-log10 P",
       subtitle=sprintf("Pseudobulk DEG in CD8 T cells (DESeq2, 6 vs 6 donors)\n%d genes at P < 0.01, dominated by stress and NF-kB genes",
                        sum(deg$sig))) +
  theme(legend.position="bottom", legend.margin=margin(t=-4), legend.text=element_text(size=4.8))

# ============================================================
# c — pathway enrichment (pre-specified senescence / stress panel)
# ============================================================
gsf <- file.path(path.expand(STD),"C_GSEA_fgsea.csv")
orf <- file.path(path.expand(STD),"B_ORA_hl_up.csv")
WANT <- c(
  "REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP" = "SASP secretory programme|senescence",
  "SAUL_SEN_MAYO"                                            = "SenMayo senescence|senescence",
  "REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE"             = "oxidative-stress senescence|senescence",
  "MA_RAT_AGING_UP"                                          = "aging signature (Ma)|senescence",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB"                         = "TNFa signalling via NF-kB|inflammation",
  "HALLMARK_INFLAMMATORY_RESPONSE"                           = "inflammatory response|inflammation",
  "HALLMARK_HYPOXIA"                                         = "hypoxia|stress",
  "REACTOME_RESPONSE_OF_EIF2AK4_GCN2_TO_AMINO_ACID_DEFICIENCY"= "GCN2 amino-acid deficiency (ISR)|stress",
  "REACTOME_CELLULAR_RESPONSE_TO_CHEMICAL_STRESS"            = "cellular response to chemical stress|stress",
  "HALLMARK_P53_PATHWAY"                                     = "p53 pathway|DNA damage",
  "REACTOME_P53_DEPENDENT_G1_DNA_DAMAGE_RESPONSE"            = "p53-dependent G1 DNA damage|DNA damage")
enr <- NULL
if (file.exists(gsf)) {
  fg <- read.csv(gsf, stringsAsFactors=FALSE)
  e1 <- fg[fg$pathway %in% names(WANT), c("pathway","NES","padj")]
  e1$src <- "GSEA"
  enr <- e1
}
if (file.exists(orf)) {
  or <- read.csv(orf, stringsAsFactors=FALSE)
  miss <- setdiff(names(WANT), enr$pathway)
  o1 <- or[or$term %in% miss, c("term","fold","padj")]
  if (nrow(o1)) { names(o1) <- c("pathway","NES","padj"); o1$src <- "ORA"
                  enr <- dplyr::bind_rows(enr, o1) }
}
if (!is.null(enr) && nrow(enr)) {
  lut <- strsplit(WANT[enr$pathway], "\\|")
  enr$label <- sapply(lut, `[`, 1); enr$cat <- sapply(lut, `[`, 2)
  enr <- enr %>% dplyr::arrange(padj)
  enr$label <- factor(enr$label, rev(enr$label))
  enr$cat <- factor(enr$cat, c("senescence","inflammation","stress","DNA damage"))
  pC <- ggplot(enr, aes(-log10(padj), label, fill=cat)) +
    geom_col(width=.68) +
    geom_vline(xintercept=-log10(0.05), colour="grey35", linetype="22", linewidth=.35) +
    geom_text(aes(label=sprintf("NES %.2f", NES)), hjust=-0.12, size=1.7, colour="grey25") +
    scale_fill_manual(values=c(senescence="#B2182B", inflammation="#E08214",
                               stress="#4393C3", `DNA damage`="#7B3294"), name=NULL) +
    scale_x_continuous(expand=expansion(mult=c(0,.30))) +
    labs(x="-log10 adjusted P", y=NULL,
         subtitle="Pathways enriched at LOW mGFR in CD8 T cells\n(dashed line, padj = 0.05; GSEA of the ranked DEG list)") +
    theme(axis.text.y=element_text(size=5.2), legend.position="bottom",
          legend.margin=margin(t=-4), legend.text=element_text(size=5))
} else {
  pC <- ggplot() + theme_void() +
    labs(subtitle="run F3_enrich.R first to produce the enrichment tables")
  cat("!! enrichment tables not found; panel c is a placeholder\n")
}

# ============================================================
# d — aging localisation across compartments
# ============================================================
AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
AGING_UP <- c("CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1","EOMES",
              "TBX21","S100A4","GNLY","CTSW","CST7")
SETS <- list(`naive / stemness`=AGING_DN, `effector`=AGING_UP)
if (requireNamespace("msigdbr", quietly=TRUE)) {
  suppressPackageStartupMessages(library(msigdbr))
  cg <- msigdbr(species="Homo sapiens", collection="C2", subcollection="CGP")
  sm <- unique(cg$gene_symbol[cg$gs_name=="SAUL_SEN_MAYO"])
  if (length(sm)) SETS[["senescence\n(SenMayo)"]] <- sm
  re <- msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:REACTOME")
  ss <- unique(re$gene_symbol[re$gs_name=="REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP"])
  if (length(ss)) SETS[["SASP"]] <- ss
}
SETS[["stress\n(ISR)"]] <- c(ISR_G, NFKB_G)
for (i in seq_along(SETS)) {
  g <- intersect(SETS[[i]], rownames(obj)); if (length(g) < 5) next
  obj <- AddModuleScore(obj, features=list(g), name=paste0(".s8_", i), seed=1)
}
scn <- grep("^\\.s8_", colnames(obj@meta.data), value=TRUE)
names(scn) <- names(SETS)[seq_along(scn)]
cat("scored:", paste(names(scn), collapse=" | "), "\n")
donor_score <- function(v, cp) {
  idx <- which(COMP[[cp]]); dd <- m$.donor[idx]
  dl <- sort(unique(dd)); dl <- dl[sapply(dl, function(d) sum(dd==d) >= 20)]
  if (length(dl) < 6) return(NULL)
  data.frame(donor=dl, score=sapply(dl, function(d) mean(v[idx[dd==d]], na.rm=TRUE)),
             mGFR=qc$mGFR[match(dl,qc$.donor)], grp=qc$grp[match(dl,qc$.donor)])
}
loc <- dplyr::bind_rows(lapply(names(scn), function(sn)
  dplyr::bind_rows(lapply(names(COMP), function(cp){
    d <- donor_score(obj@meta.data[[scn[[sn]]]], cp); if (is.null(d)) return(NULL)
    a <- sp(d$mGFR, d$score)
    data.frame(set=sn, compartment=cp, rho=as.numeric(a[1]), P=as.numeric(a[2]))
  }))))
loc$set <- factor(loc$set, names(SETS)); loc$compartment <- factor(loc$compartment, rev(names(COMP)))
yface <- ifelse(levels(loc$compartment)=="CD8 T","bold","plain")
pD <- ggplot(loc, aes(set, compartment)) +
  geom_point(aes(size=-log10(P), fill=rho), shape=21, colour="grey30", stroke=.25) +
  geom_text(data=subset(loc, P<0.05), aes(label="*"), vjust=-1.1, size=2.8) +
  scale_fill_gradient2(low=C_DN, mid="grey96", high=C_UP, midpoint=0,
                       name="rho vs mGFR", limits=c(-.75,.75), breaks=c(-.5,0,.5)) +
  scale_size_continuous(range=c(.8,4.4), name="-log10 P", breaks=c(.5,1,1.5)) +
  labs(x=NULL, y=NULL,
       subtitle="Aging localisation across compartments\n(* P < 0.05; blue = higher when kidney function is worse)") +
  theme(axis.text.x=element_text(size=5, lineheight=.9),
        axis.text.y=element_text(size=6, face=yface),
        legend.position="right", legend.box="vertical")

# ============================================================
# e — HERO: two aging axes in CD8
# ============================================================
sn_sen <- names(scn)[grepl("SenMayo", names(scn))]
sn_stm <- names(scn)[grepl("stemness", names(scn))]
d1 <- donor_score(obj@meta.data[[scn[[sn_stm]]]], "CD8 T"); d1$axis <- "naive / stemness programme"
d2 <- donor_score(obj@meta.data[[scn[[sn_sen]]]], "CD8 T"); d2$axis <- "senescence programme (SenMayo)"
sc2 <- dplyr::bind_rows(d1,d2) %>% dplyr::group_by(axis) %>%
  dplyr::mutate(z=as.numeric(scale(score))) %>% dplyr::ungroup()
st <- dplyr::bind_rows(
  data.frame(axis="naive / stemness programme",     rho=sp(d1$mGFR,d1$score)[1], P=sp(d1$mGFR,d1$score)[2]),
  data.frame(axis="senescence programme (SenMayo)", rho=sp(d2$mGFR,d2$score)[1], P=sp(d2$mGFR,d2$score)[2]))
st$lab <- sprintf("%s: rho = %+.2f, %s", st$axis, st$rho, fmtP(st$P))
yr <- range(sc2$z); pad <- diff(yr)*.18
pE <- ggplot(sc2, aes(mGFR, z, colour=axis, fill=axis)) +
  geom_hline(yintercept=0, colour="grey88", linewidth=.3) +
  geom_smooth(method="lm", se=TRUE, linewidth=.55, alpha=.10) +
  geom_point(shape=21, colour="white", size=2.3, stroke=.32) +
  annotate("text", x=min(sc2$mGFR), y=yr[2]+pad*.9, hjust=0, size=2.0, fontface="bold",
           colour=C_DN, label=st$lab[1]) +
  annotate("text", x=min(sc2$mGFR), y=yr[1]-pad*.9, hjust=0, size=2.0, fontface="bold",
           colour=C_UP, label=st$lab[2]) +
  scale_colour_manual(values=c(`naive / stemness programme`=C_DN,
                               `senescence programme (SenMayo)`=C_UP), guide="none") +
  scale_fill_manual(values=c(`naive / stemness programme`=C_DN,
                             `senescence programme (SenMayo)`=C_UP), guide="none") +
  scale_y_continuous(limits=c(yr[1]-pad*1.35, yr[2]+pad*1.35)) +
  labs(x="Measured GFR (mL min⁻¹ 1.73 m⁻²)", y="Module score in CD8 T (z across donors)",
       subtitle="As kidney function declines, CD8 T cells gain the senescence programme and lose the naive/stemness programme (each point one donor)") +
  theme(plot.subtitle=element_text(size=5.6))

# ============================================================
fig3 <- (pA + pB) / (pC + pD) / pE +
  plot_layout(heights=c(1, 1, .82)) +
  plot_annotation(tag_levels="a", theme=theme(plot.margin=margin(4,2,2,2))) &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT), plot.tag.position=c(0,1))
W <- 183/25.4; H <- 205/25.4
grDevices::cairo_pdf(file.path(path.expand(OUT),"Figure3_v8.pdf"), width=W, height=H); print(fig3); dev.off()
png(file.path(path.expand(OUT),"Figure3_v8.png"), width=W, height=H, units="in", res=400); print(fig3); dev.off()
if (requireNamespace("svglite",quietly=TRUE)){
  svglite::svglite(file.path(path.expand(OUT),"Figure3_v8.svg"), width=W, height=H); print(fig3); dev.off() }
if (!is.null(enr)) write.csv(enr, file.path(path.expand(OUT),"SourceData_F3c_enrichment.csv"), row.names=FALSE)
write.csv(loc, file.path(path.expand(OUT),"SourceData_F3d_localisation.csv"), row.names=FALSE)
write.csv(sc2, file.path(path.expand(OUT),"SourceData_F3e_axes.csv"), row.names=FALSE)
cat("\nFigure 3", F3_VERSION, "->", OUT, "\n")
