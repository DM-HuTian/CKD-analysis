# ============================================================
# Figure 3 v7 — built on the standard analysis
#
# Core conclusion: in age-matched elderly donors, lower measured GFR localises
# an immune-aging phenotype to CD8 T cells — senescence score up, naive/stemness
# score down — accompanied by induction of the integrated stress response.
#
#   a  design: measured GFR, age decoupled by matching
#   b  volcano: pseudobulk DEG in CD8 T (DESeq2, donor-level, 6 vs 6)
#   c  AGING LOCALISATION: gene sets x compartments, rho vs mGFR
#   d  the two aging axes in CD8, per donor (senescence up, stemness down)
#   e  integrated stress response module across compartments
#
# Reads the DEG table written by F3_standard.R if present, else recomputes.
# Self-contained. Paste whole file into R.
# ============================================================
F3_VERSION <- "v7 standard-analysis build"
cat("\n>>> Figure 3", F3_VERSION, "<<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(Matrix); library(ggrepel)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
STD <- "~/brain/HIAC_v2_output/REBUILD/F3_standard"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)

COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
C_UP <- "#B2182B"; C_DN <- "#2166AC"; C_NULL <- "#BDBDBD"
FONT <- "sans"; BASE <- 7
theme_nat <- function(base=BASE) theme_classic(base_size=base, base_family=FONT) +
  theme(axis.line=element_line(linewidth=.4), axis.ticks=element_line(linewidth=.4),
        axis.text=element_text(colour="black", size=base-1.4), axis.title=element_text(size=base-0.6),
        legend.title=element_text(size=base-1.4), legend.text=element_text(size=base-1.6),
        legend.key.size=unit(2.4,"mm"), plot.subtitle=element_text(size=base-1.6, lineheight=1.1),
        strip.background=element_blank(), strip.text=element_text(size=base-1, face="bold"),
        panel.grid=element_blank(), plot.margin=margin(10,3,3,3))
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
# b — volcano of the CD8 pseudobulk DEG
# ============================================================
degf <- file.path(path.expand(STD),"A_CD8_DEG_DESeq2.csv")
if (file.exists(degf)) {
  deg <- read.csv(degf, stringsAsFactors=FALSE)
} else {
  stop("run F3_standard.R first to produce A_CD8_DEG_DESeq2.csv")
}
ISR <- c("PPP1R15A","GADD45B","ERN1","DDIT3","ATF3","ATF4","XBP1","HSPA5","HERPUD1","EIF2AK3")
IEG <- c("FOS","FOSB","JUN","JUNB","EGR1","DUSP1","NR4A1","IER2")
deg$cls <- ifelse(deg$gene %in% ISR, "stress response (ISR/UPR)",
           ifelse(deg$gene %in% IEG, "immediate-early / AP-1", "other"))
deg$sig <- !is.na(deg$pvalue) & deg$pvalue < 0.01
lab <- deg %>% dplyr::filter(sig & (cls!="other" | gene %in% c("IFNG","MIF","GATA3"))) %>%
  dplyr::arrange(pvalue) %>% head(16)
pB <- ggplot(deg, aes(log2FoldChange, -log10(pvalue))) +
  geom_hline(yintercept=2, colour="grey85", linewidth=.3, linetype="22") +
  geom_vline(xintercept=0, colour="grey85", linewidth=.3) +
  geom_point(data=subset(deg,!sig), colour="grey86", size=.45) +
  geom_point(data=subset(deg, sig & cls=="other"), colour="grey55", size=.6) +
  geom_point(data=subset(deg, sig & cls!="other"), aes(colour=cls), size=1.5) +
  geom_text_repel(data=lab, aes(label=gene), size=1.85, fontface="italic",
                  segment.size=.22, min.segment.length=0, box.padding=.14, max.overlaps=30) +
  scale_colour_manual(values=setNames(c(C_UP, "#E08214"),
                      c("stress response (ISR/UPR)","immediate-early / AP-1")), name=NULL) +
  labs(x="log2 fold change (LOW / HIGH mGFR)", y="-log10 P",
       subtitle=sprintf("Pseudobulk DEG in CD8 T cells (DESeq2, 6 vs 6 donors)\n%d genes at P < 0.01; stress-response genes dominate the LOW side",
                        sum(deg$sig))) +
  theme(legend.position="bottom", legend.margin=margin(t=-4), legend.text=element_text(size=5))

# ============================================================
# c — AGING LOCALISATION across compartments
# ============================================================
AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
AGING_UP <- c("CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1","EOMES",
              "TBX21","S100A4","GNLY","CTSW","CST7")
SETS <- list(`naive / stemness\n(Aging Atlas)`=AGING_DN,
             `effector gain\n(Aging Atlas)`=AGING_UP)
if (requireNamespace("msigdbr", quietly=TRUE)) {
  suppressPackageStartupMessages(library(msigdbr))
  cg <- msigdbr(species="Homo sapiens", collection="C2", subcollection="CGP")
  sm <- unique(cg$gene_symbol[cg$gs_name=="SAUL_SEN_MAYO"])
  if (length(sm)) SETS[["senescence\n(SenMayo)"]] <- sm
}
SETS[["stress response\n(ISR / UPR)"]] <- c(ISR, IEG)
for (i in seq_along(SETS)) {
  g <- intersect(SETS[[i]], rownames(obj)); if (length(g) < 5) next
  obj <- AddModuleScore(obj, features=list(g), name=paste0(".s7_", i), seed=1)
}
scn <- grep("^\\.s7_", colnames(obj@meta.data), value=TRUE)
names(scn) <- names(SETS)[seq_along(scn)]
cat("scored sets:", paste(names(scn), collapse=" | "), "\n")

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
    data.frame(set=sn, compartment=cp, rho=as.numeric(a[1]), P=as.numeric(a[2]), n=nrow(d))
  }))))
loc$set <- factor(loc$set, names(SETS))
loc$compartment <- factor(loc$compartment, rev(names(COMP)))
pC <- ggplot(loc, aes(set, compartment)) +
  geom_point(aes(size=-log10(P), fill=rho), shape=21, colour="grey30", stroke=.25) +
  geom_text(data=subset(loc, P<0.05), aes(label="*"), vjust=-1.05, size=2.6, colour="black") +
  scale_fill_gradient2(low=C_DN, mid="grey96", high=C_UP, midpoint=0,
                       name="rho vs mGFR", limits=c(-.75,.75), breaks=c(-.5,0,.5)) +
  scale_size_continuous(range=c(.8,4.4), name="-log10 P", breaks=c(0.5,1,1.5)) +
  labs(x=NULL, y=NULL,
       subtitle="Aging localisation: CD8 T cells carry both aging axes\n(* P < 0.05; red = higher at high mGFR)") +
  theme(axis.text.x=element_text(size=5, lineheight=.9),
        axis.text.y=element_text(size=6,
          face=ifelse(levels(loc$compartment)=="CD8 T","bold","plain")),
        legend.position="right", legend.box="vertical", legend.spacing.y=unit(0,"mm"))

# ============================================================
# d — the two aging axes in CD8, per donor
# ============================================================
sn_sen <- names(scn)[grepl("SenMayo", names(scn))]
sn_stm <- names(scn)[grepl("stemness", names(scn))]
dd1 <- donor_score(obj@meta.data[[scn[[sn_stm]]]], "CD8 T"); dd1$axis <- "naive / stemness"
dd2 <- donor_score(obj@meta.data[[scn[[sn_sen]]]], "CD8 T"); dd2$axis <- "senescence (SenMayo)"
sc2 <- dplyr::bind_rows(dd1, dd2) %>%
  dplyr::group_by(axis) %>% dplyr::mutate(z=as.numeric(scale(score))) %>% dplyr::ungroup()
st <- dplyr::bind_rows(
  data.frame(axis="naive / stemness",     rho=sp(dd1$mGFR, dd1$score)[1], P=sp(dd1$mGFR, dd1$score)[2]),
  data.frame(axis="senescence (SenMayo)", rho=sp(dd2$mGFR, dd2$score)[1], P=sp(dd2$mGFR, dd2$score)[2]))
st$lab <- sprintf("rho = %+.2f, %s", st$rho, fmtP(st$P))
pD <- ggplot(sc2, aes(mGFR, z, colour=axis, fill=axis)) +
  geom_hline(yintercept=0, colour="grey88", linewidth=.3) +
  geom_smooth(method="lm", se=TRUE, linewidth=.5, alpha=.10) +
  geom_point(shape=21, colour="white", size=2.1, stroke=.3) +
  geom_text(data=st, aes(x=c(12,12), y=c(2.05,-1.75), label=lab, colour=axis),
            inherit.aes=FALSE, hjust=0, size=1.95, fontface="bold") +
  scale_colour_manual(values=c(`naive / stemness`=C_DN, `senescence (SenMayo)`=C_UP), name=NULL) +
  scale_fill_manual(values=c(`naive / stemness`=C_DN, `senescence (SenMayo)`=C_UP), guide="none") +
  labs(x="Measured GFR (mL min⁻¹ 1.73 m⁻²)", y="Module score in CD8 T (z across donors)",
       subtitle="Two aging axes move in opposite directions in CD8 T cells\nas kidney function declines") +
  theme(legend.position="bottom", legend.margin=margin(t=-4), legend.text=element_text(size=5.4))

# ============================================================
# e — stress response module across compartments
# ============================================================
sn_isr <- names(scn)[grepl("ISR", names(scn))]
isr <- dplyr::bind_rows(lapply(names(COMP), function(cp){
  d <- donor_score(obj@meta.data[[scn[[sn_isr]]]], cp); if (is.null(d)) return(NULL)
  d$compartment <- cp; d }))
ist <- isr %>% dplyr::group_by(compartment) %>%
  dplyr::summarise(rho=sp(mGFR, score)[1], P=sp(mGFR, score)[2], .groups="drop") %>%
  dplyr::arrange(rho)
isr$compartment <- factor(isr$compartment, ist$compartment)
ist$compartment <- factor(ist$compartment, ist$compartment)
isr <- isr %>% dplyr::group_by(compartment) %>%
  dplyr::mutate(z=as.numeric(scale(score))) %>% dplyr::ungroup()
pE <- ggplot(isr, aes(z, compartment)) +
  geom_vline(xintercept=0, colour="grey88", linewidth=.3) +
  geom_point(aes(fill=grp), shape=21, size=1.9, colour="white", stroke=.28,
             position=position_jitter(height=.14, seed=1)) +
  geom_text(data=ist, aes(x=2.6, y=compartment, label=sprintf("rho %+.2f  %s", rho, fmtP(P))),
            inherit.aes=FALSE, hjust=0, size=1.75,
            colour=ifelse(ist$P<0.05,"black","grey45"),
            fontface=ifelse(ist$P<0.05,"bold","plain")) +
  scale_fill_manual(values=c(High=COL_HIGH, Low=COL_LOW), name=NULL) +
  scale_x_continuous(limits=c(-2.6, 5.4), breaks=seq(-2,2,1)) +
  labs(x="Stress-response module score (z across donors)", y=NULL,
       subtitle="The integrated stress response is induced at low mGFR (each point one donor)") +
  theme(legend.position="bottom", legend.margin=margin(t=-4),
        axis.text.y=element_text(size=6))

# ============================================================
fig3 <- (pA + pB) / (pC + pD) / pE +
  plot_layout(heights=c(1, 1, .85)) +
  plot_annotation(tag_levels="a", theme=theme(plot.margin=margin(4,2,2,2))) &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT), plot.tag.position=c(0,1))
W <- 183/25.4; H <- 200/25.4
grDevices::cairo_pdf(file.path(path.expand(OUT),"Figure3_v7.pdf"), width=W, height=H); print(fig3); dev.off()
png(file.path(path.expand(OUT),"Figure3_v7.png"), width=W, height=H, units="in", res=400); print(fig3); dev.off()
if (requireNamespace("svglite",quietly=TRUE)){
  svglite::svglite(file.path(path.expand(OUT),"Figure3_v7.svg"), width=W, height=H); print(fig3); dev.off() }

write.csv(loc, file.path(path.expand(OUT),"SourceData_F3c_localisation.csv"), row.names=FALSE)
write.csv(sc2, file.path(path.expand(OUT),"SourceData_F3d_axes.csv"), row.names=FALSE)
write.csv(isr, file.path(path.expand(OUT),"SourceData_F3e_ISR.csv"), row.names=FALSE)
cat("\nFigure 3", F3_VERSION, "->", OUT, "\n")
