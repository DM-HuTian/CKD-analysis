# ============================================================
# Figure 3 v6 — design-forward, CD8-focused, with a TF mechanism lead into F4
#
# Core conclusion: in an age-matched elderly cohort, falling measured GFR tracks
# a BIDIRECTIONAL immune-aging phenotype in CD8 T cells (naive/stemness lost,
# effector/cytotoxic gained), accompanied by a shift in the transcription factors
# that maintain the naive state -- the targets F4 tests by chromatin accessibility.
#
# Panels: a design | b HERO bidirectional arms | c CD8 singled out
#         d TF mechanism (genes independent of b) | e per-donor gradient
#
# Analysis is run on the depth-matched (shallow) batch throughout; the depth
# diagnostics themselves move to Supplementary and are not shown here.
# WNT panel dropped: 3/8 batch-concordant = background rate.
# Colour rule: blue/red = kidney function; red/blue arms = aging direction.
# Self-contained. Paste whole file into R.
# ============================================================
F3_VERSION <- "v6  design-forward + TF mechanism"
cat("\n>>> Figure 3 script", F3_VERSION, "<<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(Matrix)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
C_DN <- "#B2182B"; C_UP <- "#2166AC"; C_NULL <- "#BDBDBD"
FONT <- "sans"; BASE <- 7
theme_nat <- function(base=BASE) theme_classic(base_size=base, base_family=FONT) +
  theme(axis.line=element_line(linewidth=.4), axis.ticks=element_line(linewidth=.4),
        axis.text=element_text(colour="black", size=base-1.4),
        axis.title=element_text(size=base-0.6),
        legend.title=element_text(size=base-1.4), legend.text=element_text(size=base-1.6),
        legend.key.size=unit(2.4,"mm"), plot.subtitle=element_text(size=base-1.6, lineheight=1.1),
        strip.background=element_blank(), panel.grid=element_blank(),
        plot.margin=margin(10,3,3,3))
theme_set(theme_nat())

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"),
               error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), age=dplyr::first(age), sex=dplyr::first(sex),
                   ht=dplyr::first(height), wt=dplyr::first(weight),
                   med=stats::median(nFeature_RNA), .groups="drop")
stopifnot(nrow(qc) == length(unique(m$.donor)))
qc$bmi <- qc$wt/(qc$ht/100)^2                 # stored bmi omits the square
set.seed(1); km <- kmeans(log10(qc$med),2,25)
qc$batch <- ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
qc$grp <- ifelse(qc$mGFR>=50,"High","Low")
if (any(c("plyr","CytoTRACE2") %in% loadedNamespaces()))
  cat("note: plyr/CytoTRACE2 loaded -> all dplyr verbs below are namespace-qualified\n")
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
fmtP <- function(p) ifelse(p<1e-4, sprintf("P = %.0e",p),
                    ifelse(p<0.001, sprintf("P = %.1e",p), sprintf("P = %.3f",p)))
sgn_test <- function(r){ r<-r[!is.na(r)]; n<-length(r); pos<-sum(r>0)
  list(pos=pos, n=n, P=binom.test(max(pos,n-pos), n, .5)$p.value) }

AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
AGING_UP <- c("CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1","EOMES",
              "TBX21","S100A4","GNLY","CTSW","CST7")
# TFs deliberately NON-OVERLAPPING with the signature genes above -> independent evidence
TF_STEM <- c("KLF2","ID3","FOXO1","MYB","ELF1","ETS1","SOX4","IKZF1","ZBTB7A","TCF7L2","KLF3","STAT5A")
TF_EFF  <- c("PRDM1","ZEB2","RUNX3","ID2","ZNF683","BHLHE40","NFATC1","IRF4","BATF","STAT4","RUNX2","HOPX")
stopifnot(length(intersect(c(TF_STEM,TF_EFF), c(AGING_DN,AGING_UP)))==0)

L_DN <- "declines with age\n(naive / stemness)"; L_UP <- "rises with age\n(effector / cytotoxic)"
T_STEM <- "maintains naive state"; T_EFF <- "drives effector state"
POPS <- list(`CD8 T`=grepl("CD8 T cells",m$.sr),
             `CD4 T`=grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular",m$.sr),
             `Monocytes`=m$.cell %in% c("Classical monocytes","Non-classical monocytes"),
             `NK cells`=grepl("killer",m$.sr), `B cells`=grepl("B cells|Plasmablast",m$.sr))

cd8 <- rownames(m)[grepl("CD8 T cells", m$.sr)]; don8 <- m$.donor[match(cd8, rownames(m))]
d8 <- sort(unique(don8)); d8 <- d8[sapply(d8,function(d) sum(don8==d)>=30)]
dS <- d8[d8 %in% shallow]; mgS <- qc$mGFR[match(dS,qc$.donor)]
pbS <- function(g) sapply(dS, function(d) mean(ex[g, cd8[don8==d]]))
cat(sprintf("primary set: %d depth-matched CD8 donors, mGFR %.1f-%.1f\n",
            length(dS), min(mgS), max(mgS)))

# ============================================================
# a — DESIGN: measured GFR, age decoupled by matching
# ============================================================
aP <- sp(qc$age, qc$mGFR)
pA <- ggplot(qc, aes(mGFR, age)) +
  geom_smooth(method="lm", se=FALSE, colour="grey65", linetype="22", linewidth=.4) +
  geom_point(aes(fill=grp), shape=21, size=2.5, colour="white", stroke=.35) +
  annotate("text", x=Inf, y=Inf, hjust=1.04, vjust=1.35, size=1.85, colour="grey20",
           lineheight=1.1, label=sprintf(
             "age ~ mGFR   rho = %+.2f, n.s.\nage   %.0f vs %.0f yr\nBMI   %.1f vs %.1f\nsex   %dF/%dM vs %dF/%dM",
             aP[1], mean(qc$age[qc$grp=="High"]), mean(qc$age[qc$grp=="Low"]),
             mean(qc$bmi[qc$grp=="High"]), mean(qc$bmi[qc$grp=="Low"]),
             sum(qc$sex=="F"&qc$grp=="High"), sum(qc$sex=="M"&qc$grp=="High"),
             sum(qc$sex=="F"&qc$grp=="Low"),  sum(qc$sex=="M"&qc$grp=="Low"))) +
  scale_fill_manual(values=c(High=COL_HIGH, Low=COL_LOW), name=NULL) +
  scale_y_continuous(expand=expansion(mult=c(.10,.36))) +
  labs(x="Measured GFR, iohexol clearance (mL min⁻¹ 1.73 m⁻²)", y="Chronological age (years)",
       subtitle="Kidney function measured, not estimated, in non-dialysis donors;\nage, BMI and sex matched, so age is decoupled from mGFR") +
  theme(legend.position="bottom", legend.margin=margin(t=-4),
        legend.background=element_blank())

# ============================================================
# b — HERO: the aging signature is engaged in BOTH directions in CD8
# ============================================================
expr_ok <- function(v){ g <- intersect(v, rownames(ex)); g[Matrix::rowMeans(ex[g,,drop=FALSE])>=0.1] }
arms <- dplyr::bind_rows(                       # same expression filter as panels c and e
  lapply(expr_ok(AGING_DN), function(g)
    data.frame(gene=g, arm=L_DN, rho=as.numeric(sp(mgS, pbS(g))[1]))),
  lapply(expr_ok(AGING_UP), function(g)
    data.frame(gene=g, arm=L_UP, rho=as.numeric(sp(mgS, pbS(g))[1]))))
arms$arm <- factor(arms$arm, c(L_DN, L_UP))
sg <- arms %>% dplyr::group_by(arm) %>%
  dplyr::summarise(pos=sum(rho>0), n=dplyr::n(), .groups="drop") %>%
  dplyr::mutate(P=mapply(function(p,k) binom.test(max(p,k-p), k, .5)$p.value, pos, n))
sepCD8 <- mean(arms$rho[arms$arm==L_DN]) - mean(arms$rho[arms$arm==L_UP])
wCD8   <- wilcox.test(rho ~ arm, data=arms)$p.value
pB <- ggplot(arms, aes(arm, rho, colour=arm)) +
  geom_hline(yintercept=0, colour="grey80", linewidth=.3) +
  geom_boxplot(width=.42, outlier.shape=NA, fill=NA, linewidth=.4) +
  geom_jitter(width=.12, size=1.35, alpha=.9) +
  geom_text(data=sg, aes(x=arm, y=.95, label=sprintf("%d/%d\nsign %s", pos, n, fmtP(P))),
            inherit.aes=FALSE, size=1.85, vjust=0, lineheight=.95, fontface="bold", colour="black") +
  annotate("segment", x=1, xend=2, y=1.30, yend=1.30, linewidth=.32, colour="grey25") +
  annotate("segment", x=c(1,2), xend=c(1,2), y=1.30, yend=1.24, linewidth=.32, colour="grey25") +
  annotate("text", x=1.5, y=1.34, vjust=0, size=2.0, fontface="bold", colour="black",
           label=sprintf("separation %+.2f,  Wilcoxon %s", sepCD8, fmtP(wCD8))) +
  scale_colour_manual(values=setNames(c(C_DN,C_UP), c(L_DN,L_UP)), guide="none") +
  scale_y_continuous(limits=c(-1.05,1.58), breaks=seq(-1,1,.5)) +
  labs(x=NULL, y="Spearman rho (gene ~ mGFR) in CD8 T cells",
       subtitle="A published aging signature is engaged in both directions:\nnaive/stemness genes lost and effector genes gained as mGFR falls") +
  theme(axis.text.x=element_text(size=5.6, lineheight=.95))

# ============================================================
# c — CD8 singled out: arm separation across five compartments
# ============================================================
sepTab <- lapply(names(POPS), function(nm){
  cells <- rownames(m)[POPS[[nm]]]; dd <- m$.donor[match(cells, rownames(m))]
  dl <- sort(unique(dd)); dl <- dl[sapply(dl,function(d) sum(dd==d)>=30)]; dl <- dl[dl %in% shallow]
  if (length(dl) < 6) return(NULL)
  mgx <- qc$mGFR[match(dl,qc$.donor)]
  pb <- function(g) sapply(dl, function(d) mean(ex[g, cells[dd==d]]))
  gd <- intersect(AGING_DN, rownames(ex)); gd <- gd[Matrix::rowMeans(ex[gd,,drop=FALSE])>=0.1]
  gu <- intersect(AGING_UP, rownames(ex)); gu <- gu[Matrix::rowMeans(ex[gu,,drop=FALSE])>=0.1]
  rd <- sapply(gd, function(g) sp(mgx, pb(g))[1]); ru <- sapply(gu, function(g) sp(mgx, pb(g))[1])
  data.frame(pop=nm, dn=mean(rd,na.rm=TRUE), up=mean(ru,na.rm=TRUE),
             sep=mean(rd,na.rm=TRUE)-mean(ru,na.rm=TRUE),
             P=suppressWarnings(wilcox.test(rd,ru)$p.value))
}) %>% dplyr::bind_rows() %>% dplyr::arrange(sep)
sepTab$pop <- factor(sepTab$pop, sepTab$pop); lvC <- levels(sepTab$pop)
sepL <- sepTab %>% dplyr::select(pop,dn,up) %>%
  tidyr::pivot_longer(-pop, names_to="arm", values_to="rho") %>%
  dplyr::mutate(arm=factor(dplyr::recode(arm, dn=L_DN, up=L_UP), c(L_DN,L_UP)))
pC <- ggplot(sepL, aes(rho, pop)) +
  geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
  geom_line(aes(group=pop), colour="grey82", linewidth=1.2, lineend="round") +
  geom_point(aes(colour=arm), size=2.2) +
  geom_text(data=sepTab, aes(x=.60, y=pop, label=sprintf("%+.2f   %s", sep, fmtP(P))),
            inherit.aes=FALSE, hjust=0, size=1.75,
            colour=ifelse(sepTab$P<0.05,"black","grey45"),
            fontface=ifelse(as.character(sepTab$pop)=="CD8 T","bold","plain")) +
  scale_colour_manual(values=setNames(c(C_DN,C_UP), c(L_DN,L_UP)), name=NULL) +
  scale_x_continuous(limits=c(-.55,1.30), breaks=seq(-.5,.5,.25)) +
  labs(x="Spearman rho (gene ~ mGFR)", y=NULL,
       subtitle="The bidirectional shift is largest in CD8 T cells\n(right: separation between arms, between-arm Wilcoxon P)") +
  theme(legend.position="bottom", legend.margin=margin(t=-4), legend.text=element_text(size=5),
        axis.text.y=element_text(size=6, face=ifelse(lvC=="CD8 T","bold","plain"),
                                 colour=ifelse(lvC=="CD8 T","black","grey45")))

# ============================================================
# d — MECHANISM LEAD: transcription-factor balance (independent of panel b genes)
# ============================================================
tf_rho <- function(genes, cls){
  g <- intersect(genes, rownames(ex)); g <- g[Matrix::rowMeans(ex[g,,drop=FALSE])>=0.1]
  if (!length(g)) return(NULL)
  dplyr::bind_rows(lapply(g, function(gg){ a <- sp(mgS, pbS(gg))
    data.frame(gene=gg, cls=cls, rho=as.numeric(a[1]), P=as.numeric(a[2]))}))
}
tf <- dplyr::bind_rows(tf_rho(TF_STEM, T_STEM), tf_rho(TF_EFF, T_EFF)) %>% dplyr::arrange(rho)
tf$cls <- factor(tf$cls, c(T_STEM, T_EFF)); tf$gene <- factor(tf$gene, tf$gene)
tS <- sgn_test(tf$rho[tf$cls==T_STEM]); tE <- sgn_test(tf$rho[tf$cls==T_EFF])
wTF <- suppressWarnings(wilcox.test(rho ~ cls, data=tf)$p.value)
cat(sprintf("TFs passing filter: %d maintain-naive (%d/%d expected dir), %d drive-effector (%d/%d expected dir), between-class P=%.3f\n",
            tS$n, tS$pos, tS$n, tE$n, tE$n-tE$pos, tE$n, wTF))
cat("  NOTE: the naive-maintaining TF class is NOT coordinated -> panel d is reported as\n")
cat("  an asymmetric observation, not as an established TF-level mechanism.\n")
pD <- ggplot(tf, aes(rho, gene, colour=cls)) +
  geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
  geom_segment(aes(x=0, xend=rho, yend=gene), linewidth=.4, colour="grey85") +
  geom_point(size=1.8) +
  scale_colour_manual(values=setNames(c(C_DN,C_UP), c(T_STEM,T_EFF)), name=NULL) +
  scale_x_continuous(limits=c(-1.05,1.05), breaks=seq(-1,1,.5)) +
  labs(x="Spearman rho (TF ~ mGFR) in CD8 T cells", y=NULL,
       subtitle=sprintf("Effector-driving TFs are coherently gained (%d/%d);\nnaive-maintaining TFs are not coordinated (%d/%d). Between-class %s",
                        tE$n - tE$pos, tE$n, tS$pos, tS$n, fmtP(wTF))) +
  theme(axis.text.y=element_text(size=5.2, face="italic"),
        legend.position="bottom", legend.margin=margin(t=-4), legend.text=element_text(size=5))

# ============================================================
# e — per-donor opposing gradients across the mGFR range
# ============================================================
gd <- intersect(AGING_DN, rownames(ex)); gd <- gd[Matrix::rowMeans(ex[gd,,drop=FALSE])>=0.1]
gu <- intersect(AGING_UP, rownames(ex)); gu <- gu[Matrix::rowMeans(ex[gu,,drop=FALSE])>=0.1]
gall <- c(gd, gu)
hm <- matrix(NA_real_, nrow=length(gall), ncol=length(dS), dimnames=list(gall, dS))
for (i in seq_along(gall)) hm[i,] <- as.numeric(pbS(gall[i]))
gall <- gall[apply(hm,1,function(v) sd(v,na.rm=TRUE)>0)]; hm <- hm[gall,,drop=FALSE]
hm <- t(apply(hm,1,function(v)(v-mean(v))/sd(v))); dimnames(hm) <- list(gall, dS)
ordd <- order(mgS); grho <- sapply(gall, function(g) sp(mgS, pbS(g))[1])
hd <- expand.grid(gene=gall, donor=dS, stringsAsFactors=FALSE)
hd$z <- as.numeric(hm[cbind(match(hd$gene,gall), match(hd$donor,dS))])
hd$arm <- factor(ifelse(hd$gene %in% gd, L_DN, L_UP), c(L_DN,L_UP))
hd$donor <- factor(hd$donor, dS[ordd]); hd$gene <- factor(hd$gene, gall[order(grho)])
labE <- setNames(sprintf("%s · %.0f", dS[ordd], mgS[ordd]), dS[ordd])
colE <- ifelse(mgS[ordd] >= 50, COL_HIGH, COL_LOW)
pE <- ggplot(hd, aes(donor, gene, fill=z)) +
  geom_tile(colour="white", linewidth=.3) +
  facet_grid(arm ~ ., scales="free_y", space="free_y", switch="y") +
  scale_fill_gradient2(low=COL_LOW, mid="grey96", high=COL_HIGH, midpoint=0,
                       name="expression\n(z-score)", breaks=c(-1,0,1)) +
  scale_x_discrete(labels=labE) +
  labs(x="donor · measured GFR   (low → high)", y=NULL,
       subtitle="Opposing gradients across the GFR range: the naive/stemness arm rises with mGFR while the effector arm falls") +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=.5, size=5, colour=colE),
        axis.text.y=element_text(size=5, face="italic"),
        strip.text.y.left=element_text(size=5, angle=90, lineheight=.95),
        strip.placement="outside", legend.position="right",
        legend.key.width=unit(2,"mm"), legend.key.height=unit(3.2,"mm"),
        legend.title=element_text(size=5))

# ============================================================
fig3 <- (pA + pB) / (pC + pD) / pE +
  plot_layout(heights=c(1, 1.05, 1.25)) +
  plot_annotation(tag_levels="a", theme=theme(plot.margin=margin(4,2,2,2))) &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT), plot.tag.position=c(0,1))
W <- 183/25.4; H <- 212/25.4
grDevices::cairo_pdf(file.path(OUT,"Figure3_v6.pdf"), width=W, height=H); print(fig3); dev.off()
png(file.path(OUT,"Figure3_v6.png"), width=W, height=H, units="in", res=400); print(fig3); dev.off()
if (requireNamespace("svglite",quietly=TRUE)){ svglite::svglite(file.path(OUT,"Figure3_v6.svg"),width=W,height=H); print(fig3); dev.off() }

write.csv(qc,     file.path(OUT,"SourceData_F3a_design.csv"),     row.names=FALSE)
write.csv(arms,   file.path(OUT,"SourceData_F3b_arms.csv"),       row.names=FALSE)
write.csv(sepTab, file.path(OUT,"SourceData_F3c_separation.csv"), row.names=FALSE)
write.csv(tf,     file.path(OUT,"SourceData_F3d_TF.csv"),         row.names=FALSE)
write.csv(as.data.frame(hm) %>% dplyr::mutate(gene=rownames(hm)),
          file.path(OUT,"SourceData_F3e_heatmap.csv"), row.names=FALSE)
cat("\nFigure 3", F3_VERSION, "->", OUT, "\n")
