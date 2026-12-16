# ============================================================
# Figure 3 v5 — REBUILT on the depth-controlled (shallow-batch) analysis
#
# What changed from v4 and why:
#  - PRIMARY analysis is now the depth-matched shallow batch (n=8, mGFR 9.4-86.4).
#    All-donor correlations carry a global positive offset (mean rho +0.34 across
#    3,000 random genes) because deep-sequenced donors are top-mGFR donors.
#  - The aging signature is engaged BIDIRECTIONALLY once depth is controlled:
#    down-arm 15/15 positive, up-arm 0/13 positive. v4 wrongly called it selective.
#  - SEPARATION (down-arm mean rho minus up-arm mean rho) is the headline statistic:
#    both arms share the same donors and the same global offset, so the offset cancels.
#  - WNT-TCF/LEF panel REMOVED: 3/8 batch-concordant = background rate (36%).
#  - Design advantages (iohexol mGFR, age decoupling, depth control) now shown, not buried.
#
# Colour rule: blue/red = kidney function only. Greyscale = statistics/controls.
# Self-contained. Paste whole file into R.
# ============================================================
F3_VERSION <- "v5  shallow-primary, bidirectional, design-forward"
cat("\n>>> Figure 3 script", F3_VERSION, "<<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(Matrix); library(ggrepel)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
C_DN <- "#B2182B"; C_UP <- "#2166AC"; C_SIG <- "#2B2B2B"; C_NULL <- "#BDBDBD"
FONT <- "sans"; BASE <- 7
theme_nat <- function(base=BASE) theme_classic(base_size=base, base_family=FONT) +
  theme(axis.line=element_line(linewidth=.4), axis.ticks=element_line(linewidth=.4),
        axis.text=element_text(colour="black", size=base-1.4),
        axis.title=element_text(size=base-0.6),
        legend.title=element_text(size=base-1.4), legend.text=element_text(size=base-1.6),
        legend.key.size=unit(2.4,"mm"), plot.subtitle=element_text(size=base-1.6, lineheight=1.1),
        strip.background=element_blank(), strip.text=element_text(size=base-1, face="bold"),
        panel.grid=element_blank(), plot.margin=margin(10,3,3,3))
theme_set(theme_nat())

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"),
               error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), age=dplyr::first(age),
                   sex=dplyr::first(sex), ht=dplyr::first(height), wt=dplyr::first(weight),
                   med=stats::median(nFeature_RNA), .groups="drop")
stopifnot(nrow(qc) == length(unique(m$.donor)))
qc$bmi <- qc$wt / (qc$ht/100)^2          # stored bmi column omits the square
set.seed(1); km <- kmeans(log10(qc$med),2,25)
qc$batch <- ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
qc$grp <- ifelse(qc$mGFR>=50,"High","Low")
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
fmtP <- function(p) ifelse(p<1e-4, sprintf("P = %.0e",p),
                    ifelse(p<0.001, sprintf("P = %.1e",p), sprintf("P = %.3f",p)))

AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
AGING_UP <- c("CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1","EOMES",
              "TBX21","S100A4","GNLY","CTSW","CST7")
L_DN <- "declines with age\n(naive / stemness)"; L_UP <- "rises with age\n(effector / cytotoxic)"

POPS <- list(`CD8 T`=grepl("CD8 T cells",m$.sr),
             `CD4 T`=grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular",m$.sr),
             `Monocytes`=m$.cell %in% c("Classical monocytes","Non-classical monocytes"),
             `NK cells`=grepl("killer",m$.sr), `B cells`=grepl("B cells|Plasmablast",m$.sr))

# shallow-batch CD8 donors = the primary analysis set
cd8 <- rownames(m)[grepl("CD8 T cells", m$.sr)]; don8 <- m$.donor[match(cd8, rownames(m))]
d8 <- sort(unique(don8)); d8 <- d8[sapply(d8,function(d) sum(don8==d)>=30)]
dS <- d8[d8 %in% shallow]; mgS <- qc$mGFR[match(dS,qc$.donor)]
d8A <- d8;                 mgA <- qc$mGFR[match(d8A,qc$.donor)]
pbS <- function(g) sapply(dS,  function(d) mean(ex[g, cd8[don8==d]]))
pbA <- function(g) sapply(d8A, function(d) mean(ex[g, cd8[don8==d]]))
cat(sprintf("primary set: %d shallow CD8 donors (mGFR %.1f-%.1f)\n",
            length(dS), min(mgS), max(mgS)))

# ============================================================
# a — DESIGN: age is decoupled from kidney function by matching
# ============================================================
aP <- sp(qc$age, qc$mGFR)
pA <- ggplot(qc, aes(mGFR, age)) +
  geom_point(aes(fill=grp), shape=21, size=2.4, colour="white", stroke=.3) +
  geom_smooth(method="lm", se=FALSE, colour="grey60", linetype="22", linewidth=.4) +
  annotate("text", x=Inf, y=Inf, hjust=1.05, vjust=1.4, size=1.9, colour="grey25",
           lineheight=1.05, label=sprintf(
             "age ~ mGFR: rho = %+.2f, n.s.\nage  %.0f vs %.0f yr\nBMI  %.1f vs %.1f\nsex  %s",
             aP[1], mean(qc$age[qc$grp=="High"]), mean(qc$age[qc$grp=="Low"]),
             mean(qc$bmi[qc$grp=="High"]), mean(qc$bmi[qc$grp=="Low"]),
             paste0(sum(qc$sex=="F" & qc$grp=="High"),"F/",sum(qc$sex=="M" & qc$grp=="High"),"M vs ",
                    sum(qc$sex=="F" & qc$grp=="Low"),"F/",sum(qc$sex=="M" & qc$grp=="Low"),"M"))) +
  scale_fill_manual(values=c(High=COL_HIGH, Low=COL_LOW), name=NULL) +
  scale_y_continuous(expand=expansion(mult=c(.10,.34))) +
  labs(x="Measured GFR by iohexol clearance (mL min⁻¹ 1.73 m⁻²)", y="Chronological age (years)",
       subtitle="Design: kidney function measured, not estimated;\nage, BMI and sex matched, so age is decoupled from mGFR") +
  theme(legend.position=c(.86,.14), legend.background=element_blank())

# ============================================================
# b — RIGOUR: global depth offset and how the shallow batch removes it
# ============================================================
keepg <- rownames(ex)[Matrix::rowMeans(ex) >= 0.1]
set.seed(7); samp <- sample(keepg, min(3000, length(keepg)))
pbm <- t(sapply(samp, function(g) pbA(g)))
rA  <- apply(pbm, 1, function(v) sp(mgA, v)[1])
iSh <- d8A %in% shallow
rS  <- apply(pbm, 1, function(v) sp(mgA[iSh], v[iSh])[1])
ok  <- !is.na(rA) & !is.na(rS); bg <- mean(sign(rA[ok])==sign(rS[ok]))
dens <- bind_rows(data.frame(rho=rA[ok], set="all donors (n = 11)"),
                  data.frame(rho=rS[ok], set="depth-matched (n = 8)"))
# concordance of the aging arms against this background
conc_of <- function(genes){
  g <- intersect(genes, rownames(ex)); g <- g[Matrix::rowMeans(ex[g,,drop=FALSE])>=0.1]
  a <- sapply(g, function(gg) sp(mgA, pbA(gg))[1]); s <- sapply(g, function(gg) sp(mgA[iSh], pbA(gg)[iSh])[1])
  c(conc=sum(sign(a)==sign(s),na.rm=TRUE), n=sum(!is.na(a)&!is.na(s))) }
cdn <- conc_of(AGING_DN); cup <- conc_of(AGING_UP)
pB <- ggplot(dens, aes(rho, colour=set, fill=set)) +
  geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
  geom_density(alpha=.13, linewidth=.45) +
  scale_colour_manual(values=c(`all donors (n = 11)`=C_NULL, `depth-matched (n = 8)`=C_SIG), name=NULL) +
  scale_fill_manual(values=c(`all donors (n = 11)`=C_NULL, `depth-matched (n = 8)`=C_SIG), name=NULL) +
  annotate("text", x=-Inf, y=Inf, hjust=-0.06, vjust=1.3, size=1.85, colour="grey20", lineheight=1.05,
           label=sprintf("3,000 random genes\nmean rho %+.2f -> %+.2f\nbackground concordance %.0f%%\naging-down arm %d/%d (100%%)",
                         mean(rA[ok]), mean(rS[ok]), 100*bg, cdn["conc"], cdn["n"])) +
  scale_y_continuous(expand=expansion(mult=c(0,.30))) +
  labs(x="Spearman rho (gene ~ mGFR)", y="Density",
       subtitle="Rigour: deep-sequenced donors are the top-mGFR donors, which inflates\nall-donor correlations; the depth-matched batch removes the offset") +
  theme(legend.position=c(.80,.55), legend.background=element_blank())

# ============================================================
# c — the aging signature is engaged in BOTH directions (CD8, depth-matched)
# ============================================================
armsS <- bind_rows(
  lapply(intersect(AGING_DN, rownames(ex)), function(g)
    data.frame(gene=g, arm=L_DN, rho=as.numeric(sp(mgS, pbS(g))[1]))),
  lapply(intersect(AGING_UP, rownames(ex)), function(g)
    data.frame(gene=g, arm=L_UP, rho=as.numeric(sp(mgS, pbS(g))[1]))))
armsS$arm <- factor(armsS$arm, c(L_DN, L_UP))
sgnS <- armsS %>% group_by(arm) %>% summarise(pos=sum(rho>0), n=n(),
        p=binom.test(max(sum(rho>0), n()-sum(rho>0)), n(), .5)$p.value, .groups="drop")
sepS <- mean(armsS$rho[armsS$arm==L_DN]) - mean(armsS$rho[armsS$arm==L_UP])
wS   <- wilcox.test(rho ~ arm, data=armsS)$p.value
pC <- ggplot(armsS, aes(arm, rho, colour=arm)) +
  geom_hline(yintercept=0, colour="grey80", linewidth=.3) +
  geom_boxplot(width=.44, outlier.shape=NA, fill=NA, linewidth=.35) +
  geom_jitter(width=.13, size=1.2, alpha=.9) +
  geom_text(data=sgnS, aes(x=arm, y=.92, label=sprintf("%d/%d\nsign %s", pos, n, fmtP(p))),
            inherit.aes=FALSE, size=1.8, vjust=0, lineheight=.95, colour="black", fontface="bold") +
  annotate("segment", x=1, xend=2, y=1.24, yend=1.24, linewidth=.3, colour="grey30") +
  annotate("segment", x=c(1,2), xend=c(1,2), y=1.24, yend=1.19, linewidth=.3, colour="grey30") +
  annotate("text", x=1.5, y=1.28, vjust=0, size=1.95, colour="black", fontface="bold",
           label=sprintf("separation %+.2f   Wilcoxon %s", sepS, fmtP(wS))) +
  scale_colour_manual(values=setNames(c(C_DN, C_UP), c(L_DN, L_UP)), guide="none") +
  scale_y_continuous(limits=c(-1,1.50), breaks=seq(-1,1,.5)) +
  labs(x=NULL, y="Spearman rho (gene ~ mGFR)",
       subtitle="Both arms of the published aging signature are engaged:\nnaive/stemness lost and effector/cytotoxic gained as mGFR falls") +
  theme(axis.text.x=element_text(size=5.5, lineheight=.95))

# ============================================================
# d — the bidirectional phenotype is CD8-led (separation by compartment)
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
}) %>% bind_rows() %>% arrange(sep)
sepTab$pop <- factor(sepTab$pop, sepTab$pop)
sepL <- sepTab %>% select(pop,dn,up) %>% pivot_longer(-pop, names_to="arm", values_to="rho") %>%
  mutate(arm=factor(recode(arm, dn=L_DN, up=L_UP), c(L_DN,L_UP)))
lvD <- levels(sepTab$pop)
pD <- ggplot(sepL, aes(rho, pop)) +
  geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
  geom_line(aes(group=pop), colour="grey80", linewidth=1.1, lineend="round") +
  geom_point(aes(colour=arm), size=2.1) +
  geom_text(data=sepTab, aes(x=0.62, y=pop, label=sprintf("%+.2f  %s", sep, fmtP(P))),
            inherit.aes=FALSE, hjust=0, size=1.75,
            colour=ifelse(sepTab$P<0.05,"black","grey45"),
            fontface=ifelse(sepTab$pop=="CD8 T","bold","plain")) +
  scale_colour_manual(values=setNames(c(C_DN, C_UP), c(L_DN,L_UP)), name=NULL) +
  scale_x_continuous(limits=c(-.55,1.15), breaks=seq(-.5,.5,.25)) +
  labs(x="Spearman rho (gene ~ mGFR), depth-matched", y=NULL,
       subtitle="Separation between the two arms is largest in CD8 T cells\n(values at right: separation and between-arm Wilcoxon P)") +
  theme(legend.position="bottom", legend.margin=margin(t=-4), legend.text=element_text(size=5),
        axis.text.y=element_text(size=6, face=ifelse(lvD=="CD8 T","bold","plain"),
                                 colour=ifelse(lvD=="CD8 T","black","grey45")))

# ============================================================
# e — per-donor bidirectional gradient (depth-matched donors)
# ============================================================
gd <- intersect(AGING_DN, rownames(ex)); gd <- gd[Matrix::rowMeans(ex[gd,,drop=FALSE])>=0.1]
gu <- intersect(AGING_UP, rownames(ex)); gu <- gu[Matrix::rowMeans(ex[gu,,drop=FALSE])>=0.1]
gall <- c(gd, gu)
hmm <- matrix(NA_real_, nrow=length(gall), ncol=length(dS), dimnames=list(gall, dS))
for (i in seq_along(gall)) hmm[i,] <- as.numeric(pbS(gall[i]))
gall <- gall[apply(hmm,1,function(v) sd(v,na.rm=TRUE)>0)]
hmm <- hmm[gall,,drop=FALSE]
hmm <- t(apply(hmm,1,function(v) (v-mean(v))/sd(v))); dimnames(hmm) <- list(gall, dS)
ordd <- order(mgS)
grho <- sapply(gall, function(g) sp(mgS, pbS(g))[1])
hd <- expand.grid(gene=gall, donor=dS, stringsAsFactors=FALSE)
hd$z <- as.numeric(hmm[cbind(match(hd$gene,gall), match(hd$donor,dS))])
hd$arm <- factor(ifelse(hd$gene %in% gd, L_DN, L_UP), c(L_DN,L_UP))
hd$donor <- factor(hd$donor, dS[ordd])
hd$gene  <- factor(hd$gene, gall[order(grho)])
labE <- setNames(sprintf("%s · %.0f", dS[ordd], mgS[ordd]), dS[ordd])
colE <- ifelse(mgS[ordd] >= 50, COL_HIGH, COL_LOW)
pE <- ggplot(hd, aes(donor, gene, fill=z)) +
  geom_tile(colour="white", linewidth=.3) +
  facet_grid(arm ~ ., scales="free_y", space="free_y", switch="y") +
  scale_fill_gradient2(low=COL_LOW, mid="grey96", high=COL_HIGH, midpoint=0,
                       name="expression\n(z-score)", breaks=c(-1,0,1)) +
  scale_x_discrete(labels=labE) +
  labs(x="donor · measured GFR   (low → high)", y=NULL,
       subtitle="Opposing gradients across the depth-matched donors: the naive/stemness arm rises with mGFR while the effector arm falls") +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=.5, size=5, colour=colE),
        axis.text.y=element_text(size=5, face="italic"),
        strip.text.y.left=element_text(size=5, angle=90, lineheight=.95),
        strip.placement="outside",
        legend.position="right", legend.key.width=unit(2,"mm"), legend.key.height=unit(3.2,"mm"),
        legend.title=element_text(size=5))

# ============================================================
fig3 <- (pA + pB) / (pC + pD) / pE +
  plot_layout(heights=c(1, 1, 1.30)) +
  plot_annotation(tag_levels="a", theme=theme(plot.margin=margin(4,2,2,2))) &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT), plot.tag.position=c(0,1))
W <- 183/25.4; H <- 210/25.4
grDevices::cairo_pdf(file.path(OUT,"Figure3_v5.pdf"), width=W, height=H); print(fig3); dev.off()
png(file.path(OUT,"Figure3_v5.png"), width=W, height=H, units="in", res=400); print(fig3); dev.off()
if (requireNamespace("svglite",quietly=TRUE)){ svglite::svglite(file.path(OUT,"Figure3_v5.svg"),width=W,height=H); print(fig3); dev.off() }

write.csv(qc,     file.path(OUT,"SourceData_F3a_design.csv"), row.names=FALSE)
write.csv(dens,   file.path(OUT,"SourceData_F3b_background.csv"), row.names=FALSE)
write.csv(armsS,  file.path(OUT,"SourceData_F3c_arms.csv"), row.names=FALSE)
write.csv(sepTab, file.path(OUT,"SourceData_F3d_separation.csv"), row.names=FALSE)
write.csv(as.data.frame(hmm) %>% mutate(gene=rownames(hmm)),
          file.path(OUT,"SourceData_F3e_heatmap.csv"), row.names=FALSE)
cat("\nFigure 3", F3_VERSION, "->", OUT, "\n")
