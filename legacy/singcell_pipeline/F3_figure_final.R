# ============================================================
# Figure 3 — CD8-specific erosion of the WNT-TCF/LEF stemness programme
# Aging link WITHOUT a clock: established age-declining genes, canonical
# immunosenescence markers CD27/CD28, tracking mGFR but NOT chronological age.
#
# COLOUR RULE (one meaning per colour across the whole figure):
#   blue / red  = high / low kidney function ONLY  (matches Fig 1 and Fig 2)
#   charcoal    = the signal (all donors, significant)
#   grey        = null, control, or shallow-batch replicate
# Panels that plot a correlation coefficient are greyscale by design.
# Self-contained. Paste whole file into R.
# ============================================================
F3_VERSION <- "v4  2026-07-22  5-panel, unified colour rule"
cat("\n>>> Figure 3 script", F3_VERSION, "<<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(Matrix); library(scales); library(ggrepel)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

COL_HIGH <- "#4DBBD5"   # high mGFR  (same as Fig 1/2)
COL_LOW  <- "#E64B35"   # low  mGFR  (same as Fig 1/2)
C_SIG    <- "#2B2B2B"   # signal
C_NULL   <- "#BDBDBD"   # null / control / shallow batch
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
m <- obj@meta.data; m$.donor<-as.character(m$orig.ident)
m$.sr<-as.character(m$singleR_label); m$.cell<-as.character(m$final_celltype)
DefaultAssay(obj)<-"RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"), error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% group_by(.donor) %>% summarise(mGFR=first(mGFR), age=first(age), med=median(nFeature_RNA), .groups="drop")
set.seed(1); km<-kmeans(log10(qc$med),2,25); qc$batch<-ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]

sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
fmtP <- function(p) ifelse(p < 1e-4, sprintf("P = %.0e", p),
                    ifelse(p < 0.001, sprintf("P = %.1e", p), sprintf("P = %.3f", p)))

AGING_DN <- c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2","MAL","BACH2",
              "FOXP1","BCL11B","SATB1","TXK","NOSIP")
AGING_UP <- c("CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1","EOMES",
              "TBX21","S100A4","GNLY","CTSW","CST7")
WNT <- c("LEF1","TCF7","TCF7L2","DVL2","TLE4","CTNNB1","GSK3B","AXIN1","APC","TLE3","DVL1","CSNK1A1","TLE1")

cd8 <- rownames(m)[grepl("CD8 T cells", m$.sr)]; don8 <- m$.donor[match(cd8, rownames(m))]
ds <- sort(unique(don8)); ds <- ds[sapply(ds,function(d) sum(don8==d)>=30)]
mg <- qc$mGFR[match(ds,qc$.donor)]; ag <- qc$age[match(ds,qc$.donor)]; ish <- ds %in% shallow
pbulk <- function(g) sapply(ds, function(d) mean(ex[g, cd8[don8==d]]))
GDN <- intersect(AGING_DN, rownames(ex)); GDN <- GDN[Matrix::rowMeans(ex[GDN,,drop=FALSE])>=0.1]

# ============================================================
# a — SPECIFICITY, shown as real donor-level data in five compartments
#     score is z-scored within each compartment so slopes are comparable
# ============================================================
POPS <- list(`CD8 T`=grepl("CD8 T cells",m$.sr),
             `CD4 T`=grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular",m$.sr),
             `Monocytes`=m$.cell %in% c("Classical monocytes","Non-classical monocytes"),
             `NK cells`=grepl("killer",m$.sr), `B cells`=grepl("B cells|Plasmablast",m$.sr))
aDat <- bind_rows(lapply(names(POPS), function(nm){
  idx <- which(POPS[[nm]]); cells <- rownames(m)[idx]; dd <- m$.donor[idx]
  dl <- sort(unique(dd)); dl <- dl[sapply(dl, function(d) sum(dd==d)>=30)]
  s  <- sapply(dl, function(d) mean(Matrix::colMeans(ex[GDN, cells[dd==d], drop=FALSE])))
  data.frame(pop=nm, donor=dl, z=as.numeric(scale(as.numeric(s))),
             mGFR=qc$mGFR[match(dl,qc$.donor)], shallow=dl %in% shallow)
}))
aSt <- aDat %>% group_by(pop) %>%
  summarise(rho=sp(mGFR,z)[1], P=sp(mGFR,z)[2], rho_sh=sp(mGFR[shallow],z[shallow])[1],
            n=n(), .groups="drop") %>% arrange(desc(rho))
aDat$pop <- factor(aDat$pop, aSt$pop); aSt$pop <- factor(aSt$pop, aSt$pop)
aSt$sig <- aSt$P < 0.05
aSt$lab <- sprintf("ρ = %+.2f  %s\nshallow ρ = %+.2f", aSt$rho,
                   ifelse(aSt$sig, fmtP(aSt$P), "n.s."), aSt$rho_sh)
aDat <- left_join(aDat, aSt[,c("pop","sig")], by="pop")
aDat$grp <- ifelse(aDat$mGFR >= 50, "High", "Low")
labN <- setNames(sprintf("%s  (n = %d)", aSt$pop, aSt$n), aSt$pop)

pA <- ggplot(aDat, aes(mGFR, z)) +
  # ns fits are drawn faint on purpose: z-scoring equalises spread, so a null
  # compartment can still show a visually steep line. Weight follows the statistic.
  geom_smooth(data=subset(aDat,!sig), method="lm", se=FALSE, colour="grey78",
              linetype="22", linewidth=.32) +
  geom_smooth(data=subset(aDat, sig), method="lm", se=FALSE, colour=C_SIG, linewidth=.6) +
  geom_point(aes(fill=grp, shape=shallow), size=1.6, colour="white", stroke=.22) +
  geom_text(data=aSt, aes(x=-Inf, y=Inf, label=lab), inherit.aes=FALSE, hjust=-0.06, vjust=1.25,
            size=1.75, lineheight=.95, colour=ifelse(aSt$sig,"black","grey45"),
            fontface=ifelse(aSt$sig,"bold","plain")) +
  facet_wrap(~pop, nrow=1, labeller=labeller(pop=labN)) +
  scale_fill_manual(values=c(High=COL_HIGH, Low=COL_LOW), name=NULL,
                    guide=guide_legend(override.aes=list(shape=21, size=1.9))) +
  scale_shape_manual(values=c(`FALSE`=21, `TRUE`=24), name=NULL,
                     labels=c(`FALSE`="deep batch", `TRUE`="shallow batch"),
                     guide=guide_legend(override.aes=list(fill="grey55", size=1.9))) +
  scale_x_continuous(breaks=c(25,50,75,100)) +
  scale_y_continuous(expand=expansion(mult=c(.10,.30))) +
  labs(x="Measured GFR (mL min⁻¹ 1.73 m⁻²)", y="Aging-down programme\n(z-score across donors)",
       subtitle="The aging-down (naive/stemness) programme falls with kidney function in CD8 T cells only") +
  theme(legend.position="bottom", legend.margin=margin(t=-4), legend.box.spacing=unit(1,"mm"),
        panel.spacing.x=unit(2.4,"mm"), strip.text=element_text(size=5.8))

# ============================================================
# b — only the naive-loss ARM of immune aging is engaged
# ============================================================
arm <- function(genes, tag){
  g<-intersect(genes,rownames(ex)); g<-g[Matrix::rowMeans(ex[g,,drop=FALSE])>=0.1]
  lapply(g,function(gg){ v<-pbulk(gg); a<-sp(mg,v)
    data.frame(gene=gg, rho=as.numeric(a[1]), arm=tag)}) %>% bind_rows()
}
A_DN <- "declines with age\n(naive / stemness)"; A_UP <- "rises with age\n(effector / cytotoxic)"
arms <- bind_rows(arm(AGING_DN, A_DN), arm(AGING_UP, A_UP))
arms$arm <- factor(arms$arm, c(A_DN, A_UP))
sgn <- arms %>% group_by(arm) %>% summarise(pos=sum(rho>0), n=n(),
        p=binom.test(max(sum(rho>0),n()-sum(rho>0)), n(), .5)$p.value, .groups="drop")
wilP <- wilcox.test(rho ~ arm, data=arms)$p.value
pB <- ggplot(arms, aes(arm, rho)) +
  geom_hline(yintercept=0, colour="grey80", linewidth=.3) +
  geom_boxplot(aes(colour=arm), width=.46, outlier.shape=NA, fill=NA, linewidth=.35) +
  geom_jitter(aes(colour=arm), width=.13, size=1.15, alpha=.9) +
  geom_text(data=sgn, aes(x=arm, y=1.02, label=sprintf("%d/%d same direction\nsign %s", pos, n, fmtP(p))),
            inherit.aes=FALSE, size=1.75, vjust=0, lineheight=.95,
            colour=ifelse(sgn$p<0.05, "black", "grey45"),
            fontface=ifelse(sgn$p<0.05, "bold", "plain")) +
  annotate("segment", x=1, xend=2, y=1.36, yend=1.36, linewidth=.3, colour="grey30") +
  annotate("segment", x=c(1,2), xend=c(1,2), y=1.36, yend=1.31, linewidth=.3, colour="grey30") +
  annotate("text", x=1.5, y=1.40, vjust=0, size=1.9, colour="black",
           label=sprintf("Wilcoxon %s", fmtP(wilP))) +
  scale_colour_manual(values=setNames(c(C_SIG, C_NULL), c(A_DN, A_UP)), guide="none") +
  scale_y_continuous(limits=c(-1,1.62), breaks=seq(-1,1,.5)) +
  labs(x=NULL, y="Spearman ρ (gene ~ mGFR)",
       subtitle="Only the naive-loss arm of immune aging is engaged") +
  theme(axis.text.x=element_text(size=5.5, lineheight=.95))

# ============================================================
# c — the programme tracks kidney function, NOT chronological age
# ============================================================
slope <- lapply(GDN, function(gg){ v<-pbulk(gg); a<-sp(mg,v); b<-sp(ag,v)
  data.frame(gene=gg, r_gfr=as.numeric(a[1]), P_gfr=as.numeric(a[2]),
             r_age=as.numeric(b[1]), P_age=as.numeric(b[2]))}) %>% bind_rows()
wilD <- wilcox.test(slope$r_gfr, slope$r_age, paired=TRUE)$p.value
L_GFR <- "~ measured\nGFR"; L_AGE <- "~ chronological\nage"
slL <- slope %>% select(gene, r_gfr, r_age) %>%
  pivot_longer(-gene, names_to="var", values_to="r") %>%
  mutate(var=factor(recode(var, r_gfr=L_GFR, r_age=L_AGE), c(L_GFR, L_AGE)),
         canon=gene %in% c("CD27","CD28"))
muD <- slL %>% group_by(var) %>% summarise(r=mean(r), .groups="drop")
pC <- ggplot(slL, aes(var, r)) +
  geom_hline(yintercept=0, colour="grey80", linewidth=.3) +
  geom_line(data=subset(slL,!canon), aes(group=gene), colour="grey80", linewidth=.35) +
  geom_line(data=subset(slL, canon), aes(group=gene), colour=C_SIG, linewidth=.7) +
  geom_point(aes(colour=var), size=1.4) +
  geom_text_repel(data=subset(slL, canon & var==L_GFR), aes(label=gene), nudge_x=-.32,
            direction="y", hjust=1, size=1.9, fontface="bold.italic", segment.size=.25,
            segment.colour="grey45", min.segment.length=0, box.padding=.12) +
  geom_point(data=muD, shape=23, size=2.8, fill="white", colour="black", stroke=.45) +
  scale_colour_manual(values=setNames(c(C_SIG, C_NULL), c(L_GFR, L_AGE)), guide="none") +
  scale_x_discrete(expand=expansion(add=c(.66,.30))) +
  scale_y_continuous(expand=expansion(mult=c(.10,.12))) +
  labs(x=NULL, y="Spearman ρ (gene ~ variable)",
       subtitle=sprintf("Tracks kidney function, not age: %d/%d genes; mean ρ %+.2f vs %+.2f\npaired Wilcoxon %s across the %d programme genes (diamonds = means)",
                        sum(slope$r_gfr>slope$r_age), nrow(slope), muD$r[1], muD$r[2],
                        fmtP(wilD), nrow(slope))) +
  theme(axis.text.x=element_text(size=5.6, lineheight=.95))

# ============================================================
# d — HERO: coordinated gradient across the whole GFR spectrum
#     fill follows the same blue/red kidney-function rule as panel a
# ============================================================
pbm <- matrix(NA_real_, nrow=length(GDN), ncol=length(ds), dimnames=list(GDN, ds))
for (i in seq_along(GDN)) pbm[i, ] <- as.numeric(pbulk(GDN[i]))
gk  <- GDN[apply(pbm, 1, function(v) sd(v, na.rm=TRUE) > 0)]
pbm <- pbm[gk, , drop=FALSE]
pbm <- t(apply(pbm, 1, function(v) (v-mean(v))/sd(v)))
dimnames(pbm) <- list(gk, ds)
ord <- order(mg)
gene_rho <- sapply(gk, function(gg) sp(mg, pbulk(gg))[1])
hm <- expand.grid(gene=gk, donor=ds, stringsAsFactors=FALSE)
hm$z <- as.numeric(pbm[cbind(match(hm$gene, gk), match(hm$donor, ds))])
hm$donor <- factor(hm$donor, levels=ds[ord]); hm$gene <- factor(hm$gene, levels=gk[order(gene_rho)])
cat(sprintf("panel d: %d genes x %d donors\n", nrow(pbm), ncol(pbm)))
lvD  <- levels(hm$gene)
labD <- setNames(sprintf("%s · %.0f", ds[ord], mg[ord]), ds[ord])
colD <- ifelse(mg[ord] >= 50, COL_HIGH, COL_LOW)
pD <- ggplot(hm, aes(donor, gene, fill=z)) +
  geom_tile(colour="white", linewidth=.3) +
  scale_fill_gradient2(low=COL_LOW, mid="grey96", high=COL_HIGH, midpoint=0,
                       name="expression\n(z-score)", breaks=c(-1,0,1,2)) +
  scale_x_discrete(labels=labD) +
  labs(x="donor · measured GFR   (low → high)", y=NULL,
       subtitle="Coherent gradient of the programme across the GFR spectrum") +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=.5, size=4.8, colour=colD),
        axis.text.y=element_text(size=5.4, colour="black",
          face=ifelse(lvD %in% c("CD27","CD28"), "bold.italic", "italic")),
        legend.position="right", legend.key.width=unit(2,"mm"),
        legend.key.height=unit(3.4,"mm"), legend.title=element_text(size=5))

# ============================================================
# e — the WNT-TCF/LEF axis gives the programme a pathway name
# ============================================================
wg <- intersect(WNT, rownames(ex)); wg <- wg[Matrix::rowMeans(ex[wg,,drop=FALSE])>=0.05]
wt <- lapply(wg, function(g){ v<-pbulk(g); a<-sp(mg,v); b<-sp(mg[ish],v[ish])
  data.frame(gene=g, rho=as.numeric(a[1]), P=as.numeric(a[2]), rho_sh=as.numeric(b[1]))}) %>%
  bind_rows() %>% arrange(rho)
wt$conc <- sign(wt$rho)==sign(wt$rho_sh); wt$hit <- wt$P<0.05 & wt$conc
wt$gene <- factor(wt$gene, wt$gene); lvE <- levels(wt$gene)
wtL <- wt %>% select(gene,rho,rho_sh) %>% pivot_longer(-gene, names_to="set", values_to="r") %>%
  mutate(set=factor(recode(set, rho="all donors", rho_sh="shallow batch"),
                    c("all donors","shallow batch")))
wp <- binom.test(max(sum(wt$rho>0), nrow(wt)-sum(wt$rho>0)), nrow(wt), .5)$p.value
pE <- ggplot(wtL, aes(r, gene)) +
  geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
  geom_line(aes(group=gene), colour="grey85", linewidth=.35) +
  geom_point(aes(colour=set), size=1.5) +
  scale_colour_manual(values=setNames(c(C_SIG, C_NULL), c("all donors","shallow batch")), name=NULL) +
  labs(x="Spearman ρ (~ mGFR)", y=NULL,
       subtitle=sprintf("WNT–TCF/LEF axis: %d/%d same direction, sign %s\nbold = P < 0.05 and batch-concordant",
                        sum(wt$rho>0), nrow(wt), fmtP(wp))) +
  theme(axis.text.y=element_text(size=5.4,
          face=ifelse(wt$hit[match(lvE, as.character(wt$gene))], "bold.italic", "italic"),
          colour=ifelse(wt$hit[match(lvE, as.character(wt$gene))], "black", "grey45")),
        legend.position="bottom", legend.margin=margin(t=-4), legend.box.spacing=unit(1,"mm"))

# ============================================================
# assemble — one wide discovery row, then evidence, then the hero heatmap
# ============================================================
row3 <- pD + pE + plot_layout(widths=c(1.55, 1))
fig3 <- pA / (pB | pC) / row3 +
  plot_layout(heights=c(1.00, 0.92, 1.22)) +
  plot_annotation(tag_levels="a", theme=theme(plot.margin=margin(4,2,2,2))) &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT), plot.tag.position=c(0,1))

W <- 183/25.4; H <- 205/25.4
grDevices::cairo_pdf(file.path(OUT,"Figure3_final.pdf"), width=W, height=H); print(fig3); dev.off()
png(file.path(OUT,"Figure3_final.png"), width=W, height=H, units="in", res=400); print(fig3); dev.off()
if (requireNamespace("svglite", quietly=TRUE)) {
  svglite::svglite(file.path(OUT,"Figure3_final.svg"), width=W, height=H); print(fig3); dev.off() }

write.csv(aDat,  file.path(OUT,"SourceData_F3a_specificity.csv"), row.names=FALSE)
write.csv(arms,  file.path(OUT,"SourceData_F3b_arms.csv"),        row.names=FALSE)
write.csv(slope, file.path(OUT,"SourceData_F3c_gfr_vs_age.csv"),  row.names=FALSE)
write.csv(as.data.frame(pbm) %>% mutate(gene=rownames(pbm)),
          file.path(OUT,"SourceData_F3d_heatmap.csv"), row.names=FALSE)
write.csv(wt,    file.path(OUT,"SourceData_F3e_wnt.csv"),         row.names=FALSE)
write.csv(data.frame(donor=ds, mGFR=mg, age=ag, batch=ifelse(ish,"Shallow","Deep")),
          file.path(OUT,"SourceData_F3_donors.csv"), row.names=FALSE)
cat("Figure 3", F3_VERSION, "->", OUT, "\n")
