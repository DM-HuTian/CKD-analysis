# ============================================================
# Figure 3 (v2) — naive CD8 transcriptomic age acceleration (STATE axis)
# Companion to Fig 2 (naive CD8 QUANTITY axis). Same cell, two axes.
# scImmuAging applied at native fine granularity (see F3_rerun_clock.R).
# Honest: single clock, narrow-age calibration limits -> reported as corroboration.
# Self-contained. Run F3_rerun_clock.R first (needs res / F3_rerun csv). Paste whole file.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(ggrepel); library(scales); library(Matrix)
})

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
RERUN_CSV  <- "~/brain/HIAC_v2_output/REBUILD/F3/F3_rerun_scImmuAging_per_ct.csv"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"; COL_N8 <- "#B2182B"; FONT <- "sans"; BASE <- 7; LW <- 0.4
theme_nat <- function(base=BASE) theme_classic(base_size=base, base_family=FONT) +
  theme(axis.line=element_line(linewidth=LW), axis.ticks=element_line(linewidth=LW),
        axis.text=element_text(colour="black", size=base-1), axis.title=element_text(size=base),
        legend.title=element_text(size=base-1), legend.text=element_text(size=base-1.5),
        legend.key.size=unit(2.6,"mm"), plot.subtitle=element_text(size=base-1.5),
        panel.grid=element_blank(), plot.margin=margin(3,3,3,3))
theme_set(theme_nat())

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)
res <- read.csv(RERUN_CSV)   # per model_ct x donor: Tx_age, age, mGFR, n_cells
sp <- function(x,y){ ok<-!is.na(x)&!is.na(y); ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(rho=unname(ct$estimate),P=ct$p.value) }
fmtR <- function(x,y){ r<-sp(x,y); sprintf("Spearman ρ = %.2f, P = %.3f (n = %d)", r["rho"], r["P"], sum(!is.na(x)&!is.na(y))) }

# ---- a: lineage-wide Tx_age~mGFR forest (exploration; naive CD8 emerges) ----
lab_ct <- c(Tn_CD8="Naive CD8 T", cDC="Myeloid DC", Th1="Th1", Treg="Treg", Bm="Memory B",
            Tcm_CD8="Cm CD8", CTL="Term-eff CD8", Tn_CD4="Naive CD4", Th2="Th2", Th17="Th17",
            cMC="Classical mono", nMC="Non-classical mono", NK1="NK1", NK2="NK2", Tem="Em CD8",
            Bn="Naive B", HSPC="Progenitor", "γδT"="γδ T")
sc <- res %>% group_by(model_ct) %>%
  summarise(rho=sp(mGFR,Tx_age)["rho"], P=sp(mGFR,Tx_age)["P"], n=n(), .groups="drop") %>%
  filter(n>=8) %>% mutate(lab=ifelse(model_ct %in% names(lab_ct), lab_ct[model_ct], model_ct),
                          sig=ifelse(P<0.05,"P<0.05","ns")) %>% arrange(rho) %>% mutate(lab=factor(lab, lab))
pA <- ggplot(sc, aes(rho, lab, colour=sig)) +
  geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
  geom_segment(aes(x=0, xend=rho, yend=lab), linewidth=.5, colour="grey75") +
  geom_point(aes(size=model_ct=="Tn_CD8")) +
  scale_colour_manual(values=c(`P<0.05`=COL_N8, ns="grey60"), name=NULL) +
  scale_size_manual(values=c(`FALSE`=1.5,`TRUE`=2.8), guide="none") +
  labs(x="Spearman ρ (transcriptomic age ~ mGFR)", y=NULL,
       subtitle="Correctly re-applied scImmuAging: naive CD8 shows the strongest age acceleration") +
  theme(axis.text.y=element_text(size=5.5), legend.position=c(.8,.25), legend.key.size=unit(2,"mm"),
        plot.subtitle=element_text(size=BASE-2, lineheight=1.1))

# ---- b: naive CD8 Tx_age ~ mGFR (hero) ----
n8 <- res %>% filter(model_ct=="Tn_CD8")
sb <- fmtR(n8$mGFR, n8$Tx_age)
loo_b <- range(sapply(1:nrow(n8), function(i) suppressWarnings(cor(n8$mGFR[-i], n8$Tx_age[-i], method="spearman"))))
pB <- ggplot(n8, aes(mGFR, Tx_age)) +
  geom_smooth(method="lm", se=TRUE, colour="grey45", fill="grey90", linewidth=.4) +
  geom_point(aes(colour=ifelse(mGFR>=50,"High","Low")), size=2) +
  scale_colour_manual(values=c(High=COL_HIGH, Low=COL_LOW), name=NULL) +
  labs(x="Measured GFR (mL min⁻¹ 1.73 m⁻²)", y="Naive CD8 transcriptomic age (years)",
       subtitle=sprintf("Older naive CD8 at lower GFR — %s\nleave-one-out ρ %.2f to %.2f; donors with <20 naive CD8 excluded",
                        sb, loo_b[1], loo_b[2])) +
  theme(legend.position=c(.85,.85), legend.key.size=unit(2.2,"mm"),
        plot.subtitle=element_text(size=BASE-2, lineheight=1.1))

# ---- c: TWO AXES — naive CD8 quantity (Fig2) & state (Fig3) side by side ----
n8prop <- data.frame(donor=m$.donor, lab=m$.sr) %>% filter(!is.na(lab)) %>% group_by(donor) %>%
  summarise(nCD8=sum(grepl("CD8 T cells",lab)), nN8=sum(lab=="Naive CD8 T cells"), .groups="drop") %>%
  mutate(pN8=nN8/nCD8) %>% left_join(res %>% filter(model_ct=="Tn_CD8") %>% select(donor, mGFR), by="donor")
mg <- m %>% distinct(.donor, mGFR) %>% rename(donor=.donor)
n8prop <- n8prop %>% select(-mGFR) %>% left_join(mg, by="donor")
two <- bind_rows(
  n8prop %>% transmute(mGFR, val=pN8, axis="Quantity (naive CD8 / CD8, %)"),
  n8      %>% transmute(mGFR, val=scales::rescale(Tx_age), axis="State (transcriptomic age)"))
# plot separately to keep native units
pC1 <- ggplot(n8prop, aes(mGFR, pN8)) +
  geom_smooth(method="lm", se=TRUE, colour=COL_HIGH, fill="grey92", linewidth=.4) +
  geom_point(size=1.6, colour="grey20") + scale_y_continuous(labels=percent_format(1)) +
  labs(x=NULL, y="Naive CD8 / CD8", subtitle=paste0("Quantity (Fig 2): ", fmtR(n8prop$mGFR,n8prop$pN8))) +
  theme(plot.subtitle=element_text(size=BASE-2))
pC2 <- ggplot(n8, aes(mGFR, Tx_age)) +
  geom_smooth(method="lm", se=TRUE, colour=COL_N8, fill="grey92", linewidth=.4) +
  geom_point(size=1.6, colour="grey20") +
  labs(x="Measured GFR", y="Transcriptomic age (yr)", subtitle=paste0("State (Fig 3): ", sb)) +
  theme(plot.subtitle=element_text(size=BASE-2))
pC <- (pC1 / pC2) + plot_layout(heights=c(1,1))

# ---- d: naive CD8 pseudobulk genes ~ mGFR (what is changing) ----
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj, assay="RNA", layer="data"),
               error=function(e) GetAssayData(obj, assay="RNA", slot="data"))
cells <- rownames(m)[m$.sr=="Naive CD8 T cells"]
don <- m$.donor[match(cells, rownames(m))]
donors <- sort(unique(don)); donors <- donors[sapply(donors, function(d) sum(don==d)>=20)]
mgfr <- sapply(donors, function(d) m$mGFR[m$.donor==d][1])
hv <- VariableFeatures(obj); if (length(hv)<500) hv <- rownames(ex)
pb <- sapply(donors, function(d) Matrix::rowMeans(ex[hv, cells[don==d], drop=FALSE]))
keep <- rowSums(pb>0) >= length(donors)*0.8; pb <- pb[keep,]
rho <- apply(pb, 1, function(g) suppressWarnings(cor(mgfr, g, method="spearman")))
pv  <- apply(pb, 1, function(g) suppressWarnings(cor.test(mgfr, g, method="spearman", exact=FALSE)$p.value))
deg <- data.frame(gene=rownames(pb), rho=rho, P=pv) %>% mutate(padj=p.adjust(P,"BH")) %>% arrange(P)
write.csv(deg, file.path(OUT,"F3_naiveCD8_pseudobulk_genes_vs_mGFR.csv"), row.names=FALSE)
top <- bind_rows(head(deg[deg$rho<0,],10), head(deg[deg$rho>0,],10)) %>%
  mutate(gene=factor(gene, gene[order(rho)]), dir=ifelse(rho<0,"down with GFR\n(up at low GFR)","up with GFR"))
pD <- ggplot(top, aes(rho, gene, fill=dir)) +
  geom_col(width=.7, linewidth=0) +
  scale_fill_manual(values=c("down with GFR\n(up at low GFR)"=COL_LOW, "up with GFR"=COL_HIGH), name=NULL) +
  labs(x="Spearman ρ (gene ~ mGFR)", y=NULL,
       subtitle="Top naive CD8 genes shifting with mGFR (pseudobulk)") +
  theme(axis.text.y=element_text(size=5, face="italic"), legend.position=c(.75,.25),
        legend.key.size=unit(2.2,"mm"), legend.text=element_text(size=4.6))
cat("\ntop naive CD8 genes vs mGFR:\n"); print(head(deg,12), digits=3)

# ---- compose ----
fig3 <- (pA + pB) / (wrap_elements(full=pC) + pD) +
  plot_layout(heights=c(1,1.25)) +
  plot_annotation(tag_levels="a") &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT), plot.tag.position=c(0,1))
W <- 183/25.4; H <- 180/25.4
grDevices::cairo_pdf(file.path(OUT,"Figure3_v2.pdf"), width=W, height=H); print(fig3); dev.off()
png(file.path(OUT,"Figure3_v2.png"), width=W, height=H, units="in", res=300); print(fig3); dev.off()
if (requireNamespace("svglite",quietly=TRUE)){ svglite::svglite(file.path(OUT,"Figure3_v2.svg"),width=W,height=H); print(fig3); dev.off() }
cat("Figure 3 v2 ->", OUT, "\n")
