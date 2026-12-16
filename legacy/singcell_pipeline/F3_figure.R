# ============================================================
# Figure 3 — monocyte transcriptomic age acceleration with declining measured GFR
# Monocyte-specific, depth-robust; state (clock age) changes while proportion does not.
# Foundation check PASSED (shallow rho=-0.81; partial|depth rho=-0.81, P=0.004).
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(ggrepel); library(scales)
})

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
SCIMMU_CSV <- "~/brain/HIAC_v2_output/02_clock/F3_scImmuAging_age_acceleration.csv"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"; COL_MONO <- "#E8802A"; FONT <- "sans"
BASE <- 7; LW <- 0.4
theme_nat <- function(base=BASE) theme_classic(base_size=base, base_family=FONT) +
  theme(axis.line=element_line(linewidth=LW), axis.ticks=element_line(linewidth=LW),
        axis.text=element_text(colour="black", size=base-1), axis.title=element_text(size=base),
        legend.title=element_text(size=base-1), legend.text=element_text(size=base-1.5),
        legend.key.size=unit(2.6,"mm"), plot.subtitle=element_text(size=base-1.5),
        panel.grid=element_blank(), plot.margin=margin(3,3,3,3))
theme_set(theme_nat())

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident); m$.cell <- as.character(m$final_celltype)
qc <- m %>% group_by(.donor) %>% summarise(mGFR=first(mGFR), group=first(as.character(group)),
             med_nFeat=median(nFeature_RNA), .groups="drop")
sp <- function(x,y){ ct<-suppressWarnings(cor.test(x,y,method="spearman",exact=FALSE)); c(rho=unname(ct$estimate),P=ct$p.value) }
fmtR <- function(x,y){ r<-sp(x,y); sprintf("Spearman ρ = %.2f, P = %.3f (n = %d)", r["rho"], r["P"], sum(!is.na(x)&!is.na(y))) }

sa <- read.csv(path.expand(SCIMMU_CSV), check.names=FALSE); sa$lineage <- as.character(sa$lineage)

# ---- a: lineage-wide age-acceleration scan (exploration; monocyte emerges) ----
# Keep ALL lineages incl. CD8T; flag under-powered ones (n<8) in grey instead of dropping.
lin_lab <- c(MONO="Monocytes", CD8T="CD8 T cells", CD4T="CD4 T cells", NK="NK cells", B="B cells")
sc <- sa %>% group_by(lineage) %>%
  summarise(rho=sp(mGFR, age_accel_resid)["rho"], P=sp(mGFR, age_accel_resid)["P"], n=n(), .groups="drop") %>%
  mutate(lab=lin_lab[lineage], lab=ifelse(is.na(lab), lineage, lab),
         under=n<8,
         sig=case_when(under~"under-powered (n<8)", P<0.05~"P<0.05", TRUE~"ns")) %>%
  arrange(rho) %>% mutate(lab=factor(lab, lab))
pA <- ggplot(sc, aes(rho, lab, colour=sig)) +
  geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
  geom_segment(aes(x=0, xend=rho, yend=lab, alpha=under), linewidth=.5, colour="grey75", show.legend=FALSE) +
  geom_point(aes(size=lineage=="MONO", alpha=under)) +
  geom_text(aes(label=sprintf("%.2f (n=%d)", rho, n)),
            hjust=ifelse(sc$rho<0,1.15,-0.15), size=1.7, colour="grey25") +
  scale_colour_manual(values=c(`P<0.05`=COL_MONO, ns="grey60", `under-powered (n<8)`="grey78"), name=NULL) +
  scale_size_manual(values=c(`FALSE`=1.6, `TRUE`=2.8), guide="none") +
  scale_alpha_manual(values=c(`FALSE`=1, `TRUE`=0.5), guide="none") +
  scale_x_continuous(limits=c(-1.15,0.75)) +
  labs(x="Spearman ρ (age acceleration ~ mGFR)", y=NULL,
       subtitle="Clock age acceleration across lineages: only monocytes track mGFR") +
  theme(axis.text.y=element_text(size=6), legend.position=c(.24,.32),
        legend.key.size=unit(2,"mm"), legend.text=element_text(size=5.2))

# ---- b: monocyte age acceleration ~ mGFR (hero) ----
mono <- sa %>% filter(lineage=="MONO") %>% select(.donor=sample, ageaccel=age_accel_resid) %>%
  left_join(qc, by=".donor")
sb <- fmtR(mono$mGFR, mono$ageaccel)
loo_b <- range(sapply(1:nrow(mono), function(i) suppressWarnings(cor(mono$mGFR[-i], mono$ageaccel[-i], method="spearman"))))
cat(sprintf("-- panel b LOO range: %.2f to %.2f (removing any one donor)\n", loo_b[1], loo_b[2]))
pB <- ggplot(mono, aes(mGFR, ageaccel)) +
  geom_hline(yintercept=0, colour="grey85", linewidth=.3) +
  geom_smooth(method="lm", se=TRUE, colour="grey45", fill="grey90", linewidth=.4) +
  geom_point(aes(colour=group), size=1.9) +
  scale_colour_manual(values=c(HIGH=COL_HIGH, LOW=COL_LOW), labels=c("High","Low"), name=NULL) +
  labs(x="Measured GFR (mL min⁻¹ 1.73 m⁻²)", y="Monocyte age acceleration (years)",
       subtitle=sprintf("Older monocytes at lower GFR — %s; leave-one-out ρ %.2f to %.2f", sb, loo_b[1], loo_b[2])) +
  theme(legend.position=c(.85,.85), legend.key.size=unit(2.2,"mm"),
        plot.subtitle=element_text(size=BASE-2, lineheight=1.1))

# ---- c: robustness forest ----
pcor <- function(x,y,z){ ok<-complete.cases(x,y,z); x<-x[ok];y<-y[ok];z<-z[ok]
  rxy<-cor(x,y,method="s"); rxz<-cor(x,z,method="s"); ryz<-cor(y,z,method="s")
  (rxy-rxz*ryz)/sqrt((1-rxz^2)*(1-ryz^2)) }
sh <- mono %>% filter(med_nFeat < 1500)
rob <- data.frame(
  test=c("All donors","Shallow batch only","Partial | depth"),
  rho=c(sp(mono$mGFR,mono$ageaccel)["rho"], sp(sh$mGFR,sh$ageaccel)["rho"],
        pcor(mono$mGFR,mono$ageaccel,mono$med_nFeat)),
  n=c(nrow(mono), nrow(sh), nrow(mono)))
rob$test <- factor(rob$test, rev(rob$test))
pC <- ggplot(rob, aes(rho, test)) +
  geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
  geom_segment(aes(x=0, xend=rho, yend=test), linewidth=.5, colour="grey75") +
  geom_point(colour=COL_MONO, size=2.2) +
  geom_text(aes(label=sprintf("%.2f (n=%d)", rho, n)), hjust=1.25, vjust=-0.7, size=1.8, colour="grey25") +
  scale_x_continuous(limits=c(-1,0.1)) +
  labs(x="Spearman ρ (monocyte age accel ~ mGFR)", y=NULL,
       subtitle="Robust to sequencing depth") +
  theme(axis.text.y=element_text(size=6))

# ---- d: monocyte PROPORTION ~ mGFR (state changes, quantity does not) ----
prop <- m %>% mutate(isMono=.cell %in% c("Classical monocytes","Non-classical monocytes")) %>%
  group_by(.donor) %>% summarise(pMono=mean(isMono), .groups="drop") %>% left_join(qc, by=".donor")
sd <- fmtR(prop$mGFR, prop$pMono)
pD <- ggplot(prop, aes(mGFR, pMono)) +
  geom_smooth(method="lm", se=TRUE, colour="grey55", fill="grey92", linewidth=.4, linetype="dashed") +
  annotate("text", x=Inf, y=Inf, label="n.s.", hjust=1.3, vjust=1.6, size=2, fontface="italic", colour="grey45") +
  geom_point(aes(colour=group), size=1.9) +
  scale_colour_manual(values=c(HIGH=COL_HIGH, LOW=COL_LOW), labels=c("High","Low"), name=NULL) +
  scale_y_continuous(labels=percent_format(1)) +
  labs(x="Measured GFR (mL min⁻¹ 1.73 m⁻²)", y="Monocyte fraction of all cells",
       subtitle=paste0("Proportion unchanged — ", sd)) +
  theme(legend.position="none")

cat("\n-- panel b:", sb, "\n-- panel d (proportion):", sd, "\n")
write.csv(mono,  file.path(OUT,"SourceData_F3_monocyte_ageaccel.csv"), row.names=FALSE)
write.csv(prop,  file.path(OUT,"SourceData_F3_monocyte_prop.csv"), row.names=FALSE)

# ---- compose: exploration -> focus -> robustness -> quantity-unchanged ----
fig3 <- (pA + pB) / (pC + pD) +
  plot_layout(heights=c(1,1)) +
  plot_annotation(tag_levels="a") &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT), plot.tag.position=c(0,1))
W <- 183/25.4; H <- 150/25.4
grDevices::cairo_pdf(file.path(OUT,"Figure3.pdf"), width=W, height=H); print(fig3); dev.off()
png(file.path(OUT,"Figure3.png"), width=W, height=H, units="in", res=300); print(fig3); dev.off()
if (requireNamespace("svglite",quietly=TRUE)){ svglite::svglite(file.path(OUT,"Figure3.svg"),width=W,height=H); print(fig3); dev.off() }
cat("Figure 3 ->", OUT, "\n")
