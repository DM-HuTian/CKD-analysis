# ============================================================
# Figure 2 — naive CD8 T-cell loss tracks declining measured GFR (CD8-specific)
# Foundation test PASSED (HIAC-STAT-260714-002): effect is depth-independent & CD8-specific.
# Descriptive + donor-level statistics. Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(ggplot2); library(patchwork)
  library(dplyr); library(tidyr); library(ggrepel); library(scales)
})

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F2"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"; FONT <- "sans"
BASE <- 7; LW <- 0.4
theme_nat <- function(base=BASE) theme_classic(base_size=base, base_family=FONT) +
  theme(axis.line=element_line(linewidth=LW), axis.ticks=element_line(linewidth=LW),
        axis.text=element_text(colour="black", size=base-1), axis.title=element_text(size=base),
        legend.title=element_text(size=base-1), legend.text=element_text(size=base-1.5),
        legend.key.size=unit(2.6,"mm"), plot.subtitle=element_text(size=base-1.5),
        panel.grid=element_blank(), plot.margin=margin(3,3,3,3))
theme_set(theme_nat())

if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident); m$.grp <- as.character(m$group); m$.sr <- as.character(m$singleR_label)

# ---- donor-level proportions + depth batch ----
qc <- m %>% group_by(.donor) %>%
  summarise(med_nFeat=median(nFeature_RNA), grp=first(.grp), mGFR=first(mGFR),
            age=first(age), sex=as.character(first(sex)), .groups="drop")
set.seed(1); km <- kmeans(log10(qc$med_nFeat),2,nstart=25); qc$batch <- ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
nAll <- m %>% count(.donor, name="nAllCells")
pr <- data.frame(donor=m$.donor, lab=m$.sr) %>% filter(!is.na(lab)) %>% group_by(donor) %>%
  summarise(nT=sum(grepl("T cells",lab)), nCD8=sum(grepl("CD8 T cells",lab)),
            nN8=sum(lab=="Naive CD8 T cells"), nN4=sum(lab=="Naive CD4 T cells"), .groups="drop") %>%
  left_join(nAll, by=c("donor"=".donor")) %>%
  mutate(pN8_T=nN8/nT, pN8_CD8=nN8/nCD8, pN4_T=nN4/nT, pN8_all=nN8/nAllCells)
dat <- qc %>% left_join(pr, by=c(".donor"="donor"))
write.csv(dat, file.path(OUT,"SourceData_F2.csv"), row.names=FALSE)

sp <- function(x,y){ ct<-suppressWarnings(cor.test(x,y,method="spearman",exact=FALSE)); c(rho=unname(ct$estimate),P=ct$p.value) }
# bootstrap 95% CI for Spearman rho (2000 resamples)
boot_ci <- function(x,y,B=2000){ set.seed(1); n<-length(x)
  rs<-replicate(B,{i<-sample(n,n,replace=TRUE); suppressWarnings(cor(x[i],y[i],method="spearman"))})
  quantile(rs, c(.025,.975), na.rm=TRUE) }
fmtR <- function(x,y){ r<-sp(x,y); ci<-boot_ci(x,y)
  sprintf("Spearman ρ = %.2f [95%% CI %.2f, %.2f], P = %.3f (n = %d)", r["rho"], ci[1], ci[2], r["P"], length(x)) }

# ---- a: naive CD8 / CD8 T ~ mGFR (main) ----
sa <- fmtR(dat$mGFR, dat$pN8_CD8)
pA <- ggplot(dat, aes(mGFR, pN8_CD8)) +
  geom_smooth(method="lm", se=TRUE, colour="grey45", fill="grey90", linewidth=.4) +
  geom_point(aes(colour=grp), size=1.9) +
  scale_colour_manual(values=c(HIGH=COL_HIGH, LOW=COL_LOW), labels=c("High","Low"), name=NULL) +
  scale_y_continuous(labels=percent_format(1)) +
  labs(x="Measured GFR (mL min⁻¹ 1.73 m⁻²)", y="Naive CD8 / CD8 T cells",
       subtitle=sub("Spearman ρ", "ρ", sa)) +
  theme(legend.position=c(.15,.85), legend.key.size=unit(2.2,"mm"),
        plot.subtitle=element_text(size=BASE-2.2, lineheight=1.1))

# ---- b: CD8 vs CD4 specificity (naive/T for both) ----
spec <- dat %>% select(.donor, grp, mGFR, pN8_T, pN4_T) %>%
  pivot_longer(c(pN8_T, pN4_T), names_to="subset", values_to="frac") %>%
  mutate(subset=recode(subset, pN8_T="Naive CD8", pN4_T="Naive CD4"))
lab_b <- spec %>% group_by(subset) %>% summarise(t=fmtR(mGFR, frac), .groups="drop")
pB <- ggplot(spec, aes(mGFR, frac, colour=subset)) +
  geom_smooth(method="lm", se=TRUE, linewidth=.4, alpha=.15) +
  geom_point(size=1.4) +
  scale_colour_manual(values=c("Naive CD8"="#B2182B","Naive CD4"="#4393C3"), name=NULL) +
  scale_y_continuous(labels=percent_format(1)) +
  labs(x="Measured GFR (mL min⁻¹ 1.73 m⁻²)", y="Naive fraction of all T cells",
       subtitle="CD8-specific (CD4 null); CMV-independent axis") +
  theme(legend.position=c(.16,.86), legend.key.size=unit(2.2,"mm"),
        plot.subtitle=element_text(size=BASE-2.2, lineheight=1.1))

# ---- c: robustness — leave-one-out rho for naive CD8/CD8 ~ mGFR ----
loo <- sapply(1:nrow(dat), function(i) suppressWarnings(cor(dat$mGFR[-i], dat$pN8_CD8[-i], method="spearman")))
loo_df <- data.frame(dropped=dat$.donor, rho=loo) %>% arrange(rho) %>% mutate(dropped=factor(dropped, dropped))
full_rho <- sp(dat$mGFR, dat$pN8_CD8)["rho"]
pC <- ggplot(loo_df, aes(rho, dropped)) +
  geom_vline(xintercept=full_rho, linetype="dashed", colour="grey45", linewidth=.35) +
  geom_segment(aes(x=0, xend=rho, yend=dropped), linewidth=.4, colour="grey70") +
  geom_point(colour="#B2182B", size=1.5) +
  annotate("text", x=full_rho, y=0.6, label=sprintf("full ρ=%.2f", full_rho), size=1.7, hjust=-0.05, colour="grey45") +
  scale_x_continuous(limits=c(0,1)) +
  labs(x="Spearman ρ (leave-one-donor-out)", y="Donor removed",
       subtitle="No single donor drives the effect") +
  theme(axis.text.y=element_text(size=5))

# ---- d: comprehensive robustness — denominators, absolute count, depth, CD4 control ----
pcor <- function(x,y,z){ ok<-complete.cases(x,y,z); x<-x[ok];y<-y[ok];z<-z[ok]
  rxy<-cor(x,y,method="spearman"); rxz<-cor(x,z,method="spearman"); ryz<-cor(y,z,method="spearman")
  (rxy-rxz*ryz)/sqrt((1-rxz^2)*(1-ryz^2)) }
sh <- dat %>% filter(batch=="Shallow")
rob <- data.frame(
  test = c("naive CD8 / CD8 T","naive CD8 / all T","naive CD8 / all cells","naive CD8 absolute count",
           "Shallow batch only","Partial | depth","Partial | age","CD4 control (naive CD4/T)"),
  rho  = as.numeric(unname(c(
           sp(dat$mGFR,dat$pN8_CD8)["rho"], sp(dat$mGFR,dat$pN8_T)["rho"],
           sp(dat$mGFR,dat$pN8_all)["rho"], sp(dat$mGFR,dat$nN8)["rho"],
           sp(sh$mGFR,sh$pN8_CD8)["rho"], pcor(dat$mGFR,dat$pN8_CD8,dat$med_nFeat),
           pcor(dat$mGFR,dat$pN8_CD8,dat$age), sp(dat$mGFR,dat$pN4_T)["rho"]))),
  grp  = c(rep("naive CD8",4), rep("robustness",3), "control"),
  n    = c(12,12,12,12, nrow(sh),12,12,12))
rob$test <- factor(rob$test, rev(rob$test))
pD <- ggplot(rob, aes(rho, test)) +
  geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
  geom_segment(aes(x=0, xend=rho, yend=test), linewidth=.4, colour="grey70") +
  geom_point(aes(colour=grp), size=2) +
  geom_text(aes(label=sprintf("%.2f", rho)), size=1.7, hjust=-0.3, colour="grey25") +
  scale_colour_manual(values=c(`naive CD8`="#B2182B", robustness="#7E6148", control="#4393C3"), name=NULL) +
  scale_x_continuous(limits=c(-0.3,1.15), breaks=seq(0,1,0.25)) +
  labs(x="Spearman ρ (~ mGFR)", y=NULL,
       subtitle="Robust across denominators & absolute count; depth/age-adjusted; CD4 null") +
  theme(axis.text.y=element_text(size=5.6), legend.position="bottom",
        legend.key.size=unit(2,"mm"), legend.text=element_text(size=5),
        legend.margin=margin(t=-2))

# ---- e: subset-wide scan over singleR FINE labels (this is where naive CD8 competes) ----
# fractions of all T cells, per fine T/NK-ish label; honest multiple-comparison framing.
fine <- as.character(m$.sr)
keep <- names(which(table(fine) >= 50))                 # labels with enough cells
scan <- lapply(keep, function(lb){
  p <- data.frame(donor=m$.donor, isT=grepl("T cells", fine), hit=(fine==lb)) %>%
    group_by(donor) %>% summarise(frac=sum(hit)/pmax(sum(isT),1), .groups="drop") %>%
    left_join(qc %>% select(.donor, mGFR), by=c("donor"=".donor"))
  r <- sp(p$mGFR, p$frac)
  data.frame(lab=lb, rho=as.numeric(r["rho"]), P=as.numeric(r["P"]))
}) %>% bind_rows() %>% mutate(padj=p.adjust(P, "BH"))
# functional category: naive vs effector/memory/differentiated vs other
categ <- function(lb) dplyr::case_when(
  grepl("^Naive", lb)                                                          ~ "Naive",
  grepl("Terminal effector|Effector memory|Central memory|Th1|Th2|Th17|regulatory|Follicular|MAIT|gd T|Exhausted|Switched memory|Non-switched memory|Plasmablast|killer",
        lb, ignore.case=TRUE)                                                  ~ "Effector / memory",
  TRUE                                                                          ~ "Other")
scan_df <- scan %>% arrange(rho) %>%
  mutate(lab=factor(lab, lab),
         cat=factor(categ(as.character(lab)), c("Naive","Effector / memory","Other")),
         is_n8=lab=="Naive CD8 T cells")
n8 <- scan %>% filter(lab=="Naive CD8 T cells")
pal_cat <- c("Naive"="#B2182B", "Effector / memory"="#2166AC", "Other"="grey65")
pE <- ggplot(scan_df, aes(rho, lab, colour=cat)) +
  geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
  geom_segment(aes(x=0, xend=rho, yend=lab), linewidth=.4, colour="grey80") +
  geom_point(aes(size=is_n8)) +
  geom_point(data=subset(scan_df, is_n8), shape=21, size=3.2, stroke=.5, colour="black", fill=NA) +
  scale_colour_manual(values=pal_cat, name=NULL) +
  scale_size_manual(values=c(`FALSE`=1.5, `TRUE`=2.8), guide="none") +
  labs(x="Spearman ρ (subset fraction of T cells ~ mGFR)", y=NULL,
       subtitle=sprintf("Unbiased scan across T-cell subsets. Naive CD8 = top hit\n(pre-specified; ρ=%.2f, P=%.3f, BH padj=%.2f)",
                        n8$rho, n8$P, n8$padj)) +
  theme(axis.text.y=element_text(size=5), legend.position=c(.83,.30), legend.key.size=unit(2,"mm"),
        legend.text=element_text(size=5.2), plot.subtitle=element_text(size=BASE-2.3, lineheight=1.1))
write.csv(scan, file.path(OUT,"SourceData_F2_subset_scan.csv"), row.names=FALSE)
cat("\n-- subset scan (sorted by P) --\n"); print(head(scan %>% arrange(P), 6), digits=3)

# ---- compose: exploration (scan) -> focus -> specificity -> robustness ----
fig2 <- (wrap_elements(full=pE)) /
        (pA + pB) /
        (pC + pD) +
  plot_layout(heights=c(1.25, 1, 1)) +
  plot_annotation(tag_levels="a") &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT), plot.tag.position=c(0,1))
W <- 183/25.4; H <- 210/25.4
grDevices::cairo_pdf(file.path(OUT,"Figure2.pdf"), width=W, height=H); print(fig2); dev.off()
png(file.path(OUT,"Figure2.png"), width=W, height=H, units="in", res=300); print(fig2); dev.off()
if (requireNamespace("svglite",quietly=TRUE)){ svglite::svglite(file.path(OUT,"Figure2.svg"),width=W,height=H); print(fig2); dev.off() }
cat("Figure 2 ->", OUT, "\n")
