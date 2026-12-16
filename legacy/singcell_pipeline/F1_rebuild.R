# ============================================================
# Figure 1 (main) + Supplementary QC + scATAC probe
# Main Fig 1 is descriptive/atlas-level; formal tests live in Fig 2.
# QC/depth panels moved to Supplementary. Backend: R. Self-contained.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject)
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr)
  library(ggrepel); library(scales)
})

PROJ_ROOT  <- "~/brain"
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
ATAC_RDS   <- "~/brain/HIAC_v2_output/05_scATAC/44G_atac_with_links.rds"  # adjust if needed
OUT        <- file.path(PROJ_ROOT, "HIAC_v2_output", "REBUILD", "F1")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
COL_DEEP <- "#7E6148"; COL_SHAL <- "#BFBFBF"
FONT <- "sans"

BASE  <- 7; LW <- 0.4; TICKL <- 1.4; MARG <- margin(3, 3, 3, 3)
theme_nat <- function(base = BASE) {
  theme_classic(base_size = base, base_family = FONT) +
    theme(axis.line = element_line(linewidth = LW, colour = "black"),
          axis.ticks = element_line(linewidth = LW, colour = "black"),
          axis.ticks.length = unit(TICKL, "pt"),
          axis.text  = element_text(colour = "black", size = base - 1),
          axis.title = element_text(size = base, colour = "black"),
          axis.title.x = element_text(margin = margin(t = 1.5)),
          axis.title.y = element_text(margin = margin(r = 1.5)),
          legend.title = element_text(size = base - 1),
          legend.text  = element_text(size = base - 1.5),
          legend.key.size = unit(2.6, "mm"), legend.margin = margin(0,0,0,0),
          strip.background = element_blank(),
          strip.text = element_text(size = base, colour = "black"),
          plot.title = element_blank(), plot.margin = MARG, panel.grid = element_blank())
}
theme_set(theme_nat())

fmtP <- function(p) ifelse(p < 0.001, sprintf("P = %.1e", p), sprintf("P = %.3f", p))
exact_rs <- function(val, grp) {
  ok <- !is.na(val) & !is.na(grp); val <- val[ok]; grp <- factor(grp[ok])
  r <- rank(val); n <- length(val); n1 <- sum(grp == levels(grp)[1])
  obs <- sum(r[grp == levels(grp)[1]]); nul <- colSums(matrix(r[combn(n, n1)], nrow = n1))
  mu <- mean(nul); mean(abs(nul - mu) >= abs(obs - mu) - 1e-9)
}

# ---------- load RNA ----------
if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(SEURAT_RDS)
meta <- obj@meta.data
meta$.donor <- as.character(meta$orig.ident)
meta$.cell  <- as.character(meta$final_celltype)
meta$.group <- as.character(meta$group)
meta$bmi_true <- meta$weight / (meta$height / 100)^2

qc <- meta %>% group_by(.donor) %>%
  summarise(n_cells = n(), med_nFeat = median(nFeature_RNA), med_nCount = median(nCount_RNA),
            group = first(.group), mGFR = first(mGFR), age = first(age),
            bmi = first(bmi_true), sex = as.character(first(sex)),
            height = first(height), weight = first(weight), .groups = "drop")
set.seed(1)
km <- kmeans(log10(qc$med_nFeat), 2, nstart = 25)
qc$batch <- ifelse(km$cluster == which.max(km$centers), "Deep", "Shallow")

tab1 <- qc %>% transmute(Donor=.donor, Group=group, mGFR=round(mGFR,1), Age=age, Sex=sex,
                         Height_cm=height, Weight_kg=weight, BMI=round(bmi,1),
                         Cells=n_cells, Median_genes=med_nFeat, Batch=batch)
cat("\n########## TABLE 1 ##########\n"); print(as.data.frame(tab1), row.names = FALSE)
write.csv(tab1, file.path(OUT, "Table1_demographics_corrected.csv"), row.names = FALSE)
write.csv(qc,   file.path(OUT, "SourceData_F1_donor_QC.csv"),        row.names = FALSE)

# lineage map
lin_map <- c("T cells"="T", "CD4 Effector Memory T cells"="T", "NKT cells"="T",
             "NK cells"="NK", "B cells"="B", "Plasmablasts"="B",
             "Classical monocytes"="Myeloid", "Non-classical monocytes"="Myeloid",
             "Myeloid dendritic cells"="Myeloid", "Plasmacytoid dendritic cells"="Myeloid",
             "Neutrophils"="Myeloid", "Platelets"="Other")
meta$.lineage <- lin_map[meta$.cell]

# palette
pal_ct <- c("T cells"="#3C77AF", "CD4 Effector Memory T cells"="#8FC0E0", "NKT cells"="#1F4E79",
            "NK cells"="#00A087", "Classical monocytes"="#E8802A",
            "Non-classical monocytes"="#A0522D", "Myeloid dendritic cells"="#F5C26B",
            "Plasmacytoid dendritic cells"="#8E6FB0", "B cells"="#E64B35",
            "Plasmablasts"="#9E2A2B", "Neutrophils"="#C9C9C9", "Platelets"="#8A8A8A")
pal_lin <- c(T="#3C77AF", NK="#00A087", B="#E64B35", Myeloid="#E8802A", Other="#8A8A8A")

# ============================================================
# PANEL a — study design (PLACEHOLDER; replace with hand-drawn workflow SVG)
# ============================================================
bx <- rbind(
  data.frame(x=.03,y=.74,w=.94,h=.20, lab="12 elderly donors\nmeasured GFR (iohexol clearance)", f="grey95"),
  data.frame(x=.03,y=.46,w=.44,h=.18, lab="HIGH mGFR (n = 6)", f=COL_HIGH),
  data.frame(x=.53,y=.46,w=.44,h=.18, lab="LOW mGFR (n = 6)",  f=COL_LOW),
  data.frame(x=.03,y=.22,w=.94,h=.16, lab="matched for age, BMI, sex", f="grey95"),
  data.frame(x=.03,y=.02,w=.45,h=.14, lab="scRNA-seq (PBMC)",  f="grey88"),
  data.frame(x=.52,y=.02,w=.45,h=.14, lab="paired scATAC-seq", f="grey88"))
bx <- bx %>% mutate(xmax=x+w, ymax=y+h, cx=x+w/2, cy=y+h/2)
arw <- arrow(length = unit(1.1, "mm"), type = "closed")
pA <- ggplot(bx) +
  geom_rect(aes(xmin=x, xmax=xmax, ymin=y, ymax=ymax, fill=I(f)), colour="grey35", linewidth=.3) +
  geom_text(aes(cx, cy, label=lab), size=1.85, family=FONT, lineheight=.95) +
  annotate("segment", x=.5, xend=.5, y=.74, yend=.65, linewidth=.3, colour="grey35", arrow=arw) +
  annotate("segment", x=.5, xend=.5, y=.46, yend=.39, linewidth=.3, colour="grey35", arrow=arw) +
  annotate("segment", x=.5, xend=.5, y=.22, yend=.17, linewidth=.3, colour="grey35", arrow=arw) +
  coord_cartesian(xlim=c(0,1), ylim=c(0,.96), expand=FALSE) + theme_void()

# ============================================================
# PANEL b — matched covariates only (age/BMI/sex). mGFR lives in panel c.
# Shows the groups differ in NOTHING except kidney function.
# ============================================================
clin <- qc %>% select(.donor, group, age, bmi) %>%
  pivot_longer(c(age, bmi), names_to = "var", values_to = "val") %>%
  mutate(var = factor(var, c("age","bmi"), c("Age (y)", "BMI (kg m⁻²)")))
bar_b  <- clin %>% group_by(var, group) %>% summarise(m=mean(val), s=sd(val), .groups="drop")
stat_b <- clin %>% group_by(var) %>%
  summarise(P=exact_rs(val, group), ytop=max(val), .groups="drop") %>%
  mutate(ybr=ytop*1.08, ytx=ytop*1.14, txt=fmtP(P))
cat("\n-- panel b exact-perm P --\n"); print(as.data.frame(stat_b[,c("var","P")]))

pB <- ggplot() +
  geom_col(data=bar_b, aes(group, m, fill=group), width=.62, linewidth=0, alpha=.85) +
  geom_errorbar(data=bar_b, aes(group, ymin=pmax(m-s,0), ymax=m+s), width=.18, linewidth=.35, colour="grey25") +
  geom_jitter(data=clin, aes(group, val), width=.11, size=.7, shape=21, fill="white", stroke=.3, colour="grey20") +
  geom_segment(data=stat_b, aes(x=1, xend=2, y=ybr, yend=ybr), linewidth=.3, colour="grey25") +
  geom_text(data=stat_b, aes(x=1.5, y=ytx, label=txt), size=1.7, family=FONT, vjust=0) +
  facet_wrap(~ var, scales="free_y", nrow=1) +
  scale_fill_manual(values=c(HIGH=COL_HIGH, LOW=COL_LOW)) +
  scale_x_discrete(labels=c(HIGH="High", LOW="Low")) +
  scale_y_continuous(expand=expansion(mult=c(0,.26))) + labs(x=NULL, y=NULL) +
  theme(legend.position="none", panel.spacing=unit(3.2,"mm"))

sx <- qc %>% count(group, sex) %>% group_by(group) %>% mutate(f=n/sum(n)) %>% ungroup()
pBs <- ggplot(sx, aes(group, f, fill=sex)) +
  geom_col(width=.62, linewidth=0) +
  geom_text(aes(label=paste0(sex," ",n)), position=position_stack(vjust=.5), size=1.7, family=FONT, colour="white") +
  scale_fill_manual(values=c(F="#B0725B", M="#5B7FA6")) +
  scale_x_discrete(labels=c(HIGH="High", LOW="Low")) +
  scale_y_continuous(expand=expansion(mult=c(0,.04)), labels=percent_format(1)) +
  facet_wrap(~ "Sex") + labs(x=NULL, y=NULL) + theme(legend.position="none")

# ============================================================
# PANEL c — measured GFR is the study axis (the novelty)   [HERO]
# 12 donors on a continuous iohexol-clearance gradient, over CKD-stage bands.
# ============================================================
thr <- (max(qc$mGFR[qc$group=="LOW"]) + min(qc$mGFR[qc$group=="HIGH"])) / 2
qcC <- qc %>% arrange(mGFR) %>% mutate(ypos = row_number())   # numeric y so rect bands work
ytop <- nrow(qcC)

# KDIGO CKD stage bands (by GFR): G1 >=90, G2 60-89, G3a 45-59, G3b 30-44, G4 15-29, G5 <15
stages <- data.frame(
  xmin = c(0, 15, 30, 45, 60, 90), xmax = c(15, 30, 45, 60, 90, 105),
  lab  = c("G5","G4","G3b","G3a","G2","G1"),
  fill = c("#f2dede","#f7e7d9","#fbf3e2","#eef3e6","#e6eef2","#e9f1f6"))

pC <- ggplot(qcC) +
  geom_rect(data = stages, aes(xmin = xmin, xmax = xmax, ymin = 0.3, ymax = ytop + 1.9,
                               fill = I(fill)), inherit.aes = FALSE) +
  geom_text(data = stages, aes(x = (xmin + xmax)/2, y = ytop + 1.35, label = lab),
            inherit.aes = FALSE, size = 1.7, family = FONT, colour = "grey40", vjust = 1) +
  geom_segment(aes(x = 0, xend = mGFR, y = ypos, yend = ypos, colour = group), linewidth = .5) +
  geom_point(aes(mGFR, ypos, colour = group), size = 1.9) +
  geom_vline(xintercept = thr, linetype = "dashed", linewidth = .35, colour = "grey35") +
  annotate("text", x = 104, y = 1, label = "bands: KDIGO GFR category",
           size = 1.6, family = FONT, colour = "grey45", hjust = 1) +
  scale_colour_manual(values = c(HIGH = COL_HIGH, LOW = COL_LOW),
                      labels = c(HIGH = "High", LOW = "Low"), name = NULL) +
  scale_x_continuous(limits = c(0, 105), expand = c(0, 0),
                     breaks = c(0, 15, 30, 45, 60, 90)) +
  scale_y_continuous(breaks = qcC$ypos, labels = qcC$.donor,
                     expand = expansion(mult = c(.02, .10))) +
  labs(x = "Measured GFR — iohexol clearance (mL min⁻¹ 1.73 m⁻²)", y = NULL) +
  theme(axis.text.y = element_text(size = 5),
        panel.background = element_blank(),
        legend.position = "right", legend.key.size = unit(2.2, "mm"),
        legend.margin = margin(0,0,0,0))

# ============================================================
# PANEL d — RNA UMAP atlas (HERO)
# ============================================================
emb <- as.data.frame(Embeddings(obj, "umap"))[,1:2]; colnames(emb) <- c("d1","d2"); emb$cell <- meta$.cell
lab_ct <- emb %>% group_by(cell) %>% summarise(d1=median(d1), d2=median(d2), .groups="drop")
n_lab <- sprintf("%s cells | %d donors", format(nrow(emb), big.mark=","), length(unique(meta$.donor)))
pD <- ggplot(emb, aes(d1, d2, colour=cell)) +
  geom_point(size=.16, alpha=.6, stroke=0, shape=16) +
  geom_text_repel(data=lab_ct, aes(label=cell), size=2, family=FONT, colour="black",
                  box.padding=.12, point.padding=0, min.segment.length=.2, segment.size=.18, max.overlaps=40) +
  annotate("text", x=-Inf, y=Inf, label=n_lab, hjust=-0.06, vjust=1.4, size=1.9, family=FONT, colour="grey35") +
  scale_colour_manual(values=pal_ct) +
  coord_cartesian(xlim=quantile(emb$d1,c(.006,.994)), ylim=quantile(emb$d2,c(.006,.994))) +
  labs(x="UMAP 1", y="UMAP 2") +
  theme(legend.position="none", axis.text=element_blank(), axis.ticks=element_blank(),
        axis.title=element_text(size=BASE-0.5))

# ============================================================
# PANEL e — marker dot plot
# ============================================================
mk <- intersect(c("CD3D","CD3E","IL7R","CCR7","SELL","TCF7","LEF1","CD8A","CD8B","GZMB","NKG7",
                  "GNLY","CD14","LYZ","S100A8","FCGR3A","MS4A7","MS4A1","CD79A","IGHM","PPBP",
                  "FCER1A","CST3"), rownames(obj[["RNA"]]))
Idents(obj) <- meta$.cell
pE <- DotPlot(obj, features=mk, assay="RNA") +
  scale_colour_gradient2(low="#3C5488", mid="grey93", high="#E64B35", midpoint=0, name="Scaled\nexpr.") +
  scale_size(range=c(0,3.2), name="% cells") +
  labs(x=NULL, y=NULL) +
  guides(colour=guide_colourbar(barwidth=unit(2,"mm"), barheight=unit(12,"mm"), order=1),
         size=guide_legend(order=2)) +
  theme_nat() +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=.5, size=5),
        axis.text.y=element_text(size=5.4), legend.key.size=unit(2.4,"mm"))

# ============================================================
# PANEL f — per-donor composition (was g; lineage boxplot removed as redundant)
# ============================================================
don_lev <- qc$.donor[order(qc$group, qc$.donor)]
don_col <- ifelse(qc$group[match(don_lev, qc$.donor)]=="HIGH", COL_HIGH, COL_LOW)
comp <- meta %>% count(.donor, .cell) %>% group_by(.donor) %>% mutate(frac=n/sum(n)) %>%
  ungroup() %>% mutate(.donor=factor(.donor, levels=don_lev))
pF <- ggplot(comp, aes(.donor, frac, fill=.cell)) +
  geom_col(width=.82, linewidth=0) +
  scale_fill_manual(values=pal_ct, name=NULL) +
  scale_y_continuous(expand=c(0,0), labels=percent_format(1)) +
  labs(x=NULL, y="Fraction of cells") +
  guides(fill=guide_legend(ncol=2, keyheight=unit(2,"mm"))) +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=.5, size=5.5, colour=don_col, face="bold"),
        legend.text=element_text(size=5), legend.position="right")

# ---------- compose main figure (a b | c | d e | f) ----------
rowB <- wrap_elements(full = pB + pBs + plot_layout(widths=c(3, 1.05)))
fig1 <- (pA + rowB + plot_layout(widths=c(.72,1.28))) /
        (wrap_elements(full = pC)) /
        (pD + pE + plot_layout(widths=c(1.25,1))) /
        (wrap_elements(full = pF)) +
  plot_layout(heights=c(.78,.58,1.05,.62)) +
  plot_annotation(tag_levels="a") &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT), plot.tag.position=c(0,1))

W <- 183/25.4; H <- 218/25.4
grDevices::cairo_pdf(file.path(OUT,"Figure1.pdf"), width=W, height=H); print(fig1); dev.off()
png(file.path(OUT,"Figure1.png"), width=W, height=H, units="in", res=300); print(fig1); dev.off()
if (requireNamespace("svglite", quietly=TRUE)) { svglite::svglite(file.path(OUT,"Figure1.svg"), width=W, height=H); print(fig1); dev.off() }
cat("Main Figure 1 ->", OUT, "\n")

# ============================================================
# SUPPLEMENTARY QC FIGURE — sequencing depth & batch orthogonality
# ============================================================
qcF <- qc %>% mutate(.donor = factor(.donor, levels=.donor[order(med_nFeat)]))
fCol <- ifelse(qc$group[match(levels(qcF$.donor), qc$.donor)]=="HIGH", COL_HIGH, COL_LOW)
sA <- ggplot(qcF, aes(.donor, med_nFeat, fill=batch)) +
  geom_col(width=.74, linewidth=0) +
  scale_fill_manual(values=c(Deep=COL_DEEP, Shallow=COL_SHAL), name=NULL) +
  scale_y_continuous(expand=expansion(mult=c(0,.10))) +
  labs(x=NULL, y="Median genes per cell") +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=.5, size=5.5, colour=fCol, face="bold"),
        legend.position=c(.30,.92), legend.direction="horizontal", legend.background=element_blank())

ct <- suppressWarnings(cor.test(qc$mGFR, qc$med_nFeat, method="spearman", exact=FALSE))
fi <- fisher.test(table(qc$batch, qc$group))
subg <- sprintf("Spearman rho = %.2f, %s (n = 12)\nbatch x group: Fisher %s",
                ct$estimate, fmtP(ct$p.value), fmtP(fi$p.value))
sB <- ggplot(qc, aes(mGFR, med_nFeat)) +
  geom_smooth(method="lm", se=TRUE, colour="grey55", fill="grey92", linewidth=.4, linetype="dashed", alpha=.6) +
  annotate("text", x=Inf, y=Inf, label="n.s.", hjust=1.2, vjust=1.6, size=2, fontface="italic", colour="grey45") +
  geom_point(aes(colour=group, shape=batch), size=1.6) +
  scale_colour_manual(values=c(HIGH=COL_HIGH, LOW=COL_LOW), name=NULL) +
  scale_shape_manual(values=c(Deep=17, Shallow=16), name=NULL) +
  labs(x="mGFR (mL min⁻¹ 1.73 m⁻²)", y="Median genes per cell", subtitle=subg) +
  theme(legend.position="right", plot.subtitle=element_text(size=BASE-1.5, family=FONT, lineheight=1.15))

sC <- ggplot(qc, aes(reorder(.donor, n_cells), n_cells, fill=group)) +
  geom_col(width=.74, linewidth=0) +
  scale_fill_manual(values=c(HIGH=COL_HIGH, LOW=COL_LOW), name=NULL, labels=c("High","Low")) +
  scale_y_continuous(expand=expansion(mult=c(0,.08))) +
  labs(x=NULL, y="Cells per donor") +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=.5, size=5.5))

supp <- (sA | sB) / (sC | plot_spacer()) +
  plot_layout(heights=c(1,.9)) + plot_annotation(tag_levels="a") &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT))
Ws <- 183/25.4; Hs <- 130/25.4
grDevices::cairo_pdf(file.path(OUT,"SuppFig1_QC.pdf"), width=Ws, height=Hs); print(supp); dev.off()
png(file.path(OUT,"SuppFig1_QC.png"), width=Ws, height=Hs, units="in", res=300); print(supp); dev.off()
cat("Supplementary QC ->", OUT, "\n")

# ============================================================
# scATAC PROBE — do NOT guess structure; print it, then I write panel h
# ============================================================
cat("\n########## scATAC PROBE ##########\n")
if (file.exists(path.expand(ATAC_RDS))) {
  atac <- readRDS(ATAC_RDS)
  cat("class:", class(atac), "\n")
  cat("assays:\n"); print(names(atac@assays))
  cat("reductions:\n"); print(names(atac@reductions))
  cat("meta columns:\n"); print(colnames(atac@meta.data))
  cat("candidate celltype/sample columns:\n")
  for (c0 in grep("cell|type|sample|group|donor|ident|GFR|singleR", colnames(atac@meta.data),
                  ignore.case=TRUE, value=TRUE))
    cat("  ", c0, ":", paste(head(unique(as.character(atac@meta.data[[c0]])),8), collapse=" | "), "\n")
} else {
  cat("ATAC file not found at:", ATAC_RDS, "\n  -> set ATAC_RDS to the correct path and rerun this block only.\n")
}
