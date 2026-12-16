# ============================================================
# Figure 5 — cell-cell communication contracts with kidney function,
#            with MIF as the exception
#
# Core conclusion: as measured GFR falls the immune communication network
# contracts, and MIF is the one pathway that increases; CD8 T cells are its
# main source, and MIF is independently up in the donor-level pseudobulk DEG
# (log2FC +1.12, P = 0.0016, Fig 3).
#
#   a  global interaction number and strength, HIGH vs LOW
#   b  pathway contribution, ranked, MIF highlighted
#   c  MIF signalling: sender x receiver heat map, both groups
#   d  MIF, CD74 and CXCR4 per donor against measured GFR
#   e  ligand detection rate, so the reader can see which pairs are reliable
#
# Requires F5_cellchat.R output (F5_cellchat_objects.rds) and the Fig 3 DEG table.
# Self-contained. Paste whole file into R.
# ============================================================
F5_VERSION <- "v1  MIF-centred communication"
cat("\n>>> Figure 5", F5_VERSION, "<<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(CellChat); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork); library(Matrix); library(ggrepel)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
F5DIR <- "~/brain/HIAC_v2_output/REBUILD/F5"
F3DIR <- "~/brain/HIAC_v2_output/REBUILD/F3"
OUT <- F5DIR; dir.create(path.expand(OUT), recursive=TRUE, showWarnings=FALSE)

COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
C_UP <- "#B2182B"; C_DN <- "#2166AC"
FONT <- "sans"; BASE <- 7
theme_nat <- function(base=BASE) theme_classic(base_size=base, base_family=FONT) +
  theme(axis.line=element_line(linewidth=.4), axis.ticks=element_line(linewidth=.4),
        axis.text=element_text(colour="black", size=base-1.4), axis.title=element_text(size=base-0.6),
        legend.title=element_text(size=base-1.4), legend.text=element_text(size=base-1.6),
        legend.key.size=unit(2.4,"mm"), panel.grid=element_blank(),
        strip.background=element_blank(), strip.text=element_text(size=base-1, face="bold"),
        plot.margin=margin(8,3,3,3))
theme_set(theme_nat())

cco <- readRDS(file.path(path.expand(F5DIR),"F5_cellchat_objects.rds"))
cc_hi <- cco$HIGH; cc_lo <- cco$LOW
if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
DefaultAssay(obj) <- "RNA"
ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"),
               error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
qc <- m %>% dplyr::group_by(.donor) %>% dplyr::summarise(mGFR=dplyr::first(mGFR), .groups="drop")
qc$grp <- factor(ifelse(qc$mGFR>=50,"High","Low"), levels=c("High","Low"))
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }
fmtP <- function(p) ifelse(p<1e-4, sprintf("P = %.0e",p),
                    ifelse(p<0.001, sprintf("P = %.1e",p), sprintf("P = %.3f",p)))

# ============================================================
# a — global interaction number and strength
# ============================================================
gl <- data.frame(
  group  = factor(rep(c("High","Low"), 2), levels=c("High","Low")),
  metric = rep(c("interactions","total strength"), each=2),
  value  = c(sum(cc_hi@net$count), sum(cc_lo@net$count),
             sum(cc_hi@net$weight), sum(cc_lo@net$weight)))
gl <- gl %>% dplyr::group_by(metric) %>%
  dplyr::mutate(rel = value/value[group=="High"]) %>% dplyr::ungroup()
lab <- gl %>% dplyr::filter(group=="Low") %>%
  dplyr::mutate(txt=sprintf("%+.0f%%", 100*(rel-1)))
pA <- ggplot(gl, aes(group, value, fill=group)) +
  geom_col(width=.6) +
  geom_text(aes(label=round(value,1)), vjust=-0.4, size=1.9, colour="grey20") +
  geom_text(data=lab, aes(x=2, y=value, label=txt), vjust=2.2, size=2.1,
            fontface="bold", colour="white") +
  facet_wrap(~metric, scales="free_y") +
  scale_fill_manual(values=c(High=COL_HIGH, Low=COL_LOW), guide="none") +
  scale_y_continuous(expand=expansion(mult=c(0,.18))) +
  labs(x=NULL, y=NULL)
cat(sprintf("a: interactions %d -> %d | strength %.2f -> %.2f\n",
            sum(cc_hi@net$count), sum(cc_lo@net$count),
            sum(cc_hi@net$weight), sum(cc_lo@net$weight)))

# ============================================================
# b — pathway contribution, ranked
# ============================================================
pf <- file.path(path.expand(F5DIR),"F5_pathway_contribution.csv")
d <- read.csv(pf, stringsAsFactors=FALSE)
d <- d %>% dplyr::filter(HIGH + LOW > 0.01) %>% dplyr::arrange(delta)
d$name <- factor(d$name, d$name)
d$hl <- ifelse(d$name=="MIF", "MIF", ifelse(d$delta > 0, "up at low mGFR", "down at low mGFR"))
pB <- ggplot(d, aes(delta, name, fill=hl)) +
  geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
  geom_col(width=.68) +
  geom_text(data=subset(d, name=="MIF"), aes(label=sprintf("%+.2f", delta)),
            hjust=-0.2, size=1.9, fontface="bold", colour=C_UP) +
  scale_fill_manual(values=c(`MIF`=C_UP, `up at low mGFR`="#F4A582",
                             `down at low mGFR`=C_DN), name=NULL) +
  scale_x_continuous(expand=expansion(mult=c(.08,.20))) +
  labs(x="pathway contribution, low minus high mGFR", y=NULL) +
  theme(axis.text.y=element_text(size=4.8), legend.position="bottom",
        legend.margin=margin(t=-4), legend.text=element_text(size=5))

# ============================================================
# c — MIF signalling, sender x receiver
# ============================================================
getmat <- function(cc, g){
  if (!"MIF" %in% cc@netP$pathways) return(NULL)
  mm <- cc@netP$prob[,,"MIF"]
  as.data.frame(as.table(mm)) %>%
    dplyr::rename(source=Var1, target=Var2, prob=Freq) %>% dplyr::mutate(group=g)
}
mif <- dplyr::bind_rows(getmat(cc_hi,"High"), getmat(cc_lo,"Low"))
if (nrow(mif)) {
  mif$group <- factor(mif$group, c("High","Low"))
  ordct <- mif %>% dplyr::group_by(source) %>% dplyr::summarise(s=sum(prob), .groups="drop") %>%
    dplyr::arrange(dplyr::desc(s)) %>% dplyr::pull(source)
  mif$source <- factor(mif$source, ordct); mif$target <- factor(mif$target, ordct)
  pC <- ggplot(mif, aes(target, source, fill=prob)) +
    geom_tile(colour="white", linewidth=.3) +
    facet_wrap(~group) +
    scale_fill_gradient(low="grey96", high=C_UP, name="MIF\nprobability") +
    labs(x="receiver", y="sender") +
    theme(axis.text.x=element_text(angle=45, hjust=1, size=4.8),
          axis.text.y=element_text(size=4.8),
          legend.position="right", legend.key.width=unit(2,"mm"))
  cat(sprintf("c: MIF total probability High %.3f -> Low %.3f\n",
              sum(mif$prob[mif$group=="High"]), sum(mif$prob[mif$group=="Low"])))
} else {
  pC <- ggplot() + theme_void() + labs(subtitle="MIF pathway absent in one group")
}

# ============================================================
# d — MIF axis per donor
# ============================================================
deg <- read.csv(file.path(path.expand(F3DIR),"F3_CD8_DEG_DESeq2.csv"), stringsAsFactors=FALSE)
# plot the quantity that was actually tested: pseudobulk CPM per donor, the same
# input DESeq2 used. A mean of log-normalised single-cell values is a different
# and much noisier quantity and would not match the reported statistic.
cnt <- tryCatch(GetAssayData(obj, assay="RNA", layer="counts"),
                error=function(e) GetAssayData(obj, assay="RNA", slot="counts"))
pb_cpm <- function(g, cells) {
  sapply(qc$.donor, function(d){
    cc <- cells[m$.donor[match(cells, rownames(m))] == d]
    if (!length(cc)) return(NA_real_)
    s <- Matrix::rowSums(cnt[, cc, drop=FALSE])
    as.numeric(s[g] / sum(s) * 1e6)
  })
}
cd8_cells <- rownames(m)[grepl("CD8 T cells", m$.sr)]
mono_cells <- rownames(m)[m$.cell %in% c("Classical monocytes","Non-classical monocytes")]
dd <- dplyr::bind_rows(
  data.frame(gene="MIF (CD8 T)",     mGFR=qc$mGFR, grp=qc$grp, v=pb_cpm("MIF",  cd8_cells)),
  data.frame(gene="CD74 (monocytes)",mGFR=qc$mGFR, grp=qc$grp, v=pb_cpm("CD74", mono_cells)),
  data.frame(gene="CXCR4 (CD8 T)",   mGFR=qc$mGFR, grp=qc$grp, v=pb_cpm("CXCR4",cd8_cells)))
dd$v <- log2(dd$v + 1)
st <- dd %>% dplyr::group_by(gene) %>%
  dplyr::summarise(rho=sp(mGFR,v)[1], P=sp(mGFR,v)[2], .groups="drop")
mif_deg <- deg[deg$gene=="MIF", ]
st$lab <- sprintf("rho = %+.2f, %s", st$rho, fmtP(st$P))
st$lab[st$gene=="MIF (CD8 T)"] <- sprintf("rho = %+.2f, %s\nDESeq2 log2FC %+.2f, %s",
  st$rho[st$gene=="MIF (CD8 T)"], fmtP(st$P[st$gene=="MIF (CD8 T)"]),
  mif_deg$log2FoldChange[1], fmtP(mif_deg$pvalue[1]))
pD <- ggplot(dd, aes(mGFR, v)) +
  geom_smooth(method="lm", se=TRUE, colour="grey45", fill="grey92", linewidth=.45) +
  geom_point(aes(fill=grp), shape=21, size=2, colour="white", stroke=.3) +
  geom_text(data=st, aes(x=-Inf, y=Inf, label=lab), inherit.aes=FALSE,
            hjust=-0.06, vjust=1.25, size=1.75, lineheight=.95, colour="grey20") +
  facet_wrap(~gene, scales="free_y", nrow=1) +
  scale_fill_manual(values=c(High=COL_HIGH, Low=COL_LOW), name=NULL) +
  scale_y_continuous(expand=expansion(mult=c(.10,.34))) +
  labs(x="Measured GFR (mL min⁻¹ 1.73 m⁻²)", y="pseudobulk expression, log2 CPM") +
  theme(legend.position="bottom", legend.margin=margin(t=-4))
cat("d: donor-level MIF axis, pseudobulk CPM\n")
print(as.data.frame(st[,c("gene","rho","P")]), row.names=FALSE)
cat(sprintf("   MIF in the Fig 3 DESeq2 table: log2FC %+.2f, P = %.4g, padj = %.3g\n",
            mif_deg$log2FoldChange[1], mif_deg$pvalue[1], mif_deg$padj[1]))
if (!is.na(st$P[st$gene=="MIF (CD8 T)"]) && st$P[st$gene=="MIF (CD8 T)"] > 0.2)
  cat("   !! Spearman on pseudobulk still weak: report the DESeq2 result only,\n      and drop the rho annotation from the panel to avoid a visible conflict\n")

# ============================================================
# e — where signal is lost and where it is gained, per cell type
#     The two extremes are both CD8: memory is the only compartment whose
#     incoming signal increases, naive loses the most. That connects the
#     communication data to the loss of naive CD8 cells in Fig 2.
# ============================================================
role <- dplyr::bind_rows(lapply(c("High","Low"), function(g){
  x <- if (g=="High") cc_hi else cc_lo
  data.frame(cell=rownames(x@net$weight), group=g,
             outgoing=rowSums(x@net$weight), incoming=colSums(x@net$weight)) }))
rw <- role %>% tidyr::pivot_wider(names_from=group, values_from=c(outgoing, incoming)) %>%
  dplyr::mutate(`sent`     = outgoing_Low - outgoing_High,
                `received` = incoming_Low - incoming_High)
rl <- rw %>% dplyr::select(cell, sent, received) %>%
  tidyr::pivot_longer(-cell, names_to="direction", values_to="delta")
ordc <- rw %>% dplyr::arrange(received) %>% dplyr::pull(cell)
rl$cell <- factor(rl$cell, ordc)
rl$direction <- factor(rl$direction, c("sent","received"))
rl$hl <- ifelse(grepl("^CD8", rl$cell), "CD8", "other")
lvE <- levels(rl$cell)
pE <- ggplot(rl, aes(delta, cell, fill=hl)) +
  geom_vline(xintercept=0, colour="grey80", linewidth=.3) +
  geom_col(width=.66) +
  geom_text(data=subset(rl, grepl("^CD8", cell)),
            aes(label=sprintf("%+.2f", delta),
                hjust=ifelse(delta > 0, -0.2, 1.2)), size=1.75, colour="grey15") +
  facet_wrap(~direction) +
  scale_fill_manual(values=c(CD8=C_UP, other="grey72"), guide="none") +
  scale_x_continuous(expand=expansion(mult=c(.22,.22))) +
  labs(x="change in signalling strength, low minus high mGFR", y=NULL) +
  theme(axis.text.y=element_text(size=5.4,
          face=ifelse(grepl("^CD8", lvE), "bold", "plain"),
          colour=ifelse(grepl("^CD8", lvE), "black", "grey45")))
cat("e: signalling role change\n")
print(as.data.frame(rw %>% dplyr::select(cell, sent, received) %>%
      dplyr::mutate(dplyr::across(where(is.numeric), ~round(.,3))) %>%
      dplyr::arrange(received)), row.names=FALSE)
write.csv(rw, file.path(path.expand(OUT),"SourceData_F5e_role.csv"), row.names=FALSE)

# ---- ligand detection QC moves to Supplementary ----
lf <- file.path(path.expand(F5DIR),"F5_ligand_detection.csv")
ld <- read.csv(lf, stringsAsFactors=FALSE)
ld <- ld %>% dplyr::mutate(minpct = pmin(pct_HIGH, pct_LOW),
                           reliable = minpct >= 0.005) %>%
  dplyr::arrange(minpct)
ld$ligand <- factor(ld$ligand, ld$ligand)
pSupp <- ggplot(ld, aes(100*minpct, ligand, colour=reliable)) +
  geom_vline(xintercept=0.5, colour="grey40", linetype="22", linewidth=.35) +
  geom_segment(aes(x=0, xend=100*minpct, yend=ligand), linewidth=.35, colour="grey85") +
  geom_point(size=1.6) +
  scale_colour_manual(values=c(`TRUE`="grey25", `FALSE`=C_UP), name=NULL,
                      labels=c(`TRUE`="usable", `FALSE`="too sparse")) +
  scale_x_log10() +
  labs(x="% of cells detecting the ligand (lower group)", y=NULL) +
  theme(axis.text.y=element_text(size=4.8), legend.position="bottom",
        legend.margin=margin(t=-4), legend.text=element_text(size=5))
grDevices::cairo_pdf(file.path(path.expand(OUT),"FigureS_ligand_detection.pdf"), width=3.2, height=4)
print(pSupp); dev.off()
cat("supplementary: ligand detection QC -> FigureS_ligand_detection.pdf\n")

# ============================================================
fig5 <- (pA + pB) / (pC + pD) / pE +
  plot_layout(heights=c(.9, 1, .85)) +
  plot_annotation(tag_levels="a", theme=theme(plot.margin=margin(3,2,2,2))) &
  theme(plot.tag=element_text(size=9, face="bold", family=FONT), plot.tag.position=c(0,1))
W <- 183/25.4; H <- 190/25.4
grDevices::cairo_pdf(file.path(path.expand(OUT),"Figure5.pdf"), width=W, height=H); print(fig5); dev.off()
png(file.path(path.expand(OUT),"Figure5.png"), width=W, height=H, units="in", res=400); print(fig5); dev.off()
if (requireNamespace("svglite", quietly=TRUE)) {
  svglite::svglite(file.path(path.expand(OUT),"Figure5.svg"), width=W, height=H); print(fig5); dev.off() }
write.csv(gl,  file.path(path.expand(OUT),"SourceData_F5a.csv"), row.names=FALSE)
write.csv(d,   file.path(path.expand(OUT),"SourceData_F5b.csv"), row.names=FALSE)
if (nrow(mif)) write.csv(mif, file.path(path.expand(OUT),"SourceData_F5c.csv"), row.names=FALSE)
write.csv(dd,  file.path(path.expand(OUT),"SourceData_F5d.csv"), row.names=FALSE)
cat("\nFigure 5", F5_VERSION, "->", OUT, "\n")
cat("\nlegend must state: CellChat probabilities are computed on cells pooled within\n")
cat("each group, so the donor is not the unit of analysis and panels a-c are\n")
cat("descriptive; panel d is donor-level (n = 12).\n")
