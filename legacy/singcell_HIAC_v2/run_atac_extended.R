# ============================================================
# run_atac_extended.R  —  HIAC v2 Part 5b 一体化脚本
#   scATAC 扩展: donor 级 chromVAR / 全 motif 火山 / DAR /
#   RNA-ATAC 一致性 / footprint 定量 + 拼图. 全部下游, 不重算上游.
#   零外部 source, 所有配置内联. chromVAR 行名按命名空间无关方式匹配.
# ============================================================
suppressPackageStartupMessages({
  library(Signac); library(Seurat); library(SeuratObject); library(Matrix)
  library(dplyr); library(ggplot2); library(ggrepel); library(patchwork)
  library(RColorBrewer); library(GenomicRanges)
})

# ===== 【用户必填 1】路径 =====
PROJ_ROOT  <- "~/brain"
SEURAT_RDS <- file.path(PROJ_ROOT, "HIGH_vs_LOW_celltypenew_with_meta_singleR.rds")
OUT_ROOT   <- file.path(PROJ_ROOT, "HIAC_v2_output")
OUT_ATAC   <- file.path(OUT_ROOT, "05_scATAC")
OUT_FIG    <- file.path(OUT_ROOT, "figures")
for (p in c(OUT_ATAC, OUT_FIG)) dir.create(p, showWarnings=FALSE, recursive=TRUE)

# ===== 【用户必填 2】Part5 处理后对象 =====
ATAC_OBJ_PATH <- file.path(OUT_ATAC, "44G_atac_with_links.rds")
.atac_candidates <- c(ATAC_OBJ_PATH,
  file.path(OUT_ATAC, "44_atac_with_chromvar.rds"),
  file.path(OUT_ATAC, "43_atac_labeled.rds"))

# ===== 【用户必填 3】53 的 donor 映射 (donor_atac,donor_rna,group) =====
ATAC2RNA_MAP <- file.path(OUT_ATAC, "atac2rna_donor.csv")

# ---------- 内联配置 ----------
COL_CT <- "singleR_label"; COL_SAMPLE <- "orig.ident"
COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
COL_GROUP_VEC <- c(HIGH=COL_HIGH, LOW=COL_LOW)
theme_paper <- theme_classic(base_size=11, base_family="sans") +
  theme(axis.title=element_text(size=11,color="black"),
        axis.text=element_text(size=10,color="black"),
        axis.line=element_line(color="black",linewidth=0.4),
        axis.ticks=element_line(color="black",linewidth=0.4),
        legend.title=element_text(size=10), legend.text=element_text(size=9),
        legend.key.size=unit(0.4,"cm"), panel.grid=element_blank(),
        plot.margin=margin(8,8,8,8), strip.background=element_blank(),
        strip.text=element_text(face="bold",size=11))
get_data <- function(o, assay="RNA", layer="data") {
  a <- o[[assay]]
  if (inherits(a,"Assay5")) {
    o <- SeuratObject::JoinLayers(o, assay=assay)
    SeuratObject::LayerData(o, assay=assay, layer=layer)
  } else SeuratObject::GetAssayData(o, assay=assay, layer=layer)
}
OUT <- OUT_ATAC
ATAC_FOCUS_CT <- "Naive CD8 T cells"
NAIVE_GENES <- c("TCF7","LEF1","SELL","CCR7","BACH2","IL7R","KLF2")
AP1_TFS     <- c("FOS","FOSB","JUN","JUNB","JUND","ATF3","BATF")
FOCUS_TFS   <- c("TCF7","LEF1",AP1_TFS,"KLF2","STAT1")
has_lmer <- requireNamespace("lme4", quietly=TRUE) && requireNamespace("lmerTest", quietly=TRUE)

# ---------- 工具 ----------
load_atac <- function() {
  hit <- .atac_candidates[file.exists(.atac_candidates)]
  if (length(hit)==0) stop("找不到 ATAC 对象, 改 ATAC_OBJ_PATH. 试过:\n  ", paste(.atac_candidates, collapse="\n  "))
  cat("[atac] 读取 ", hit[1], "\n", sep="")
  o <- readRDS(hit[1])
  if (!"group" %in% colnames(o@meta.data) && "Group" %in% colnames(o@meta.data)) o$group <- o$Group
  if (!"predicted.id" %in% colnames(o@meta.data) && "predicted_id" %in% colnames(o@meta.data)) o$predicted.id <- o$predicted_id
  cand <- intersect(c("sample","Sample","donor","orig.ident","dataset"), colnames(o@meta.data))
  cand <- cand[sapply(cand, function(cc) length(unique(o@meta.data[[cc]])) > 1)]
  if (length(cand)==0) stop("找不到有效样本列 (>1 取值).")
  dc <- cand[1]; cat("[atac] donor 列 = ", dc, " (", length(unique(o@meta.data[[dc]])), " 个样本)\n", sep="")
  o$donor <- o@meta.data[[dc]]
  o$group <- factor(o$group, levels=c("HIGH","LOW"))
  stopifnot("predicted.id" %in% colnames(o@meta.data)); o
}
get_motif_map <- function(o, assay="ATAC") {
  mo <- Signac::Motifs(o[[assay]]); if (is.null(mo)) return(NULL)
  nm <- mo@motif.names
  list(id2name=setNames(unlist(nm), names(nm)), name2id=setNames(names(nm), toupper(unlist(nm))))
}
aggregate_to_donor <- function(o, rows, assay="chromvar", lyr="data", ct=ATAC_FOCUS_CT) {
  cells <- rownames(o@meta.data)[o$predicted.id==ct]
  if (length(cells)<20) stop("目标 ct 细胞太少: ", length(cells))
  m <- SeuratObject::GetAssayData(o, assay=assay, layer=lyr)[,cells,drop=FALSE]
  rows <- intersect(rows, rownames(m)); if (length(rows)==0) stop("没有 feature 命中 ", assay)
  m <- m[rows,,drop=FALSE]
  meta <- o@meta.data[cells,]; donors <- unique(meta$donor)
  agg <- vapply(donors, function(d) Matrix::rowMeans(m[, rownames(meta)[meta$donor==d], drop=FALSE]),
                FUN.VALUE=numeric(nrow(m)))
  agg <- matrix(agg, nrow=nrow(m), dimnames=list(rownames(m), donors))
  list(mat=agg, group=setNames(meta$group[match(donors, meta$donor)], donors),
       ncell=setNames(as.integer(table(meta$donor)[donors]), donors))
}

obj <- load_atac()
# ---- chromVAR 行名 <-> TF 名 双向表 (行名是 JASPAR id 就翻成名字, 是名字就直接用) ----
mm <- tryCatch(get_motif_map(obj), error=function(e) NULL)
cv_rows <- rownames(obj[["chromvar"]])
cv_tf <- if (!is.null(mm)) ifelse(cv_rows %in% names(mm$id2name), unname(mm$id2name[cv_rows]), cv_rows) else cv_rows
names(cv_tf) <- cv_rows
tf_row <- function(tf) cv_rows[match(toupper(tf), toupper(cv_tf))]   # TF -> chromVAR 行名
cat("[init] chromVAR features=", length(cv_rows),
    " | 行名样例: ", paste(head(cv_rows,3),collapse=", "),
    " => TF: ", paste(head(cv_tf,3),collapse=", "), "\n", sep="")

# ========================================================================
# 50  donor 级 chromVAR (修 F6B 伪重复)
# ========================================================================
cat("\n===== [50] donor-level chromVAR =====\n")
focus_rows <- tf_row(FOCUS_TFS); names(focus_rows) <- FOCUS_TFS
focus_rows <- focus_rows[!is.na(focus_rows)]
if (length(focus_rows)==0) stop("[50] FOCUS_TFS 一个都没匹配到 chromVAR — 看 [init] 行名样例.")
id2tf <- setNames(names(focus_rows), unname(focus_rows))   # 行名 -> TF
agg <- aggregate_to_donor(obj, unname(focus_rows), "chromvar","data", ATAC_FOCUS_CT)
dg <- agg$group; n_high <- sum(dg=="HIGH"); n_low <- sum(dg=="LOW")
matched <- rownames(agg$mat)
cat("[50] donor: HIGH=",n_high," LOW=",n_low," | 用到 ",length(matched)," TF: ",
    paste(id2tf[matched],collapse=", "),"\n",sep="")
stat_df <- do.call(rbind, lapply(matched, function(id){
  tf<-id2tf[[id]]; v<-agg$mat[id,]; h<-v[dg=="HIGH"]; l<-v[dg=="LOW"]
  data.frame(TF=tf, motif_id=id, mean_HIGH=mean(h,na.rm=TRUE), mean_LOW=mean(l,na.rm=TRUE),
    delta_LOW_minus_HIGH=mean(l,na.rm=TRUE)-mean(h,na.rm=TRUE),
    p_ttest=tryCatch(t.test(l,h)$p.value,error=function(e)NA_real_),
    p_wilcox=tryCatch(suppressWarnings(wilcox.test(l,h)$p.value),error=function(e)NA_real_))
}))
if (has_lmer) {
  cells <- rownames(obj@meta.data)[obj$predicted.id==ATAC_FOCUS_CT]
  zmat <- SeuratObject::GetAssayData(obj,assay="chromvar",layer="data")[matched,cells,drop=FALSE]
  meta <- obj@meta.data[cells,c("group","donor")]
  stat_df$p_lmer_groupLOW <- sapply(matched, function(id){
    d<-data.frame(z=as.numeric(zmat[id,]), group=meta$group, donor=meta$donor)
    fit<-tryCatch(lmerTest::lmer(z~group+(1|donor),data=d),error=function(e)NULL)
    if(is.null(fit)) return(NA_real_)
    co<-summary(fit)$coefficients; co[grep("group",rownames(co))[1],"Pr(>|t|)"]})
} else cat("[50] 未装 lme4/lmerTest, 跳过混合模型.\n")
write.csv(stat_df, file.path(OUT,"50_chromVAR_donorlevel_stats.csv"), row.names=FALSE)
plot_df <- do.call(rbind, lapply(matched, function(id)
  data.frame(TF=id2tf[[id]], donor=colnames(agg$mat), z=agg$mat[id,], group=dg)))
plot_df$TF <- factor(plot_df$TF, levels=id2tf[matched])
lab_df <- stat_df
lab_df$lab <- paste0("d=",sprintf("%+.2f",lab_df$delta_LOW_minus_HIGH),"\np=",
  signif(if("p_lmer_groupLOW" %in% names(lab_df)) lab_df$p_lmer_groupLOW else lab_df$p_ttest,2))
p <- ggplot(plot_df, aes(group,z,color=group)) +
  geom_boxplot(width=.5,outlier.shape=NA,fill=NA,linewidth=.4) +
  geom_jitter(width=.12,size=2,alpha=.9) + facet_wrap(~TF,scales="free_y",nrow=1) +
  scale_color_manual(values=COL_GROUP_VEC) +
  geom_text(data=lab_df,aes(x=1.5,y=Inf,label=lab),inherit.aes=FALSE,vjust=1.3,size=2.7) +
  labs(x=NULL,y="chromVAR (donor mean, Naive CD8)",
    title="Donor-level chromVAR (pseudoreplication-corrected)",
    subtitle=paste0("n(donor): HIGH=",n_high,"  LOW=",n_low)) +
  theme_paper + theme(legend.position="none")
ggsave(file.path(OUT,"50_chromVAR_donor_points.pdf"),p,width=2.1*length(matched),height=3.4,useDingbats=FALSE)

# ========================================================================
# 51  全 motif 火山
# ========================================================================
cat("\n===== [51] genome-wide motif volcano =====\n")
cells <- rownames(obj@meta.data)[obj$predicted.id==ATAC_FOCUS_CT]
Z <- SeuratObject::GetAssayData(obj,assay="chromvar",layer="data")[,cells,drop=FALSE]
Z <- Z[rowSums(is.finite(as.matrix(Z)))==ncol(Z),,drop=FALSE]
meta <- obj@meta.data[cells,c("group","donor")]; grp <- meta$group
delta <- Matrix::rowMeans(Z[,grp=="LOW",drop=FALSE]) - Matrix::rowMeans(Z[,grp=="HIGH",drop=FALSE])
use_lmer <- has_lmer && length(unique(meta$donor))>=4
if (use_lmer) {
  cat("[51] lmer 逐 motif...\n")
  pvals <- apply(Z,1,function(z){
    d<-data.frame(z=as.numeric(z),group=grp,donor=meta$donor)
    fit<-tryCatch(lmerTest::lmer(z~group+(1|donor),data=d),error=function(e)NULL)
    if(is.null(fit)) return(NA_real_)
    co<-summary(fit)$coefficients; co[grep("group",rownames(co))[1],"Pr(>|t|)"]})
  pm <- "lmer group fixed effect"
} else {
  cat("[51] 退化 cell-level Wilcoxon (仅排序参考)\n")
  pvals <- apply(Z,1,function(z) tryCatch(suppressWarnings(
    wilcox.test(z[grp=="LOW"],z[grp=="HIGH"])$p.value),error=function(e)NA_real_))
  pm <- "cell-level Wilcoxon (rank only)"
}
res <- data.frame(motif_id=rownames(Z), TF=unname(cv_tf[rownames(Z)]), delta_LOW_minus_HIGH=delta, p=pvals)
res$FDR <- p.adjust(res$p,"BH"); res <- res[order(-abs(res$delta_LOW_minus_HIGH)),]
write.csv(res, file.path(OUT,"51_motif_diff_full.csv"), row.names=FALSE)
write.csv(head(res,30), file.path(OUT,"51_motif_top_table.csv"), row.names=FALSE)
res$nlp <- -log10(pmax(res$p,.Machine$double.xmin))
res$cat <- "ns"
res$cat[res$FDR<0.05 & res$delta_LOW_minus_HIGH<0] <- "down_in_LOW"
res$cat[res$FDR<0.05 & res$delta_LOW_minus_HIGH>0] <- "up_in_LOW"
hl <- toupper(res$TF) %in% toupper(FOCUS_TFS); res$label <- ifelse(hl,res$TF,NA)
p <- ggplot(res, aes(delta_LOW_minus_HIGH,nlp)) +
  geom_point(aes(color=cat),size=1.1,alpha=.7) +
  geom_point(data=subset(res,hl),color="black",size=2.2) +
  ggrepel::geom_text_repel(aes(label=label),size=3,max.overlaps=30,min.segment.length=0) +
  geom_vline(xintercept=0,linetype=2,linewidth=.3,color="grey50") +
  geom_hline(yintercept=-log10(.05),linetype=2,linewidth=.3,color="grey50") +
  scale_color_manual(values=c(ns="grey75",down_in_LOW=COL_LOW,up_in_LOW=COL_HIGH),name="FDR<0.05") +
  labs(x="d motif (LOW-HIGH)",y="-log10 p", title="Genome-wide motif: HIGH vs LOW (Naive CD8)",
    subtitle=paste0("unbiased over ",nrow(res)," motifs - p: ",pm)) + theme_paper
ggsave(file.path(OUT,"51_motif_volcano.pdf"),p,width=7.5,height=6,useDingbats=FALSE)
rk <- match(toupper(c("TCF7","LEF1")),toupper(res$TF))
cat("[51] TCF7 rank=",rk[1],"/",nrow(res),"  LEF1 rank=",rk[2],"/",nrow(res),"\n",sep="")

# ========================================================================
# 52  DAR + 注释 + GO
# ========================================================================
cat("\n===== [52] DAR =====\n")
DefaultAssay(obj) <- "ATAC"
sub <- subset(obj, subset = predicted.id == ATAC_FOCUS_CT)
Idents(sub) <- "group"
lat <- intersect(c("nCount_ATAC","nCount_peaks","peak_region_fragments"),colnames(sub@meta.data))[1]
cat("[52] cells=",ncol(sub)," latent=",lat,"\n",sep="")
dar <- FindMarkers(sub, ident.1="LOW", ident.2="HIGH", test.use="LR",
  latent.vars=lat, min.pct=0.05, logfc.threshold=0.1)
dar$region <- rownames(dar)
cf <- ClosestFeature(obj, regions=dar$region)
dar <- merge(dar, cf[,c("query_region","gene_name","distance","type")],
  by.x="region", by.y="query_region", all.x=TRUE)
dar <- dar[order(dar$p_val_adj,-abs(dar$avg_log2FC)),]
write.csv(dar, file.path(OUT,"52_DAR_NaiveCD8_HIGHvsLOW.csv"), row.names=FALSE)
sig <- subset(dar, p_val_adj<0.05)
cat("[52] sig DAR=",nrow(sig)," (LOW up",sum(sig$avg_log2FC>0)," / LOW down",sum(sig$avg_log2FC<0),")\n",sep="")
write.csv(subset(dar, toupper(gene_name) %in% toupper(c(NAIVE_GENES,AP1_TFS))),
  file.path(OUT,"52_DAR_naive_gene_hits.csv"), row.names=FALSE)
if (requireNamespace("clusterProfiler",quietly=TRUE) && requireNamespace("org.Hs.eg.db",quietly=TRUE)) {
  dgs <- unique(na.omit(subset(sig, avg_log2FC<0)$gene_name))
  if (length(dgs)>=10) {
    ego <- clusterProfiler::enrichGO(dgs, org.Hs.eg.db::org.Hs.eg.db, keyType="SYMBOL",
      ont="BP", pAdjustMethod="BH", qvalueCutoff=0.1)
    if(!is.null(ego)&&nrow(as.data.frame(ego))>0)
      write.csv(as.data.frame(ego), file.path(OUT,"52_DAR_GO_downInLOW.csv"), row.names=FALSE)
  } else cat("[52] down 邻近基因<10, 跳过 GO.\n")
} else cat("[52] 未装 clusterProfiler, 跳过 GO.\n")
dar$nlp <- -log10(pmax(dar$p_val,.Machine$double.xmin))
dar$catv <- ifelse(dar$p_val_adj<0.05&dar$avg_log2FC<0,"closed_in_LOW",
  ifelse(dar$p_val_adj<0.05&dar$avg_log2FC>0,"open_in_LOW","ns"))
dar$lab <- ifelse(toupper(dar$gene_name)%in%toupper(c("TCF7","LEF1","SELL","CCR7"))&dar$p_val_adj<0.05,dar$gene_name,NA)
p <- ggplot(dar, aes(avg_log2FC,nlp,color=catv)) + geom_point(size=1,alpha=.6) +
  ggrepel::geom_text_repel(aes(label=lab),size=3,color="black",max.overlaps=25) +
  geom_vline(xintercept=0,linetype=2,linewidth=.3,color="grey50") +
  scale_color_manual(values=c(ns="grey75",closed_in_LOW=COL_LOW,open_in_LOW=COL_HIGH),name="FDR<0.05") +
  labs(x="avg log2FC (LOW/HIGH)",y="-log10 p",
    title="DAR: Naive CD8 LOW vs HIGH",subtitle=paste0(nrow(sig)," sig (FDR<0.05)")) + theme_paper
ggsave(file.path(OUT,"52_DAR_volcano.pdf"),p,width=7,height=6,useDingbats=FALSE)

# ========================================================================
# 53  RNA-ATAC 一致性
# ========================================================================
cat("\n===== [53] RNA-ATAC concordance =====\n")
genes <- NAIVE_GENES
act_assay <- intersect(c("GA","ACTIVITY","GeneActivity","RNA"),Assays(obj))[1]
if (is.na(act_assay)) {
  cat("[53][skip] ATAC 对象无 gene activity assay, 跳过 53.\n")
} else {
  cat("[53] activity assay=",act_assay,"\n",sep="")
  acells <- rownames(obj@meta.data)[obj$predicted.id==ATAC_FOCUS_CT]
  A <- SeuratObject::GetAssayData(obj,assay=act_assay,layer="data")
  A <- A[intersect(genes,rownames(A)),acells,drop=FALSE]
  ma <- obj@meta.data[acells,]
  atac_donor <- as.data.frame(t(sapply(unique(ma$donor), function(d)
    Matrix::rowMeans(A[,rownames(ma)[ma$donor==d],drop=FALSE]))))
  atac_donor$donor_atac <- rownames(atac_donor)
  rna <- readRDS(SEURAT_RDS)
  rcells <- rownames(rna@meta.data)[rna@meta.data[[COL_CT]]==ATAC_FOCUS_CT]
  R <- get_data(rna,assay="RNA",layer="data"); R <- R[intersect(genes,rownames(R)),rcells,drop=FALSE]
  rm_ <- rna@meta.data[rcells,]
  rna_donor <- as.data.frame(t(sapply(unique(rm_[[COL_SAMPLE]]), function(s)
    Matrix::rowMeans(R[,rownames(rm_)[rm_[[COL_SAMPLE]]==s],drop=FALSE]))))
  rna_donor$donor_rna <- rownames(rna_donor)
  if (file.exists(ATAC2RNA_MAP)) {
    dmap <- read.csv(ATAC2RNA_MAP)
    long <- do.call(rbind, lapply(genes[genes %in% colnames(atac_donor)], function(g){
      m <- merge(dmap, atac_donor[,c("donor_atac",g)], by="donor_atac")
      m <- merge(m, rna_donor[,c("donor_rna",g)], by="donor_rna", suffixes=c("_atac","_rna"))
      data.frame(gene=g, group=m$group, donor_atac=m$donor_atac, donor_rna=m$donor_rna,
        ATAC=m[[paste0(g,"_atac")]], RNA=m[[paste0(g,"_rna")]])}))
    write.csv(long, file.path(OUT,"53_RNAvsATAC_naivegenes.csv"), row.names=FALSE)
    rtab <- do.call(rbind, lapply(split(long,long$gene), function(d){
      if(nrow(d)<3) return(NULL); ct<-suppressWarnings(cor.test(d$RNA,d$ATAC))
      data.frame(gene=d$gene[1],n=nrow(d),r=unname(ct$estimate),p=ct$p.value)}))
    write.csv(rtab, file.path(OUT,"53_RNAvsATAC_cor.csv"), row.names=FALSE)
    p <- ggplot(long, aes(RNA,ATAC,color=group)) + geom_point(size=2) +
      geom_smooth(aes(group=1),method="lm",se=FALSE,color="grey40",linewidth=.4) +
      facet_wrap(~gene,scales="free") + scale_color_manual(values=COL_GROUP_VEC) +
      labs(x="scRNA pseudobulk",y="scATAC gene activity", title="Per-donor multi-omic concordance") + theme_paper
    ggsave(file.path(OUT,"53_RNAvsATAC_scatter.pdf"),p,width=8,height=6,useDingbats=FALSE)
  } else {
    cat("[53][warn] 缺 ",ATAC2RNA_MAP," — 只落盘 donor 均值表.\n",sep="")
    write.csv(atac_donor, file.path(OUT,"53_ATAC_geneactivity_donor.csv"), row.names=FALSE)
    write.csv(rna_donor,  file.path(OUT,"53_RNA_expr_donor.csv"), row.names=FALSE)
  }
}

# ========================================================================
# 54  footprint 定量 + 与 chromVAR 自洽
# ========================================================================
cat("\n===== [54] footprint quant =====\n")
TFS <- c("TCF7","LEF1","FOS"); FLANK <- 200L; CORE <- 50L
gp <- "BSgenome.Hsapiens.UCSC.hg38"
if (!requireNamespace(gp,quietly=TRUE)) {
  cat("[54][skip] 缺 ",gp,", 跳过 footprint.\n",sep="")
} else {
  genome <- getExportedValue(gp,"BSgenome.Hsapiens.UCSC.hg38")
  DefaultAssay(obj) <- "ATAC"
  sub2 <- subset(obj, subset = predicted.id == ATAC_FOCUS_CT)
  sub2 <- Footprint(sub2, motif.name=TFS, genome=genome, key="footprint")
  Idents(sub2) <- "group"
  fp <- GetFootprintData(sub2, features=TFS, assay="ATAC", group.by="group")
  vc <- intersect(c("norm.value","value"),colnames(fp))[1]
  fl <- abs(fp$position)>=CORE & abs(fp$position)<=FLANK
  q <- aggregate(fp[[vc]][fl], by=list(TF=fp$feature[fl],group=fp$group[fl]), FUN=mean,na.rm=TRUE)
  colnames(q)[3] <- "flank_mean"
  wide <- reshape(q, idvar="TF", timevar="group", direction="wide")
  colnames(wide) <- sub("flank_mean\\.","flank_",colnames(wide))
  wide$delta_LOW_minus_HIGH <- wide$flank_LOW - wide$flank_HIGH
  write.csv(wide, file.path(OUT,"54_footprint_flanking_quant.csv"), row.names=FALSE)
  p <- ggplot(subset(fp, abs(position)<=250), aes(position,.data[[vc]],color=group)) +
    geom_line(linewidth=.4) + facet_wrap(~feature,scales="free_y",nrow=1) +
    scale_color_manual(values=COL_GROUP_VEC) +
    geom_vline(xintercept=c(-CORE,CORE),linetype=3,linewidth=.25,color="grey60") +
    labs(x="Distance from motif (bp)",y="Tn5 (expected-normalized)",
      title="Recomputed footprints (depth-normalized)") + theme_paper
  ggsave(file.path(OUT,"54_footprint_recomputed.pdf"),p,width=2.6*length(TFS),height=3.4,useDingbats=FALSE)
  cv <- file.path(OUT,"50_chromVAR_donorlevel_stats.csv")
  note <- c("Footprint flanking vs chromVAR 自洽性", strrep("-",46))
  for (i in seq_len(nrow(wide))) {
    tf<-wide$TF[i]; d<-wide$delta_LOW_minus_HIGH[i]
    line<-sprintf("%-6s flanking d(LOW-HIGH)=%+.4f => %s", tf, d, ifelse(d<0,"closed in LOW","open in LOW"))
    if (file.exists(cv)) { cvt<-read.csv(cv); m<-cvt[toupper(cvt$TF)==toupper(tf),]
      if(nrow(m)==1) line<-paste0(line,sprintf("  | chromVAR d=%+.2f => %s", m$delta_LOW_minus_HIGH,
        ifelse(sign(d)==sign(m$delta_LOW_minus_HIGH),"AGREE","CONFLICT-正文需说明"))) }
    note<-c(note,line)
  }
  writeLines(note, file.path(OUT,"54_footprint_RECONCILE_NOTE.txt"))
  cat(paste(note,collapse="\n"),"\n")
}

# ========================================================================
# F7  拼图
# ========================================================================
cat("\n===== [F7] assemble =====\n")
rd <- function(f){pp<-file.path(OUT,f); if(file.exists(pp)) read.csv(pp) else NULL}
panels <- list()
if(!is.null(s<-rd("50_chromVAR_donorlevel_stats.csv"))){
  d<-data.frame(TF=rep(s$TF,2),group=rep(c("HIGH","LOW"),each=nrow(s)),z=c(s$mean_HIGH,s$mean_LOW))
  panels$A<-ggplot(d,aes(z,reorder(TF,z),color=group))+geom_line(aes(group=TF),color="grey70",linewidth=.5)+
    geom_point(size=2.4)+scale_color_manual(values=COL_GROUP_VEC)+labs(x="chromVAR (donor mean)",y=NULL,title="A Donor motif")+theme_paper}
if(!is.null(s<-rd("51_motif_diff_full.csv"))){
  s$nlp<--log10(pmax(s$p,1e-300)); s$hl<-toupper(s$TF)%in%toupper(FOCUS_TFS)
  panels$B<-ggplot(s,aes(delta_LOW_minus_HIGH,nlp))+geom_point(color="grey78",size=.8,alpha=.6)+
    geom_point(data=subset(s,hl),color=COL_LOW,size=1.8)+
    ggrepel::geom_text_repel(data=subset(s,hl),aes(label=TF),size=2.6)+
    geom_vline(xintercept=0,linetype=2,linewidth=.3)+labs(x="d motif (LOW-HIGH)",y="-log10 p",title="B All motifs")+theme_paper}
if(!is.null(s<-rd("52_DAR_NaiveCD8_HIGHvsLOW.csv"))){
  s$nlp<--log10(pmax(s$p_val,1e-300)); s$sig<-s$p_val_adj<0.05
  panels$C<-ggplot(s,aes(avg_log2FC,nlp,color=sig))+geom_point(size=.8,alpha=.6)+
    scale_color_manual(values=c(`FALSE`="grey78",`TRUE`=COL_LOW),guide="none")+
    geom_vline(xintercept=0,linetype=2,linewidth=.3)+labs(x="log2FC (LOW/HIGH)",y="-log10 p",title="C DAR")+theme_paper}
if(!is.null(s<-rd("53_RNAvsATAC_naivegenes.csv"))){
  panels$D<-ggplot(s,aes(RNA,ATAC,color=group))+geom_point(size=1.6)+
    geom_smooth(aes(group=1),method="lm",se=FALSE,color="grey40",linewidth=.4)+
    scale_color_manual(values=COL_GROUP_VEC)+labs(x="scRNA expr",y="scATAC activity",title="D Multi-omic")+theme_paper}
s54<-rd("54_footprint_flanking_quant.csv")
if(!is.null(s54)&&"delta_LOW_minus_HIGH"%in%names(s54)){
  panels$E<-ggplot(s54,aes(reorder(TF,delta_LOW_minus_HIGH),delta_LOW_minus_HIGH,fill=delta_LOW_minus_HIGH<0))+
    geom_col(width=.6)+scale_fill_manual(values=c(`TRUE`=COL_LOW,`FALSE`=COL_HIGH),guide="none")+
    geom_hline(yintercept=0,linewidth=.3)+labs(x=NULL,y="flank d (LOW-HIGH)",title="E Footprint")+theme_paper}
panels <- Filter(Negate(is.null), panels)
if (length(panels)>0) {
  fig <- patchwork::wrap_plots(panels,ncol=3) +
    patchwork::plot_annotation(title="Figure 7 - Extended chromatin evidence (scATAC, Naive CD8)")
  ggsave(file.path(OUT_FIG,"F7_ATAC_extended.pdf"),fig,width=13,height=7,useDingbats=FALSE)
  cat("[F7] -> ",file.path(OUT_FIG,"F7_ATAC_extended.pdf"),"\n",sep="")
}
cat("\n===== Part 5b 完成. 输出在 ", OUT, " 与 ", OUT_FIG, " =====\n", sep="")
