# ============================================================
# 66_directional_enrichment.R
#   救功效: 用 ClosestFeature(最近基因) ∪ Links 给 relaxed closing peak
#   分配基因, 再做方向性 rank enrichment —— 问 "这些关闭区附近的基因
#   是否整体落在 RNA 下调端", 而不是数有几个同时 FDR 显著.
#   分集合: AP-1 / RFX / RUNX / family-any / TCF7-target.
#
#   依赖: 同会话 obj (Links + Motifs); 52b, 61; fgsea 可选.
#   输出 (OUT):
#     66_directional_enrichment.csv   每集合: n, median log2FC, Wilcoxon p, fgsea NES/p
#     66_enrichment_bar.pdf
# ============================================================
stopifnot(exists("obj"), exists("OUT"))
suppressPackageStartupMessages({ library(Signac); library(Seurat); library(GenomicRanges); library(ggplot2) })
if (!exists("COL_LOW")) COL_LOW <- "#E64B35"
if (!exists("theme_paper")) theme_paper <- theme_classic(base_size=11)
cat("\n===== [66] directional rank enrichment (nearest-gene rescue) =====\n")
DefaultAssay(obj) <- "ATAC"

d <- read.csv(file.path(OUT,"52b_DAR_DESeq2_NaiveCD8.csv"))
cand <- d$region[d$log2FoldChange<0 & !is.na(d$pvalue) & d$pvalue<0.05]
cat("[66] relaxed closing peaks: ", length(cand), "\n", sep="")

# peak -> 家族 motif
fam_of <- function(tf){ tf<-toupper(tf)
  if(grepl("^FOS|^JUN|^ATF3$|^BATF|^JDP2",tf))"AP-1" else if(grepl("^RFX[0-9]",tf))"RFX" else if(grepl("^RUNX[0-9]",tf))"RUNX" else NA_character_}
mtf <- Signac::Motifs(obj[["ATAC"]]); id2name <- setNames(unlist(mtf@motif.names), names(mtf@motif.names))
match_mat <- tryCatch(GetMotifData(obj, assay="ATAC", layer="data"),
                      error=function(e) GetMotifData(obj, assay="ATAC", slot="data"))
fam_id <- names(id2name)[!is.na(sapply(id2name, fam_of))]; fam_id <- intersect(fam_id, colnames(match_mat))
fam_lab <- sapply(id2name[fam_id], fam_of)
peak_fam <- function(pk){ if(!pk %in% rownames(match_mat)) return(character(0))
  unique(fam_lab[fam_id[as.numeric(match_mat[pk,fam_id])>0]]) }

# peak -> 基因 : ClosestFeature ∪ Links
cf <- ClosestFeature(obj, regions=cand)
near <- setNames(cf$gene_name, cf$query_region)
lk <- as.data.frame(Links(obj[["ATAC"]])); lk <- lk[lk$peak %in% cand, c("peak","gene")]
peak2genes <- function(pk){
  g <- c(near[[pk]], lk$gene[lk$peak==pk]); unique(g[!is.na(g) & g!=""]) }

# 建集合
fams <- c("AP-1","RFX","RUNX")
set_genes <- setNames(vector("list", length(fams)+1), c(fams,"family_any"))
for (pk in cand) {
  fmh <- peak_fam(pk); g <- peak2genes(pk)
  if (length(g)==0) next
  for (fm in intersect(fmh, fams)) set_genes[[fm]] <- union(set_genes[[fm]], g)
  if (length(fmh)>0) set_genes[["family_any"]] <- union(set_genes[["family_any"]], g)
}
# TCF7 target (若 net 在内存)
if (exists("net")) {
  tg <- unique(net$target[toupper(net$source)=="TCF7"])
  set_genes[["TCF7_target_inClosing"]] <- intersect(
    unique(unlist(lapply(cand, peak2genes))), tg)
}

deg <- read.csv(file.path(OUT,"61_RNA_DEG_NaiveCD8_pseudobulk.csv"))
rank_stat <- setNames(deg$log2FC_LOW_vs_HIGH, deg$gene); rank_stat <- rank_stat[is.finite(rank_stat)]
has_fgsea <- requireNamespace("fgsea", quietly=TRUE)

enr <- do.call(rbind, lapply(names(set_genes), function(nm){
  g <- intersect(set_genes[[nm]], names(rank_stat))
  if (length(g)<5) return(data.frame(set=nm, n_genes=length(g), median_log2FC=NA,
                                     wilcox_p=NA, fgsea_NES=NA, fgsea_p=NA))
  wp <- suppressWarnings(wilcox.test(rank_stat[g], rank_stat[setdiff(names(rank_stat),g)],
                                     alternative="less")$p.value)
  nes<-NA; fp<-NA
  if (has_fgsea){ fg <- tryCatch(fgsea::fgsea(pathways=list(s=g), stats=sort(rank_stat),
                                   minSize=5, maxSize=5000), error=function(e) NULL)
    if(!is.null(fg)&&nrow(fg)>0){ nes<-fg$NES[1]; fp<-fg$pval[1] } }
  data.frame(set=nm, n_genes=length(g), median_log2FC=median(rank_stat[g]),
             wilcox_p=wp, fgsea_NES=nes, fgsea_p=fp)
}))
enr$wilcox_FDR <- p.adjust(enr$wilcox_p, "BH")
write.csv(enr, file.path(OUT,"66_directional_enrichment.csv"), row.names=FALSE)
cat("[66] 方向性富集 (下调端):\n"); print(enr)

pl <- subset(enr, !is.na(wilcox_p))
if (nrow(pl)>0) {
  pl$lab <- sprintf("n=%d, p=%.3g", pl$n_genes, pl$wilcox_p)
  p <- ggplot(pl, aes(reorder(set, median_log2FC), median_log2FC,
                      fill = wilcox_p<0.05)) +
    geom_col(width=.6) + geom_hline(yintercept=0, linewidth=.3) +
    geom_text(aes(label=lab), hjust=ifelse(pl$median_log2FC<0,1.05,-0.05), size=2.8) +
    scale_fill_manual(values=c(`FALSE`="grey70",`TRUE`=COL_LOW), guide="none") +
    coord_flip() +
    labs(x=NULL, y="median RNA log2FC of linked genes (LOW/HIGH)",
         title="Directional enrichment of closing-peak linked genes",
         subtitle="负 + p<0.05 = 该集合基因整体在 RNA 下调端") +
    theme_paper
  ggsave(file.path(OUT,"66_enrichment_bar.pdf"), p, width=7, height=4.5, useDingbats=FALSE)
}
cat("[66] done.\n")
