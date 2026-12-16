# ============================================================
# 62_ATAC_links_to_RNA.R   ★ 核心闭环
#   LOW 中关闭的 peak -> 含 AP-1/RFX/RUNX motif -> Link 到基因
#   -> 该基因在 scRNA (donor-level DEG) 是否下调.
#   再做方向性基因集检验 (不靠单基因显著): 这些 linked gene 是否
#   整体集中在 RNA 下调端 (fgsea + Wilcoxon 双保险).
#
#   依赖: 同一会话有 obj (含 Motifs + Links); 已跑 52b (ATAC DAR)
#         和 61 (RNA DEG). fgsea 可选.
#   输出 (OUT):
#     62_peak_motif_link_RNA.csv     核心整合表 (peak×gene 行)
#     62_linkedgene_enrichment.csv   家族级 linked-gene 方向富集
#     62_concordance_summary.csv     方向一致性汇总
#     62_link_RNA_scatter.pdf        ATAC peak link 强度 vs RNA log2FC
# ============================================================
stopifnot(exists("obj"), exists("OUT"))
suppressPackageStartupMessages({ library(Signac); library(Seurat); library(GenomicRanges); library(ggplot2) })
cat("\n===== [62] ATAC link -> RNA 闭环 =====\n")
DefaultAssay(obj) <- "ATAC"

# ---------- 1. 关闭候选 peak (relaxed, 方向一致) ----------
f_deseq <- file.path(OUT,"52b_DAR_DESeq2_NaiveCD8.csv")
if (!file.exists(f_deseq)) stop("先跑 52b.")
d <- read.csv(f_deseq)
close_strict <- d$region[!is.na(d$padj) & d$padj<0.1 & d$log2FoldChange<0]
close_relax  <- d$region[d$log2FoldChange<0 & !is.na(d$pvalue) & d$pvalue<0.05]
cat("[62] closing peaks: strict(FDR<0.1)=", length(close_strict),
    " relax(p<0.05)=", length(close_relax), "\n", sep="")
cand <- if (length(close_relax)>=15) close_relax else close_strict

# ---------- 2. 每 peak 的家族 motif ----------
fam_of <- function(tf){ tf<-toupper(tf)
  if(grepl("^FOS|^JUN|^ATF3$|^BATF|^JDP2", tf)) "AP-1"
  else if(grepl("^RFX[0-9]", tf)) "RFX"
  else if(grepl("^RUNX[0-9]", tf)) "RUNX" else NA_character_ }
mtf <- Signac::Motifs(obj[["ATAC"]])
id2name <- setNames(unlist(mtf@motif.names), names(mtf@motif.names))
match_mat <- tryCatch(GetMotifData(obj, assay="ATAC", layer="data"),
                      error=function(e) GetMotifData(obj, assay="ATAC", slot="data"))  # peaks × motifs (0/1)
fam_id <- names(id2name)[!is.na(sapply(id2name, fam_of))]
fam_id <- intersect(fam_id, colnames(match_mat))
fam_lab <- sapply(id2name[fam_id], fam_of)
# 每 peak -> 命中的家族集合
peak_fam <- function(pk){
  if (!pk %in% rownames(match_mat)) return(NA_character_)
  hit <- fam_id[as.numeric(match_mat[pk, fam_id])>0]
  if (length(hit)==0) return(NA_character_)
  paste(sort(unique(fam_lab[hit])), collapse=";")
}

# ---------- 3. Links: peak -> gene ----------
lk <- as.data.frame(Links(obj[["ATAC"]]))
if (nrow(lk)==0) stop("obj 没有 Links, 先跑 LinkPeaks.")
lk <- lk[lk$peak %in% cand, c("peak","gene","score","pvalue")]
cat("[62] candidate peaks 的 link 数: ", nrow(lk), " (genes=", length(unique(lk$gene)), ")\n", sep="")
lk$motif_family <- sapply(lk$peak, peak_fam)

# ---------- 4. 接 RNA DEG ----------
f_deg <- file.path(OUT,"61_RNA_DEG_NaiveCD8_pseudobulk.csv")
if (!file.exists(f_deg)) stop("先跑 61.")
deg <- read.csv(f_deg)
core <- merge(lk, deg, by="gene", all.x=TRUE)
core$ATAC_dir <- "closed_in_LOW"
core$RNA_dir  <- ifelse(is.na(core$log2FC_LOW_vs_HIGH), NA,
                        ifelse(core$log2FC_LOW_vs_HIGH<0,"down_in_LOW","up_in_LOW"))
core$concordant <- core$RNA_dir=="down_in_LOW"            # 关闭 & 表达下降
core <- core[order(core$motif_family, core$FDR, core$pvalue.x),]
write.csv(core, file.path(OUT,"62_peak_motif_link_RNA.csv"), row.names=FALSE)

# ---------- 5. 方向一致性汇总 ----------
withfam <- subset(core, !is.na(motif_family) & !is.na(RNA_dir))
conc <- data.frame(
  set = c("all_candidate_links","family_motif_links"),
  n   = c(sum(!is.na(core$RNA_dir)), nrow(withfam)),
  pct_concordant = c(mean(core$concordant,na.rm=TRUE), mean(withfam$concordant,na.rm=TRUE)))
write.csv(conc, file.path(OUT,"62_concordance_summary.csv"), row.names=FALSE)
cat("[62] family-motif links 方向一致(关闭&下调)比例: ",
    round(100*mean(withfam$concordant,na.rm=TRUE),1), "%\n", sep="")

# ---------- 6. 方向性基因集检验 (核心稳健证据) ----------
rank_stat <- setNames(deg$log2FC_LOW_vs_HIGH, deg$gene)
rank_stat <- rank_stat[is.finite(rank_stat)]
enr_rows <- lapply(c("AP-1","RFX","RUNX","ANY"), function(fm){
  g <- if (fm=="ANY") unique(withfam$gene) else
       unique(withfam$gene[grepl(fm, withfam$motif_family, fixed=TRUE)])
  g <- intersect(g, names(rank_stat))
  if (length(g)<5) return(data.frame(family=fm, n_genes=length(g),
        median_log2FC=NA, wilcox_p=NA, fgsea_NES=NA, fgsea_p=NA))
  wp <- suppressWarnings(wilcox.test(rank_stat[g], rank_stat[setdiff(names(rank_stat),g)],
                                     alternative="less")$p.value)  # set 更偏下调?
  nes<-NA; fp<-NA
  if (requireNamespace("fgsea", quietly=TRUE)) {
    fg <- tryCatch(fgsea::fgsea(pathways=list(set=g), stats=sort(rank_stat),
                                minSize=5, maxSize=5000), error=function(e) NULL)
    if (!is.null(fg) && nrow(fg)>0){ nes<-fg$NES[1]; fp<-fg$pval[1] }
  }
  data.frame(family=fm, n_genes=length(g), median_log2FC=median(rank_stat[g]),
             wilcox_p=wp, fgsea_NES=nes, fgsea_p=fp)
})
enr <- do.call(rbind, enr_rows)
write.csv(enr, file.path(OUT,"62_linkedgene_enrichment.csv"), row.names=FALSE)
cat("[62] linked-gene 下调富集 (Wilcoxon p):\n"); print(enr[,c("family","n_genes","median_log2FC","wilcox_p")])

# ---------- 图: link 强度 vs RNA log2FC ----------
pl <- subset(core, !is.na(motif_family) & !is.na(log2FC_LOW_vs_HIGH))
if (nrow(pl)>0) {
  p <- ggplot(pl, aes(score, log2FC_LOW_vs_HIGH, color=motif_family)) +
    geom_hline(yintercept=0, linetype=2, linewidth=.3, color="grey50") +
    geom_point(size=2, alpha=.8) +
    labs(x="peak-gene link score (ATAC)", y="RNA log2FC (LOW/HIGH)",
         title="Closing peaks (family motif) -> linked gene RNA change",
         subtitle="下半区 = 关闭区连到的基因在 RNA 也下调 (闭环)") + theme_paper
  ggsave(file.path(OUT,"62_link_RNA_scatter.pdf"), p, width=7, height=5.5, useDingbats=FALSE)
}
cat("[62] done.\n")
