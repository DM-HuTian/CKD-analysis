# ============================================================
# 65_linked_genes_detail.R
#   把 62 闭环里的 (少数) linked gene 逐一画像 —— 少不等于没价值,
#   关键看是不是核心基因 (naive/TCF7 program? 衰老相关?).
#   每基因: RNA log2FC/FDR, peak 位置, link score/pvalue, motif 家族,
#           是否属 naive 程序, 12 donor 表达散点.
#
#   依赖: 62_peak_motif_link_RNA.csv, 61 DEG, SEURAT_RDS.
#   输出 (OUT):
#     65_linked_genes_detail.csv
#     65_linked_genes_donor_expr.pdf
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(ggplot2); library(tidyr) })
if (!exists("SEURAT_RDS")) SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
if (!exists("OUT")) OUT <- "~/brain/HIAC_v2_output/05_scATAC"
if (!exists("COL_CT")) COL_CT <- "singleR_label"; if (!exists("COL_SAMPLE")) COL_SAMPLE <- "orig.ident"
if (!exists("ATAC_FOCUS_CT")) ATAC_FOCUS_CT <- "Naive CD8 T cells"
if (!exists("COL_GROUP_VEC")) COL_GROUP_VEC <- c(HIGH="#4DBBD5", LOW="#E64B35")
if (!exists("theme_paper")) theme_paper <- theme_classic(base_size=11)
cat("\n===== [65] linked genes detail =====\n")

core <- read.csv(file.path(OUT,"62_peak_motif_link_RNA.csv"))
# 关注带家族 motif 的 link (闭环那几条); 若想看全部 candidate, 去掉下行过滤
det <- core[!is.na(core$motif_family), ]
if (nrow(det)==0) { cat("[65] 无家族-motif linked gene, 改看全部 candidate linked genes.\n")
  det <- core[!is.na(core$gene), ] }
naive_all <- unique(c("TCF7","LEF1","SELL","CCR7","IL7R","BACH2","FOXP1","KLF2","S1PR1",
  "CD27","CD28","NOSIP","ACTN1","TXK","CAMK4","PLAC8","NELL2","FOXO1","ID3","MYB","BCL2"))
det$in_naive_program <- toupper(det$gene) %in% toupper(naive_all)
keep_cols <- intersect(c("gene","peak","motif_family","score","pvalue.x",
                         "log2FC_LOW_vs_HIGH","FDR","in_naive_program"), colnames(det))
det <- det[order(det$log2FC_LOW_vs_HIGH), keep_cols]
write.csv(det, file.path(OUT,"65_linked_genes_detail.csv"), row.names=FALSE)
cat("[65] linked genes:\n"); print(det)

# 12 donor 表达散点
genes <- unique(det$gene)
rna <- readRDS(SEURAT_RDS); DefaultAssay(rna) <- "RNA"
expr <- if (inherits(rna[["RNA"]],"Assay5")) SeuratObject::LayerData(SeuratObject::JoinLayers(rna,assay="RNA"),assay="RNA",layer="data") else SeuratObject::GetAssayData(rna,assay="RNA",layer="data")
md <- rna@meta.data
cells <- rownames(md)[md[[COL_CT]]==ATAC_FOCUS_CT]
genes <- intersect(genes, rownames(expr))
if (length(genes)>0) {
  mc <- md[cells,]; donors <- unique(mc[[COL_SAMPLE]])
  dexp <- do.call(rbind, lapply(genes, function(g)
    data.frame(gene=g, donor=donors,
      expr=sapply(donors, function(s) mean(expr[g, cells[mc[[COL_SAMPLE]]==s]])),
      group=mc$group[match(donors, mc[[COL_SAMPLE]])])))
  dexp$group <- factor(dexp$group, levels=c("HIGH","LOW"))
  p <- ggplot(dexp, aes(group, expr, color=group)) +
    geom_boxplot(width=.5, outlier.shape=NA, fill=NA, linewidth=.4) +
    geom_jitter(width=.12, size=1.8, alpha=.9) +
    facet_wrap(~gene, scales="free_y") +
    scale_color_manual(values=COL_GROUP_VEC) +
    labs(x=NULL, y="mean expression (donor, Naive CD8)",
         title="Linked genes: per-donor expression HIGH vs LOW") +
    theme_paper + theme(legend.position="none")
  ggsave(file.path(OUT,"65_linked_genes_donor_expr.pdf"), p,
         width=2.4*min(4,length(genes)), height=2.6*ceiling(length(genes)/4), useDingbats=FALSE)
}
cat("[65] done.\n")
