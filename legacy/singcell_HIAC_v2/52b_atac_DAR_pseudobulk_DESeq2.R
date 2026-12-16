# ============================================================
# 52b_atac_DAR_pseudobulk_DESeq2.R
#   把 DAR 从 cell-level LR (伪重复) 换成 donor 级诚实统计:
#   每个 donor 在 Naive CD8 内把 peak 计数加总成 1 个伪样本 ->
#   4 个伪样本 (2 HIGH + 2 LOW) -> DESeq2 ~group.
#   n=4 功效有限, 但不再把上万个细胞当独立样本.
#
#   依赖: 已在同一 R 会话跑过 run_atac_extended.R (obj 在内存).
#         需要 DESeq2.
#   输出 (05_scATAC/):
#     52b_DAR_DESeq2_NaiveCD8.csv   donor 级 DAR + 最近基因
#     52b_DAR_DESeq2_volcano.pdf
#     52b_DAR_naive_gene_hits.csv
# ============================================================
stopifnot(exists("obj"), exists("OUT"), exists("ATAC_FOCUS_CT"))
if (!requireNamespace("DESeq2", quietly=TRUE)) stop("需要 DESeq2: BiocManager::install('DESeq2')")
cat("\n===== [52b] donor pseudobulk DESeq2 DAR =====\n")

DefaultAssay(obj) <- "ATAC"
sub <- subset(obj, subset = predicted.id == ATAC_FOCUS_CT)
counts <- SeuratObject::GetAssayData(sub, assay="ATAC", layer="counts")
donors <- unique(sub$donor)
if (length(donors) < 4) cat("[52b][warn] 只有 ", length(donors), " 个 donor, DESeq2 几乎无功效.\n", sep="")

# peak × donor 伪bulk (加总 raw counts)
pb <- vapply(donors, function(d)
  Matrix::rowSums(counts[, colnames(sub)[sub$donor==d], drop=FALSE]),
  FUN.VALUE=numeric(nrow(counts)))
pb <- matrix(as.integer(round(pb)), nrow=nrow(counts), dimnames=list(rownames(counts), donors))

# 过滤极低计数 peak (提高功效 + 稳定 dispersion)
keep <- rowSums(pb >= 5) >= 2
pb <- pb[keep,,drop=FALSE]
cat("[52b] peaks 进 DESeq2: ", nrow(pb), " / ", nrow(counts), "\n", sep="")

grp <- factor(sub$group[match(donors, sub$donor)], levels=c("HIGH","LOW"))
cd  <- data.frame(group=grp, row.names=donors)
dds <- DESeq2::DESeqDataSetFromMatrix(pb, colData=cd, design=~group)
dds <- DESeq2::DESeq(dds, quiet=TRUE)
res <- as.data.frame(DESeq2::results(dds, contrast=c("group","LOW","HIGH")))
res$region <- rownames(res)

# 注释最近基因
cf <- ClosestFeature(obj, regions=res$region)
res <- merge(res, cf[,c("query_region","gene_name","distance","type")],
             by.x="region", by.y="query_region", all.x=TRUE)
res <- res[order(res$padj, -abs(res$log2FoldChange)),]
write.csv(res, file.path(OUT,"52b_DAR_DESeq2_NaiveCD8.csv"), row.names=FALSE)

sig <- subset(res, !is.na(padj) & padj < 0.1)   # n=4 用 FDR<0.1 更现实
cat("[52b] sig DAR (FDR<0.1): ", nrow(sig),
    " (closed_in_LOW ", sum(sig$log2FoldChange<0),
    " / open_in_LOW ", sum(sig$log2FoldChange>0), ")\n", sep="")
write.csv(subset(res, toupper(gene_name) %in% toupper(c(NAIVE_GENES,AP1_TFS))),
          file.path(OUT,"52b_DAR_naive_gene_hits.csv"), row.names=FALSE)

# volcano
res$nlp <- -log10(pmax(res$pvalue, .Machine$double.xmin))
res$catv <- ifelse(!is.na(res$padj)&res$padj<0.1&res$log2FoldChange<0,"closed_in_LOW",
            ifelse(!is.na(res$padj)&res$padj<0.1&res$log2FoldChange>0,"open_in_LOW","ns"))
res$lab <- ifelse(toupper(res$gene_name)%in%toupper(c("TCF7","LEF1","SELL","CCR7","BACH2"))&
                  !is.na(res$padj)&res$padj<0.1, res$gene_name, NA)
p <- ggplot(res, aes(log2FoldChange, nlp, color=catv)) + geom_point(size=1, alpha=.6) +
  ggrepel::geom_text_repel(aes(label=lab), size=3, color="black", max.overlaps=25) +
  geom_vline(xintercept=0, linetype=2, linewidth=.3, color="grey50") +
  scale_color_manual(values=c(ns="grey75",closed_in_LOW=COL_LOW,open_in_LOW=COL_HIGH), name="FDR<0.1") +
  labs(x="log2FC (LOW/HIGH)  [DESeq2 donor pseudobulk]", y="-log10 p",
       title="Donor-level DAR: Naive CD8 LOW vs HIGH (DESeq2)",
       subtitle=paste0("n=", length(donors), " donor pseudobulk; ", nrow(sig), " sig (FDR<0.1)")) +
  theme_paper
ggsave(file.path(OUT,"52b_DAR_DESeq2_volcano.pdf"), p, width=7, height=6, useDingbats=FALSE)
cat("[52b] done.\n")
