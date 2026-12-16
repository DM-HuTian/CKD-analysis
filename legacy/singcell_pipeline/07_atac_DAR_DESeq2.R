# Donor-pseudobulk differential accessibility (LOW vs HIGH) in Naive CD8, DESeq2.
source("04_atac_setup.R")

DefaultAssay(obj) <- "ATAC"
sub    <- subset(obj, subset = predicted.id == FOCUS_CT)
counts <- SeuratObject::GetAssayData(sub, assay = "ATAC", layer = "counts")
donors <- unique(sub$donor)
pb <- vapply(donors, function(d) Matrix::rowSums(counts[, colnames(sub)[sub$donor == d], drop = FALSE]), numeric(nrow(counts)))
pb <- matrix(as.integer(round(pb)), nrow = nrow(counts), dimnames = list(rownames(counts), donors))
pb <- pb[rowSums(pb >= 5) >= 2, , drop = FALSE]

grp <- factor(sub$group[match(donors, sub$donor)], levels = c("HIGH","LOW"))
dds <- DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(pb, data.frame(group = grp, row.names = donors), ~ group), quiet = TRUE)
res <- as.data.frame(DESeq2::results(dds, contrast = c("group","LOW","HIGH"))); res$region <- rownames(res)
cf  <- ClosestFeature(obj, regions = res$region)
res <- merge(res, cf[, c("query_region","gene_name","distance","type")], by.x = "region", by.y = "query_region", all.x = TRUE)
res <- res[order(res$padj, -abs(res$log2FoldChange)), ]
write.csv(res, file.path(OUT, "07_DAR_DESeq2.csv"), row.names = FALSE)

res$nlp <- -log10(pmax(res$pvalue, .Machine$double.xmin))
res$cat <- ifelse(!is.na(res$padj) & res$padj < 0.1 & res$log2FoldChange < 0, "closed_in_LOW",
            ifelse(!is.na(res$padj) & res$padj < 0.1 & res$log2FoldChange > 0, "open_in_LOW", "ns"))
p <- ggplot(res, aes(log2FoldChange, nlp, color = cat)) + geom_point(size = 1, alpha = .6) +
  scale_color_manual(values = c(ns = "grey75", closed_in_LOW = COL_LOW, open_in_LOW = COL_HIGH)) +
  geom_vline(xintercept = 0, linetype = 2) + labs(x = "log2FC (LOW/HIGH)", y = "-log10 p") + theme_paper
ggsave_pdf(p, "07_DAR_DESeq2_volcano.pdf", w = 7, h = 6)
