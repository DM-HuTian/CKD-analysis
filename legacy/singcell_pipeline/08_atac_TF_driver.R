# Candidate TF drivers: motif enrichment in closing DARs x chromVAR direction x donor consistency.
source("04_atac_setup.R")

d <- read.csv(file.path(OUT, "07_DAR_DESeq2.csv"))
close_pk <- d$region[d$log2FoldChange < 0 & !is.na(d$pvalue) & d$pvalue < 0.05]   # trend-level foreground
if (length(close_pk) < 5) stop("too few closing peaks for motif enrichment")
bg_pk <- d$region

DefaultAssay(obj) <- "ATAC"
if (!"GC.percent" %in% colnames(obj[["ATAC"]][[]]) && requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE))
  obj <- RegionStats(obj, genome = BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38)
enr <- FindMotifs(obj, features = close_pk, background = bg_pk); enr$TF <- enr$motif.name
write.csv(enr, file.path(OUT, "08_motif_enrich_closing.csv"), row.names = FALSE)

agg <- atac_donor_mean(cv_rows); dg <- agg$group
cv <- do.call(rbind, lapply(rownames(agg$mat), function(id) {
  v <- agg$mat[id, ]; h <- v[dg == "HIGH"]; l <- v[dg == "LOW"]
  data.frame(TF = unname(cv_tf[id]), cv_delta = mean(l) - mean(h), clean_sep_down = max(l) < min(h))
}))
drv <- merge(enr[, c("TF","fold.enrichment","pvalue","p.adjust")], cv, by = "TF", all.x = TRUE)
names(drv)[2:4] <- c("enrich_fold","enrich_p","enrich_FDR")
drv$driver_candidate <- with(drv, !is.na(enrich_p) & enrich_p < 0.05 & enrich_fold > 1 & !is.na(cv_delta) & cv_delta < 0 & clean_sep_down %in% TRUE)
drv <- drv[order(-(-log10(pmax(drv$enrich_p, 1e-300)) * pmax(0, -drv$cv_delta))), ]
write.csv(drv, file.path(OUT, "08_TF_driver_table.csv"), row.names = FALSE)

drv$lab <- ifelse(toupper(drv$TF) %in% toupper(FOCUS_TFS) | drv$driver_candidate, drv$TF, NA)
p <- ggplot(drv, aes(log2(enrich_fold), cv_delta)) +
  geom_hline(yintercept = 0, linetype = 2) + geom_vline(xintercept = 0, linetype = 2) +
  geom_point(aes(color = driver_candidate, size = -log10(pmax(enrich_p, 1e-300))), alpha = .8) +
  geom_text_repel(aes(label = lab), size = 2.8, max.overlaps = 30) +
  scale_color_manual(values = c(`FALSE` = "grey70", `TRUE` = COL_LOW)) +
  labs(x = "log2 motif enrichment in closing peaks", y = "chromVAR donor delta (LOW-HIGH)") + theme_paper
ggsave_pdf(p, "08_TF_driver_scatter.pdf", w = 7.5, h = 6)
