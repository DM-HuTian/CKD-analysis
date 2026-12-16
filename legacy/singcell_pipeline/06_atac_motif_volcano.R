# Unbiased genome-wide chromVAR motif diff (LOW vs HIGH) in Naive CD8.
source("04_atac_setup.R")

cells <- rownames(obj@meta.data)[obj$predicted.id == FOCUS_CT]
Z <- SeuratObject::GetAssayData(obj, assay = "chromvar", layer = "data")[, cells, drop = FALSE]
Z <- Z[rowSums(is.finite(as.matrix(Z))) == ncol(Z), , drop = FALSE]
meta <- obj@meta.data[cells, c("group","donor")]; grp <- meta$group
delta <- Matrix::rowMeans(Z[, grp == "LOW", drop = FALSE]) - Matrix::rowMeans(Z[, grp == "HIGH", drop = FALSE])

use_lmer <- requireNamespace("lmerTest", quietly = TRUE) && length(unique(meta$donor)) >= 4
pvals <- apply(Z, 1, function(z) {
  if (use_lmer) {
    fit <- tryCatch(lmerTest::lmer(z ~ group + (1 | donor), data.frame(z = as.numeric(z), group = grp, donor = meta$donor)), error = function(e) NULL)
    if (is.null(fit)) NA else summary(fit)$coefficients[grep("group", rownames(summary(fit)$coefficients))[1], "Pr(>|t|)"]
  } else tryCatch(suppressWarnings(wilcox.test(z[grp == "LOW"], z[grp == "HIGH"])$p.value), error = function(e) NA)
})
res <- data.frame(motif_id = rownames(Z), TF = unname(cv_tf[rownames(Z)]), delta_LOW_minus_HIGH = delta, p = pvals)
res$FDR <- p.adjust(res$p, "BH"); res <- res[order(-abs(res$delta_LOW_minus_HIGH)), ]
write.csv(res, file.path(OUT, "06_motif_diff_full.csv"), row.names = FALSE)

res$nlp <- -log10(pmax(res$p, .Machine$double.xmin))
hl <- toupper(res$TF) %in% toupper(FOCUS_TFS)
p <- ggplot(res, aes(delta_LOW_minus_HIGH, nlp)) +
  geom_point(color = "grey75", size = 1, alpha = .6) +
  geom_point(data = res[hl, ], color = "black", size = 2) +
  geom_text_repel(data = res[hl, ], aes(label = TF), size = 3, max.overlaps = 30) +
  geom_vline(xintercept = 0, linetype = 2) + geom_hline(yintercept = -log10(.05), linetype = 2) +
  labs(x = "delta motif (LOW-HIGH)", y = "-log10 p") + theme_paper
ggsave_pdf(p, "06_motif_volcano.pdf", w = 7.5, h = 6)
