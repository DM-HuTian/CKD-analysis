# Donor-level chromVAR for focus TFs in Naive CD8 (fixes cell-level pseudoreplication).
source("04_atac_setup.R")

rows <- na.omit(setNames(tf_row(FOCUS_TFS), FOCUS_TFS)); rows <- rows[!is.na(rows)]
id2tf <- setNames(names(rows), unname(rows))
agg <- atac_donor_mean(unname(rows)); dg <- agg$group
has_lmer <- requireNamespace("lmerTest", quietly = TRUE)

stat <- do.call(rbind, lapply(rownames(agg$mat), function(id) {
  v <- agg$mat[id, ]; h <- v[dg == "HIGH"]; l <- v[dg == "LOW"]
  data.frame(TF = id2tf[[id]], motif_id = id, mean_HIGH = mean(h), mean_LOW = mean(l),
             delta_LOW_minus_HIGH = mean(l) - mean(h),
             p_ttest  = tryCatch(t.test(l, h)$p.value, error = function(e) NA),
             p_wilcox = tryCatch(suppressWarnings(wilcox.test(l, h)$p.value), error = function(e) NA))
}))
if (has_lmer) {
  cells <- rownames(obj@meta.data)[obj$predicted.id == FOCUS_CT]
  Z <- SeuratObject::GetAssayData(obj, assay = "chromvar", layer = "data")[rownames(agg$mat), cells, drop = FALSE]
  meta <- obj@meta.data[cells, c("group","donor")]
  stat$p_lmer <- sapply(rownames(agg$mat), function(id) {
    fit <- tryCatch(lmerTest::lmer(z ~ group + (1 | donor), data.frame(z = as.numeric(Z[id, ]), group = meta$group, donor = meta$donor)), error = function(e) NULL)
    if (is.null(fit)) NA else summary(fit)$coefficients[grep("group", rownames(summary(fit)$coefficients))[1], "Pr(>|t|)"]
  })
}
write.csv(stat, file.path(OUT, "05_chromVAR_donor_stats.csv"), row.names = FALSE)

pdf_df <- do.call(rbind, lapply(rownames(agg$mat), function(id)
  data.frame(TF = id2tf[[id]], z = agg$mat[id, ], group = dg)))
p <- ggplot(pdf_df, aes(group, z, color = group)) +
  geom_boxplot(width = .5, outlier.shape = NA, fill = NA) + geom_jitter(width = .12, size = 2) +
  facet_wrap(~ TF, scales = "free_y", nrow = 1) + scale_color_manual(values = GROUP_COL) +
  labs(x = NULL, y = "chromVAR (donor mean)") + theme_paper + theme(legend.position = "none")
ggsave_pdf(p, "05_chromVAR_donor_points.pdf", w = 2.1 * nrow(agg$mat), h = 3.4)
