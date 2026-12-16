# ============================================================
# 51_atac_motif_volcano.R
#   无偏 motif 扫描: 不再只看手选的 5 个 TF, 而是对 chromvar assay
#   里全部 JASPAR motif 做 HIGH vs LOW 差异, 画火山图. 目的是让
#   TCF7/LEF1 (及 AP-1) 作为 unbiased 的 top hit 自己浮出来 ——
#   比 hand-pick 5 个有说服力得多.
#
#   统计: 优先 donor-level (lmer group 固定效应), 退化到 cell-level
#   Wilcoxon (并明确标注). effect size 用 Δz = mean(LOW)-mean(HIGH).
#
#   输出 (~/brain/HIAC_v2_output/05_scATAC/):
#     51_motif_diff_full.csv      全 motif: Δz, p, FDR, 方向
#     51_motif_volcano.pdf        火山图, 高亮 TCF7/LEF1/AP-1
#     51_motif_top_table.csv      按 |Δz| 排序的 top 30
# ============================================================

source("~/brain/HIAC_v2/00_config.R")
source("~/brain/HIAC_v2/00_atac_config.R")
OUT <- OUT_ATAC

has_lmer <- requireNamespace("lme4", quietly = TRUE) &&
            requireNamespace("lmerTest", quietly = TRUE)

obj <- load_atac()
mm  <- get_motif_map(obj)

cells <- rownames(obj@meta.data)[obj$predicted.id == ATAC_FOCUS_CT]
cat("[51] Naive CD8 细胞数 = ", length(cells), "\n", sep = "")
Z <- SeuratObject::GetAssayData(obj, assay = "chromvar", slot = "data")[, cells, drop = FALSE]
Z <- Z[rowSums(is.finite(as.matrix(Z))) == ncol(Z), , drop = FALSE]   # 去 NA motif
meta <- obj@meta.data[cells, c("group", "donor")]
grp  <- meta$group

# ---- Δz (LOW - HIGH) ----
mu_high <- Matrix::rowMeans(Z[, grp == "HIGH", drop = FALSE])
mu_low  <- Matrix::rowMeans(Z[, grp == "LOW",  drop = FALSE])
delta   <- mu_low - mu_high

# ---- p 值: donor-level lmer 优先 ----
use_lmer <- has_lmer && length(unique(meta$donor)) >= 4
if (use_lmer) {
  cat("[51] 用 lmer(z~group+(1|donor)) 逐 motif (可能稍慢)\n")
  pvals <- apply(Z, 1, function(z) {
    d <- data.frame(z = as.numeric(z), group = grp, donor = meta$donor)
    fit <- tryCatch(lmerTest::lmer(z ~ group + (1 | donor), data = d),
                    error = function(e) NULL)
    if (is.null(fit)) return(NA_real_)
    co <- summary(fit)$coefficients
    co[grep("group", rownames(co))[1], "Pr(>|t|)"]
  })
  p_method <- "lmer group fixed effect (donor random)"
} else {
  cat("[51][warn] 退化到 cell-level Wilcoxon (伪重复, 仅供排序参考)\n")
  pvals <- apply(Z, 1, function(z)
    tryCatch(suppressWarnings(
      wilcox.test(z[grp == "LOW"], z[grp == "HIGH"])$p.value),
      error = function(e) NA_real_))
  p_method <- "cell-level Wilcoxon (pseudoreplicated — rank only)"
}

res <- data.frame(
  motif_id = rownames(Z),
  TF       = mm$id2name[rownames(Z)],
  delta_LOW_minus_HIGH = delta,
  p = pvals
)
res$FDR <- p.adjust(res$p, method = "BH")
res <- res[order(-abs(res$delta_LOW_minus_HIGH)), ]
attr(res, "p_method") <- p_method
write.csv(res, file.path(OUT, "51_motif_diff_full.csv"), row.names = FALSE)
write.csv(head(res, 30), file.path(OUT, "51_motif_top_table.csv"), row.names = FALSE)

# ---- 火山图 ----
res$neglog10p <- -log10(pmax(res$p, .Machine$double.xmin))
res$cat <- "ns"
res$cat[res$FDR < 0.05 & res$delta_LOW_minus_HIGH < 0] <- "down_in_LOW"
res$cat[res$FDR < 0.05 & res$delta_LOW_minus_HIGH > 0] <- "up_in_LOW"
hl <- toupper(res$TF) %in% toupper(FOCUS_TFS)
res$label <- ifelse(hl, res$TF, NA)

p <- ggplot(res, aes(delta_LOW_minus_HIGH, neglog10p)) +
  geom_point(aes(color = cat), size = 1.1, alpha = 0.7) +
  geom_point(data = subset(res, hl), color = "black", size = 2.2) +
  ggrepel::geom_text_repel(aes(label = label), size = 3,
                           max.overlaps = 30, min.segment.length = 0) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = 2,
             linewidth = 0.3, color = "grey50") +
  scale_color_manual(values = c(ns = "grey75",
                                down_in_LOW = COL_LOW, up_in_LOW = COL_HIGH),
                     name = "FDR<0.05") +
  labs(x = "Δ motif activity  (LOW − HIGH)",
       y = "-log10 p",
       title = "Genome-wide motif accessibility: HIGH vs LOW (Naive CD8)",
       subtitle = paste0("unbiased over ", nrow(res), " JASPAR motifs — p: ",
                         attr(res, "p_method"))) +
  theme_paper
save_pdf(p, file.path(OUT, "51_motif_volcano.pdf"), w = 7.5, h = 6)

# ---- TCF7/LEF1 是否在 top 给个明确结论 ----
rk <- match(toupper(c("TCF7", "LEF1")), toupper(res$TF))
cat("[51] TCF7 排名 (|Δz|): ", rk[1], "/", nrow(res),
    " ; LEF1: ", rk[2], "/", nrow(res), "\n", sep = "")
cat("[51] done.\n")
