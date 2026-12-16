# 装 + load
if (!requireNamespace("SummarizedExperiment", quietly = TRUE))
  BiocManager::install("SummarizedExperiment", update=FALSE, ask=FALSE)
library(SummarizedExperiment)
library(BiocParallel)

# 继续从 SummarizedExperiment 这步走
se <- SummarizedExperiment(
  assays = list(counts = counts),
  rowRanges = peaks)
se <- addGCBias(se, genome = BSgenome.Hsapiens.UCSC.hg38)

cat("\n[44B fix v2] computeDeviations...\n")
ts <- Sys.time()
register(SerialParam())
dev <- computeDeviations(object = se, annotations = motif_ix)
cat("  耗时: ", round(as.numeric(Sys.time() - ts, units="mins"), 1), " min\n", sep="")

dev_mat <- assay(dev, "z")
mname <- TFBSTools::name(pfm)
rownames(dev_mat) <- mname[match(rownames(dev_mat), names(mname))]
dev_mat <- dev_mat[!duplicated(rownames(dev_mat)), ]
cat("  chromVAR z-score: ", nrow(dev_mat), " TF × ",
    ncol(dev_mat), " cell\n", sep="")

stopifnot(ncol(dev_mat) == ncol(atac_merged))

atac_merged[["chromvar"]] <- CreateAssayObject(data = dev_mat)
DefaultAssay(atac_merged) <- "chromvar"
saveRDS(atac_merged, file.path(OUT_ATAC, "44_atac_with_chromvar.rds"))

AGING_TFS <- c("FOS","JUN","JUNB","JUND","FOSB","FOSL1","FOSL2","ATF3",
               "NFKB1","RELA","STAT1","STAT3","IRF1","IRF7","IRF8",
               "TP53","MYC","FOXO1","FOXO3","TCF7","LEF1","KLF2","BCL6",
               "TBX21","EOMES","BACH2")
found <- intersect(AGING_TFS, rownames(atac_merged))
missing <- setdiff(AGING_TFS, rownames(atac_merged))
cat("\nAGING TF found: ", length(found), "/", length(AGING_TFS), "\n", sep="")
cat("  found:   ", paste(found, collapse=", "), "\n", sep="")
cat("  missing: ", paste(missing, collapse=", "), "\n", sep="")

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject)
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr)
})

OUT_ATAC <- "~/brain/HIAC_v2_output/05_scATAC"

# 取 chromvar
DefaultAssay(atac_merged) <- "chromvar"
chromvar_mat <- GetAssayData(atac_merged, assay = "chromvar", layer = "data")

# Naive CD8 (prediction score > 0.3) cells
ncd8_cells <- which(atac_merged$predicted.id == "Naive CD8 T cells" &
                      atac_merged$prediction.score.max > 0.3)
cat("Naive CD8 cells: ", length(ncd8_cells), "\n", sep="")
print(table(atac_merged$sample[ncd8_cells], atac_merged$group[ncd8_cells]))

# Key TFs
AP1_TFS <- intersect(c("FOS","JUN","JUNB","JUND","FOSL1","FOSL2","ATF3"),
                     rownames(chromvar_mat))
KEY_TFS <- intersect(c("FOS","JUN","JUNB","JUND","FOSL1","FOSL2","ATF3",
                       "NFKB1","RELA","STAT1","STAT3",
                       "TCF7","LEF1","KLF2","BCL6"),
                     rownames(chromvar_mat))

# Long format
df_ncd8 <- as.data.frame(t(as.matrix(chromvar_mat[KEY_TFS, ncd8_cells])))
df_ncd8$cell <- rownames(df_ncd8)
df_ncd8$group <- atac_merged$group[df_ncd8$cell]
df_ncd8$sample <- atac_merged$sample[df_ncd8$cell]

df_ncd8_long <- df_ncd8 %>%
  tidyr::pivot_longer(dplyr::all_of(KEY_TFS),
                      names_to = "TF", values_to = "motif_z")

# 每 TF Wilcoxon (cell-level)
ncd8_stats <- df_ncd8_long %>%
  dplyr::group_by(TF) %>%
  dplyr::group_modify(~{
    d <- .x
    h <- d$motif_z[d$group == "HIGH"]
    l <- d$motif_z[d$group == "LOW"]
    if (length(h) < 5 || length(l) < 5)
      return(tibble::tibble(mean_high=NA, mean_low=NA, delta=NA, p=NA))
    w <- suppressWarnings(wilcox.test(l, h, exact = FALSE))
    tibble::tibble(mean_high = mean(h), mean_low = mean(l),
                   delta = mean(l) - mean(h),
                   p = w$p.value)
  }) %>% dplyr::ungroup() %>%
  dplyr::arrange(p)
cat("\nNaive CD8 motif activity HIGH vs LOW:\n")
print(ncd8_stats)
write.csv(ncd8_stats, file.path(OUT_ATAC, "44C_naive_CD8_motif_stats.csv"),
          row.names = FALSE)

COL_GROUP_VEC <- c(HIGH = "#4DBBD5", LOW = "#E64B35")

# ============================================================
# Panel B: per-cell violin AP-1
# ============================================================
ap1_in_ncd8 <- intersect(AP1_TFS, KEY_TFS)
df_ap1_ncd8 <- df_ncd8_long %>% dplyr::filter(TF %in% ap1_in_ncd8)
df_ap1_ncd8$TF <- factor(df_ap1_ncd8$TF, levels = ap1_in_ncd8)
label_df <- ncd8_stats %>% dplyr::filter(TF %in% ap1_in_ncd8) %>%
  dplyr::mutate(label = sprintf("Δ=%+.2f\np=%.3f", delta, p))

p_B <- ggplot(df_ap1_ncd8, aes(group, motif_z, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey60", linewidth = 0.3) +
  geom_violin(scale = "width", color = NA, alpha = 0.7) +
  geom_boxplot(width = 0.18, outlier.shape = NA,
               color = "grey20", linewidth = 0.3, alpha = 0.95) +
  scale_fill_manual(values = COL_GROUP_VEC, guide = "none") +
  scale_x_discrete(labels = c(HIGH="High mGFR", LOW="Low mGFR")) +
  facet_wrap(~ TF, nrow = 1, scales = "free_y") +
  geom_text(data = label_df, aes(x = 1.5, y = Inf, label = label),
            inherit.aes = FALSE, size = 2.8,
            vjust = 1.4, lineheight = 0.9,
            fontface = "bold", color = "grey15") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = NULL, y = "chromVAR motif activity (z-score)",
       title = "AP-1 motif accessibility in Naive CD8 T cells",
       subtitle = sprintf("n = %d cells | 2v2: HIGH5/HIGH6 vs LOW6/LOW7",
                          length(ncd8_cells))) +
  theme_classic(base_size = 10) +
  theme(strip.text = element_text(face = "italic", size = 10),
        plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 9, color = "grey30"))

cairo_pdf(file.path(OUT_ATAC, "44C_B_naive_CD8_AP1_HIGH_vs_LOW.pdf"),
          width = 13, height = 4.5)
print(p_B); dev.off()

# ============================================================
# Panel C: per-sample mean
# ============================================================
per_smp <- df_ncd8_long %>%
  dplyr::filter(TF %in% ap1_in_ncd8) %>%
  dplyr::group_by(sample, group, TF) %>%
  dplyr::summarise(mean_z = mean(motif_z),
                   n_cells = dplyr::n(),
                   .groups = "drop")

# 加 mGFR
per_smp$mGFR <- atac_merged$mGFR[match(per_smp$sample, atac_merged$sample)]
per_smp$sample_label <- sprintf("%s\n(mGFR=%.1f)", per_smp$sample, per_smp$mGFR)
per_smp$TF <- factor(per_smp$TF, levels = ap1_in_ncd8)

p_C <- ggplot(per_smp, aes(group, mean_z, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey60", linewidth = 0.3) +
  geom_boxplot(width = 0.4, outlier.shape = NA,
               color = "black", linewidth = 0.3, alpha = 0.85) +
  geom_point(aes(fill = group), shape = 21, size = 3.5,
             color = "black", stroke = 0.4) +
  ggrepel::geom_text_repel(aes(label = sample_label),
                           size = 2.5, color = "grey20", segment.color = "grey70",
                           box.padding = 0.4, lineheight = 0.85, seed = 42) +
  scale_fill_manual(values = COL_GROUP_VEC, guide = "none") +
  scale_x_discrete(labels = c(HIGH="High mGFR (n=2)",
                              LOW="Low mGFR (n=2)")) +
  facet_wrap(~ TF, nrow = 1, scales = "free_y") +
  labs(x = NULL, y = "Mean motif activity per donor",
       title = "Per-donor AP-1 motif accessibility in Naive CD8 T cells",
       subtitle = "All donors female; HIGH: HIGH5 mGFR=93.9, HIGH6 mGFR=94.5; LOW: LOW6 mGFR=31.2, LOW7 mGFR=28.9") +
  theme_classic(base_size = 10) +
  theme(strip.text = element_text(face = "italic", size = 10),
        plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8.5, color = "grey30"))

cairo_pdf(file.path(OUT_ATAC, "44C_C_naive_CD8_AP1_per_sample.pdf"),
          width = 13, height = 5)
print(p_C); dev.off()

cat("\n[44C B+C] 完成\n")
print(list.files(OUT_ATAC, pattern = "^44C"))