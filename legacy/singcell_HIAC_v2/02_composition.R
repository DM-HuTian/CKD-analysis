# ============================================================
# 02_composition.R
#   细胞组成 HIGH vs LOW: 比例对比 + 统计
#
#   输出 (~/brain/HIAC_v2_output/01_scRNA/):
#     02_composition_stacked.pdf    — sample × ct 堆叠柱
#     02_composition_box.pdf        — 每 ct 的 HIGH vs LOW 箱图
#     02_composition_volcano.pdf    — log2FC × -log10(p) (Wilcoxon)
#     02_composition_table.csv      — 主结果表 (含 cor with mGFR)
# ============================================================

source("~/brain/HIAC_v2/00_config.R")
OUT <- OUT_RNA

cat("[02] Loading Seurat\n")
obj <- readRDS(SEURAT_RDS)

# 提取 sample meta
smp_meta <- unique(obj@meta.data[, c(COL_SAMPLE, COL_GROUP, COL_MGFR,
                                      COL_AGE, COL_SEX)])
colnames(smp_meta) <- c("sample", "group", "mGFR", "age", "sex")
rownames(smp_meta) <- NULL

# 每 sample × ct 比例
cnt <- obj@meta.data %>%
  dplyr::rename(sample := !!COL_SAMPLE,
                celltype := !!COL_CT) %>%
  dplyr::count(sample, celltype, name = "n")

total <- cnt %>% dplyr::group_by(sample) %>%
  dplyr::summarise(total = sum(n), .groups = "drop")

prop <- cnt %>%
  dplyr::left_join(total, by = "sample") %>%
  dplyr::mutate(prop = n / total) %>%
  dplyr::left_join(smp_meta, by = "sample")

# ============================================================
# Panel 1: 堆叠柱
# ============================================================
cat("[02] Stacked composition\n")

prop$sample <- factor(prop$sample, levels = c(SAMPLES_HIGH, SAMPLES_LOW))

n_ct <- length(unique(prop$celltype))
ct_pal <- colorRampPalette(brewer.pal(12, "Paired"))(n_ct)

p_stack <- ggplot(prop, aes(sample, prop, fill = celltype)) +
  geom_col(width = 0.85, color = "white", linewidth = 0.1) +
  scale_fill_manual(values = ct_pal, name = "Cell type") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02)),
                     labels = scales::percent) +
  facet_grid(~ group, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Proportion") +
  theme_paper +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.32, "cm")) +
  guides(fill = guide_legend(ncol = 1))
save_pdf(p_stack, file.path(OUT, "02_composition_stacked.pdf"),
         w = 13, h = 6.5)

# ============================================================
# Panel 2: 每 ct HIGH vs LOW 箱图 + Wilcoxon
# ============================================================
cat("[02] Per-ct box + Wilcoxon\n")

# 统计每 ct 的 group 差异
stats <- prop %>%
  dplyr::group_by(celltype) %>%
  dplyr::group_modify(~{
    d <- .x
    if (length(unique(d$group)) < 2 || nrow(d) < 4)
      return(tibble::tibble(p_wilcox = NA, log2FC = NA,
                            cor_r = NA, cor_p = NA,
                            mean_high = NA, mean_low = NA))
    w <- suppressWarnings(wilcox.test(d$prop[d$group == "LOW"],
                                       d$prop[d$group == "HIGH"]))
    ct <- suppressWarnings(cor.test(d$prop, d$mGFR))
    mh <- mean(d$prop[d$group == "HIGH"])
    ml <- mean(d$prop[d$group == "LOW"])
    tibble::tibble(
      p_wilcox  = w$p.value,
      log2FC    = log2((ml + 1e-6) / (mh + 1e-6)),
      cor_r     = unname(ct$estimate),
      cor_p     = ct$p.value,
      mean_high = mh, mean_low = ml)
  }) %>% dplyr::ungroup() %>%
  dplyr::mutate(padj = p.adjust(p_wilcox, method = "BH"),
                sig  = stars(padj))

write.csv(stats, file.path(OUT, "02_composition_table.csv"),
          row.names = FALSE)

# 取细胞数足够大的 ct 画箱图 (n >= 30 in at least 8 samples)
ct_keep <- prop %>%
  dplyr::filter(n >= 30) %>%
  dplyr::count(celltype) %>%
  dplyr::filter(n >= 8) %>%
  dplyr::pull(celltype)

prop_box <- prop %>% dplyr::filter(celltype %in% ct_keep)
prop_box$celltype <- factor(prop_box$celltype,
  levels = stats %>%
    dplyr::filter(celltype %in% ct_keep) %>%
    dplyr::arrange(log2FC) %>%
    dplyr::pull(celltype))

stat_label <- stats %>%
  dplyr::filter(celltype %in% ct_keep) %>%
  dplyr::mutate(label = sprintf("%s\np=%.3f", sig, p_wilcox))

p_box <- ggplot(prop_box, aes(group, prop, fill = group)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, color = "black",
               linewidth = 0.4, alpha = 0.85) +
  geom_jitter(width = 0.15, size = 1.2, shape = 21,
              color = "black", stroke = 0.3, fill = "white") +
  scale_fill_manual(values = COL_GROUP_VEC, guide = "none") +
  facet_wrap(~ celltype, scales = "free_y", ncol = 6) +
  geom_text(data = stat_label,
            aes(x = 1.5, y = Inf, label = label),
            inherit.aes = FALSE, size = 2.6,
            vjust = 1.4, lineheight = 0.9, color = "grey15") +
  labs(x = NULL, y = "Proportion") +
  theme_paper +
  theme(axis.text.x = element_text(size = 8))
save_pdf(p_box, file.path(OUT, "02_composition_box.pdf"),
         w = 14, h = max(6, ceiling(length(ct_keep) / 6) * 2.2))

# ============================================================
# Panel 3: Volcano (log2FC vs -log10 p)
# ============================================================
cat("[02] Volcano\n")

vol <- stats %>% dplyr::filter(!is.na(p_wilcox))
vol$sig_class <- ifelse(vol$padj < 0.05, "FDR<0.05",
                ifelse(vol$p_wilcox < 0.05, "p<0.05", "ns"))

p_vol <- ggplot(vol, aes(log2FC, -log10(p_wilcox))) +
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, color = "grey60") +
  geom_point(aes(color = sig_class, size = abs(log2FC))) +
  geom_text_repel(data = vol %>%
                    dplyr::filter(p_wilcox < 0.05 | abs(log2FC) > 1),
                  aes(label = celltype),
                  size = 2.8, max.overlaps = 30,
                  segment.color = "grey70") +
  scale_color_manual(values = c("FDR<0.05" = "#D7263D",
                                "p<0.05"   = "#F46036",
                                "ns"       = "grey70")) +
  scale_size_continuous(range = c(1.5, 5), guide = "none") +
  labs(x = "log2 FC (LOW / HIGH)",
       y = expression(-log[10] ~ p ~ "(Wilcoxon)"),
       color = NULL) +
  theme_paper +
  theme(legend.position = "top")
save_pdf(p_vol, file.path(OUT, "02_composition_volcano.pdf"),
         w = 8, h = 6.5)

cat("\n[02] 完成. 显著 ct (padj<0.05):\n")
print(stats %>% dplyr::filter(padj < 0.05) %>%
      dplyr::arrange(padj) %>%
      dplyr::select(celltype, log2FC, p_wilcox, padj, cor_r, cor_p))
