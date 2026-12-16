# ============================================================
# make_F6_integration.R
#   Figure 6 (整合 + 扩展) 各 panel 单独生成
#
#   Figure 6 故事:
#   "CKD 免疫衰老不只是 Tn_CD8 — 记忆 T/B 系统、整个 lineage 池都受累"
#   "提供多种统计/方法的稳健性证据, 防御审稿"
#
#   设计原则 (与 F3/F4/F5 完全一致): 无标题, 统一字体颜色
#
#   输出 (~/brain/paper_figures/F6_integration/):
#     F6A_cartoon_placeholder.pdf       — 机制示意图占位 (BioRender 替换)
#     F6B_memoryT_multi_metric.pdf      — Central memory CD8 T 多 metric 散点
#     F6C_memoryB_multi_metric.pdf      — Memory B 细胞多 metric 散点
#     F6D_lineage_pool_aging.pdf        — T/B/myeloid/NK 池 aging score
#     F6E_heterogeneity_per_ct.pdf      — 异质性 LOW vs HIGH 对比
#     F6F_robustness_forest.pdf         — top 12 metric × ct 稳健性森林
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel); library(patchwork)
  library(RColorBrewer)
})

OUT  <- "~/brain/paper_figures/F6_integration"
RES  <- "~/brain/HIAC_output_singleR/results"
DOWN <- "~/brain/HIAC_downstream"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 全局美学 (与 F3/F4/F5 同) ----
COL_HIGH <- "#4DBBD5"
COL_LOW  <- "#E64B35"
PALETTE  <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(101)

F6_theme <- theme_classic(base_size = 11, base_family = "sans") +
  theme(
    plot.title       = element_blank(),
    plot.subtitle    = element_blank(),
    axis.title       = element_text(size = 11, color = "black"),
    axis.text        = element_text(size = 10, color = "black"),
    axis.line        = element_line(color = "black", linewidth = 0.4),
    axis.ticks       = element_line(color = "black", linewidth = 0.4),
    legend.title     = element_text(size = 10),
    legend.text      = element_text(size = 9),
    legend.key.size  = unit(0.4, "cm"),
    panel.grid       = element_blank(),
    plot.margin      = margin(8, 8, 8, 8),
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold", size = 10)
  )

# 通用散点 panel 函数 (与 F3 一致)
scatter_panel <- function(df, x_col, y_col, x_lab, y_lab) {
  d <- df[!is.na(df[[x_col]]) & !is.na(df[[y_col]]), ]
  if (nrow(d) < 4) return(ggplot() + theme_void())
  ct  <- suppressWarnings(cor.test(d[[x_col]], d[[y_col]], method = "pearson"))
  ann <- sprintf("r = %.2f, p = %.3f", unname(ct$estimate), ct$p.value)
  ggplot(d, aes(x = .data[[x_col]], y = .data[[y_col]])) +
    geom_smooth(method = "lm", se = TRUE,
                color = "grey30", fill = "grey85",
                linetype = "dashed", linewidth = 0.5) +
    geom_point(aes(fill = group), shape = 21, size = 3.5,
               color = "black", stroke = 0.5) +
    scale_fill_manual(values = c(HIGH = COL_HIGH, LOW = COL_LOW),
                      name = NULL, guide = "none") +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.5,
             label = ann, size = 3.2, color = "grey15",
             fontface = "italic") +
    labs(x = x_lab, y = y_lab) +
    F6_theme
}

# ============================================================
# Panel A: 机制 cartoon 占位
# ============================================================
cat("[F6] Panel A: cartoon placeholder\n")

pA <- ggplot() + theme_void() +
  annotate("rect", xmin = -1, xmax = 1, ymin = -1, ymax = 1,
           fill = "grey95", color = "grey60", linewidth = 0.5) +
  annotate("text", x = 0, y = 0.4,
           label = "Mechanism cartoon",
           size = 6, fontface = "bold", color = "grey40") +
  annotate("text", x = 0, y = 0.05,
           label = "(replace with BioRender illustration)",
           size = 4, color = "grey50") +
  annotate("text", x = 0, y = -0.3,
           label = "CKD → uremic stress → GCN2 → AP-1 →\nMHC-I/II ↓ → CD8 senescence",
           size = 3.5, color = "grey30", fontface = "italic") +
  xlim(-1.05, 1.05) + ylim(-1.05, 1.05) +
  coord_fixed()
ggsave(file.path(OUT, "F6A_cartoon_placeholder.pdf"),
       pA, width = 6, height = 5)

# ============================================================
# Panel B: Central memory CD8 T 多 metric 散点 (4 panel)
# ============================================================
cat("[F6] Panel B: CM CD8 multi-metric\n")

ms <- read.csv(file.path(DOWN, "07_multiclock/multi_signature_per_sample_ct.csv"))
mey <- read.csv(file.path(DOWN, "tier3_01_stochastic/stochastic_age_per_sample_ct.csv"))

target_ct_B <- "Central memory CD8 T cells"
d_msB  <- subset(ms, celltype == target_ct_B)
d_meyB <- subset(mey, celltype == target_ct_B)

p_B1 <- scatter_panel(d_msB, "mGFR", "Hallmark_Senescence_score",
                      "mGFR", "Hallmark Senescence")
p_B2 <- scatter_panel(d_meyB, "mGFR", "mean_stoch_age",
                      "mGFR", "Meyer stochastic age")
p_B3 <- scatter_panel(d_msB, "mGFR", "Tarkhov_RNA_score",
                      "mGFR", "Tarkhov RNA clock")
p_B4 <- scatter_panel(d_msB, "mGFR", "GenAge_Core_score",
                      "mGFR", "GenAge Core")

pB <- (p_B1 | p_B2) / (p_B3 | p_B4)
ggsave(file.path(OUT, "F6B_memoryT_multi_metric.pdf"),
       pB, width = 9, height = 7)

# ============================================================
# Panel C: Memory B 细胞多 metric (单一 ct, Non-switched memory B)
# ============================================================
cat("[F6] Panel C: Memory B multi-metric\n")

target_ct_C <- "Non-switched memory B cells"
d_msC  <- subset(ms, celltype == target_ct_C)
d_meyC <- subset(mey, celltype == target_ct_C)

p_C1 <- scatter_panel(d_msC, "mGFR", "Hallmark_Senescence_score",
                      "mGFR", "Hallmark Senescence")
p_C2 <- scatter_panel(d_meyC, "mGFR", "mean_stoch_age",
                      "mGFR", "Meyer stochastic age")
p_C3 <- scatter_panel(d_msC, "mGFR", "Tarkhov_RNA_score",
                      "mGFR", "Tarkhov RNA clock")
p_C4 <- scatter_panel(d_msC, "mGFR", "SenMayo_score",
                      "mGFR", "SenMayo")

pC <- (p_C1 | p_C2) / (p_C3 | p_C4)
ggsave(file.path(OUT, "F6C_memoryB_multi_metric.pdf"),
       pC, width = 9, height = 7)

# ============================================================
# Panel D: Lineage 池 aging score 对比 (T vs B vs myeloid vs NK)
# ============================================================
cat("[F6] Panel D: lineage pool comparison\n")

# 定义 lineage
lineage_map <- list(
  T_cells = c("Naive CD4 T cells","Naive CD8 T cells",
              "Th1 cells","Th2 cells","Th17 cells","Th1/Th17 cells",
              "T regulatory cells","Follicular helper T cells",
              "Central memory CD8 T cells","Effector memory CD8 T cells",
              "Terminal effector CD4 T cells","Terminal effector CD8 T cells",
              "Vd2 gd T cells","Non-Vd2 gd T cells","MAIT cells"),
  B_cells = c("Naive B cells","Non-switched memory B cells",
              "Switched memory B cells","Exhausted B cells","Plasmablasts"),
  Myeloid = c("Classical monocytes","Non classical monocytes",
              "Intermediate monocytes","Myeloid dendritic cells",
              "Plasmacytoid dendritic cells"),
  NK_cells = c("Natural killer cells")
)

# 取 Hallmark Senescence 作为代表性 metric
agg_pool <- ms %>%
  dplyr::filter(!is.na(Hallmark_Senescence_score)) %>%
  dplyr::mutate(lineage = case_when(
    celltype %in% lineage_map$T_cells  ~ "T cells",
    celltype %in% lineage_map$B_cells  ~ "B cells",
    celltype %in% lineage_map$Myeloid  ~ "Myeloid",
    celltype %in% lineage_map$NK_cells ~ "NK cells",
    TRUE ~ NA_character_
  )) %>%
  dplyr::filter(!is.na(lineage)) %>%
  dplyr::group_by(sample, group, mGFR, lineage) %>%
  dplyr::summarise(pool_score = weighted.mean(Hallmark_Senescence_score,
                                               n_cells, na.rm = TRUE),
                   .groups = "drop")

# 每 lineage 独立计算 cor with mGFR
ann_D <- agg_pool %>%
  dplyr::group_by(lineage) %>%
  dplyr::summarise(r = cor(mGFR, pool_score),
                   p = cor.test(mGFR, pool_score)$p.value,
                   .groups = "drop") %>%
  dplyr::mutate(label = sprintf("r = %.2f, p = %.3f", r, p))

agg_pool$lineage <- factor(agg_pool$lineage,
                            levels = c("T cells","B cells","Myeloid","NK cells"))
ann_D$lineage    <- factor(ann_D$lineage,
                            levels = c("T cells","B cells","Myeloid","NK cells"))

pD <- ggplot(agg_pool, aes(mGFR, pool_score)) +
  geom_smooth(method = "lm", se = TRUE,
              color = "grey30", fill = "grey85",
              linetype = "dashed", linewidth = 0.5) +
  geom_point(aes(fill = group), shape = 21, size = 3.5,
             color = "black", stroke = 0.5) +
  scale_fill_manual(values = c(HIGH = COL_HIGH, LOW = COL_LOW), guide = "none") +
  geom_text(data = ann_D, aes(label = label),
            x = -Inf, y = Inf, hjust = -0.08, vjust = 1.5,
            size = 3.2, color = "grey15", fontface = "italic",
            inherit.aes = FALSE) +
  facet_wrap(~ lineage, nrow = 1, scales = "free_y") +
  labs(x = "mGFR (mL/min/1.73m²)",
       y = "Pool-level Hallmark Senescence score") +
  F6_theme
ggsave(file.path(OUT, "F6D_lineage_pool_aging.pdf"),
       pD, width = 13, height = 4)

# ============================================================
# Panel E: 异质性 per ct (top 8 ct)
# ============================================================
cat("[F6] Panel E: heterogeneity\n")

het <- read.csv(file.path(DOWN,
        "tier3_03_heterogeneity/pairwise_distance_per_sample_ct.csv"),
        stringsAsFactors = FALSE)

het_test <- read.csv(file.path(DOWN,
        "tier3_03_heterogeneity/heterogeneity_test_pairwise_dist.csv"),
        stringsAsFactors = FALSE)
top_het_ct <- het_test %>%
  dplyr::arrange(p_wilcox) %>%
  head(8) %>%
  dplyr::pull(celltype)

het_focus <- subset(het, celltype %in% top_het_ct)
het_focus$celltype <- factor(het_focus$celltype, levels = top_het_ct)

ann_E <- het_test %>%
  dplyr::filter(celltype %in% top_het_ct) %>%
  dplyr::mutate(celltype = factor(celltype, levels = top_het_ct),
                label    = sprintf("p = %.3f", p_wilcox))

pE <- ggplot(het_focus, aes(group, mean_dist, fill = group)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.7,
              color = "black", linewidth = 0.3) +
  geom_jitter(width = 0.12, size = 1.5, color = "grey20") +
  scale_fill_manual(values = c(HIGH = COL_HIGH, LOW = COL_LOW),
                    name = NULL, guide = "none") +
  geom_text(data = ann_E, aes(label = label),
            x = 1.5, y = Inf, hjust = 0.5, vjust = 1.4,
            size = 3, color = "grey15", fontface = "italic",
            inherit.aes = FALSE) +
  facet_wrap(~ celltype, scales = "free_y", nrow = 2) +
  labs(x = NULL, y = "Mean pairwise distance (within sample)") +
  F6_theme
ggsave(file.path(OUT, "F6E_heterogeneity_per_ct.pdf"),
       pE, width = 12, height = 6)

# ============================================================
# Panel F: 稳健性 forest plot (跨方法一致性)
# ============================================================
cat("[F6] Panel F: robustness forest\n")

rb <- read.csv(file.path(DOWN, "tier3_04_robustness/robustness_summary.csv"),
               stringsAsFactors = FALSE)

# 简化 metric 名
rb <- rb %>%
  dplyr::mutate(metric_short = gsub(" Naive CD8 T cells", "", metric),
                metric_short = gsub("score: |_score: ", " ", metric_short),
                metric_short = trimws(metric_short))

rb_long <- rb %>%
  tidyr::pivot_longer(c(pearson_r, spearman_r, pcor_r),
                      names_to = "method", values_to = "r") %>%
  dplyr::mutate(method = factor(method,
                                levels = c("pearson_r","spearman_r","pcor_r"),
                                labels = c("Pearson",
                                           "Spearman",
                                           "Partial cor (age/sex/BMI)")))

rb_long$metric_short <- factor(rb_long$metric_short,
                                levels = unique(rb$metric_short)[order(rb$pearson_r)])

pF <- ggplot(rb_long, aes(x = r, y = metric_short)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_errorbarh(data = rb,
                 aes(y = factor(metric_short, levels = unique(rb$metric_short)[order(rb$pearson_r)]),
                     xmin = boot_95CI_lo, xmax = boot_95CI_hi),
                 color = "grey75", height = 0.15,
                 inherit.aes = FALSE) +
  geom_point(aes(color = method, shape = method), size = 3,
             position = position_dodge(width = 0.5)) +
  scale_color_manual(values = c(Pearson = "#0073C2",
                                 Spearman = "#EFC000",
                                 `Partial cor (age/sex/BMI)` = "#868686")) +
  scale_shape_manual(values = c(Pearson = 16, Spearman = 17,
                                 `Partial cor (age/sex/BMI)` = 15)) +
  scale_x_continuous(limits = c(-1, 1)) +
  labs(x = "Correlation with mGFR (95% CI from bootstrap)",
       y = NULL, color = NULL, shape = NULL) +
  F6_theme +
  theme(legend.position = "top",
        axis.text.y = element_text(size = 9))
ggsave(file.path(OUT, "F6F_robustness_forest.pdf"),
       pF, width = 10, height = 6)

# ============================================================
cat("\n========== F6 全部 panel 完成 ==========\n")
cat("输出: ", OUT, "\n", sep = "")
print(list.files(OUT))
cat("\n下一步组图建议 (A4 横版):\n")
cat("  ┌──────────────┬──────────────┐\n")
cat("  │  A. cartoon  │ B. CM CD8    │\n")
cat("  │  (BioRender) │  multi-metric│\n")
cat("  ├──────────────┼──────────────┤\n")
cat("  │ C. Memory B  │ D. lineage 池│\n")
cat("  │  multi-metric│              │\n")
cat("  ├──────────────┼──────────────┤\n")
cat("  │ E. heter.    │ F. robust.   │\n")
cat("  │              │  forest      │\n")
cat("  └──────────────┴──────────────┘\n")
