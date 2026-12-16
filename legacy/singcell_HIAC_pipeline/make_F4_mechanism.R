# ============================================================
# make_F4_mechanism.R
#   Figure 4 (分子机制) 各 panel 单独生成
#
#   Figure 4 故事: "Tn_CD8 衰老的分子机制 = 饥饿应激 + AP-1 + 抗原呈递崩塌"
#
#   设计原则 (与 F3 完全一致):
#     - 每个 PDF = 一个独立 panel, 无内部标题
#     - 全部统一字体: 11pt sans
#     - 颜色: HIGH=#4DBBD5, LOW=#E64B35, RdBu diverging palette
#     - theme_classic + 黑色 axis line + 无 panel grid
#
#   输出 (~/brain/paper_figures/F4_mechanism/):
#     F4A_pathway_UP_dotplot.pdf       — Tn_CD8 LOW 上调通路 (核糖体, GCN2)
#     F4B_pathway_DN_dotplot.pdf       — Tn_CD8 LOW 下调通路 (抗原呈递)
#     F4C_TF_activity_heatmap.pdf      — 26 重点 TF × 7 核心 ct
#     F4D_AP1_family_bar.pdf           — Tn_CD8 内 AP-1 家族 TF 活性
#     F4E_DEG_volcano_4ct.pdf          — 4 核心 ct DEG 火山图
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel); library(patchwork)
  library(pheatmap); library(RColorBrewer)
})

OUT  <- "~/brain/paper_figures/F4_mechanism"
RES  <- "~/brain/HIAC_output_singleR/results"
DOWN <- "~/brain/HIAC_downstream"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 全局美学
# ============================================================
COL_HIGH <- "#4DBBD5"
COL_LOW  <- "#E64B35"
PALETTE  <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(101)

F4_theme <- theme_classic(base_size = 11, base_family = "sans") +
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
    strip.text       = element_text(face = "bold", size = 11)
  )

# ============================================================
# Panel A: Tn_CD8 LOW 上调通路 dotplot (核糖体 / GCN2)
# ============================================================
cat("[F4] Panel A: Tn_CD8 UP pathways\n")

enrich <- read.csv(file.path(DOWN, "01_pathway/all_enrichment.csv"),
                   stringsAsFactors = FALSE)
up_tn8 <- subset(enrich,
                 celltype == "Naive CD8 T cells" &
                 direction == "UP_in_LOW") %>%
  dplyr::arrange(padj) %>%
  dplyr::group_by(db) %>%
  dplyr::slice_head(n = 4) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(short = substr(gsub("_", " ",
                              gsub("^GOBP_|^REACTOME_|^HALLMARK_|^KEGG_", "",
                                   gs_name)), 1, 50),
                logp = -log10(pmax(padj, 1e-300)))

pA <- ggplot(up_tn8, aes(x = logp, y = reorder(short, logp),
                          color = db, size = k)) +
  geom_segment(aes(x = 0, xend = logp, yend = short),
               color = "grey80", linewidth = 0.3) +
  geom_point() +
  scale_color_manual(values = c(KEGG = "#E64B35", GO_BP = "#3C5488",
                                 Hallmark = "#F39B7F", Reactome = "#4DBBD5"),
                     name = "Database") +
  scale_size_continuous(range = c(2, 8), name = "Genes overlap (k)") +
  labs(x = expression(-log[10] ~ "(adj " * italic(p) * ")"), y = NULL) +
  F4_theme +
  theme(legend.position = "right")
ggsave(file.path(OUT, "F4A_pathway_UP_dotplot.pdf"),
       pA, width = 9, height = 5.5)

# ============================================================
# Panel B: Tn_CD8 LOW 下调通路 dotplot (抗原呈递)
# ============================================================
cat("[F4] Panel B: Tn_CD8 DN pathways\n")

dn_tn8 <- subset(enrich,
                 celltype == "Naive CD8 T cells" &
                 direction == "DN_in_LOW") %>%
  dplyr::arrange(padj) %>%
  dplyr::group_by(db) %>%
  dplyr::slice_head(n = 4) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(short = substr(gsub("_", " ",
                              gsub("^GOBP_|^REACTOME_|^HALLMARK_|^KEGG_", "",
                                   gs_name)), 1, 50),
                logp = -log10(pmax(padj, 1e-300)))

pB <- ggplot(dn_tn8, aes(x = logp, y = reorder(short, logp),
                          color = db, size = k)) +
  geom_segment(aes(x = 0, xend = logp, yend = short),
               color = "grey80", linewidth = 0.3) +
  geom_point() +
  scale_color_manual(values = c(KEGG = "#E64B35", GO_BP = "#3C5488",
                                 Hallmark = "#F39B7F", Reactome = "#4DBBD5"),
                     name = "Database") +
  scale_size_continuous(range = c(2, 8), name = "Genes overlap (k)") +
  labs(x = expression(-log[10] ~ "(adj " * italic(p) * ")"), y = NULL) +
  F4_theme +
  theme(legend.position = "right")
ggsave(file.path(OUT, "F4B_pathway_DN_dotplot.pdf"),
       pB, width = 9, height = 5.5)

# ============================================================
# Panel C: TF activity heatmap (重点 TF × 核心 ct)
# ============================================================
cat("[F4] Panel C: TF activity heatmap\n")

tf <- read.csv(file.path(DOWN, "02_TF/TF_activity_per_celltype.csv"),
               stringsAsFactors = FALSE)
focus_tfs <- c(
  # AP-1 family
  "FOS","JUN","JUND","JUNB","FOSB",
  # naive / lineage TF
  "TCF7","LEF1","BACH2","FOXP1","FOXO1","FOXO3","RUNX1","RUNX3",
  # T cell lineage
  "TBX21","GATA3","RORC","FOXP3","EOMES",
  # 应激 / IFN
  "STAT1","STAT3","NFKB1","REL",
  # senescence
  "TP53","HMGB2"
)
focus_cts <- c("Naive CD8 T cells", "Naive CD4 T cells",
               "Th1 cells","Th2 cells","T regulatory cells",
               "Natural killer cells","Classical monocytes")

tf_focus <- tf[tf$source %in% focus_tfs & tf$celltype %in% focus_cts, ]

mat_tf <- tf_focus %>%
  dplyr::select(source, celltype, score) %>%
  tidyr::pivot_wider(names_from = celltype, values_from = score) %>%
  tibble::column_to_rownames("source") %>%
  as.matrix()

# 按 |score| 平均排序 (最有信号的 TF 在最上)
ord_row <- order(-rowMeans(abs(mat_tf), na.rm = TRUE))
mat_tf <- mat_tf[ord_row, , drop = FALSE]

# 限制到 top 18 个 TF
if (nrow(mat_tf) > 18) mat_tf <- mat_tf[1:18, , drop = FALSE]

# 显著性星号
p_mat_tf <- tf_focus %>%
  dplyr::select(source, celltype, p_value) %>%
  tidyr::pivot_wider(names_from = celltype, values_from = p_value) %>%
  tibble::column_to_rownames("source") %>%
  as.matrix()
p_mat_tf <- p_mat_tf[rownames(mat_tf), colnames(mat_tf), drop = FALSE]

stars <- function(p) ifelse(is.na(p), "",
                     ifelse(p < 0.001, "***",
                     ifelse(p < 0.01, "**",
                     ifelse(p < 0.05, "*", ""))))

display_tf <- matrix("", nrow = nrow(mat_tf), ncol = ncol(mat_tf),
                     dimnames = list(rownames(mat_tf), colnames(mat_tf)))
for (i in seq_len(nrow(mat_tf))) for (j in seq_len(ncol(mat_tf))) {
  if (!is.na(mat_tf[i, j]))
    display_tf[i, j] <- sprintf("%.1f%s", mat_tf[i, j], stars(p_mat_tf[i, j]))
}

mat_tf_clean <- mat_tf
mat_tf_clean[is.na(mat_tf_clean)] <- 0

# 决定颜色范围 (对称)
rng <- max(abs(mat_tf_clean), na.rm = TRUE)

pdf(file.path(OUT, "F4C_TF_activity_heatmap.pdf"),
    width = max(7, 0.7 * ncol(mat_tf) + 4),
    height = max(5, 0.32 * nrow(mat_tf) + 2))
pheatmap::pheatmap(
  mat_tf_clean,
  cluster_rows = TRUE, cluster_cols = FALSE,
  color = PALETTE,
  breaks = seq(-rng, rng, length.out = length(PALETTE) + 1),
  display_numbers = display_tf,
  fontsize_number = 8, number_color = "black",
  main = "",                                 # ⭐ 删 title
  fontsize_row = 11, fontsize_col = 10,
  border_color = "white",
  cellwidth = 60, cellheight = 22,
  na_col = "grey92",
  treeheight_row = 20,
  angle_col = 45)
dev.off()

# ============================================================
# Panel D: Tn_CD8 内 AP-1 family TF activity bar
# ============================================================
cat("[F4] Panel D: AP-1 family bar in Tn_CD8\n")

ap1_genes <- c("FOS","JUN","JUNB","JUND","FOSB","ATF3","BATF","NFE2L2")
ap1_tn8 <- tf %>%
  dplyr::filter(source %in% ap1_genes,
                celltype == "Naive CD8 T cells") %>%
  dplyr::mutate(direction = ifelse(score > 0, "UP in LOW", "DN in LOW"),
                signif = ifelse(p_value < 0.05, "p < 0.05", "ns"))
ap1_tn8 <- ap1_tn8[order(ap1_tn8$score), ]
ap1_tn8$source <- factor(ap1_tn8$source, levels = ap1_tn8$source)

pD <- ggplot(ap1_tn8, aes(x = source, y = score, fill = direction)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.3) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", score),
                y = score + ifelse(score >= 0, 0.2, -0.2)),
            size = 3.2, color = "grey20",
            hjust = ifelse(ap1_tn8$score >= 0, 0, 1)) +
  scale_fill_manual(values = c(`UP in LOW` = COL_LOW,
                                `DN in LOW` = COL_HIGH),
                    name = NULL) +
  coord_flip() +
  labs(x = NULL, y = "TF activity score (decoupleR ULM)") +
  F4_theme +
  theme(legend.position = "top")
ggsave(file.path(OUT, "F4D_AP1_family_bar.pdf"),
       pD, width = 6.5, height = 4.5)

# ============================================================
# Panel E: 4 核心 ct DEG volcano (合成一张)
# ============================================================
cat("[F4] Panel E: DEG volcano (4 ct)\n")

deg <- read.csv(file.path(RES, "05_DEG_mGFR_low_vs_high_all.csv"),
                stringsAsFactors = FALSE)

focus_volcano_cts <- c("Naive CD8 T cells", "Naive CD4 T cells",
                       "Natural killer cells", "Classical monocytes")

volcano_one <- function(ct) {
  d <- subset(deg, celltype == ct)
  if (nrow(d) == 0) return(ggplot() + theme_void())
  d$logp <- -log10(pmax(d$p_val_adj, 1e-300))
  d$cls <- ifelse(d$is_sig & d$avg_log2FC > 0, "UP in LOW",
            ifelse(d$is_sig & d$avg_log2FC < 0, "DN in LOW", "ns"))
  # top labels
  top <- d %>% dplyr::filter(is_sig) %>%
    dplyr::arrange(p_val_adj) %>% head(8)
  ggplot(d, aes(avg_log2FC, logp, color = cls)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               color = "grey70", linewidth = 0.3) +
    geom_vline(xintercept = c(-0.05, 0.05), linetype = "dashed",
               color = "grey80", linewidth = 0.3) +
    geom_point(size = 0.6, alpha = 0.7) +
    ggrepel::geom_text_repel(data = top, aes(label = gene),
                             size = 2.6, max.overlaps = 30,
                             box.padding = 0.3, color = "grey20") +
    scale_color_manual(values = c(`UP in LOW` = COL_LOW,
                                   `DN in LOW` = COL_HIGH,
                                   ns = "grey80"),
                       name = NULL) +
    labs(title = ct,
         x = expression(log[2] ~ "FC (LOW − HIGH)"),
         y = expression(-log[10] ~ "(adj " * italic(p) * ")")) +
    F4_theme +
    theme(plot.title = element_text(face = "bold", size = 11,
                                     hjust = 0.5,
                                     margin = margin(b = 4)),
          legend.position = "right")
}

vol_plots <- lapply(focus_volcano_cts, volcano_one)
pE <- patchwork::wrap_plots(vol_plots, nrow = 2)
ggsave(file.path(OUT, "F4E_DEG_volcano_4ct.pdf"),
       pE, width = 12, height = 8)

# ============================================================
cat("\n========== F4 全部 panel 完成 ==========\n")
cat("输出: ", OUT, "\n", sep = "")
print(list.files(OUT))
cat("\n下一步组图:\n")
cat("  AI 里布局建议:\n")
cat("    ┌──────────────┬──────────────┐\n")
cat("    │   A. UP path │  B. DN path  │\n")
cat("    ├──────────────┴──────────────┤\n")
cat("    │           C. TF heatmap     │\n")
cat("    ├──────────────┬──────────────┤\n")
cat("    │  D. AP-1 bar │  E. Volcano  │\n")
cat("    └──────────────┴──────────────┘\n")
