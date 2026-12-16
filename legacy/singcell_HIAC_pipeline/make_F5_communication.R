# ============================================================
# make_F5_communication.R
#   Figure 5 (CellChat 通讯失能) 各 panel 单独生成
#
#   Figure 5 故事:
#   "CKD LOW 组 PBMC 通讯网络系统性衰退, 抗原呈递信号崩塌"
#
#   设计原则 (与 F3/F4 一致): 无标题, 统一字体颜色
#
#   输出 (~/brain/paper_figures/F5_communication/):
#     F5A_total_strength_bar.pdf       — HIGH vs LOW 总通讯权重 + 通讯数
#     F5B_diff_weight_heatmap.pdf      — 28 ct × 28 ct 通讯差异 (LOW − HIGH)
#     F5C_MHC-I_network.pdf            — MHC-I 通讯网络 (HIGH vs LOW)
#     F5D_MHC-II_network.pdf           — MHC-II 通讯网络
#     F5E_top_decreased_LR_bar.pdf     — Top 20 mono/DC → T 减弱的 LR
#     F5F_sender_receiver_change.pdf   — Tn_CD8 sender/receiver 角色变化
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel); library(patchwork)
  library(pheatmap); library(RColorBrewer)
})

OUT  <- "~/brain/paper_figures/F5_communication"
DOWN <- "~/brain/HIAC_downstream"
CC   <- file.path(DOWN, "04_cellchat")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 全局美学 ----
COL_HIGH <- "#4DBBD5"
COL_LOW  <- "#E64B35"
PALETTE  <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(101)

F5_theme <- theme_classic(base_size = 11, base_family = "sans") +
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
    plot.margin      = margin(8, 8, 8, 8)
  )

# ============================================================
# Panel A: 总通讯强度 + 通讯数 对比
# ============================================================
cat("[F5] Panel A: total communication strength\n")

lr <- read.csv(file.path(CC, "communication_LR_per_group.csv"),
               stringsAsFactors = FALSE)

stat_df <- lr %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(total_weight   = sum(prob, na.rm = TRUE),
                   n_interactions = dplyr::n(),
                   .groups = "drop")

# 长格式: 一行一个 metric
stat_long <- stat_df %>%
  tidyr::pivot_longer(c(total_weight, n_interactions),
                      names_to = "metric", values_to = "value") %>%
  dplyr::mutate(metric = factor(metric,
                                levels = c("total_weight", "n_interactions"),
                                labels = c("Total weight",
                                           "Number of interactions")))

pA <- ggplot(stat_long, aes(group, value, fill = group)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.4) +
  geom_text(aes(label = ifelse(metric == "Total weight",
                                sprintf("%.1f", value),
                                format(value, big.mark = ","))),
            vjust = -0.5, size = 3.6, fontface = "bold", color = "grey15") +
  scale_fill_manual(values = c(HIGH = COL_HIGH, LOW = COL_LOW),
                    guide = "none") +
  facet_wrap(~ metric, scales = "free_y", nrow = 1) +
  labs(x = NULL, y = NULL) +
  F5_theme +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 11),
        panel.spacing = unit(1, "cm")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18)))
ggsave(file.path(OUT, "F5A_total_strength_bar.pdf"),
       pA, width = 7, height = 4.2)

# ============================================================
# Panel B: 28 × 28 通讯差异热图 (LOW − HIGH)
# ============================================================
cat("[F5] Panel B: diff_weight heatmap\n")

dw <- read.csv(file.path(CC, "diff_weight_LOW_minus_HIGH.csv"),
               row.names = 1, check.names = FALSE)
dw_mat <- as.matrix(dw)

rng <- max(abs(dw_mat), na.rm = TRUE)

pdf(file.path(OUT, "F5B_diff_weight_heatmap.pdf"),
    width = max(11, 0.32 * ncol(dw_mat) + 4),
    height = max(9, 0.30 * nrow(dw_mat) + 3))
pheatmap::pheatmap(
  dw_mat,
  cluster_rows = TRUE, cluster_cols = TRUE,
  color = PALETTE,
  breaks = seq(-rng, rng, length.out = length(PALETTE) + 1),
  main = "",                                      # ⭐ 删 title
  fontsize_row = 9, fontsize_col = 9,
  border_color = NA,
  na_col = "grey92",
  treeheight_row = 25, treeheight_col = 25,
  display_numbers = matrix(ifelse(abs(dw_mat) > 0.04,
                                   sprintf("%.2f", dw_mat), ""),
                            nrow = nrow(dw_mat)),
  fontsize_number = 5, number_color = "black")
dev.off()

# ============================================================
# Panel C/D: MHC-I 与 MHC-II 网络 (用现有 PDF, 但要去标题)
# 由于 CellChat netVisual_aggregate 难以无标题输出,
# 改用 ligand-receptor 层面的 sender → receiver 矩阵, 重画
# ============================================================
cat("[F5] Panel C: MHC-I network as bipartite plot\n")

# 提取 MHC-I 和 MHC-II 通路 LR
plot_pathway_lr <- function(lr_df, pname, out_pdf) {
  d <- lr_df[lr_df$pathway_name == pname, ]
  if (nrow(d) == 0) {
    cat("  [warn] pathway", pname, "无数据, 跳过\n")
    return()
  }

  # 聚合到 source × target 层面 (汇总同 pathway 内多 LR)
  agg <- d %>%
    dplyr::group_by(source, target, group) %>%
    dplyr::summarise(prob_sum = sum(prob, na.rm = TRUE),
                     n_lr = dplyr::n(), .groups = "drop")

  # 关注 myeloid → T 信号
  myeloid <- c("Classical monocytes","Non classical monocytes",
               "Intermediate monocytes","Myeloid dendritic cells",
               "Plasmacytoid dendritic cells")
  Tcells  <- c("Naive CD8 T cells","Naive CD4 T cells","Th1 cells","Th2 cells",
               "Th17 cells","T regulatory cells","Central memory CD8 T cells",
               "Effector memory CD8 T cells","Terminal effector CD8 T cells",
               "Terminal effector CD4 T cells")

  agg_focus <- subset(agg, source %in% myeloid & target %in% Tcells)
  if (nrow(agg_focus) == 0) return()

  # 转 wide: target × source × group
  agg_focus$source <- factor(agg_focus$source, levels = rev(myeloid))
  agg_focus$target <- factor(agg_focus$target, levels = Tcells)

  p <- ggplot(agg_focus, aes(target, source, size = prob_sum, color = prob_sum)) +
    geom_point() +
    facet_wrap(~ group, ncol = 1) +
    scale_color_gradientn(colors = c("white", COL_LOW),
                          name = "Σ prob") +
    scale_size_continuous(range = c(0.5, 8), name = "Σ prob") +
    guides(color = guide_legend(), size = guide_legend()) +
    labs(x = NULL, y = NULL) +
    F5_theme +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = 11),
          legend.position = "right")

  ggsave(out_pdf, p, width = 11, height = 6)
}

plot_pathway_lr(lr, "MHC-I", file.path(OUT, "F5C_MHC-I_network.pdf"))
plot_pathway_lr(lr, "MHC-II", file.path(OUT, "F5D_MHC-II_network.pdf"))

# ============================================================
# Panel E: Top 20 mono/DC → T 减弱的 LR
# ============================================================
cat("[F5] Panel E: top decreased LR\n")

mono_lr <- read.csv(file.path(CC, "mono_DC_to_T_LR_delta.csv"),
                    stringsAsFactors = FALSE)
top20 <- mono_lr %>%
  dplyr::arrange(delta) %>%
  head(20) %>%
  dplyr::mutate(label = paste0(source, " → ", target, " | ",
                                interaction_name)) %>%
  dplyr::mutate(label = factor(label, levels = label))

pE <- ggplot(top20, aes(x = delta, y = label, fill = pathway_name)) +
  geom_col(color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.3f", delta)),
            hjust = 1.1, size = 2.8, color = "grey20") +
  scale_fill_brewer(palette = "Set2", name = "Pathway") +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.05))) +
  labs(x = "Δ probability (LOW − HIGH)", y = NULL) +
  F5_theme +
  theme(legend.position = "right",
        axis.text.y = element_text(size = 7))
ggsave(file.path(OUT, "F5E_top_decreased_LR_bar.pdf"),
       pE, width = 11, height = 6.5)

# ============================================================
# Panel F: 关注 mono/DC → Tn_CD8 的总通讯强度对比 (条形图)
# ============================================================
cat("[F5] Panel F: mono/DC -> Tn_CD8 strength\n")

myeloid_to_tn8 <- subset(lr,
  source %in% c("Classical monocytes","Non classical monocytes",
                "Intermediate monocytes","Myeloid dendritic cells",
                "Plasmacytoid dendritic cells") &
  target == "Naive CD8 T cells")

agg_F <- myeloid_to_tn8 %>%
  dplyr::group_by(source, group, pathway_name) %>%
  dplyr::summarise(prob_sum = sum(prob, na.rm = TRUE), .groups = "drop") %>%
  dplyr::group_by(source, group) %>%
  dplyr::slice_max(prob_sum, n = 4) %>%   # 每 (source × group) 取 top 4 pathway
  dplyr::ungroup()

pF <- ggplot(agg_F, aes(source, prob_sum, fill = group)) +
  geom_col(position = position_dodge(width = 0.8),
           width = 0.7, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = c(HIGH = COL_HIGH, LOW = COL_LOW)) +
  facet_wrap(~ pathway_name, scales = "free_y", nrow = 2) +
  labs(x = NULL, y = "Communication probability (sum)",
       fill = "Group") +
  F5_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 10),
        legend.position = "top")
ggsave(file.path(OUT, "F5F_myeloid_to_TnCD8_pathways.pdf"),
       pF, width = 12, height = 7)

# ============================================================
cat("\n========== F5 全部 panel 完成 ==========\n")
cat("输出: ", OUT, "\n", sep = "")
print(list.files(OUT))
cat("\n下一步组图建议:\n")
cat("  ┌──────────────┬──────────────┐\n")
cat("  │   A. 总强度  │   B. diff热图│\n")
cat("  ├──────────────┴──────────────┤\n")
cat("  │           C. MHC-I           │\n")
cat("  │           D. MHC-II          │\n")
cat("  ├──────────────┬──────────────┤\n")
cat("  │   E. top LR  │  F. → Tn_CD8 │\n")
cat("  └──────────────┴──────────────┘\n")
