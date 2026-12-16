# ============================================================
# make_scImmuAging_figure.R
#   scImmuAging (Sun 2025 Nat Aging) 独立 figure
#
#   故事:
#     "用别人发表的预训练 LASSO 模型做盲测,
#      CKD-LOW 组 PBMC 五大 lineage Tx_age 系统性偏老"
#
#   输出 (~/brain/paper_figures/scImmuAging/):
#     scImmuAging_A_box.pdf            - HIGH vs LOW Tx_age 箱图 × 5 lineage
#     scImmuAging_B_scatter.pdf        - mGFR vs Tx_age 散点 × 5 lineage
#     scImmuAging_C_heatmap.pdf        - 12 sample × 5 lineage 热图
#     scImmuAging_D_delta.pdf          - 每 lineage 的 Δ(LOW-HIGH) + cor 条形图
#     scImmuAging_combined.pdf         - 4 panel patchwork 组图
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel); library(patchwork)
  library(pheatmap); library(RColorBrewer)
})

OUT <- "~/brain/paper_figures/scImmuAging"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

COL_HIGH <- "#4DBBD5"
COL_LOW  <- "#E64B35"

theme_sci <- theme_classic(base_size = 11, base_family = "sans") +
  theme(
    plot.title    = element_blank(),
    plot.subtitle = element_blank(),
    axis.title    = element_text(size = 11, color = "black"),
    axis.text     = element_text(size = 10, color = "black"),
    axis.line     = element_line(color = "black", linewidth = 0.4),
    axis.ticks    = element_line(color = "black", linewidth = 0.4),
    legend.title  = element_text(size = 10),
    legend.text   = element_text(size = 9),
    legend.key.size = unit(0.4, "cm"),
    panel.grid    = element_blank(),
    plot.margin   = margin(8, 8, 8, 8),
    strip.background = element_blank(),
    strip.text    = element_text(face = "bold", size = 11)
  )

# ============================================================
# Step 1: 自动找 scImmuAging 输出文件
# ============================================================
cat("[1/5] 搜索 scImmuAging 输出\n")

all_csv <- list.files("~/brain", pattern="\\.csv$", recursive=TRUE,
                      full.names=TRUE, ignore.case=TRUE)
cands <- all_csv[grepl("scimmu", all_csv, ignore.case=TRUE)]
cat("  候选文件:\n")
for (f in cands) cat("    ", f, "\n", sep="")

if (length(cands) == 0)
  stop("没找到 scImmuAging CSV. 先跑 run_scImmuAging.R")

# 优先 per-sample (含 lineage 列)
psamp <- cands[grepl("per[_-]?sample\\.csv$", cands, ignore.case=TRUE) &
               !grepl("per[_-]?ct|per[_-]?cell", cands, ignore.case=TRUE)]
if (length(psamp) == 0) psamp <- cands[grepl("per[_-]?sample", cands)]
if (length(psamp) == 0) psamp <- cands[1]

f <- psamp[1]
cat("  使用: ", f, "\n", sep="")
sci <- read.csv(f, stringsAsFactors = FALSE)
cat("  列名: ", paste(names(sci), collapse=", "), "\n", sep="")
cat("  行数: ", nrow(sci), "\n", sep="")

# ============================================================
# Step 2: 列名标准化
# ============================================================
pick <- function(df, want) {
  for (w in want) {
    hit <- grep(paste0("^", w, "$"), names(df), value=TRUE, ignore.case=TRUE)
    if (length(hit)) return(hit[1])
    hit <- grep(w, names(df), value=TRUE, ignore.case=TRUE)
    if (length(hit)) return(hit[1])
  }
  NA_character_
}
s_col   <- pick(sci, c("sample","Sample","orig.ident"))
lin_col <- pick(sci, c("lineage","Lineage","celltype","cell_type"))
age_col <- pick(sci, c("Tx_age","predicted_age","scImmuAging","sciAge"))
g_col   <- pick(sci, c("group","Group"))
m_col   <- pick(sci, c("mGFR"))

stopifnot(!is.na(s_col), !is.na(lin_col), !is.na(age_col))

df <- sci %>%
  dplyr::select(sample = dplyr::all_of(s_col),
                lineage = dplyr::all_of(lin_col),
                Tx_age = dplyr::all_of(age_col),
                group  = if (!is.na(g_col)) dplyr::all_of(g_col) else NULL,
                mGFR   = if (!is.na(m_col)) dplyr::all_of(m_col) else NULL)

# 如果 group / mGFR 缺, 从其他 CSV 补 (12 sample 的固定 meta)
if (!"group" %in% names(df) || !"mGFR" %in% names(df)) {
  cat("  [info] group/mGFR 缺失, 从 03_senescence 补\n")
  sen <- read.csv("~/brain/HIAC_downstream/03_senescence/senescence_score_per_sample_ct.csv",
                  stringsAsFactors = FALSE)
  meta <- sen %>% dplyr::select(sample, group, mGFR) %>% dplyr::distinct()
  df <- df %>% dplyr::left_join(meta, by = "sample")
}

# 顺序: 5 lineage 按生物学惯例排
LIN_ORDER <- c("CD8","CD4","Monocytes","NK","B")
have <- intersect(LIN_ORDER, unique(df$lineage))
extra <- setdiff(unique(df$lineage), LIN_ORDER)
df$lineage <- factor(df$lineage, levels = c(have, extra))

cat("  lineage: ", paste(levels(df$lineage), collapse=", "), "\n", sep="")
cat("  group:   ", paste(unique(df$group), collapse=", "), "\n", sep="")

# ============================================================
# Step 3: Panel A — boxplot HIGH vs LOW per lineage
# ============================================================
cat("[2/5] Panel A boxplot\n")

# 计算每 lineage 的 wilcox p
stats_A <- df %>%
  dplyr::group_by(lineage) %>%
  dplyr::summarise(
    p = tryCatch(wilcox.test(Tx_age ~ group)$p.value,
                  error = function(e) NA),
    delta = mean(Tx_age[group == "LOW"], na.rm=TRUE) -
            mean(Tx_age[group == "HIGH"], na.rm=TRUE),
    ymax = max(Tx_age, na.rm = TRUE),
    .groups = "drop") %>%
  dplyr::mutate(label = sprintf("Δ=%+.1f y\np=%.3f", delta, p))

pA <- ggplot(df, aes(group, Tx_age, fill = group)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, color = "black",
               linewidth = 0.4, alpha = 0.85) +
  geom_jitter(width = 0.15, size = 1.8, shape = 21,
              color = "black", stroke = 0.3, fill = "white") +
  scale_fill_manual(values = c(HIGH = COL_HIGH, LOW = COL_LOW),
                    guide = "none") +
  facet_wrap(~ lineage, nrow = 1, scales = "free_y") +
  geom_text(data = stats_A, aes(x = 1.5, y = ymax * 1.05, label = label),
            inherit.aes = FALSE, size = 3.0, lineheight = 0.9,
            fontface = "bold", color = "grey15") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  labs(x = NULL, y = "Predicted Tx_age (years)") +
  theme_sci

ggsave(file.path(OUT, "scImmuAging_A_box.pdf"),
       pA, width = 11, height = 4)

# ============================================================
# Step 4: Panel B — mGFR vs Tx_age scatter per lineage
# ============================================================
cat("[3/5] Panel B scatter\n")

stats_B <- df %>%
  dplyr::group_by(lineage) %>%
  dplyr::summarise(
    r = suppressWarnings(cor(mGFR, Tx_age, use="pairwise.complete.obs")),
    p = tryCatch(cor.test(mGFR, Tx_age)$p.value,
                  error = function(e) NA),
    .groups = "drop") %>%
  dplyr::mutate(label = sprintf("r=%.2f, p=%.3f", r, p))

pB <- ggplot(df, aes(mGFR, Tx_age)) +
  geom_smooth(method = "lm", se = TRUE, color = "grey25",
              fill = "grey85", linewidth = 0.5, formula = y ~ x) +
  geom_point(aes(fill = group), shape = 21, size = 3.2,
             color = "black", stroke = 0.4) +
  scale_fill_manual(values = c(HIGH = COL_HIGH, LOW = COL_LOW),
                    name = "mGFR group") +
  facet_wrap(~ lineage, scales = "free_y", nrow = 1) +
  geom_text(data = stats_B,
            aes(x = -Inf, y = Inf, label = label),
            hjust = -0.05, vjust = 1.4, size = 3.2,
            fontface = "bold", color = "grey15",
            inherit.aes = FALSE) +
  labs(x = expression(mGFR~(mL%.%min^{-1}%.%1.73~m^{-2})),
       y = "Predicted Tx_age (years)") +
  theme_sci +
  theme(legend.position = "top",
        panel.spacing = unit(0.6, "cm"))

ggsave(file.path(OUT, "scImmuAging_B_scatter.pdf"),
       pB, width = 12, height = 4)

# ============================================================
# Step 5: Panel C — sample × lineage heatmap
# ============================================================
cat("[4/5] Panel C heatmap\n")

mat <- df %>%
  dplyr::select(sample, lineage, Tx_age) %>%
  tidyr::pivot_wider(names_from = lineage, values_from = Tx_age) %>%
  tibble::column_to_rownames("sample") %>%
  as.matrix()

# 行排序: HIGH/LOW 块内按 mGFR
samp_meta <- df %>%
  dplyr::select(sample, group, mGFR) %>%
  dplyr::distinct() %>%
  dplyr::arrange(group, dplyr::desc(mGFR))
mat <- mat[samp_meta$sample, , drop = FALSE]

ann_row <- data.frame(
  group = samp_meta$group,
  mGFR  = samp_meta$mGFR,
  row.names = samp_meta$sample)

ann_colors <- list(
  group = c(HIGH = COL_HIGH, LOW = COL_LOW),
  mGFR  = colorRampPalette(c("#FEE5D9","#A50F15"))(20))

pdf(file.path(OUT, "scImmuAging_C_heatmap.pdf"),
    width = 5.5, height = 5.5)
pheatmap::pheatmap(
  mat,
  cluster_rows = FALSE, cluster_cols = TRUE,
  scale = "none",
  color = colorRampPalette(c("#2166AC","white","#B2182B"))(101),
  annotation_row = ann_row,
  annotation_colors = ann_colors,
  display_numbers = matrix(sprintf("%.0f", mat), nrow = nrow(mat)),
  fontsize_number = 7, number_color = "grey20",
  border_color = "white",
  fontsize_row = 9, fontsize_col = 10,
  treeheight_col = 18,
  main = "")
dev.off()

# ============================================================
# Step 6: Panel D — Δ + r 双轴条形图
# ============================================================
cat("[5/5] Panel D delta + cor bar\n")

stats_D <- stats_A %>%
  dplyr::select(lineage, delta, p_box = p) %>%
  dplyr::left_join(
    stats_B %>% dplyr::select(lineage, r, p_cor = p),
    by = "lineage")

# 长格式: 两个 metric (delta, r)
plot_D <- stats_D %>%
  dplyr::select(lineage, delta, r) %>%
  tidyr::pivot_longer(-lineage, names_to = "metric", values_to = "value") %>%
  dplyr::mutate(metric = factor(metric,
                                levels = c("delta","r"),
                                labels = c("Δ Tx_age (LOW − HIGH, y)",
                                           "Pearson r (mGFR vs Tx_age)")))

pD <- ggplot(plot_D, aes(lineage, value, fill = lineage)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.4) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%+.2f", value),
                vjust = ifelse(value >= 0, -0.4, 1.3)),
            size = 3.2, fontface = "bold", color = "grey15") +
  scale_fill_brewer(palette = "Set2", guide = "none") +
  facet_wrap(~ metric, scales = "free_y", nrow = 1) +
  scale_y_continuous(expand = expansion(mult = c(0.18, 0.18))) +
  labs(x = NULL, y = NULL) +
  theme_sci +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(file.path(OUT, "scImmuAging_D_delta.pdf"),
       pD, width = 9, height = 4)

# ============================================================
# Combined 4-panel figure
# ============================================================
cat("[combined] patchwork 4-panel\n")

combo <- (pA / pB / pD) + plot_layout(heights = c(1, 1, 1))
ggsave(file.path(OUT, "scImmuAging_combined.pdf"),
       combo, width = 12, height = 12)

# ============================================================
# 保存统计表
# ============================================================
write.csv(stats_D %>% dplyr::mutate(across(where(is.numeric), \(x) round(x, 4))),
          file.path(OUT, "scImmuAging_stats.csv"),
          row.names = FALSE)

cat("\n========== scImmuAging figure 完成 ==========\n")
cat("输出: ", OUT, "\n", sep="")
print(list.files(OUT))

cat("\n关键统计:\n")
print(stats_D)
