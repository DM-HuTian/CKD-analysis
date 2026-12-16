# ============================================================
# integrate_scImmuAging_to_F2.R  (v2 - 适配实际文件路径)
#
#   把 scImmuAging (Sun 2025 Nat Aging) Tx_age 作为第 6 个
#   independent aging metric 整合进 Figure 2.
#
#   数据来源 (per-sample × ct 长格式):
#     07_multiclock/multi_signature_per_sample_ct.csv
#     tier3_01_stochastic/stochastic_age_per_sample_ct.csv
#     03_senescence/senescence_score_per_sample_ct.csv
#     scImmuAging/scImmuAging_per_sample_per_ct.csv  (新)
#
#   输出 (~/brain/paper_figures/F2_multiclock/):
#     F2A_v2_6metrics_scatter.pdf   — 6-panel mGFR vs clock 散点
#     F2C_v2_6metrics_heatmap.pdf   — 6 metrics × 28 ct heatmap
#     multiclock_master_per_sample_ct.csv     (合并长表)
#     multiclock_master_per_sample.csv        (聚合到 sample)
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(patchwork)
  library(pheatmap); library(RColorBrewer)
})

DOWN <- "~/brain/HIAC_downstream"
OUT  <- "~/brain/paper_figures/F2_multiclock"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

COL_HIGH <- "#4DBBD5"
COL_LOW  <- "#E64B35"

F2_theme <- theme_classic(base_size = 11, base_family = "sans") +
  theme(
    plot.title = element_blank(), plot.subtitle = element_blank(),
    axis.title = element_text(size = 11, color = "black"),
    axis.text  = element_text(size = 10, color = "black"),
    axis.line  = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(color = "black", linewidth = 0.4),
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    legend.key.size = unit(0.4, "cm"),
    panel.grid = element_blank(),
    plot.margin = margin(8, 8, 8, 8),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11)
  )

# ============================================================
# 工具: 自动猜列名
# ============================================================
pick_col <- function(df, want) {
  for (w in want) {
    hit <- grep(paste0("^", w, "$"), names(df),
                value = TRUE, ignore.case = TRUE)
    if (length(hit)) return(hit[1])
    hit <- grep(w, names(df), value = TRUE, ignore.case = TRUE)
    if (length(hit)) return(hit[1])
  }
  NA_character_
}
std_long <- function(df, sample_cands, ct_cands, val_cands, label) {
  s_col  <- pick_col(df, sample_cands)
  ct_col <- pick_col(df, ct_cands)
  v_col  <- pick_col(df, val_cands)
  if (any(is.na(c(s_col, ct_col, v_col)))) {
    cat("  [skip ", label, "] 缺列  sample/ct/value: ",
        s_col, "/", ct_col, "/", v_col, "\n", sep="")
    cat("    可见列: ", paste(names(df), collapse=", "), "\n", sep="")
    return(NULL)
  }
  out <- df %>%
    dplyr::select(sample = dplyr::all_of(s_col),
                  celltype = dplyr::all_of(ct_col),
                  value = dplyr::all_of(v_col)) %>%
    dplyr::mutate(metric = label)
  out
}

# ============================================================
# Step 1: 拼接 5 个原有 metric (per-sample × ct 长格式)
# ============================================================
cat("[1/5] 加载原有 5 个 metric\n")

frames <- list()

# 1a. multi_signature: 这个 CSV 应该已经长格式且含多列 metric
ms_file <- file.path(DOWN, "07_multiclock",
                      "multi_signature_per_sample_ct.csv")
if (file.exists(ms_file)) {
  ms <- read.csv(ms_file, stringsAsFactors = FALSE)
  cat("  07_multiclock 列名: ", paste(names(ms), collapse=", "), "\n", sep="")

  s_col  <- pick_col(ms, c("sample","Sample","orig.ident","sample_id"))
  ct_col <- pick_col(ms, c("celltype","cell_type","ct","label"))

  # 严格 meta 黑名单 (即便是数值也不当 metric)
  META_BLACK <- c("sample","Sample","orig.ident","sample_id",
                  "celltype","cell_type","ct","label",
                  "group","Group","mGFR","age","Age","sex","Sex",
                  "BMI","n_cells","ncells","N_cells")
  metric_cols <- setdiff(names(ms), META_BLACK)
  metric_cols <- metric_cols[sapply(ms[metric_cols], is.numeric)]
  cat("  自动识别 metric 列: ", paste(metric_cols, collapse=", "), "\n", sep="")

  for (m in metric_cols) {
    sub <- ms %>%
      dplyr::select(sample = dplyr::all_of(s_col),
                    celltype = dplyr::all_of(ct_col),
                    value = dplyr::all_of(m)) %>%
      dplyr::mutate(metric = m)
    frames[[m]] <- sub
  }
}

# 1b. Meyer stochastic
sto_file <- file.path(DOWN, "tier3_01_stochastic",
                      "stochastic_age_per_sample_ct.csv")
if (file.exists(sto_file)) {
  sto <- read.csv(sto_file, stringsAsFactors = FALSE)
  cat("  tier3_01 列名: ", paste(names(sto), collapse=", "), "\n", sep="")
  out <- std_long(sto,
    sample_cands = c("sample","Sample","orig.ident"),
    ct_cands     = c("celltype","cell_type","ct"),
    val_cands    = c("stochastic","Meyer","sto_age","age_dev","stoch_age"),
    label = "Meyer_stochastic")
  if (!is.null(out)) frames[["Meyer_stochastic"]] <- out
}

# 1c. Senescence (SenMayo + Hallmark)
sen_file <- file.path(DOWN, "03_senescence",
                      "senescence_score_per_sample_ct.csv")
if (file.exists(sen_file)) {
  sen <- read.csv(sen_file, stringsAsFactors = FALSE)
  cat("  03_senescence 列名: ", paste(names(sen), collapse=", "), "\n", sep="")
  s_col  <- pick_col(sen, c("sample","Sample","orig.ident"))
  ct_col <- pick_col(sen, c("celltype","cell_type","ct"))
  META_BLACK <- c("sample","Sample","orig.ident","sample_id",
                  "celltype","cell_type","ct","label",
                  "group","Group","mGFR","age","Age","sex","Sex",
                  "BMI","n_cells","ncells","N_cells")
  metric_cols <- setdiff(names(sen), META_BLACK)
  metric_cols <- metric_cols[sapply(sen[metric_cols], is.numeric)]
  for (m in metric_cols) {
    sub <- sen %>%
      dplyr::select(sample = dplyr::all_of(s_col),
                    celltype = dplyr::all_of(ct_col),
                    value = dplyr::all_of(m)) %>%
      dplyr::mutate(metric = m)
    frames[[m]] <- sub
  }
}

# 1d. scImmuAging per-ct - 全盘扫
all_brain_csv <- list.files("~/brain", pattern="\\.csv$",
                            recursive=TRUE, full.names=TRUE,
                            ignore.case=TRUE)
sci_candidates <- all_brain_csv[
  grepl("scimmu|sci_immu|sun.*aging", all_brain_csv, ignore.case=TRUE)]
cat("  scImmuAging 候选文件:\n")
for (f in sci_candidates) cat("    ", f, "\n", sep="")

# 优先 per-ct, 其次 per-sample
sci_ct_file <- NA_character_
hit_ct <- sci_candidates[grepl("per[_-]?sample[_-]?(per[_-]?)?ct|per[_-]?ct",
                                sci_candidates, ignore.case=TRUE)]
if (length(hit_ct)) sci_ct_file <- hit_ct[1] else {
  hit_any <- sci_candidates[grepl("per[_-]?sample", sci_candidates,
                                   ignore.case=TRUE)]
  if (length(hit_any)) sci_ct_file <- hit_any[1]
}
load_scimmu <- function(f) {
  d <- read.csv(f, stringsAsFactors = FALSE)
  cat("  scImmuAging 文件: ", basename(f), "\n", sep="")
  cat("  列名: ", paste(names(d), collapse=", "), "\n", sep="")
  s_col <- pick_col(d, c("sample","Sample","orig.ident"))
  v_col <- pick_col(d, c("Tx_age","predicted_age","scImmuAging","sciAge","age_pred"))
  if (is.na(s_col) || is.na(v_col)) {
    cat("  [skip scImmuAging] 找不到 sample / Tx_age 列\n")
    return(NULL)
  }
  ct_col <- pick_col(d, c("celltype","cell_type","ct"))
  lin_col <- pick_col(d, c("lineage","Lineage"))
  if (!is.na(ct_col)) {
    d %>% dplyr::select(sample = dplyr::all_of(s_col),
                        celltype = dplyr::all_of(ct_col),
                        value = dplyr::all_of(v_col)) %>%
      dplyr::mutate(metric = "scImmuAging")
  } else if (!is.na(lin_col)) {
    cat("  [info] per-sample × lineage 文件, 把 lineage 当 ct\n")
    d %>% dplyr::select(sample = dplyr::all_of(s_col),
                        celltype = dplyr::all_of(lin_col),
                        value = dplyr::all_of(v_col)) %>%
      dplyr::mutate(metric = "scImmuAging")
  } else {
    cat("  [info] 无 ct/lineage 列, 当成全局 metric (celltype='ALL')\n")
    d %>% dplyr::select(sample = dplyr::all_of(s_col),
                        value = dplyr::all_of(v_col)) %>%
      dplyr::mutate(celltype = "ALL", metric = "scImmuAging")
  }
}

if (!is.na(sci_ct_file) && file.exists(sci_ct_file)) {
  out <- load_scimmu(sci_ct_file)
  if (!is.null(out)) frames[["scImmuAging"]] <- out
} else {
  cat("  [warn] 没找到任何 scImmuAging 输出, F2 不会含此 metric\n")
  cat("  → 请确认 run_scImmuAging.R 写到了 ~/brain 下的某个 .csv\n")
}

if (length(frames) == 0)
  stop("没拿到任何 metric, 检查上面 [skip] 提示")

master_long <- dplyr::bind_rows(frames)
cat("[1/5] 合并完成: ", nrow(master_long), " 行, ",
    length(unique(master_long$metric)), " 个 metric\n", sep="")
cat("  metrics: ", paste(unique(master_long$metric), collapse=", "), "\n", sep="")

# ============================================================
# Step 2: 拿 sample 级 mGFR / group / age (从任一含元信息的 CSV)
# ============================================================
cat("[2/5] 加载 sample 元信息\n")

meta_src <- NULL
for (f in c(ms_file, sen_file, sto_file)) {
  if (!file.exists(f)) next
  d <- read.csv(f, stringsAsFactors = FALSE)
  s_col <- pick_col(d, c("sample","Sample","orig.ident"))
  g_col <- pick_col(d, c("group","Group"))
  m_col <- pick_col(d, c("mGFR"))
  a_col <- pick_col(d, c("age","Age"))
  if (any(is.na(c(s_col, g_col, m_col)))) next
  meta_src <- d %>%
    dplyr::select(sample = dplyr::all_of(s_col),
                  group  = dplyr::all_of(g_col),
                  mGFR   = dplyr::all_of(m_col),
                  age    = if (!is.na(a_col)) dplyr::all_of(a_col)
                           else NULL) %>%
    dplyr::distinct()
  break
}
if (is.null(meta_src)) {
  # 最后兜底: 从 scImmuAging per-sample 拿
  alt2 <- file.path(DOWN, "scImmuAging", "scImmuAging_per_sample.csv")
  if (file.exists(alt2)) {
    d <- read.csv(alt2, stringsAsFactors = FALSE)
    meta_src <- d %>%
      dplyr::select(sample, group, mGFR) %>%
      dplyr::distinct()
  }
}
if (is.null(meta_src)) stop("没找到 sample group/mGFR 信息")
cat("  sample meta: ", nrow(meta_src), " 行\n", sep="")
print(meta_src)

# ============================================================
# Step 3: 写出长表 + sample 级聚合表
# ============================================================
cat("[3/5] 写出 master tables\n")

master_long <- master_long %>%
  dplyr::left_join(meta_src, by = "sample")
write.csv(master_long, file.path(OUT, "multiclock_master_per_sample_ct.csv"),
          row.names = FALSE)

# 聚合到 sample (mean across ct)
master_sample <- master_long %>%
  dplyr::group_by(sample, group, mGFR, metric) %>%
  dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = metric, values_from = value)
write.csv(master_sample, file.path(OUT, "multiclock_master_per_sample.csv"),
          row.names = FALSE)
cat("  → 写出 ", file.path(OUT, "multiclock_master_per_sample.csv"), "\n", sep="")

# ============================================================
# Step 4: 6-panel scatter (mGFR vs each clock)
# ============================================================
cat("[4/5] 6-panel scatter\n")

# 选最多 6 个 metric (按优先级顺序)
priority <- c("Ping","Tcell_age","Meyer_stochastic","Tarkhov","RNA_clock",
              "scImmuAging","Hallmark","Senescence","SenMayo","GenAge")
all_metrics <- unique(master_long$metric)
chosen <- character(0)
for (p in priority) {
  hit <- grep(p, all_metrics, value = TRUE, ignore.case = TRUE)
  for (h in hit) if (!h %in% chosen && length(chosen) < 6) chosen <- c(chosen, h)
}
# 不够 6 个就补满
if (length(chosen) < 6)
  chosen <- c(chosen, setdiff(all_metrics, chosen))[1:min(6,length(all_metrics))]
cat("  入选 metric (顺序): ", paste(chosen, collapse=", "), "\n", sep="")

plot_df <- master_sample %>%
  dplyr::select(sample, group, mGFR, dplyr::all_of(chosen)) %>%
  tidyr::pivot_longer(-c(sample, group, mGFR),
                      names_to = "metric", values_to = "value") %>%
  dplyr::mutate(metric = factor(metric, levels = chosen))

cor_df <- plot_df %>%
  dplyr::group_by(metric) %>%
  dplyr::summarise(
    r = suppressWarnings(cor(mGFR, value, use="pairwise.complete.obs")),
    p = tryCatch(cor.test(mGFR, value)$p.value, error = function(e) NA),
    .groups = "drop") %>%
  dplyr::mutate(label = sprintf("r = %.2f, p = %.3f", r, p))

pA2 <- ggplot(plot_df, aes(mGFR, value)) +
  geom_smooth(method = "lm", se = TRUE, color = "grey30",
              fill = "grey85", linewidth = 0.6, formula = y ~ x) +
  geom_point(aes(fill = group), shape = 21, size = 3.2,
             color = "black", stroke = 0.4) +
  scale_fill_manual(values = c(HIGH = COL_HIGH, LOW = COL_LOW),
                    name = "mGFR group") +
  facet_wrap(~ metric, scales = "free_y", nrow = 2) +
  geom_text(data = cor_df,
            aes(x = -Inf, y = Inf, label = label),
            hjust = -0.05, vjust = 1.4, size = 3.4,
            fontface = "bold", color = "grey15",
            inherit.aes = FALSE) +
  labs(x = "mGFR (mL/min/1.73m^2)", y = "Aging metric (per-sample mean)") +
  F2_theme +
  theme(legend.position = "top",
        panel.spacing = unit(0.8, "cm"))

ggsave(file.path(OUT, "F2A_v2_6metrics_scatter.pdf"),
       pA2, width = 11, height = 7)
cat("  → F2A_v2 已生成\n")

# ============================================================
# Step 5: 6 metrics × ct heatmap of cor with mGFR
# ============================================================
cat("[5/5] per-celltype × metric heatmap\n")

cor_mat_long <- master_long %>%
  dplyr::filter(metric %in% chosen) %>%
  dplyr::group_by(celltype, metric) %>%
  dplyr::summarise(
    r = suppressWarnings(cor(mGFR, value, use="pairwise.complete.obs")),
    .groups = "drop") %>%
  tidyr::pivot_wider(names_from = metric, values_from = r) %>%
  tibble::column_to_rownames("celltype")

cor_mat <- as.matrix(cor_mat_long)
cor_mat[is.na(cor_mat)] <- 0
rng <- max(abs(cor_mat), na.rm = TRUE)
if (rng == 0) rng <- 0.5

pdf(file.path(OUT, "F2C_v2_6metrics_heatmap.pdf"),
    width = max(8, 0.9 * ncol(cor_mat) + 4),
    height = max(7, 0.28 * nrow(cor_mat) + 2))
pheatmap::pheatmap(
  cor_mat,
  cluster_rows = TRUE, cluster_cols = TRUE,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(101),
  breaks = seq(-rng, rng, length.out = 102),
  main = "",
  fontsize_row = 9, fontsize_col = 10,
  border_color = NA,
  treeheight_row = 18, treeheight_col = 18,
  display_numbers = matrix(
    ifelse(abs(cor_mat) > 0.3, sprintf("%.2f", cor_mat), ""),
    nrow = nrow(cor_mat)),
  fontsize_number = 6, number_color = "grey15")
dev.off()
cat("  → F2C_v2 已生成\n")

cat("\n========== F2 整合完成 ==========\n")
cat("产物:\n")
cat("  ", OUT, "/F2A_v2_6metrics_scatter.pdf\n", sep="")
cat("  ", OUT, "/F2C_v2_6metrics_heatmap.pdf\n", sep="")
cat("  ", OUT, "/multiclock_master_per_sample.csv\n", sep="")
cat("  ", OUT, "/multiclock_master_per_sample_ct.csv\n", sep="")
