# ============================================================
# 50_atac_chromVAR_donorlevel.R
#   修正 F6B 的伪重复 (pseudoreplication): F6B 的 p 值是 cell-level
#   Wilcoxon, 几千个细胞会把 p 压到人为极小. 真正的 n 是 donor 数.
#   这里给两套更稳的统计:
#     (A) donor-mean: 每 donor 在 Naive CD8 内取 motif z 均值, 再做
#         HIGH vs LOW 的 donor 级检验 (n = donor 数, 才是有效 n).
#     (B) 混合模型: lmer(z ~ group + (1|donor)) 用 cell-level 数据但把
#         donor 作随机效应, 正确处理重复测量. 报告 group 固定效应 p.
#
#   输出 (~/brain/HIAC_v2_output/05_scATAC/):
#     50_chromVAR_donorlevel_stats.csv   每 TF: donor-mean t/wilcox + lmer p
#     50_chromVAR_donor_points.pdf       donor-mean 点图 (HIGH vs LOW)
#     50_chromVAR_donorlevel_NOTE.txt    n 与功效说明
# ============================================================

source("~/brain/HIAC_v2/00_config.R")
source("~/brain/HIAC_v2/00_atac_config.R")
OUT <- OUT_ATAC

has_lmer <- requireNamespace("lme4", quietly = TRUE) &&
            requireNamespace("lmerTest", quietly = TRUE)
if (!has_lmer)
  cat("[50][warn] 未装 lme4/lmerTest, 跳过混合模型, 只出 donor-mean.\n")

obj <- load_atac()
mm  <- get_motif_map(obj)

# ---- 关注 TF -> JASPAR id ----
tf_ids <- sapply(FOCUS_TFS, function(t) {
  id <- tf_to_id(t, mm)
  if (length(id) == 0) NA_character_ else id[1]
})
tf_ids <- tf_ids[!is.na(tf_ids)]
cat("[50] 解析到 ", length(tf_ids), " 个 TF motif: ",
    paste(names(tf_ids), collapse = ", "), "\n", sep = "")

# ---- (A) donor-mean ----
agg <- aggregate_to_donor(obj, assay = "chromvar", slot = "data",
                          ct = ATAC_FOCUS_CT, features = tf_ids)
donor_grp <- agg$group
n_high <- sum(donor_grp == "HIGH"); n_low <- sum(donor_grp == "LOW")
cat("[50] donor 数: HIGH=", n_high, " LOW=", n_low, "\n", sep = "")

stat_rows <- lapply(seq_along(tf_ids), function(i) {
  id <- tf_ids[i]; tf <- names(tf_ids)[i]
  v  <- agg$mat[id, ]
  h  <- v[donor_grp == "HIGH"]; l <- v[donor_grp == "LOW"]
  delta <- mean(l, na.rm = TRUE) - mean(h, na.rm = TRUE)   # LOW - HIGH
  # donor 数太少时 t.test 可能失败, 包 tryCatch
  p_t <- tryCatch(t.test(l, h)$p.value, error = function(e) NA_real_)
  p_w <- tryCatch(suppressWarnings(
           wilcox.test(l, h)$p.value), error = function(e) NA_real_)
  data.frame(TF = tf, motif_id = id,
             mean_HIGH = mean(h, na.rm = TRUE),
             mean_LOW  = mean(l, na.rm = TRUE),
             delta_LOW_minus_HIGH = delta,
             p_ttest = p_t, p_wilcox = p_w)
})
stat_df <- do.call(rbind, stat_rows)

# ---- (B) lmer cell-level (1|donor) ----
if (has_lmer) {
  cells <- rownames(obj@meta.data)[obj$predicted.id == ATAC_FOCUS_CT]
  zmat  <- SeuratObject::GetAssayData(obj, assay = "chromvar",
                                      slot = "data")[tf_ids, cells, drop = FALSE]
  meta  <- obj@meta.data[cells, c("group", "donor")]
  p_lmer <- sapply(seq_along(tf_ids), function(i) {
    d <- data.frame(z = as.numeric(zmat[i, ]),
                    group = meta$group, donor = meta$donor)
    fit <- tryCatch(
      lmerTest::lmer(z ~ group + (1 | donor), data = d),
      error = function(e) NULL)
    if (is.null(fit)) return(NA_real_)
    co <- summary(fit)$coefficients
    co[grep("group", rownames(co))[1], "Pr(>|t|)"]
  })
  stat_df$p_lmer_groupLOW <- p_lmer
}

write.csv(stat_df, file.path(OUT, "50_chromVAR_donorlevel_stats.csv"),
          row.names = FALSE)

# ---- donor-mean 点图 ----
plot_df <- do.call(rbind, lapply(names(tf_ids), function(tf) {
  id <- tf_ids[tf]
  data.frame(TF = tf, donor = colnames(agg$mat),
             z = agg$mat[id, ], group = donor_grp)
}))
plot_df$TF <- factor(plot_df$TF, levels = names(tf_ids))

lab_df <- stat_df
lab_df$lab <- paste0("Δ=", sprintf("%+.2f", lab_df$delta_LOW_minus_HIGH),
                     "\np=", signif(
                       if ("p_lmer_groupLOW" %in% names(lab_df))
                         lab_df$p_lmer_groupLOW else lab_df$p_ttest, 2))

p <- ggplot(plot_df, aes(group, z, color = group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = NA, linewidth = 0.4) +
  geom_jitter(width = 0.12, size = 2, alpha = 0.9) +
  facet_wrap(~ TF, scales = "free_y", nrow = 1) +
  scale_color_manual(values = COL_GROUP_VEC) +
  geom_text(data = lab_df, aes(x = 1.5, y = Inf, label = lab),
            inherit.aes = FALSE, vjust = 1.3, size = 2.7) +
  labs(x = NULL, y = "chromVAR motif activity\n(donor mean, Naive CD8)",
       title = "Donor-level chromVAR (pseudoreplication-corrected)",
       subtitle = paste0("n(donor): HIGH=", n_high, "  LOW=", n_low,
                         " — p from lmer(z~group+(1|donor)) if available")) +
  theme_paper + theme(legend.position = "none")
save_pdf(p, file.path(OUT, "50_chromVAR_donor_points.pdf"),
         w = 2.1 * length(tf_ids), h = 3.4)

# ---- 功效说明 ----
note <- c(
  "Donor-level chromVAR — 解读说明",
  "------------------------------------------",
  sprintf("有效 n = donor 数 (HIGH=%d, LOW=%d), NOT 细胞数.", n_high, n_low),
  "F6B 里的 p<0.001 是 cell-level Wilcoxon, 受伪重复影响会高估显著性.",
  "下列两个 p 才是可写进正文的:",
  "  - p_ttest / p_wilcox : donor 均值的两组比较 (最保守)",
  "  - p_lmer_groupLOW    : 混合模型 group 固定效应 (cell-level + donor 随机效应)",
  "",
  if (n_high + n_low <= 4)
    paste0("⚠ 仅 ", n_high + n_low,
           " 个 donor: donor-mean 检验功效极低, 应把 chromVAR 定位为",
           " 'cell-level effect, donor 方向一致' 而非声称 donor 级显著.")
  else "",
  "建议正文写法: 报告 effect size(Δz) + 方向一致性 + lmer p, 并标注 donor n."
)
writeLines(note, file.path(OUT, "50_chromVAR_donorlevel_NOTE.txt"))

cat("[50] done. 写出 stats / 点图 / NOTE.\n")
