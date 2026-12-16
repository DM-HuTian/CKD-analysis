# ============================================================
# 96_F7_ATAC_extended.R
#   把 Part5 扩展 (50~54) 的核心面板拼成一张补充图 F7:
#     A  donor-level chromVAR 点图        (50)
#     B  全 motif 火山                    (51)
#     C  DAR 火山                         (52)
#     D  RNA-ATAC 多组学散点              (53)
#     E  归一后 footprint                 (54)
#   纯拼装: 直接引用各脚本已落盘的 pdf 不现实 (pdf 不可再编辑),
#   所以这里重画轻量版以保证排版统一. 依赖各脚本的 csv 输出.
#
#   输出: ~/brain/HIAC_v2_output/figures/F7_ATAC_extended.pdf
# ============================================================

source("~/brain/HIAC_v2/00_config.R")
source("~/brain/HIAC_v2/00_atac_config.R")
OUT <- OUT_FIG
A <- OUT_ATAC

rd <- function(f) { p <- file.path(A, f)
  if (file.exists(p)) read.csv(p) else { cat("[96][skip] 缺 ", f, "\n"); NULL } }

panels <- list()

# A: donor chromVAR (复用 50 的 stats 画 dumbbell)
s50 <- rd("50_chromVAR_donorlevel_stats.csv")
if (!is.null(s50)) {
  d <- data.frame(TF = rep(s50$TF, 2),
                  group = rep(c("HIGH", "LOW"), each = nrow(s50)),
                  z = c(s50$mean_HIGH, s50$mean_LOW))
  panels$A <- ggplot(d, aes(z, reorder(TF, z), color = group)) +
    geom_line(aes(group = TF), color = "grey70", linewidth = 0.5) +
    geom_point(size = 2.4) +
    scale_color_manual(values = COL_GROUP_VEC) +
    labs(x = "chromVAR (donor mean)", y = NULL, title = "A  Donor-level motif") +
    theme_paper
}

# B: motif 火山
s51 <- rd("51_motif_diff_full.csv")
if (!is.null(s51)) {
  s51$nlp <- -log10(pmax(s51$p, 1e-300))
  s51$hl <- toupper(s51$TF) %in% toupper(FOCUS_TFS)
  panels$B <- ggplot(s51, aes(delta_LOW_minus_HIGH, nlp)) +
    geom_point(color = "grey78", size = 0.8, alpha = 0.6) +
    geom_point(data = subset(s51, hl), color = COL_LOW, size = 1.8) +
    ggrepel::geom_text_repel(data = subset(s51, hl), aes(label = TF), size = 2.6) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
    labs(x = "Δ motif (LOW−HIGH)", y = "-log10 p", title = "B  All motifs") +
    theme_paper
}

# C: DAR 火山
s52 <- rd("52_DAR_NaiveCD8_HIGHvsLOW.csv")
if (!is.null(s52)) {
  s52$nlp <- -log10(pmax(s52$p_val, 1e-300))
  s52$sig <- s52$p_val_adj < 0.05
  panels$C <- ggplot(s52, aes(avg_log2FC, nlp, color = sig)) +
    geom_point(size = 0.8, alpha = 0.6) +
    scale_color_manual(values = c(`FALSE` = "grey78", `TRUE` = COL_LOW),
                       guide = "none") +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
    labs(x = "log2FC (LOW/HIGH)", y = "-log10 p", title = "C  DAR") +
    theme_paper
}

# D: RNA-ATAC 散点
s53 <- rd("53_RNAvsATAC_naivegenes.csv")
if (!is.null(s53)) {
  panels$D <- ggplot(s53, aes(RNA, ATAC, color = group)) +
    geom_point(size = 1.6) +
    geom_smooth(aes(group = 1), method = "lm", se = FALSE,
                color = "grey40", linewidth = 0.4) +
    scale_color_manual(values = COL_GROUP_VEC) +
    labs(x = "scRNA expr", y = "scATAC activity", title = "D  Multi-omic") +
    theme_paper
}

# E: footprint flanking 定量 (bar)
s54 <- rd("54_footprint_flanking_quant.csv")
if (!is.null(s54) && "delta_LOW_minus_HIGH" %in% names(s54)) {
  panels$E <- ggplot(s54, aes(reorder(TF, delta_LOW_minus_HIGH),
                              delta_LOW_minus_HIGH,
                              fill = delta_LOW_minus_HIGH < 0)) +
    geom_col(width = 0.6) +
    scale_fill_manual(values = c(`TRUE` = COL_LOW, `FALSE` = COL_HIGH),
                      guide = "none") +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    labs(x = NULL, y = "flanking Δ (LOW−HIGH)", title = "E  Footprint quant") +
    theme_paper
}

panels <- Filter(Negate(is.null), panels)
if (length(panels) == 0) stop("[96] 没有可用面板 — 先跑 50~54.")

fig <- patchwork::wrap_plots(panels, ncol = 3) +
  patchwork::plot_annotation(
    title = "Figure 7 — Extended chromatin evidence (scATAC, Naive CD8)")
save_pdf(fig, file.path(OUT, "F7_ATAC_extended.pdf"),
         w = 13, h = 7)
cat("[96] done -> ", file.path(OUT, "F7_ATAC_extended.pdf"), "\n", sep = "")
