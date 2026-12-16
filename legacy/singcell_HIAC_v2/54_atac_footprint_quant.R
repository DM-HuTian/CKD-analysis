# ============================================================
# 54_atac_footprint_quant.R
#   F6F 自洽性修正: F6F 的 TCF7 footprint 看上去 LOW 的 flanking
#   插入反而 ≥ HIGH, 与 chromVAR (LOW 更低) 方向矛盾. 原因通常是:
#     (1) footprint 未按测序深度/组细胞数归一
#     (2) 两组细胞数不同, 原始 Tn5 计数被规模带偏
#     (3) 只看曲线肉眼判断, 没量化 flanking accessibility
#   这里重算 footprint, 并用 Signac 的 norm.method='subtract' 期望值
#   归一, 再把 -200~-50 / +50~+200 flanking 窗口的平均插入定量成一个
#   标量 (flanking accessibility), 给出可检验的 HIGH vs LOW 数字.
#
#   输出 (~/brain/HIAC_v2_output/05_scATAC/):
#     54_footprint_flanking_quant.csv   每 TF×group flanking 平均 + Δ
#     54_footprint_recomputed.pdf       归一后 footprint 曲线
#     54_footprint_RECONCILE_NOTE.txt   与 chromVAR 方向是否一致的结论
# ============================================================

source("~/brain/HIAC_v2/00_config.R")
source("~/brain/HIAC_v2/00_atac_config.R")
OUT <- OUT_ATAC

TFS <- c("TCF7", "LEF1", "FOS")            # 与 F6F 一致
FLANK <- 200L                              # ±200bp 窗口
CORE  <- 50L                               # 排除 motif 核心 ±50bp

obj <- load_atac()
DefaultAssay(obj) <- "ATAC"
sub <- subset(obj, subset = predicted.id == ATAC_FOCUS_CT)
cat("[54] Naive CD8 = ", ncol(sub), " | HIGH=",
    sum(sub$group == "HIGH"), " LOW=", sum(sub$group == "LOW"), "\n", sep = "")

# genome: 期望 Part5 用的是 hg38
genome_pkg <- "BSgenome.Hsapiens.UCSC.hg38"
if (!requireNamespace(genome_pkg, quietly = TRUE))
  stop("需要 ", genome_pkg, " 做 footprint. 请安装或改成 Part5 实际用的 genome.")
genome <- getExportedValue(genome_pkg, "BSgenome.Hsapiens.UCSC.hg38")

# ---- footprint (Signac) ----
sub <- Footprint(sub, motif.name = TFS, genome = genome,
                 key = "footprint")

# ---- 提取 footprint 数据, 按 group 归一定量 ----
Idents(sub) <- "group"
fp <- GetFootprintData(sub, features = TFS,
                       assay = "ATAC", group.by = "group")
# fp: data.frame, 含 feature, group, position, norm.value (期望值校正后)
val_col <- intersect(c("norm.value", "value"), colnames(fp))[1]

flank_idx <- abs(fp$position) >= CORE & abs(fp$position) <= FLANK
quant <- aggregate(fp[[val_col]][flank_idx],
                   by = list(TF = fp$feature[flank_idx],
                             group = fp$group[flank_idx]),
                   FUN = mean, na.rm = TRUE)
colnames(quant)[3] <- "flank_mean"
wide <- reshape(quant, idvar = "TF", timevar = "group", direction = "wide")
colnames(wide) <- sub("flank_mean\\.", "flank_", colnames(wide))
wide$delta_LOW_minus_HIGH <- wide$flank_LOW - wide$flank_HIGH
write.csv(wide, file.path(OUT, "54_footprint_flanking_quant.csv"), row.names = FALSE)

# ---- 曲线图 (归一后) ----
p <- ggplot(subset(fp, abs(position) <= 250),
            aes(position, .data[[val_col]], color = group)) +
  geom_line(linewidth = 0.4) +
  facet_wrap(~ feature, scales = "free_y", nrow = 1) +
  scale_color_manual(values = COL_GROUP_VEC) +
  geom_vline(xintercept = c(-CORE, CORE), linetype = 3,
             linewidth = 0.25, color = "grey60") +
  labs(x = "Distance from motif (bp)",
       y = "Tn5 insertion (expected-normalized)",
       title = "Recomputed TF footprints (depth-normalized)",
       subtitle = "dotted = motif core excluded; flanking = ±50–200bp") +
  theme_paper
save_pdf(p, file.path(OUT, "54_footprint_recomputed.pdf"),
         w = 2.6 * length(TFS), h = 3.4)

# ---- 与 chromVAR 方向对比 ----
cv <- file.path(OUT, "50_chromVAR_donorlevel_stats.csv")
note <- c("Footprint flanking accessibility — 与 chromVAR 自洽性", strrep("-", 50))
for (i in seq_len(nrow(wide))) {
  tf <- wide$TF[i]; d <- wide$delta_LOW_minus_HIGH[i]
  dir_fp <- if (d < 0) "LOW<HIGH (closed in LOW)" else "LOW>HIGH (open in LOW)"
  line <- sprintf("%-6s flanking Δ(LOW-HIGH)=%+.4f  => %s", tf, d, dir_fp)
  if (file.exists(cv)) {
    cvt <- read.csv(cv)
    m <- cvt[toupper(cvt$TF) == toupper(tf), ]
    if (nrow(m) == 1) {
      agree <- sign(d) == sign(m$delta_LOW_minus_HIGH)
      line <- paste0(line, sprintf("  | chromVAR Δ=%+.2f => %s",
                     m$delta_LOW_minus_HIGH,
                     ifelse(agree, "✓ 方向一致", "✗ 方向冲突 — 需在正文说明")))
    }
  }
  note <- c(note, line)
}
note <- c(note, "",
  "若 footprint 与 chromVAR 冲突: 优先信归一后的 flanking 定量 +",
  "donor-level chromVAR; 原始 F6F 曲线未归一时易被两组细胞数差异误导.")
writeLines(note, file.path(OUT, "54_footprint_RECONCILE_NOTE.txt"))

cat("[54] done. 见 54_footprint_RECONCILE_NOTE.txt\n")
