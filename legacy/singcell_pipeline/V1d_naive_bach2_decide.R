# ============================================================
# V1d — 重做 V1c 坏掉的两个检验，并给 naive 层 BACH2 一个定论
#
# V1c 的四个读数：
#   检验 3（门槛 20/10/5/2 -> -2.52/-2.38/-2.38/-2.03，P 全 <=1.6e-4）过了。
#   检验 4（同丰度层 0/86 超过 BACH2，经验 P 触底 0.0115）过了。
#   检验 1 没判别力：我拿 Deep/Shallow 二分类当深度轴，R2 只有 0.038，而
#     长基因块一个都没塌（UTRN 的残差 z -3.89 比 BACH2 的 -3.70 还极端）。
#     真正的嫌疑是**浅批次内部的连续深度梯度**：naive 层做组间对比的 6 个
#     浅批次供者里 HIGH 侧中位基因 602、LOW 侧 498，HIGH 多测到 21%。
#   检验 2 是我写坏的：丰度过滤 `rowSums(PB>=10) >= min(6, n)` 在去掉一个
#     供者后从 6/8 变成 6/7，比例变严，BACH2 被过滤掉；而 g1() 对
#     「模型失败」和「基因被过滤」返回同一个 NULL。
#
# 本脚本的三件事
# --------------
# A. 把深度敏感性**从数据里量出来**，不用任何注释文件。
#    memory 层 12 个供者、细胞充足、深度跨 464-3201，所以每个基因的
#    「log2CPM 对 log2(中位基因数) 的斜率」就是它的深度敏感性。长转录本
#    会在这条轴上排到一头。然后给 BACH2 一个**丰度 + 深度敏感性双匹配**
#    的经验 P —— 这是 F15 那套匹配背景，用在真正的混杂上。
#    内置对照仍然是那批长基因：它们应当和 BACH2 落在同一个深度敏感层，
#    如果同层里 BACH2 还是最极端的，两者就分开了。
#
# B. 把深度当连续协变量直接放进模型。三个模型并排报 BACH2。
#
# C. 修好的留一：过滤改成比例、区分两种失败、并在 12 供者门槛上也做一遍。
#
# 判读（跑之前定好，不改）
#   - A 的双匹配经验 P < 0.05 且 BACH2 在同层里排第一 -> 不是深度轴
#   - B 加了深度协变量后 BACH2 的 log2FC 掉不到一半以内 -> 不是深度轴
#   - C 的留一每一轮方向不变、且不出现单供者翻盘 -> 不是单供者
#   三条都过 -> naive CD8 内部 BACH2 下调可以写进正文。
#   A 或 B 不过 -> 是长基因/深度轴，整条 BACH2 线撤回到 bulk 层面。
#   C 不过 -> 写成「方向一致但受单供者影响」，只进补充。
#
# 自足运行（复用 session 里的 obj）。贴进 R，约 8-15 分钟。
# ============================================================
cat("\n>>> V1d naive 层 BACH2 定论 <<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(dplyr); library(DESeq2)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT  <- "~/brain/HIAC_v2_output/REBUILD/V1_celloracle"
dir.create(path.expand(OUT), recursive = TRUE, showWarnings = FALSE)
DEEP    <- c("HIGH4", "HIGH5", "HIGH6", "LOW6")
MIN_CNT <- 10
FRAC_N  <- 0.5      # 基因要在至少这个**比例**的供者里达到 MIN_CNT（修掉 V1c 的 bug）
set.seed(1)
LONG <- c("UTRN", "AHNAK", "DOCK2", "DOCK9", "DOCK10", "MACF1", "SMCHD1",
          "ANKRD11", "VPS13C", "TMEM131L", "MAML2", "PACS1", "KAT6B", "SMARCA5")

if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(path.expand(SEURAT_RDS))
DefaultAssay(obj) <- "RNA"
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)
cnt <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
is_cd8  <- grepl("CD8 T cells", m$.sr)
stratum <- ifelse(m$.sr == "Naive CD8 T cells", "naive", "memory")
nFeat   <- Matrix::colSums(cnt > 0)

qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR = dplyr::first(mGFR), .groups = "drop") %>% as.data.frame()
qc$batch <- factor(ifelse(qc$.donor %in% DEEP, "Deep", "Shallow"), levels = c("Shallow", "Deep"))
qc$group <- factor(ifelse(qc$mGFR >= 50, "HIGH", "LOW"), levels = c("HIGH", "LOW"))
# 每个供者的测序深度：全部 CD8 细胞的中位检出基因数（与分层无关，稳定）
qc$depth <- vapply(qc$.donor, function(d) median(nFeat[is_cd8 & m$.donor == d]), numeric(1))
qc$depth_z <- as.numeric(scale(log2(qc$depth)))
qc$n_nai <- vapply(qc$.donor, function(d) sum(is_cd8 & stratum == "naive" & m$.donor == d), numeric(1))
cat("\n供者：\n")
print(qc[, c(".donor", "mGFR", "group", "batch", "depth", "depth_z", "n_nai")], digits = 3)

pbof <- function(cells, donors) vapply(donors, function(d)
  Matrix::rowSums(cnt[, cells & m$.donor == d, drop = FALSE]), numeric(nrow(cnt)))

## ============================================================
## A. 深度敏感性：从 memory 层量出来
## ============================================================
cat("\n", strrep("=", 72), "\n", sep = "")
cat("A. 每个基因的深度敏感性（memory 层 12 供者，深度跨 ", min(qc$depth), "-",
    max(qc$depth), "）\n", sep = "")
cat(strrep("=", 72), "\n", sep = "")
PBm <- pbof(is_cd8 & stratum == "memory", qc$.donor)
CPMm <- log2(t(t(PBm) / colSums(PBm)) * 1e6 + 1)
keepm <- rowSums(PBm >= MIN_CNT) >= ceiling(FRAC_N * ncol(PBm))
CPMm <- CPMm[keepm, , drop = FALSE]
xz <- qc$depth_z - mean(qc$depth_z)
slope <- as.numeric((CPMm %*% xz) / sum(xz^2))
names(slope) <- rownames(CPMm)
cat(sprintf("%d 个基因有深度斜率。斜率分布：中位 %+.3f，5%%/95%% 分位 %+.3f / %+.3f\n",
            length(slope), median(slope), quantile(slope, .05), quantile(slope, .95)))
cat("\n  BACH2 与长基因对照的深度敏感性（斜率越正 = 测得越深时相对越高）：\n")
for (g in c("BACH2", intersect(LONG, names(slope)))) {
  if (g %in% names(slope))
    cat(sprintf("  %-10s 斜率 %+.3f  （全基因组百分位 %5.1f%%）%s\n", g, slope[g],
                100 * mean(slope <= slope[g]), ifelse(g == "BACH2", "  <<<", "")))
}
cat("  若 BACH2 的百分位与那批长基因接近 -> 它们确实在同一条深度轴上，\n")
cat("    下面的双匹配经验 P 才是关键；若 BACH2 的百分位明显不同 -> 本来就不同源。\n")

## ============================================================
## B. 三个模型并排
## ============================================================
cat("\n", strrep("=", 72), "\n", sep = "")
cat("B. naive 层三个模型（深度作为连续协变量）\n")
cat(strrep("=", 72), "\n", sep = "")
run <- function(min_cell, form_terms, donors_only = NULL, drop_donor = NULL, tag = "") {
  ds <- qc$.donor[qc$n_nai >= min_cell]
  if (!is.null(donors_only)) ds <- intersect(ds, donors_only)
  ds <- setdiff(ds, drop_donor)
  if (length(ds) < 4) return(list(ok = FALSE, why = sprintf("只剩 %d 个供者", length(ds))))
  cd <- qc[match(ds, qc$.donor), ]
  cd$batch <- droplevels(cd$batch); cd$group <- droplevels(cd$group)
  tt <- form_terms[form_terms != "batch" | nlevels(cd$batch) == 2]
  if (nlevels(cd$group) < 2) return(list(ok = FALSE, why = "组只剩一个水平"))
  form <- as.formula(paste("~", paste(tt, collapse = " + ")))
  if (qr(model.matrix(form, cd))$rank < length(tt) + 1)
    return(list(ok = FALSE, why = sprintf("设计矩阵不满秩 (%s)", deparse(form))))
  PB <- pbof(is_cd8 & stratum == "naive", ds)
  kp <- rowSums(PB >= MIN_CNT) >= ceiling(FRAC_N * ncol(PB))
  PB <- round(PB[kp, , drop = FALSE])
  if (!"BACH2" %in% rownames(PB))
    return(list(ok = FALSE, why = sprintf("BACH2 未过丰度过滤（需 >=%d counts 于 >=%d/%d 供者）",
                                          MIN_CNT, ceiling(FRAC_N * length(ds)), length(ds))))
  r <- tryCatch({
    dds <- DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(PB, cd, form), quiet = TRUE)
    if (!"group_LOW_vs_HIGH" %in% DESeq2::resultsNames(dds))
      return(list(ok = FALSE, why = paste("系数名不对:", paste(DESeq2::resultsNames(dds), collapse = ","))))
    d <- as.data.frame(DESeq2::results(dds, name = "group_LOW_vs_HIGH")); d$gene <- rownames(d); d
  }, error = function(e) e)
  if (inherits(r, "error")) return(list(ok = FALSE, why = paste("DESeq2 报错:", conditionMessage(r))))
  list(ok = TRUE, de = r, n = length(ds), nH = sum(cd$group == "HIGH"),
       nL = sum(cd$group == "LOW"), form = deparse(form), donors = ds,
       b = r[r$gene == "BACH2", ], ngene = nrow(r))
}
show <- function(f, tag) {
  if (!f$ok) { cat(sprintf("  %-34s —— %s\n", tag, f$why)); return(invisible()) }
  cat(sprintf("  %-34s n=%2d (%dH/%dL) %5d基因  log2FC %+6.2f  stat %+6.2f  P %9.3g  padj %8.3g\n",
              tag, f$n, f$nH, f$nL, f$ngene, f$b$log2FoldChange, f$b$stat, f$b$pvalue, f$b$padj))
}
SH <- qc$.donor[qc$batch == "Shallow"]
MA <- run(20, c("batch", "group"),              tag = "A")
MB <- run(20, c("batch", "depth_z", "group"),   tag = "B")
MC <- run(20, c("depth_z", "group"), donors_only = SH, tag = "C")
MA2 <- run(10, c("batch", "group"))
MB2 <- run(10, c("batch", "depth_z", "group"))
MC2 <- run(10, c("depth_z", "group"), donors_only = SH)
MA3 <- run(2,  c("batch", "group"))
MB3 <- run(2,  c("batch", "depth_z", "group"))
cat("门槛 20：\n");  show(MA, "~ batch + group");  show(MB, "~ batch + depth_z + group")
show(MC, "仅浅批次 ~ depth_z + group")
cat("门槛 10：\n");  show(MA2, "~ batch + group"); show(MB2, "~ batch + depth_z + group")
show(MC2, "仅浅批次 ~ depth_z + group")
cat("门槛 2（12 供者全在）：\n"); show(MA3, "~ batch + group")
show(MB3, "~ batch + depth_z + group")
cat("\n  读法：加了 depth_z 之后 log2FC 从约 -2.4 掉到 -1.2 以内 = 一半以上是深度，撤。\n")
cat("        基本不动 = 深度解释不了它。\n")

## ============================================================
## C. 丰度 + 深度敏感性 双匹配的经验 P
## ============================================================
cat("\n", strrep("=", 72), "\n", sep = "")
cat("C. 双匹配背景（丰度层 x 深度敏感性层）下 BACH2 的经验 P\n")
cat(strrep("=", 72), "\n", sep = "")
matched_p <- function(f, tag) {
  if (!f$ok) { cat(sprintf("  %-26s 跳过（%s）\n", tag, f$why)); return(invisible()) }
  de <- f$de[!is.na(f$de$stat) & f$de$gene %in% names(slope), ]
  if (!"BACH2" %in% de$gene) { cat(sprintf("  %-26s BACH2 不在\n", tag)); return(invisible()) }
  ab <- log2(de$baseMean + 1); sl <- slope[de$gene]
  qa <- cut(ab, unique(quantile(ab, 0:5 / 5)), include.lowest = TRUE, labels = FALSE)
  qs <- cut(sl, unique(quantile(sl, 0:5 / 5)), include.lowest = TRUE, labels = FALSE)
  i <- which(de$gene == "BACH2")
  sel <- which(qa == qa[i] & qs == qs[i] & de$gene != "BACH2")
  if (length(sel) < 20) sel <- which(qs == qs[i] & de$gene != "BACH2")   # 放宽
  pool <- de$stat[sel]
  p <- (1 + sum(abs(pool) >= abs(de$stat[i]))) / (1 + length(pool))
  cat(sprintf("  %-26s BACH2 stat %+.2f | 同层 %3d 基因，|stat| 中位 %.2f，更极端 %d 个 -> P = %.4f%s\n",
              tag, de$stat[i], length(pool), median(abs(pool)),
              sum(abs(pool) >= abs(de$stat[i])), p, ifelse(p < 0.05, "  *", "")))
  ln <- intersect(LONG, de$gene)
  if (length(ln)) {
    same <- ln[qs[match(ln, de$gene)] == qs[i]]
    cat(sprintf("  %-26s 长基因对照中与 BACH2 同深度层的：%s\n", "",
                if (length(same)) paste(same, collapse = ",") else "无"))
    if (length(same)) {
      st <- de$stat[match(same, de$gene)]
      cat(sprintf("  %-26s 它们的 stat：%s（BACH2 %+.2f，排名 %d/%d）\n", "",
                  paste(sprintf("%+.2f", st), collapse = " "), de$stat[i],
                  sum(abs(c(st, de$stat[i])) >= abs(de$stat[i])), length(st) + 1))
    }
  }
}
matched_p(MA, "门槛20 ~batch+group");  matched_p(MB, "门槛20 +depth_z")
matched_p(MA2, "门槛10 ~batch+group"); matched_p(MB2, "门槛10 +depth_z")

## ============================================================
## D. 修好的留一
## ============================================================
cat("\n", strrep("=", 72), "\n", sep = "")
cat("D. 留一供者（过滤已改成比例；两种失败分开报）\n")
cat(strrep("=", 72), "\n", sep = "")
for (mc in c(20, 10)) {
  base <- run(mc, c("batch", "group"))
  if (!base$ok) { cat(sprintf("\n门槛 %d 基准不可用：%s\n", mc, base$why)); next }
  cat(sprintf("\n门槛 %d —— 基准 log2FC %+.2f, P %.3g, n=%d\n", mc,
              base$b$log2FoldChange, base$b$pvalue, base$n))
  cat(sprintf("  %-9s %-6s %9s %9s %11s %5s\n", "去掉", "组", "log2FC", "stat", "P", "n"))
  lf <- c()
  for (d in base$donors) {
    f <- run(mc, c("batch", "group"), drop_donor = d)
    g <- as.character(qc$group[qc$.donor == d])
    if (!f$ok) { cat(sprintf("  %-9s %-6s  —— %s\n", d, g, f$why)); next }
    cat(sprintf("  %-9s %-6s %+9.2f %+9.2f %11.3g %5d%s\n", d, g,
                f$b$log2FoldChange, f$b$stat, f$b$pvalue, f$n,
                ifelse(f$b$pvalue > 0.05, "  <- 掉出显著", "")))
    lf <- c(lf, f$b$log2FoldChange)
  }
  if (length(lf)) cat(sprintf("  -> %d/%d 轮成功，log2FC 范围 %+.2f ~ %+.2f\n",
                              length(lf), length(base$donors), min(lf), max(lf)))
}

## ============================================================
## E. 供者级 BACH2，12 个全列
## ============================================================
cat("\n", strrep("=", 72), "\n", sep = "")
cat("E. naive 层 BACH2 的供者级原始读数（12 个全列，看有没有单供者在出力）\n")
cat(strrep("=", 72), "\n", sep = "")
PBn <- pbof(is_cd8 & stratum == "naive", qc$.donor)
cpm <- log2(1e6 * PBn["BACH2", ] / pmax(colSums(PBn), 1) + 1)
cat(sprintf("%-7s %7s %6s %8s %7s %8s %9s %11s\n",
            "donor", "mGFR", "组", "批次", "深度", "naive", "B2 counts", "B2 log2CPM"))
for (i in order(qc$mGFR)) cat(sprintf("%-7s %7.1f %6s %8s %7.0f %8d %9.0f %11.3f\n",
  qc$.donor[i], qc$mGFR[i], as.character(qc$group[i]), as.character(qc$batch[i]),
  qc$depth[i], qc$n_nai[i], PBn["BACH2", i], cpm[i]))
use <- qc$n_nai >= 10
cat(sprintf("\n  n_nai>=10 的 %d 个供者：Spearman(BACH2 log2CPM, mGFR) rho=%+.2f P=%.3f\n",
            sum(use), cor(cpm[use], qc$mGFR[use], method = "spearman"),
            suppressWarnings(cor.test(cpm[use], qc$mGFR[use], method = "spearman")$p.value)))
ush <- use & qc$batch == "Shallow"
cat(sprintf("  其中仅浅批次 %d 个：rho=%+.2f P=%.3f\n", sum(ush),
            cor(cpm[ush], qc$mGFR[ush], method = "spearman"),
            suppressWarnings(cor.test(cpm[ush], qc$mGFR[ush], method = "spearman")$p.value)))
cat(sprintf("  Spearman(BACH2 log2CPM, 深度) rho=%+.2f  —— 接近 0 才好\n",
            cor(cpm[use], qc$depth[use], method = "spearman")))

cat("\n", strrep("=", 72), "\n", sep = "")
cat("判读（顶上写好的，不改）\n")
cat(strrep("=", 72), "\n", sep = "")
cat("  B：加 depth_z 后 log2FC 掉到一半以内 -> 撤\n")
cat("  C：双匹配经验 P >=0.05，或同深度层的长基因里 BACH2 不是最极端 -> 撤\n")
cat("  D：任一轮方向翻转或掉出显著 -> 只进补充\n")
cat("  三条都过 -> naive CD8 内部 BACH2 下调进正文，是这条线上唯一不依赖 ATAC 的硬证据\n")
if (MA$ok) write.csv(MA$de[order(MA$de$pvalue), ],
  file.path(path.expand(OUT), "V1d_naive_DEG_modelA.csv"), row.names = FALSE)
if (MB$ok) write.csv(MB$de[order(MB$de$pvalue), ],
  file.path(path.expand(OUT), "V1d_naive_DEG_modelB_depth.csv"), row.names = FALSE)
write.csv(data.frame(gene = names(slope), depth_slope = as.numeric(slope)),
          file.path(path.expand(OUT), "V1d_depth_slope.csv"), row.names = FALSE)
cat(sprintf("\n写入 %s\n", OUT))
