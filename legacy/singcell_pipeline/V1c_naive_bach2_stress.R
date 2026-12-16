# ============================================================
# V1c — naive 层 BACH2 的三个压力检验
#
# V1b 的结果：naive 层 BACH2 log2FC -2.52, padj 0.0217，869 基因里按 stat
# 第 2；而 TCF7/LEF1/SELL/CCR7/IL7R/CD27/FOXO1 全不动（符号检验 P=1.00）。
# 构成被排除（在固定细胞类型内部），stem 模块整体崩塌也被排除。
#
# 但有三件事会让它作废，必须先查：
#
# (1) 长基因轴。padj<0.10 的下调基因是 UTRN / AHNAK / DOCK2 / DOCK9 /
#     MACF1 / SMCHD1 / ANKRD11 / VPS13C / TMEM131L / MAML2 —— 功能毫不
#     相干，却全挤在 -1.6 ~ -2.6 这一个效应量上，而全部 869 基因的
#     |log2FC| 中位只有 0.38。这是转录本长度 / 深度回收率的签名。
#     检验：memory 层能干净估出 batch(Deep vs Shallow) 系数（4 个 Deep
#     供者，不嵌套在 group 里）。如果 naive 的 group 系数本质上是一条
#     深度味道的轴，它应当与 memory 的 batch 系数全基因组相关。
#     然后看 BACH2 在扣掉这条轴之后还剩多少。
#
# (2) 单供者驱动。naive 层实际是 3 对 3（两个 Deep 都是 HIGH，被批次项
#     吸收）。留一必须做，特别是三个 LOW。
#
# (3) 信息性缺失。掉队的 HIGH6(16) / LOW1(10) / LOW5(2) / LOW6(4) 里三个
#     是 LOW，而且正是 naive 区室几近消失的供者。把门槛降到 10 让 LOW1
#     回来，看结论变不变。
#
# 另外给一个丰度 + 长度匹配的经验 P（F15 那套匹配背景的做法）。
#
# ⚠ 不管结果如何，都不要回头调门槛再试。四个读数一起看。
#
# 自足运行（复用 session 里的 obj）。贴进 R，约 5-10 分钟。
# ============================================================
cat("\n>>> V1c naive 层 BACH2 压力检验 <<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(dplyr); library(DESeq2)
})

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT        <- "~/brain/HIAC_v2_output/REBUILD/V1_celloracle"
dir.create(path.expand(OUT), recursive = TRUE, showWarnings = FALSE)
DEEP     <- c("HIGH4", "HIGH5", "HIGH6", "LOW6")
MIN_CNT  <- 10; MIN_N <- 6
NRAND    <- 2000
set.seed(1)

if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(path.expand(SEURAT_RDS))
DefaultAssay(obj) <- "RNA"
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident); m$.sr <- as.character(m$singleR_label)
cnt <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
is_cd8  <- grepl("CD8 T cells", m$.sr)
stratum <- ifelse(m$.sr == "Naive CD8 T cells", "naive", "memory")

qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR = dplyr::first(mGFR), .groups = "drop") %>% as.data.frame()
qc$batch <- factor(ifelse(qc$.donor %in% DEEP, "Deep", "Shallow"), levels = c("Shallow", "Deep"))
qc$group <- factor(ifelse(qc$mGFR >= 50, "HIGH", "LOW"), levels = c("HIGH", "LOW"))

## ---- 通用：建 pseudobulk 并跑 DESeq2，返回想要的那个系数 ----
fit <- function(cells, min_cell, drop_donor = NULL, coef = "group_LOW_vs_HIGH") {
  ds <- sort(unique(m$.donor[cells]))
  ds <- setdiff(ds, drop_donor)
  ok <- ds[vapply(ds, function(d) sum(cells & m$.donor == d) >= min_cell, TRUE)]
  if (length(ok) < 5) return(NULL)
  PB <- vapply(ok, function(d)
    Matrix::rowSums(cnt[, cells & m$.donor == d, drop = FALSE]), numeric(nrow(cnt)))
  cd <- qc[match(ok, qc$.donor), ]
  cd$batch <- droplevels(cd$batch); cd$group <- droplevels(cd$group)
  if (nlevels(cd$group) < 2) return(NULL)
  PB <- round(PB[rowSums(PB >= MIN_CNT) >= min(MIN_N, ncol(PB)), , drop = FALSE])
  full <- nlevels(cd$batch) == 2 && qr(model.matrix(~ batch + group, cd))$rank == 3
  form <- if (full) ~ batch + group else ~ group
  dds <- DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(PB, cd, form), quiet = TRUE)
  if (!coef %in% DESeq2::resultsNames(dds)) return(NULL)
  r <- as.data.frame(DESeq2::results(dds, name = coef)); r$gene <- rownames(r)
  list(de = r, cd = cd, form = deparse(form), n = length(ok),
       nH = sum(cd$group == "HIGH"), nL = sum(cd$group == "LOW"),
       donors = ok, names = DESeq2::resultsNames(dds))
}
g1 <- function(f, g = "BACH2") if (is.null(f) || !(g %in% f$de$gene)) NULL else f$de[f$de$gene == g, ]

NAI <- fit(is_cd8 & stratum == "naive", 20)
MEM <- fit(is_cd8 & stratum == "memory", 20)
cat(sprintf("\nnaive  层：%d 供者（%dH/%dL）%s  模型 %s\n", NAI$n, NAI$nH, NAI$nL,
            paste0("[", paste(NAI$donors, collapse = ","), "]"), NAI$form))
cat(sprintf("memory 层：%d 供者（%dH/%dL）模型 %s\n", MEM$n, MEM$nH, MEM$nL, MEM$form))
cat(sprintf("  可用系数(naive): %s\n", paste(NAI$names, collapse = ", ")))
b0 <- g1(NAI)
cat(sprintf("\n基准：naive 层 BACH2 log2FC %+.2f  stat %+.2f  P %.3g  padj %.3g\n",
            b0$log2FoldChange, b0$stat, b0$pvalue, b0$padj))

## ============================================================
## 检验 1 —— naive 的 group 效应是不是一条深度味道的轴
## ============================================================
cat("\n", strrep("=", 72), "\n", sep = "")
cat("检验 1：naive 的 group 系数 vs memory 的 batch 系数（深度轴）\n")
cat(strrep("=", 72), "\n", sep = "")
MEMB <- fit(is_cd8 & stratum == "memory", 20, coef = "batch_Deep_vs_Shallow")
if (is.null(MEMB)) {
  cat("memory 层拿不到 batch 系数（模型里没有批次项），检验 1 跳过。\n")
} else {
  j <- intersect(NAI$de$gene, MEMB$de$gene)
  x <- MEMB$de$log2FoldChange[match(j, MEMB$de$gene)]   # Deep vs Shallow
  y <- NAI$de$log2FoldChange[match(j, NAI$de$gene)]     # LOW vs HIGH (naive)
  keep <- is.finite(x) & is.finite(y)
  j <- j[keep]; x <- x[keep]; y <- y[keep]
  rho <- cor(x, y, method = "spearman")
  ct <- suppressWarnings(cor.test(x, y, method = "spearman"))
  cat(sprintf("共用基因 %d 个。Spearman(naive group log2FC, memory batch log2FC) rho = %+.3f  P = %.3g\n",
              length(j), rho, ct$p.value))
  cat("  rho 强负 = LOW 组在 naive 里看起来像『浅测序』，即这条 group 轴带着深度味道。\n")
  lmf <- lm(y ~ x)
  res <- residuals(lmf)
  cat(sprintf("  线性回归 R2 = %.3f（group 效应里能被深度轴解释的比例）\n",
              summary(lmf)$r.squared))
  i <- which(j == "BACH2")
  if (length(i)) {
    z <- (res[i] - mean(res)) / sd(res)
    pr <- mean(abs(res) >= abs(res[i]))
    cat(sprintf("\n  BACH2：group log2FC %+.2f，深度轴预测值 %+.2f，残差 %+.2f（z = %+.2f）\n",
                y[i], fitted(lmf)[i], res[i], z))
    cat(sprintf("  残差绝对值的分位：BACH2 在最极端的 %.2f%% 内（%d/%d 个基因残差更大）\n",
                100 * pr, sum(abs(res) >= abs(res[i])), length(res)))
    cat("  读法：残差 z 仍然很大（|z|>3）且分位极端 -> BACH2 不是深度轴，站得住。\n")
    cat("        残差缩到和一般基因差不多 -> BACH2 就是那条长基因/深度轴，撤。\n")
  }
  # 那批长基因作为内置对照
  LONG <- c("UTRN", "AHNAK", "DOCK2", "DOCK9", "DOCK10", "MACF1", "SMCHD1",
            "ANKRD11", "VPS13C", "TMEM131L", "MAML2", "PACS1", "KAT6B", "SMARCA5")
  cat("\n  内置对照 —— V1b 里和 BACH2 同幅度下调的那批长基因：\n")
  cat(sprintf("  %-11s %9s %9s %9s %8s\n", "gene", "group", "depth预测", "残差", "z"))
  for (g in c("BACH2", intersect(LONG, j))) {
    i2 <- which(j == g)
    if (length(i2)) cat(sprintf("  %-11s %+9.2f %+9.2f %+9.2f %+8.2f%s\n", g, y[i2],
                                fitted(lmf)[i2], res[i2], (res[i2] - mean(res)) / sd(res),
                                ifelse(g == "BACH2", "   <<<", "")))
  }
  cat("  若这批长基因的残差都塌掉而 BACH2 的残差还在 -> BACH2 与它们不同源。\n")
  cat("  若 BACH2 的残差和它们一样塌掉 -> 同一条轴，BACH2 撤。\n")
}

## ============================================================
## 检验 2 —— 留一供者
## ============================================================
cat("\n", strrep("=", 72), "\n", sep = "")
cat("检验 2：留一供者（naive 层）\n")
cat(strrep("=", 72), "\n", sep = "")
cat(sprintf("%-9s %-7s %9s %9s %11s %9s\n", "去掉", "组", "log2FC", "stat", "P", "n"))
loo <- data.frame()
for (d in NAI$donors) {
  f <- fit(is_cd8 & stratum == "naive", 20, drop_donor = d)
  b <- g1(f)
  if (is.null(b)) { cat(sprintf("%-9s %-7s  —— 模型不可估\n", d,
                                as.character(qc$group[qc$.donor == d]))); next }
  cat(sprintf("%-9s %-7s %+9.2f %+9.2f %11.3g %9d%s\n", d,
              as.character(qc$group[qc$.donor == d]),
              b$log2FoldChange, b$stat, b$pvalue, f$n,
              ifelse(b$pvalue > 0.05, "  <- 掉出显著", "")))
  loo <- rbind(loo, data.frame(drop = d, lfc = b$log2FoldChange, P = b$pvalue))
}
if (nrow(loo)) {
  cat(sprintf("\nlog2FC 范围 %+.2f ~ %+.2f（全数据 %+.2f）；P>0.05 的留一轮次 %d/%d\n",
              min(loo$lfc), max(loo$lfc), b0$log2FoldChange, sum(loo$P > 0.05), nrow(loo)))
  cat("  任一轮次掉出显著 = 单供者驱动，只能写成『受单个供者影响』。\n")
}

## ============================================================
## 检验 3 —— 放宽细胞门槛，让掉队的 LOW 回来
## ============================================================
cat("\n", strrep("=", 72), "\n", sep = "")
cat("检验 3：细胞门槛敏感性（信息性缺失）\n")
cat(strrep("=", 72), "\n", sep = "")
cat(sprintf("%-10s %7s %7s %9s %9s %11s\n", "门槛", "n", "H/L", "log2FC", "stat", "P"))
for (mc in c(30, 20, 10, 5, 2)) {
  f <- fit(is_cd8 & stratum == "naive", mc)
  b <- g1(f)
  if (is.null(b)) { cat(sprintf("%-10d  —— 不可估\n", mc)); next }
  cat(sprintf("%-10d %7d %7s %+9.2f %+9.2f %11.3g\n", mc, f$n,
              sprintf("%d/%d", f$nH, f$nL), b$log2FoldChange, b$stat, b$pvalue))
}
cat("  门槛放到 2 时 12 个供者全在，但 LOW5 只有 2 个 naive 细胞，\n")
cat("  它的 pseudobulk 基本是噪声 —— 这一行看方向，不看 P。\n")

## ============================================================
## 检验 4 —— 丰度匹配的经验 P
## ============================================================
cat("\n", strrep("=", 72), "\n", sep = "")
cat("检验 4：丰度匹配背景下 BACH2 的经验 P（naive 层）\n")
cat(strrep("=", 72), "\n", sep = "")
de <- NAI$de[!is.na(NAI$de$stat) & !is.na(NAI$de$baseMean), ]
bm <- log2(de$baseMean + 1)
dec <- cut(bm, unique(quantile(bm, 0:10 / 10)), include.lowest = TRUE, labels = FALSE)
i <- which(de$gene == "BACH2")
pool <- de$stat[dec == dec[i] & de$gene != "BACH2"]
cat(sprintf("BACH2 baseMean %.1f -> 第 %d 丰度层，同层 %d 个基因\n",
            de$baseMean[i], dec[i], length(pool)))
cat(sprintf("同层 stat 中位 %+.3f，|stat| 中位 %.3f；BACH2 stat %+.3f\n",
            median(pool), median(abs(pool)), de$stat[i]))
cat(sprintf("经验 P（同丰度层中 |stat| 不小于 BACH2 的比例）= %.4f  （%d/%d）\n",
            (1 + sum(abs(pool) >= abs(de$stat[i]))) / (1 + length(pool)),
            sum(abs(pool) >= abs(de$stat[i])), length(pool)))
cat(sprintf("全部 %d 基因中 |stat| 不小于 BACH2 的：%d（%.2f%%）\n",
            nrow(de), sum(abs(de$stat) >= abs(de$stat[i])),
            100 * mean(abs(de$stat) >= abs(de$stat[i]))))

## ---- 汇总 ----
cat("\n", strrep("=", 72), "\n", sep = "")
cat("四个读数一起看（判读标准写在脚本顶上，不要改）\n")
cat(strrep("=", 72), "\n", sep = "")
cat("  1. 深度轴残差：BACH2 的 |z| 还大吗？那批长基因塌了吗？\n")
cat("  2. 留一：8 轮里有没有掉出显著？\n")
cat("  3. 门槛：20 -> 10 -> 5 方向和幅度稳吗？\n")
cat("  4. 匹配经验 P：<0.01 才算真的突出。\n")
cat("\n  四条都过 -> BACH2 可以作为 naive CD8 内部的单细胞调控变化写进正文，\n")
cat("              并且是目前整条 BACH2 线上唯一不依赖 ATAC 的硬证据。\n")
cat("  1 或 4 不过 -> 它是长基因/深度轴，撤掉，BACH2 整条线回到『bulk 下降，\n")
cat("              无法与构成和深度分离』。\n")
cat("  2 或 3 不过 -> 写成『方向一致但受单供者/门槛影响』，只进补充。\n")
if (!is.null(NAI)) write.csv(NAI$de[order(NAI$de$pvalue), ],
  file.path(path.expand(OUT), "V1c_naive_DEG.csv"), row.names = FALSE)
cat(sprintf("\n写入 %s\n", OUT))
