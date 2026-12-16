# ============================================================
# V1 — 导出 CD8 细胞，供 CellOracle 做 BACH2 虚拟扰动
#
# 为什么是 CellOracle 而不是 Squidiff
# ------------------------------------
# Squidiff 是扩散模型，它学的是「扰动 -> 响应」这个映射，需要带扰动标签的
# 训练数据（处理/未处理、剂量梯度、或时间序列）才能学到响应流形。我们是
# 12 人的观察性队列，没有任何扰动。拿我们的数据训练它，等于让模型在从未
# 见过 BACH2 扰动的情况下外推——输出会长得像结果，但里面不含信息。
#
# CellOracle 用的恰好是我们手上有的东西：
#   (1) base GRN —— 哪个 TF 在哪个基因的启动子上有 motif。来自序列，
#       完全不经过我们的表达数据，所以不循环。
#   (2) 在我们的 scRNA 上拟合这些边的方向和权重（正则化线性回归）。
#   (3) 把 BACH2 置 0（敲低）或抬到高分位（过表达），沿网络传播 3 轮，
#       看细胞在状态空间里往哪边动。
#
# 这一版用 CellOracle 自带的人类启动子 base GRN，不需要我们自己的 ATAC，
# 因此装起来轻（不用 gimmemotifs 扫 motif）。要不要换成我们自己 ATAC 建的
# base GRN 是第二步的事，等第一步出结果再说 —— 而且我们的 ATAC 只有 2v2，
# 用它建网络会把样本量问题带进来。
#
# ⚠ 这个分析能回答什么、不能回答什么
#   能：BACH2 水平降低时，网络预测细胞状态往 stem 还是 effector 方向移动，
#       以及哪些基因跟着动。是**方向性**预测。
#   不能：定量。它不会告诉你"BACH2 降 3.8 倍使 PRDM1 升高 X 倍"。
#   必须对冲的循环：边的权重是在我们自己的 RNA 上拟合的，所以 BACH2 的
#       "靶基因"包含了任何与 BACH2 共变的东西（含批次、亚群构成）。
#       V2 脚本里用**表达量与网络度匹配的随机 TF**做阴性对照，用
#       **TCF7 / PRDM1 / TBX21（方向已知）**做阳性对照来堵这个口。
#       这是 F13 的教训：对照必须在跑之前就放进去，让检验有机会失败。
#
# 自足运行。贴进 R，约 1-2 分钟。
# ============================================================
cat("\n>>> V1 export CD8 for CellOracle <<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(dplyr)
})

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT        <- "~/brain/HIAC_v2_output/REBUILD/V1_celloracle"
dir.create(path.expand(OUT), recursive = TRUE, showWarnings = FALSE)

DEEP      <- c("HIGH4", "HIGH5", "HIGH6", "LOW6")   # 深测序批次
MIN_CELLS <- 10      # 基因至少在这么多 CD8 细胞里检出才导出
set.seed(1)

## ---------------- 读对象，取 CD8 ----------------
if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(path.expand(SEURAT_RDS))
DefaultAssay(obj) <- "RNA"
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident)
m$.sr    <- as.character(m$singleR_label)

is_cd8 <- grepl("CD8 T cells", m$.sr)
cat(sprintf("CD8 细胞 %d / 全部 %d\n", sum(is_cd8), nrow(m)))
if (sum(is_cd8) < 200) stop("CD8 细胞太少，检查 singleR_label 的取值")

cnt <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
cnt <- cnt[, is_cd8, drop = FALSE]
keep <- Matrix::rowSums(cnt > 0) >= MIN_CELLS
cat(sprintf("基因 %d -> %d（至少在 %d 个 CD8 细胞里检出）\n",
            nrow(cnt), sum(keep), MIN_CELLS))
cnt <- cnt[keep, , drop = FALSE]
cnt <- as(cnt, "dgCMatrix")

## ---------------- 细胞层 metadata ----------------
mm <- m[is_cd8, , drop = FALSE]
md <- data.frame(
  cell    = colnames(cnt),
  donor   = mm$.donor,
  singleR = mm$.sr,
  mGFR    = suppressWarnings(as.numeric(mm$mGFR)),
  stringsAsFactors = FALSE)
md$cluster <- ifelse(md$singleR == "Naive CD8 T cells", "CD8_naive", "CD8_memory")
md$batch   <- ifelse(md$donor %in% DEEP, "Deep", "Shallow")
md$group   <- ifelse(!is.na(md$mGFR) & md$mGFR >= 50, "HIGH", "LOW")
md$nCount  <- Matrix::colSums(cnt)
md$nFeature<- Matrix::colSums(cnt > 0)

cat("\n按批次 x 组 x 亚群的细胞数：\n")
print(table(md$batch, md$group, md$cluster))
cat("\n每个供者的 CD8 细胞数与中位检出基因数：\n")
print(md %>% dplyr::group_by(donor) %>%
        dplyr::summarise(n = dplyr::n(), mGFR = dplyr::first(mGFR),
                         batch = dplyr::first(batch),
                         med_genes = median(nFeature),
                         naive_frac = round(mean(cluster == "CD8_naive"), 3),
                         .groups = "drop") %>% as.data.frame())

## ---------------- BACH2 在不在、够不够 ----------------
if (!"BACH2" %in% rownames(cnt)) {
  stop("BACH2 不在导出的基因里 —— 它在 CD8 中的检出细胞数低于 ", MIN_CELLS,
       "，虚拟扰动无法做。先确认 BACH2 的检出率。")
}
b <- cnt["BACH2", ]
cat(sprintf("\nBACH2：在 %d/%d (%.1f%%) 个 CD8 细胞中检出，均值 counts %.3f\n",
            sum(b > 0), length(b), 100 * mean(b > 0), mean(b)))
cat(sprintf("  naive  中检出率 %.1f%%，memory 中 %.1f%%\n",
            100 * mean(b[md$cluster == "CD8_naive"] > 0),
            100 * mean(b[md$cluster == "CD8_memory"] > 0)))
cat(sprintf("  HIGH   中检出率 %.1f%%，LOW    中 %.1f%%\n",
            100 * mean(b[md$group == "HIGH"] > 0),
            100 * mean(b[md$group == "LOW"] > 0)))
cat("  （检出率 <5% 时 kNN 填补后的 BACH2 值基本是邻居的平均，\n")
cat("    扰动会打在一个几乎没有信号的基因上，这时结果不要用。）\n")

## ---------------- 对照 TF 在不在 ----------------
CTRL_POS <- c("TCF7", "LEF1", "FOXO1", "PRDM1", "TBX21", "ZEB2")
cat(sprintf("\n阳性对照 TF 的在位情况：%s\n",
            paste(sprintf("%s=%s", CTRL_POS,
                          ifelse(CTRL_POS %in% rownames(cnt), "有", "缺")),
                  collapse = "  ")))

## ---------------- 写文件 ----------------
Matrix::writeMM(cnt, file.path(path.expand(OUT), "cd8_counts.mtx"))
write.table(rownames(cnt), file.path(path.expand(OUT), "cd8_genes.txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(colnames(cnt), file.path(path.expand(OUT), "cd8_cells.txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)
write.csv(md, file.path(path.expand(OUT), "cd8_meta.csv"), row.names = FALSE)

cat(sprintf("\n写入 %s\n", OUT))
cat("  cd8_counts.mtx / cd8_genes.txt / cd8_cells.txt / cd8_meta.csv\n")
cat("\n下一步：在同一台机器上跑 V2_celloracle_bach2.py\n")
cat("  安装（conda 最稳）：\n")
cat("    conda create -n oracle -c conda-forge python=3.10 -y\n")
cat("    conda activate oracle && pip install celloracle scanpy\n")
cat("  或者直接 pip install celloracle scanpy（Linux 上通常也能装上）\n")
