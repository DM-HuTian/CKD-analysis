# ============================================================
# V1b — BACH2 的下降是调控还是构成？
#        （跑 CellOracle 之前的决定性前置检验）
#
# 为什么必须先做这个
# ------------------
# V1 的三个数：BACH2 在 naive 里检出 18.0%，memory 里 4.5%（4 倍差）；
# HIGH 组 naive 占 31.6%，LOW 组 22.9%。所以"bulk CD8 里 BACH2 降 3.8 倍"
# 与三种情形完全相容：
#   (a) 单细胞水平真的下调
#   (b) 单细胞程序不变，只是细胞构成往 memory 偏
#   (c) 两者混合
# 文献（BACH2 在 naive 最高、TEMRA 最低）让 (b) 成为一个必须排除的解释，
# 而不是一个可以搁置的脚注。审稿人一定会问。
#
# 检验设计
# --------
# 主检验（决定性）：**只在 memory 细胞里**比 LOW vs HIGH。
#   memory 层 12 个供者全在，细胞 2790 个，深浅批次都有，~ batch + group
#   可识别。如果 BACH2 在固定的细胞类型内部仍然降低，那就不是构成。
#   这个问法也避开了中介问题：我们假设 BACH2↓ 导致 naive 丢失，所以
#   把 naive 比例当协变量去调整，会把要找的因果通路本身调掉。
#
# 次检验：naive 层同样做一遍（但 LOW1/LOW5/LOW6 的 naive 细胞太少会掉队，
#   功效有限，只作参考）。
#
# 第三个检验（带警告）：整个 CD8 上 ~ batch + naive_frac + group。
#   它回答"BACH2 的下降有没有超出 naive 丢失能解释的部分"，但因为
#   naive_frac 很可能是 BACH2 的下游中介，这个调整是**保守到可能过头**的。
#   报出来，但不作为否定依据。
#
# 同时把 stem/terminal 模块一起带上：如果整个模块同向移动，构成的
# 解释力更强；如果 BACH2 比模块其余成员降得更多，指向单细胞调控。
#
# 自足运行（会复用 session 里的 obj）。贴进 R，约 2-4 分钟。
# ============================================================
cat("\n>>> V1b BACH2：调控 vs 构成 <<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(dplyr); library(DESeq2)
})

SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT        <- "~/brain/HIAC_v2_output/REBUILD/V1_celloracle"
dir.create(path.expand(OUT), recursive = TRUE, showWarnings = FALSE)

DEEP     <- c("HIGH4", "HIGH5", "HIGH6", "LOW6")
MIN_CELL <- 20          # 一个供者在某层里至少要有这么多细胞
MIN_DON  <- 8           # 一层至少要有这么多供者才做检验
MIN_CNT  <- 10; MIN_N <- 6   # 与 F3 一致的 pseudobulk 基因过滤
set.seed(1)

STEM <- c("TCF7", "LEF1", "SELL", "CCR7", "IL7R", "CD27", "CD28", "FOXO1",
          "MYB", "BACH2", "MAL", "LRRN3", "NOSIP", "ACTN1", "TXK")
TERM <- c("PRDM1", "TBX21", "ZEB2", "KLRG1", "GZMB", "GZMH", "GNLY", "PRF1",
          "NKG7", "FGFBP2", "CX3CR1", "KLRD1", "EOMES", "GZMA", "ADGRG1")

## ---------------- 数据 ----------------
if (!exists("obj") || !inherits(obj, "Seurat")) obj <- readRDS(path.expand(SEURAT_RDS))
DefaultAssay(obj) <- "RNA"
m <- obj@meta.data
m$.donor <- as.character(m$orig.ident)
m$.sr    <- as.character(m$singleR_label)
cnt <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))

is_cd8  <- grepl("CD8 T cells", m$.sr)
stratum <- ifelse(m$.sr == "Naive CD8 T cells", "naive", "memory")

qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR = dplyr::first(mGFR), .groups = "drop") %>% as.data.frame()
qc$batch <- factor(ifelse(qc$.donor %in% DEEP, "Deep", "Shallow"),
                   levels = c("Shallow", "Deep"))
qc$group <- factor(ifelse(qc$mGFR >= 50, "HIGH", "LOW"), levels = c("HIGH", "LOW"))

# 每个供者的 naive 比例（协变量，也是 Fig 2 的表型）
nf <- sapply(qc$.donor, function(d) {
  j <- is_cd8 & m$.donor == d
  mean(stratum[j] == "naive") })
qc$naive_frac <- as.numeric(nf)

cat("\n供者表：\n")
print(qc[, c(".donor", "mGFR", "batch", "group", "naive_frac")], digits = 3)
cat(sprintf("\nnaive_frac 与 group 的关系：HIGH 均值 %.3f，LOW 均值 %.3f，Spearman(mGFR) rho=%.2f P=%.3f\n",
            mean(qc$naive_frac[qc$group == "HIGH"]), mean(qc$naive_frac[qc$group == "LOW"]),
            cor(qc$naive_frac, qc$mGFR, method = "spearman"),
            suppressWarnings(cor.test(qc$naive_frac, qc$mGFR, method = "spearman")$p.value)))
cat("  （两者相关但不共线，所以第三个模型可识别；不过见脚本顶上的中介警告。）\n")

## ---------------- BACH2 的原始可测量性 ----------------
cat("\n--- BACH2 的 pseudobulk 原始计数（能不能测得出来）---\n")
cat(sprintf("%-7s %6s %8s %8s %8s %8s\n", "donor", "batch", "n_mem", "B2_mem", "n_nai", "B2_nai"))
for (i in seq_len(nrow(qc))) {
  d <- qc$.donor[i]
  jm <- is_cd8 & m$.donor == d & stratum == "memory"
  jn <- is_cd8 & m$.donor == d & stratum == "naive"
  cat(sprintf("%-7s %6s %8d %8.0f %8d %8.0f\n", d, as.character(qc$batch[i]),
              sum(jm), sum(cnt["BACH2", jm]), sum(jn), sum(cnt["BACH2", jn])))
}
cat("  任一列若多数供者是 0-2，这一层的检验基本没有功效，如实说。\n")

## ---------------- pseudobulk + DESeq2 ----------------
pb_de <- function(cell_keep, extra = NULL, tag = "") {
  ds <- sort(unique(m$.donor[cell_keep]))
  ok <- ds[vapply(ds, function(d) sum(cell_keep & m$.donor == d) >= MIN_CELL, TRUE)]
  dropped <- setdiff(ds, ok)
  if (length(ok) < MIN_DON)
    return(list(ok = FALSE, msg = sprintf("%s：只有 %d 个供者过 %d 细胞线，不做",
                                          tag, length(ok), MIN_CELL)))
  PB <- vapply(ok, function(d)
    Matrix::rowSums(cnt[, cell_keep & m$.donor == d, drop = FALSE]), numeric(nrow(cnt)))
  cd <- qc[match(ok, qc$.donor), ]
  cd$batch <- droplevels(cd$batch); cd$group <- droplevels(cd$group)
  keep <- rowSums(PB >= MIN_CNT) >= MIN_N
  PB <- round(PB[keep, , drop = FALSE])
  b2_in <- "BACH2" %in% rownames(PB)

  terms <- c("batch", extra, "group")
  terms <- terms[terms != "batch" | nlevels(cd$batch) == 2]
  form <- as.formula(paste("~", paste(terms, collapse = " + ")))
  if (qr(model.matrix(form, cd))$rank < length(terms) + 1)
    form <- as.formula(paste("~", paste(setdiff(terms, "batch"), collapse = " + ")))

  d <- DESeq2::DESeqDataSetFromMatrix(PB, cd, form)
  r <- as.data.frame(DESeq2::results(DESeq2::DESeq(d, quiet = TRUE),
                                     name = "group_LOW_vs_HIGH"))
  r$gene <- rownames(r)
  list(ok = TRUE, de = r, cd = cd, form = deparse(form), n = length(ok),
       dropped = dropped, b2_in = b2_in,
       msg = sprintf("%s：%d 供者（%dH/%dL），%s，%d 基因%s",
                     tag, length(ok), sum(cd$group == "HIGH"), sum(cd$group == "LOW"),
                     deparse(form), nrow(PB),
                     if (length(dropped)) sprintf("；掉队 %s", paste(dropped, collapse = ",")) else ""))
}

show_gene <- function(res, g) {
  if (!res$ok || !(g %in% res$de$gene)) return(sprintf("  %-9s 未通过丰度过滤或缺失", g))
  r <- res$de[res$de$gene == g, ]
  sprintf("  %-9s baseMean %7.1f  log2FC %+6.2f  stat %+6.2f  P %8.3g  padj %8.3g",
          g, r$baseMean, r$log2FoldChange, r$stat, r$pvalue, r$padj)
}
show_module <- function(res, mod, nm) {
  s <- res$de$stat[res$de$gene %in% mod]; s <- s[!is.na(s)]
  g <- intersect(mod, res$de$gene)
  sprintf("  %-10s n=%2d  中位 stat %+.3f  (%d 正 / %d 负)", nm, length(s),
          median(s), sum(s > 0), sum(s < 0))
}

cat("\n", strrep("=", 72), "\n", sep = "")
cat("主检验 —— 只在 memory CD8 里。构成被固定住了。\n")
cat(strrep("=", 72), "\n", sep = "")
MEM <- pb_de(is_cd8 & stratum == "memory", tag = "memory")
cat(MEM$msg, "\n\n")
if (MEM$ok) {
  cat(show_gene(MEM, "BACH2"), "\n")
  cat("\n  同模块对照（stat 正 = 低 mGFR 时更高）：\n")
  cat(show_module(MEM, STEM, "stem"), "\n")
  cat(show_module(MEM, TERM, "terminal"), "\n")
  cat("\n  stem 模块逐基因：\n")
  for (g in intersect(STEM, MEM$de$gene)) cat(show_gene(MEM, g), "\n")
  write.csv(MEM$de[order(MEM$de$pvalue), ],
            file.path(path.expand(OUT), "V1b_DEG_memory.csv"), row.names = FALSE)
}

cat("\n", strrep("=", 72), "\n", sep = "")
cat("次检验 —— 只在 naive CD8 里（功效有限）\n")
cat(strrep("=", 72), "\n", sep = "")
NAI <- pb_de(is_cd8 & stratum == "naive", tag = "naive")
cat(NAI$msg, "\n\n")
if (NAI$ok) {
  cat(show_gene(NAI, "BACH2"), "\n")
  cat(show_module(NAI, STEM, "stem"), "\n")
  cat(show_module(NAI, TERM, "terminal"), "\n")
  write.csv(NAI$de[order(NAI$de$pvalue), ],
            file.path(path.expand(OUT), "V1b_DEG_naive.csv"), row.names = FALSE)
}

cat("\n", strrep("=", 72), "\n", sep = "")
cat("第三检验 —— 整个 CD8，把 naive 比例当协变量（保守，可能过头）\n")
cat(strrep("=", 72), "\n", sep = "")
ADJ <- pb_de(is_cd8, extra = "naive_frac", tag = "all CD8 + naive_frac")
cat(ADJ$msg, "\n\n")
if (ADJ$ok) {
  cat(show_gene(ADJ, "BACH2"), "\n")
  cat(show_module(ADJ, STEM, "stem"), "\n")
  cat(show_module(ADJ, TERM, "terminal"), "\n")
}
RAW <- pb_de(is_cd8, tag = "all CD8（不调整，对照 F3）")
cat("\n", RAW$msg, "\n", sep = "")
if (RAW$ok) cat(show_gene(RAW, "BACH2"), "\n")

## ---------------- 供者层的直观读数 ----------------
if (MEM$ok) {
  cat("\n--- memory 层 BACH2 的供者级 CPM 与 mGFR / naive 比例 ---\n")
  ok <- MEM$cd$.donor
  PBm <- vapply(ok, function(d)
    Matrix::rowSums(cnt[, is_cd8 & stratum == "memory" & m$.donor == d, drop = FALSE]),
    numeric(nrow(cnt)))
  cpm <- log2(1e6 * PBm["BACH2", ] / colSums(PBm) + 1)
  q <- MEM$cd
  cat(sprintf("%-7s %7s %7s %10s %11s\n", "donor", "mGFR", "batch", "naive_frac", "BACH2 lCPM"))
  for (i in seq_along(ok))
    cat(sprintf("%-7s %7.1f %7s %10.3f %11.3f\n", ok[i], q$mGFR[i],
                as.character(q$batch[i]), q$naive_frac[i], cpm[i]))
  sh <- q$batch == "Shallow"
  cat(sprintf("\n  全部 %d 供者   Spearman(BACH2, mGFR) rho=%+.2f P=%.3f\n",
              length(ok), cor(cpm, q$mGFR, method = "spearman"),
              suppressWarnings(cor.test(cpm, q$mGFR, method = "spearman")$p.value)))
  if (sum(sh) >= 6)
    cat(sprintf("  仅浅批次 %d 供者 Spearman(BACH2, mGFR) rho=%+.2f P=%.3f\n",
                sum(sh), cor(cpm[sh], q$mGFR[sh], method = "spearman"),
                suppressWarnings(cor.test(cpm[sh], q$mGFR[sh], method = "spearman")$p.value)))
  cat(sprintf("  Spearman(BACH2, naive_frac) rho=%+.2f  —— 若接近 0，构成解释被进一步削弱\n",
              cor(cpm, q$naive_frac, method = "spearman")))
}

## ---------------- 判读 ----------------
cat("\n", strrep("=", 72), "\n", sep = "")
cat("判读（跑之前定好的）\n")
cat(strrep("=", 72), "\n", sep = "")
b2 <- function(res) if (res$ok && "BACH2" %in% res$de$gene)
  res$de[res$de$gene == "BACH2", ] else NULL
rm_ <- b2(MEM)
cat("\nmemory 层 BACH2：")
if (is.null(rm_)) {
  cat("测不出来（未过丰度过滤）。\n")
  cat("  -> 构成这个解释无法在我们的数据里排除。BACH2 只能写成\n")
  cat("     'bulk CD8 水平降低，亚群构成的贡献无法分离'，并把它降级。\n")
  cat("  -> CellOracle 不要跑：BACH2 的细胞层信号不足以支撑扰动。\n")
} else if (rm_$log2FoldChange < 0 && rm_$pvalue < 0.05) {
  cat(sprintf("log2FC %+.2f, P %.3g —— 固定细胞类型内部仍然降低。\n",
              rm_$log2FoldChange, rm_$pvalue))
  cat("  -> 构成不是全部解释。BACH2 可以写成单细胞水平的调控变化。\n")
  cat("  -> CellOracle 值得跑（但仍用 Shallow 批次做主分析）。\n")
} else if (rm_$log2FoldChange < 0) {
  cat(sprintf("log2FC %+.2f, P %.3g —— 方向对，不显著。\n",
              rm_$log2FoldChange, rm_$pvalue))
  cat("  -> n=12 且 BACH2 稀疏，不显著不等于不存在，但也不能当证据。\n")
  cat("     写成'方向一致，分层后功效不足以确证'，并报出计数表。\n")
  cat("  -> CellOracle 可以作为探索跑，结论只能是方向性的，进补充材料。\n")
} else {
  cat(sprintf("log2FC %+.2f —— 方向反了。\n", rm_$log2FoldChange))
  cat("  -> 这是构成驱动的强证据：固定细胞类型后 BACH2 不降甚至升。\n")
  cat("  -> BACH2 作为驱动因子的说法要撤。CellOracle 不要跑。\n")
}
cat("\n（不管哪种结果，都不要回头调 MIN_CELL 或分层方式再试一遍。）\n")
cat(sprintf("\n写入 %s\n", OUT))
