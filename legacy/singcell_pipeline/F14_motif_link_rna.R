# ============================================================
# F14 — motif → peak-gene link → RNA。对 ATAC 提名的非循环检验。
#
# 问题：ATAC 提名了 NF-kB(REL/RELA/NFKB2)、ATF4、TBX21/RUNX3 在打开区富集，
# AP-1/TRE 在关闭区富集。但"motif 富集"只说明这些位点在动，不说明它们驱动表型。
#
# 本脚本问一个能用 n=12 的 RNA 回答的问题：
#   **带某个 motif 的差异可及区域，它们连到的基因，在 RNA 里是不是比
#     同方向但不带这个 motif 的连接基因动得更多？**
#
# 为什么这不循环：
#   - motif 来自序列匹配，完全不经过表达数据
#   - 内部对照是"同样是 opening peak 的连接基因，只是不带这个 motif"
#   - 推断落在 RNA 侧（n=12，批次校正），ATAC 只用来**选区域**，不承担统计
#
# 另外检验一个假说（本脚本的主要新内容）：
#   BACH2 结合 TRE 位点(TGACTCA)，与 AP-1 共用 motif，且是 AP-1 在该位点的
#   竞争性抑制因子。F4 记录的"AP-1 富集在 closing peaks(fold 2.3, P 1e-96)
#   而 RNA 里 FOS/JUN 上调"这个不一致，可能根本是 **BACH2 位点随 BACH2
#   下调而关闭**。若成立，BACH2 转录下调(-1.91) + BACH2 位点有 closing peak
#   + 全基因组 TRE 位点关闭 三者一次对上。
#
# ⚠ scATAC 仅 2 vs 2。所有 peak 层面的 P 值是**跨 peak**的，不是供者级，
#   图注与正文必须如此标注。本脚本不报任何 ATAC 的供者级统计。
#
# 自足运行（自己读对象和 RNA DEG）。贴进 R，约 5-10 分钟。
# ============================================================
cat("\n>>> F14 motif -> link -> RNA <<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Signac); library(Matrix); library(dplyr)
})

ATAC_RDS <- "~/brain/HIAC_v2_output/05_scATAC/44G_atac_with_links.rds"
RNA_DEG  <- "~/brain/HIAC_v2_output/REBUILD/F3_v12/F3_CD8_DEG_batch_group.csv"
OUT      <- "~/brain/HIAC_v2_output/REBUILD/F14"
dir.create(path.expand(OUT), recursive = TRUE, showWarnings = FALSE)
SCORE_MIN <- 0.30
NTOP      <- 2000          # 每个方向取多少 peak，与 F4_DAR_motif.R 一致
set.seed(1)

## ---------------- RNA：n=12，批次校正，推断的落点 ----------------
if (!file.exists(path.expand(RNA_DEG)))
  stop("找不到 ", RNA_DEG, " —— 先跑 F3_figure_v12.R")
rna <- read.csv(path.expand(RNA_DEG), stringsAsFactors = FALSE)
rna <- rna[!is.na(rna$stat), ]
tstat <- setNames(rna$stat, rna$gene)
cat(sprintf("RNA: %d 个基因（CD8 pseudobulk, ~ batch + group, n=12）\n", length(tstat)))

## ---------------- ATAC：只用来选区域 ----------------
if (!exists("aobj") || !inherits(aobj, "Seurat")) aobj <- readRDS(path.expand(ATAC_RDS))
DefaultAssay(aobj) <- "ATAC"
md <- aobj@meta.data
md$.donor <- as.character(md$sample); md$.lab <- as.character(md$predicted.id)
sel <- which(grepl("CD8", md$.lab) & md$prediction.score.max >= SCORE_MIN)
dn  <- md$.donor[sel]
grp <- setNames(as.character(md$group)[sel], dn)[unique(dn)]
cat(sprintf("CD8 细胞 %d，供者 %d（%s）\n", length(sel), length(unique(dn)),
            paste(sprintf("%s=%s", names(grp), grp), collapse = " ")))

pk <- tryCatch(GetAssayData(aobj, assay = "ATAC", layer = "counts"),
               error = function(e) GetAssayData(aobj, assay = "ATAC", slot = "counts"))
cells <- colnames(aobj)[sel]
PB <- vapply(unique(dn), function(d)
  Matrix::rowSums(pk[, cells[dn == d], drop = FALSE]), numeric(nrow(pk)))
PB <- PB[rowSums(PB > 0) == ncol(PB), , drop = FALSE]      # 四个供者都测到的 peak
CPM <- log2(t(t(PB) / colSums(PB)) * 1e6 + 1)
hi <- names(grp)[grp == "HIGH"]; lo <- names(grp)[grp == "LOW"]
fc <- rowMeans(CPM[, lo, drop = FALSE]) - rowMeans(CPM[, hi, drop = FALSE])
cat(sprintf("peak: %d 个在四个供者中均检出；log2FC 中位 %+.3f\n", length(fc), median(fc)))

opening <- names(sort(fc, decreasing = TRUE))[seq_len(min(NTOP, sum(fc > 0)))]
closing <- names(sort(fc))[seq_len(min(NTOP, sum(fc < 0)))]
cat(sprintf("opening %d，closing %d\n", length(opening), length(closing)))

## ---------------- motif 匹配矩阵 ----------------
M <- tryCatch(GetMotifData(aobj, assay = "ATAC", layer = "data"),
              error = function(e) GetMotifData(aobj, assay = "ATAC", slot = "data"))
mm <- Signac::Motifs(aobj[["ATAC"]])@motif.names
id2name <- setNames(toupper(unlist(mm)), names(mm))
M <- M[intersect(rownames(M), rownames(CPM)), , drop = FALSE]
cat(sprintf("motif 矩阵 %d peaks x %d motifs\n", nrow(M), ncol(M)))

ids_of <- function(pat) {
  i <- names(id2name)[grepl(pat, id2name)]
  intersect(i, colnames(M))
}
GRP <- list(
  NFKB  = ids_of("^(REL|RELA|RELB|NFKB1|NFKB2)$"),
  ATF4  = ids_of("^ATF4$"),
  TBX_RUNX = ids_of("^(TBX21|RUNX1|RUNX2|RUNX3)$"),
  BACH  = ids_of("^BACH[12]$"),
  AP1   = ids_of("^(FOS|FOSB|FOSL1|FOSL2|JUN|JUNB|JUND|BATF|BATF3|ATF3|JDP2)$"))
for (k in names(GRP))
  cat(sprintf("  %-9s %2d 个 motif: %s\n", k, length(GRP[[k]]),
              paste(unique(id2name[GRP[[k]]]), collapse = "/")))
has_motif <- function(ids) {
  if (!length(ids)) return(setNames(rep(FALSE, nrow(M)), rownames(M)))
  setNames(Matrix::rowSums(M[, ids, drop = FALSE]) > 0, rownames(M))
}

## ---------------- 1. motif 在 opening / closing 里的富集 ----------------
# 超几何，背景 = 全部检出的 peak。⚠ 跨 peak 的 P，不是供者级。
enr <- do.call(rbind, lapply(names(GRP), function(k) {
  hit <- has_motif(GRP[[k]]); bg <- sum(hit); N <- length(hit)
  do.call(rbind, lapply(c("opening", "closing"), function(dir) {
    s <- intersect(if (dir == "opening") opening else closing, names(hit))
    x <- sum(hit[s])
    data.frame(motif = k, direction = dir, n_set = length(s), n_hit = x,
               frac_set = x / length(s), frac_bg = bg / N,
               fold = (x / length(s)) / (bg / N),
               P = phyper(x - 1, bg, N - bg, length(s), lower.tail = FALSE),
               stringsAsFactors = FALSE) })) }))
write.csv(enr, file.path(path.expand(OUT), "F14_motif_enrichment.csv"), row.names = FALSE)
cat("\n=============== 1. motif 富集（跨 peak，非供者级）===============\n")
cat(sprintf("%-9s %-8s %6s %6s %7s %7s %10s\n",
            "motif", "方向", "n_set", "n_hit", "frac", "fold", "P"))
for (i in seq_len(nrow(enr))) with(enr[i, ], cat(sprintf(
  "%-9s %-8s %6d %6d %7.3f %7.2f %10.3g%s\n",
  motif, direction, n_set, n_hit, frac_set, fold, P,
  ifelse(P < 0.001 & fold > 1, "  <<", ""))))

cat("\n  BACH2 假说的读法：若 BACH 在 closing 里富集且 fold 与 AP1 接近，\n")
cat("  则 F4 记录的『AP-1 富集在 closing』很可能是共用 TRE 位点的 BACH2 位点关闭，\n")
cat("  与 BACH2 转录下调(-1.91)、BACH2 位点自身的 closing peak 三者一致。\n")

## ---------------- 2. 连接基因的 RNA 变化：带 motif vs 不带 ----------------
lk <- as.data.frame(Links(aobj[["ATAC"]]))
lk <- lk[!is.na(lk$gene) & lk$gene != "" & lk$peak %in% rownames(M), c("peak", "gene", "score")]
cat(sprintf("\npeak-gene links: %d 条，涉及 %d 个基因\n", nrow(lk), length(unique(lk$gene))))

link_test <- function(ids, dir, label) {
  s <- intersect(if (dir == "opening") opening else closing, rownames(M))
  L <- lk[lk$peak %in% s, ]
  if (!nrow(L)) return(NULL)
  hit <- has_motif(ids)
  L$with <- hit[L$peak]
  # 一个基因只算一次：只要它有任一条带 motif 的连接就算 with
  g <- L %>% dplyr::group_by(gene) %>%
    dplyr::summarise(with = any(with), .groups = "drop")
  g$t <- tstat[g$gene]
  g <- g[!is.na(g$t), ]
  a <- g$t[g$with]; b <- g$t[!g$with]
  if (length(a) < 5 || length(b) < 5) return(
    data.frame(set = label, direction = dir, n_with = length(a), n_without = length(b),
               med_with = NA, med_without = NA, P = NA, stringsAsFactors = FALSE))
  data.frame(set = label, direction = dir, n_with = length(a), n_without = length(b),
             med_with = median(a), med_without = median(b),
             P = suppressWarnings(wilcox.test(a, b)$p.value), stringsAsFactors = FALSE)
}
tests <- rbind(
  link_test(GRP$NFKB,     "opening", "NFKB"),
  link_test(GRP$ATF4,     "opening", "ATF4"),
  link_test(GRP$TBX_RUNX, "opening", "TBX21/RUNX"),
  link_test(GRP$BACH,     "closing", "BACH"),
  link_test(GRP$AP1,      "closing", "AP-1"))
write.csv(tests, file.path(path.expand(OUT), "F14_link_rna.csv"), row.names = FALSE)

cat("\n====== 2. 连接基因的 RNA 变化：带 motif vs 同方向不带 motif ======\n")
cat(sprintf("%-12s %-8s %7s %9s %9s %10s %9s\n",
            "motif", "方向", "n(带)", "n(不带)", "中位t(带)", "中位t(不带)", "P"))
for (i in seq_len(nrow(tests))) with(tests[i, ], cat(sprintf(
  "%-12s %-8s %7d %9d %9.3f %10.3f %9.4f%s\n",
  set, direction, n_with, n_without, med_with, med_without, P,
  ifelse(!is.na(P) & P < 0.05, "  *", ""))))

cat("\n  读法：RNA 的 t 统计量，正 = 低 mGFR 时更高。\n")
cat("  opening + 带 motif 的连接基因若中位 t 显著高于不带的 → 该 motif 的\n")
cat("  可及性变化确实带动了它连接的基因。closing + BACH 则应显著更低。\n")
cat("  不显著 → 这个 motif 的富集没有转录层面的后果，提名止步于提名。\n")

cat(sprintf("\n写入 %s\n", OUT))
