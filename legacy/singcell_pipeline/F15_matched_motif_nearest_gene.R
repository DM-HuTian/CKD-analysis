# ============================================================
# F15 — 两件事
#
# A. 用**分层匹配的背景**重算 motif 富集，定下 F14 与 F4 的分歧。
#    F14 用全部 peak 做超几何，F4 用 Signac FindMotifs（GC 匹配背景）。
#    两者在 NF-kB / ATF4 上结论相反（F4: REL 1.14 P 0.017、ATF4 1.15 P 0.032
#    在 opening 富集；F14: 1.03 P 0.18、0.97 P 0.70）。NF-kB motif 偏 GC 富集，
#    对背景最敏感，所以必须匹配后再判。
#    本脚本抽 NBG 组背景 peak，逐组匹配 opening/closing 的
#    **宽度 × 平均可及性 × GC（若对象里有）** 分布，给经验 P。
#
# B. 用**最近基因**替代 peak-gene links。对象里的 links 只有 214 条、覆盖
#    12 个基因，任何检验都做不了。最近基因粗一些，但这是 DAR 注释的标准做法，
#    F4 本来也在用。
#    问题不变：**带某 motif 的差异可及区域，它们最近的基因在 RNA 里是不是
#    比同方向但不带该 motif 的基因动得更多？** 内部对照就在集合内部。
#
# 关键设计：**两个方向都测**。BACH 应当只在 closing 显著（基因下调），
# 在 opening 不显著；NF-kB 若为真应当只在 opening 显著。一个 motif 在两个
# 方向都"显著"说明测的是别的东西。
#
# ⚠ scATAC 2 vs 2。所有 ATAC 侧的 P 是跨 peak 的，不是供者级。
#   推断落在 RNA 侧（n=12，批次校正）。
#
# 自足运行。贴进 R，约 10-20 分钟（背景抽样是主要开销）。
# ============================================================
cat("\n>>> F15 matched background + nearest gene <<<\n")
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Signac); library(Matrix); library(dplyr)
})

ATAC_RDS <- "~/brain/HIAC_v2_output/05_scATAC/44G_atac_with_links.rds"
RNA_DEG  <- "~/brain/HIAC_v2_output/REBUILD/F3_v12/F3_CD8_DEG_batch_group.csv"
OUT      <- "~/brain/HIAC_v2_output/REBUILD/F15"
dir.create(path.expand(OUT), recursive = TRUE, showWarnings = FALSE)
SCORE_MIN <- 0.30; NTOP <- 2000; NBG <- 2000
DIST <- c(promoter = 2000, regulatory = 50000)   # 最近基因的两个距离阈值
set.seed(1)

rna <- read.csv(path.expand(RNA_DEG), stringsAsFactors = FALSE)
rna <- rna[!is.na(rna$stat), ]
tstat <- setNames(rna$stat, rna$gene)

if (!exists("aobj") || !inherits(aobj, "Seurat")) aobj <- readRDS(path.expand(ATAC_RDS))
DefaultAssay(aobj) <- "ATAC"
md <- aobj@meta.data; md$.donor <- as.character(md$sample); md$.lab <- as.character(md$predicted.id)
sel <- which(grepl("CD8", md$.lab) & md$prediction.score.max >= SCORE_MIN)
dn <- md$.donor[sel]; cells <- colnames(aobj)[sel]
grp <- setNames(as.character(md$group)[sel], dn)[unique(dn)]

pk <- tryCatch(GetAssayData(aobj, assay = "ATAC", layer = "counts"),
               error = function(e) GetAssayData(aobj, assay = "ATAC", slot = "counts"))
PB <- vapply(unique(dn), function(d)
  Matrix::rowSums(pk[, cells[dn == d], drop = FALSE]), numeric(nrow(pk)))
PB <- PB[rowSums(PB > 0) == ncol(PB), , drop = FALSE]
CPM <- log2(t(t(PB) / colSums(PB)) * 1e6 + 1)
hi <- names(grp)[grp == "HIGH"]; lo <- names(grp)[grp == "LOW"]
fc <- rowMeans(CPM[, lo, drop = FALSE]) - rowMeans(CPM[, hi, drop = FALSE])
opening <- names(sort(fc, decreasing = TRUE))[seq_len(min(NTOP, sum(fc > 0)))]
closing <- names(sort(fc))[seq_len(min(NTOP, sum(fc < 0)))]
cat(sprintf("CD8 %d 细胞 / %d 供者；peak %d；opening %d closing %d\n",
            length(sel), length(unique(dn)), nrow(CPM), length(opening), length(closing)))

M <- tryCatch(GetMotifData(aobj, assay = "ATAC", layer = "data"),
              error = function(e) GetMotifData(aobj, assay = "ATAC", slot = "data"))
mm <- Signac::Motifs(aobj[["ATAC"]])@motif.names
id2name <- setNames(toupper(unlist(mm)), names(mm))
M <- M[intersect(rownames(M), rownames(CPM)), , drop = FALSE]
ids_of <- function(p) intersect(names(id2name)[grepl(p, id2name)], colnames(M))
GRP <- list(
  BACH     = ids_of("^BACH[12]$"),
  AP1      = ids_of("^(FOS|FOSB|FOSL1|FOSL2|JUN|JUNB|JUND|BATF|BATF3|ATF3|JDP2)$"),
  NFKB     = ids_of("^(REL|RELA|RELB|NFKB1|NFKB2)$"),
  ATF4     = ids_of("^ATF4$"),
  TBX_RUNX = ids_of("^(TBX21|RUNX1|RUNX2|RUNX3)$"))
has_motif <- function(ids) setNames(Matrix::rowSums(M[, ids, drop = FALSE]) > 0, rownames(M))
HIT <- lapply(GRP, has_motif)

## ============================================================
## A. 分层匹配背景的 motif 富集
## ============================================================
cat("\n=============== A. 匹配背景的 motif 富集 ===============\n")
pp <- do.call(rbind, strsplit(rownames(M), "-"))
wid <- as.numeric(pp[, 3]) - as.numeric(pp[, 2])
acc <- rowMeans(CPM[rownames(M), , drop = FALSE])
mfeat <- tryCatch(GetAssayData(aobj, assay = "ATAC", slot = "meta.features"),
                  error = function(e) NULL)
gc <- if (!is.null(mfeat) && "GC.percent" %in% colnames(mfeat))
  mfeat[rownames(M), "GC.percent"] else NULL
cat(sprintf("匹配变量：peak 宽度、平均可及性%s\n",
            if (is.null(gc)) "（对象里没有 GC.percent，**GC 未匹配**，见下方说明）"
            else "、GC 含量"))

q5 <- function(x) cut(x, unique(quantile(x, 0:5 / 5, na.rm = TRUE)),
                      include.lowest = TRUE, labels = FALSE)
fac <- list(w = q5(wid), a = q5(acc))
if (!is.null(gc)) fac$g <- q5(gc)
st <- interaction(as.data.frame(fac), drop = TRUE)
names(st) <- rownames(M)
pool_st <- split(rownames(M), st)
cat(sprintf("分层数 %d，每层 %d-%d 个 peak\n",
            length(pool_st), min(lengths(pool_st)), max(lengths(pool_st))))

draw_bg <- function(peaks) {
  tab <- table(st[peaks])
  unlist(lapply(names(tab), function(s) {
    p <- pool_st[[s]]; sample(p, min(tab[[s]], length(p))) }), use.names = FALSE)
}
enrA <- do.call(rbind, lapply(names(GRP), function(k) {
  hit <- HIT[[k]]
  do.call(rbind, lapply(c("opening", "closing"), function(dir) {
    s <- intersect(if (dir == "opening") opening else closing, names(hit))
    obs <- sum(hit[s])
    nul <- replicate(NBG, sum(hit[draw_bg(s)]))
    data.frame(motif = k, direction = dir, n_set = length(s), obs = obs,
               bg_mean = mean(nul), fold_matched = obs / mean(nul),
               P_enrich = (1 + sum(nul >= obs)) / (1 + NBG),
               P_deplete = (1 + sum(nul <= obs)) / (1 + NBG),
               stringsAsFactors = FALSE) })) }))
write.csv(enrA, file.path(path.expand(OUT), "F15_motif_matched.csv"), row.names = FALSE)
cat(sprintf("\n%-9s %-8s %6s %6s %8s %7s %9s %9s\n",
            "motif", "方向", "n_set", "obs", "bg_mean", "fold", "P_富集", "P_耗竭"))
for (i in seq_len(nrow(enrA))) with(enrA[i, ], cat(sprintf(
  "%-9s %-8s %6d %6d %8.1f %7.2f %9.4f %9.4f%s\n",
  motif, direction, n_set, obs, bg_mean, fold_matched, P_enrich, P_deplete,
  ifelse(P_enrich < 0.01, "  <<", ifelse(P_deplete < 0.01, "  >>", "")))))
cat("\n  << 富集    >> 耗竭。与 F14（全部 peak 做背景）对比即可看出 GC/宽度/\n")
cat("  可及性解释了多少。fold 掉到 1.0 附近的，原来的富集是背景组成造成的。\n")

## ============================================================
## B. 最近基因 → RNA
## ============================================================
cat("\n=============== B. 最近基因的 RNA 变化 ===============\n")
cf <- ClosestFeature(aobj, regions = union(opening, closing))
cf <- cf[, c("query_region", "gene_name", "distance")]
colnames(cf) <- c("peak", "gene", "dist")
cf <- cf[!is.na(cf$gene) & cf$gene != "" & cf$gene %in% names(tstat), ]
cat(sprintf("最近基因注释：%d 条，%d 个基因在 RNA 里有统计量\n",
            nrow(cf), length(unique(cf$gene))))

near_test <- function(k, dir, dmax) {
  s <- intersect(if (dir == "opening") opening else closing, rownames(M))
  A <- cf[cf$peak %in% s & cf$dist <= dmax, ]
  if (!nrow(A)) return(NULL)
  hit <- HIT[[k]]
  A$with <- hit[A$peak]
  g <- A %>% dplyr::group_by(gene) %>% dplyr::summarise(with = any(with), .groups = "drop")
  g$t <- tstat[g$gene]; g <- g[!is.na(g$t), ]
  a <- g$t[g$with]; b <- g$t[!g$with]
  if (length(a) < 10 || length(b) < 10)
    return(data.frame(motif = k, direction = dir, window = names(DIST)[DIST == dmax],
                      n_with = length(a), n_without = length(b),
                      med_with = NA, med_without = NA, delta = NA, P = NA,
                      stringsAsFactors = FALSE))
  data.frame(motif = k, direction = dir, window = names(DIST)[DIST == dmax],
             n_with = length(a), n_without = length(b),
             med_with = median(a), med_without = median(b),
             delta = median(a) - median(b),
             P = suppressWarnings(wilcox.test(a, b)$p.value), stringsAsFactors = FALSE)
}
tests <- do.call(rbind, lapply(names(GRP), function(k)
  do.call(rbind, lapply(c("opening", "closing"), function(dir)
    do.call(rbind, lapply(DIST, function(d) near_test(k, dir, d)))))))
tests$padj <- p.adjust(tests$P, "BH")
write.csv(tests, file.path(path.expand(OUT), "F15_nearest_gene_rna.csv"), row.names = FALSE)

for (w in names(DIST)) {
  cat(sprintf("\n--- 窗口 %s (<= %d bp) ---\n", w, DIST[[w]]))
  cat(sprintf("%-9s %-8s %7s %9s %10s %11s %8s %9s %8s\n",
              "motif", "方向", "n(带)", "n(不带)", "中位t(带)", "中位t(不带)",
              "差值", "P", "padj"))
  tw <- tests[tests$window == w, ]
  for (i in seq_len(nrow(tw))) with(tw[i, ], cat(sprintf(
    "%-9s %-8s %7d %9d %10.3f %11.3f %8.3f %9.4f %8.3f%s\n",
    motif, direction, n_with, n_without, med_with, med_without, delta, P, padj,
    ifelse(!is.na(padj) & padj < 0.05, "  *", ""))))
}

cat("\n  读法：RNA 的 t 统计量，正 = 低 mGFR 时更高。\n")
cat("  BACH 的预期模式：closing 方向带 motif 的基因中位 t **更低**（差值为负）\n")
cat("                  且 opening 方向不显著。两个方向都显著说明测的是别的东西。\n")
cat("  NF-kB 若为真：opening 方向差值为正且显著，closing 不显著。\n")
cat(sprintf("\n写入 %s\n", OUT))
