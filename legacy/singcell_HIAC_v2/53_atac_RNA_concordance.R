# ============================================================
# 53_atac_RNA_concordance.R
#   多组学一致性: 把 ATAC 的 gene activity (染色质开放度代理表达) 与
#   scRNA pseudobulk 表达在 per-donor 层面配对相关. 用来证明
#   TCF7/LEF1 的衰老信号在两个 modality 同向 —— 直接加固 robustness.
#
#   注意: ATAC 与 RNA 是不同 donor 编号 (nh###_C vs HIGH#/LOW#).
#   需要一张映射表 atac2rna_donor.csv (donor_atac, donor_rna, group).
#   若没有, 退化为 group-level (HIGH/LOW 各取均值) 相关.
#
#   输出 (~/brain/HIAC_v2_output/05_scATAC/):
#     53_RNAvsATAC_naivegenes.csv     每基因 per-donor RNA vs ATAC + r
#     53_RNAvsATAC_scatter.pdf        naive 基因散点 (RNA x, ATAC y)
#     53_RNAvsATAC_group_bar.pdf      HIGH vs LOW 两 modality 并排
# ============================================================

source("~/brain/HIAC_v2/00_config.R")
source("~/brain/HIAC_v2/00_atac_config.R")
OUT <- OUT_ATAC

genes <- NAIVE_GENES   # TCF7 LEF1 SELL CCR7 BACH2 IL7R KLF2

# ---------- ATAC gene activity, donor 聚合 (Naive CD8) ----------
obj <- load_atac()
act_assay <- intersect(c("ACTIVITY", "GeneActivity", "RNA"), Assays(obj))[1]
if (is.na(act_assay))
  stop("ATAC 对象没有 gene activity assay. 先在 Part5 跑 GeneActivity().")
cat("[53] gene activity assay = ", act_assay, "\n", sep = "")

cells <- rownames(obj@meta.data)[obj$predicted.id == ATAC_FOCUS_CT]
A <- SeuratObject::GetAssayData(obj, assay = act_assay, slot = "data")
A <- A[intersect(genes, rownames(A)), cells, drop = FALSE]
meta_a <- obj@meta.data[cells, ]
atac_donor <- sapply(unique(meta_a$donor), function(d)
  Matrix::rowMeans(A[, rownames(meta_a)[meta_a$donor == d], drop = FALSE]))
atac_donor <- as.data.frame(t(atac_donor))           # donor × gene
atac_donor$donor_atac <- rownames(atac_donor)

# ---------- RNA pseudobulk (Naive CD8), from Part1 输出 ----------
pb_file <- file.path(OUT_RNA, "01_pseudobulk_meta.csv")
pb_rds  <- file.path(dirname(OUT_RNA), "..", "1", "01_pseudobulk.rds")
# RNA naive CD8 表达: 从已注释 Seurat 直接算更稳
rna <- readRDS(SEURAT_RDS)
rna_assay <- if ("RNA" %in% Assays(rna)) "RNA" else DefaultAssay(rna)
rcells <- rownames(rna@meta.data)[rna@meta.data[[COL_CT]] == ATAC_FOCUS_CT]
R <- get_data(rna, assay = "RNA", layer = "data")
R <- R[intersect(genes, rownames(R)), rcells, drop = FALSE]
rmeta <- rna@meta.data[rcells, ]
rna_donor <- sapply(unique(rmeta[[COL_SAMPLE]]), function(s)
  Matrix::rowMeans(R[, rownames(rmeta)[rmeta[[COL_SAMPLE]] == s], drop = FALSE]))
rna_donor <- as.data.frame(t(rna_donor))
rna_donor$donor_rna <- rownames(rna_donor)

# ---------- donor 映射 ----------
map_path <- file.path(OUT_ATAC, "atac2rna_donor.csv")
if (file.exists(map_path)) {
  dmap <- read.csv(map_path)                       # donor_atac, donor_rna, group
  cat("[53] 使用 donor 映射 ", map_path, "\n", sep = "")
  long <- do.call(rbind, lapply(genes[genes %in% colnames(atac_donor)], function(g) {
    m <- merge(dmap, atac_donor[, c("donor_atac", g)], by = "donor_atac")
    m <- merge(m, rna_donor[, c("donor_rna", g)], by = "donor_rna",
               suffixes = c("_atac", "_rna"))
    data.frame(gene = g, group = m$group,
               donor_atac = m$donor_atac, donor_rna = m$donor_rna,
               ATAC = m[[paste0(g, "_atac")]], RNA = m[[paste0(g, "_rna")]])
  }))
  write.csv(long, file.path(OUT, "53_RNAvsATAC_naivegenes.csv"), row.names = FALSE)

  # per-gene 相关
  rtab <- do.call(rbind, lapply(split(long, long$gene), function(d) {
    if (nrow(d) < 3) return(NULL)
    ct <- suppressWarnings(cor.test(d$RNA, d$ATAC))
    data.frame(gene = d$gene[1], n = nrow(d), r = unname(ct$estimate),
               p = ct$p.value)
  }))
  write.csv(rtab, file.path(OUT, "53_RNAvsATAC_cor.csv"), row.names = FALSE)

  p <- ggplot(long, aes(RNA, ATAC, color = group)) +
    geom_point(size = 2) +
    geom_smooth(method = "lm", se = FALSE, color = "grey40",
                linewidth = 0.4, aes(group = 1)) +
    facet_wrap(~ gene, scales = "free") +
    scale_color_manual(values = COL_GROUP_VEC) +
    labs(x = "scRNA pseudobulk expression (Naive CD8)",
         y = "scATAC gene activity (Naive CD8)",
         title = "Per-donor multi-omic concordance",
         subtitle = "paired RNA vs ATAC, naive/stemness genes") +
    theme_paper
  save_pdf(p, file.path(OUT, "53_RNAvsATAC_scatter.pdf"), w = 8, h = 6)

} else {
  cat("[53][warn] 缺 ", map_path, " — 退化为 group-level.\n", sep = "")
  cat("           需要一张 csv: donor_atac, donor_rna, group (4 行).\n")
  # group-level: ATAC 与 RNA 各按 HIGH/LOW 取均值, 看方向是否一致
  atac_g <- merge(atac_donor,
                  data.frame(donor_atac = rownames(obj@meta.data[
                    match(unique(meta_a$donor), meta_a$donor), ]),
                    group = NA), all.x = TRUE)
  cat("           本次只落盘 ATAC/RNA donor 均值表, 供手工核对方向.\n")
  write.csv(atac_donor, file.path(OUT, "53_ATAC_geneactivity_donor.csv"), row.names = FALSE)
  write.csv(rna_donor,  file.path(OUT, "53_RNA_expr_donor.csv"), row.names = FALSE)
}

cat("[53] done.\n")
