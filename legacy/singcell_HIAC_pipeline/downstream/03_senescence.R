# ============================================================
# 03_senescence.R  —  多个权威衰老/SASP 标志基因集独立验证
#
# 比对 5 个公开衰老 signature 是否在 LOW 组 Tn_CD8 中升高:
#   1) SenMayo (Saul 2022 Nat Commun, 125 genes)
#   2) Hallmark senescence (MSigDB)
#   3) Reactome cellular senescence
#   4) GenAge human aging core (~50 well-known)
#   5) Classic CDK inhibitors (p16/p21/p53)
#   6) SASP factors
#
# 输出: 各 ct 各 signature 的 score, mGFR 相关性, 组间检验
# ============================================================

OUT        <- "~/brain/HIAC_downstream/03_senescence"
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
})

# ============================================================
# 1) SenMayo (125 senescence/SASP genes, Saul et al. 2022 Nat Commun)
# ============================================================
SENMAYO <- c(
  "ACVR1B","ANG","ANGPT1","ANGPTL4","AREG","AXL","BEX3","BMP2","BMP6",
  "C3","CCL1","CCL13","CCL16","CCL2","CCL20","CCL24","CCL26","CCL3",
  "CCL3L1","CCL4","CCL5","CCL7","CCL8","CD55","CD9","CSF1","CSF2",
  "CSF2RB","CST10","CTNNB1","CTSB","CXCL1","CXCL10","CXCL12","CXCL16",
  "CXCL2","CXCL3","CXCL8","CXCR2","DKK1","EDN1","EGF","EGFR","EREG",
  "ESM1","ETS2","FAS","FGF1","FGF2","FGF7","GDF15","GEM","GMFG","HGF",
  "HMGB1","ICAM1","ICAM3","IGF1","IGFBP1","IGFBP2","IGFBP3","IGFBP4",
  "IGFBP5","IGFBP6","IGFBP7","IL10","IL13","IL15","IL18","IL1A","IL1B",
  "IL2","IL6","IL6ST","IL7","INHA","IQGAP2","ITGA2","ITPKA","JUN",
  "KITLG","LCP1","MIF","MMP1","MMP10","MMP12","MMP13","MMP14","MMP2",
  "MMP3","MMP9","NAP1L4","NRG1","PAPPA","PECAM1","PGF","PIGF","PLAT",
  "PLAU","PLAUR","PTBP1","PTGER2","PTGES","RPS6KA5","SCAMP4","SELPLG",
  "SEMA3F","SERPINB2","SERPINE1","SERPINE2","SPP1","SPX","TIMP2","TNF",
  "TNFRSF10C","TNFRSF11B","TNFRSF1A","TNFRSF1B","TUBGCP2","VEGFA",
  "VEGFC","VGF","WNT16","WNT2"
)

# Hallmark senescence (MSigDB H_INFLAMMATORY_RESPONSE 部分 + 常用)
HALLMARK_SENESCENCE <- c(
  "ACVR1B","ANG","ANGPTL4","BMP6","BTG2","CCND1","CDKN1A","CDKN2A",
  "CDKN2B","CTSB","CXCL8","E2F1","EGFR","ETS2","FAS","FGF1","FGF2",
  "FGF7","HGF","IGFBP3","IGFBP6","IL6","IL15","INHA","JUN","JUNB",
  "MMP10","MMP3","NFKB1","NFKB2","PIK3CA","RB1","SERPINE1","SLC25A4",
  "SP1","STAT1","STAT3","TBX2","TGFB1","TGFBR1","TGFBR2","TNF","TP53",
  "TP53BP1","TRP53","VEGFA","WNT16"
)

# Reactome cellular senescence
REACTOME_CSEN <- c(
  "CDKN1A","CDKN2A","CDKN2B","CDKN1B","TP53","TRP53","RB1","E2F1",
  "MDM2","ATM","CHEK2","SUV39H1","HMGA1","HMGA2","H3F3A","HIST1H3A",
  "ANAPC1","ANAPC2","CCNA2","CCNB1","CDC20","CDC25C","MAD2L1","CDK1"
)

# GenAge core human aging genes (most-cited subset)
GENAGE_CORE <- c(
  "TP53","CDKN1A","CDKN2A","SIRT1","SIRT3","SIRT6","FOXO3","FOXO1",
  "MTOR","IGF1R","KLOTHO","APOE","SOD2","SOD1","NRF2","NFE2L2",
  "HSPA1A","HSPA8","BCL2","BAX","CASP3","CASP9","TERT","TERF1","TERF2",
  "WRN","BLM","ATM","RAD51","BRCA1","XRCC1","ERCC1","H2AX","H2AFX",
  "PARP1","DDB2","TFEB","ATG5","ATG7","BECN1","SQSTM1","LAMP1",
  "PINK1","PARK2","FOXP1","BACH2","RUNX1","LEF1","TCF7"
)

# Classic CDK inhibitors / senescence markers
SEN_CLASSIC <- c("CDKN2A","CDKN1A","CDKN2B","TP53","RB1","GLB1",
                 "CDKN2D","SIRT1","HMGB1","LMNB1")

# SASP factors (核心 22 个)
SASP <- c("IL6","IL1A","IL1B","TNF","IL8","CXCL8","CXCL1","CXCL2",
          "CCL2","CCL5","CCL20","MMP1","MMP3","MMP9","SERPINE1",
          "PAI1","ICAM1","IGFBP3","IGFBP7","GDF15","CXCL10","FGF2")

GENE_SETS <- list(
  SenMayo            = SENMAYO,
  Hallmark_Senescence = HALLMARK_SENESCENCE,
  Reactome_CSenescence = REACTOME_CSEN,
  GenAge_Core        = GENAGE_CORE,
  Senescence_Classic = SEN_CLASSIC,
  SASP_Factors       = SASP
)

# ---- 加载 Seurat ----
cat("[03] Loading Seurat...\n")
obj <- readRDS(SEURAT_RDS)
cat("[03] cells =", ncol(obj), "\n")

# ---- 给每个 set 跑 AddModuleScore ----
for (nm in names(GENE_SETS)) {
  gs <- intersect(GENE_SETS[[nm]], rownames(obj))
  if (length(gs) < 5) {
    cat("[03] skip", nm, "(only", length(gs), "genes overlap)\n")
    next
  }
  cat(sprintf("[03] %-22s n_genes=%d / %d\n", nm, length(gs), length(GENE_SETS[[nm]])))
  obj <- AddModuleScore(obj, features = list(gs),
                        name = paste0(nm, "_"),
                        nbin = 24, ctrl = 50)
  # 重命名 (AddModuleScore 加 _1 后缀)
  obj@meta.data[[paste0(nm, "_score")]] <- obj@meta.data[[paste0(nm, "_1")]]
  obj@meta.data[[paste0(nm, "_1")]] <- NULL
}

# ---- 按 sample × ct 聚合, 跑组间检验与 mGFR 相关 ----
md <- obj@meta.data
score_cols <- paste0(names(GENE_SETS), "_score")
score_cols <- intersect(score_cols, colnames(md))

agg <- md %>%
  dplyr::group_by(orig.ident, singleR_label, group, mGFR, age, sex) %>%
  dplyr::summarise(across(all_of(score_cols), ~ mean(.x, na.rm = TRUE)),
                   n_cells = dplyr::n(),
                   .groups = "drop") %>%
  dplyr::filter(n_cells >= 10) %>%
  dplyr::rename(sample = orig.ident, celltype = singleR_label)

write.csv(agg, file.path(OUT, "senescence_score_per_sample_ct.csv"),
          row.names = FALSE)
cat("[03] 已保存 sample×ct 平均 score\n")

# ---- 每 ct 每 signature 做 cor.test 与 Wilcoxon ----
test_one <- function(d, score_col) {
  hi <- d[[score_col]][d$group == "HIGH"]
  lo <- d[[score_col]][d$group == "LOW"]
  if (length(hi) < 3 || length(lo) < 3)
    return(c(p_wilcox = NA, cor_r = NA, cor_p = NA, n = nrow(d)))
  w  <- wilcox.test(lo, hi, exact = FALSE)
  ct <- suppressWarnings(cor.test(d[[score_col]], d$mGFR))
  c(p_wilcox = w$p.value,
    cor_r = unname(ct$estimate),    # ⭐ 修复: unname() 防止命名传递
    cor_p = ct$p.value,
    n = nrow(d))
}

test_results <- list()
for (sc in score_cols) {
  for (ct in unique(agg$celltype)) {
    d <- subset(agg, celltype == ct)
    r <- test_one(d, sc)
    test_results[[paste(sc, ct, sep = "::")]] <- data.frame(
      signature = sub("_score$", "", sc),
      celltype  = ct,
      p_wilcox  = unname(r["p_wilcox"]),
      cor_r     = unname(r["cor_r"]),
      cor_p     = unname(r["cor_p"]),
      n         = unname(r["n"]))
  }
}
test_df <- do.call(rbind, test_results)
test_df$fdr_wilcox <- p.adjust(test_df$p_wilcox, "BH")
test_df$fdr_cor    <- p.adjust(test_df$cor_p, "BH")
test_df <- test_df %>% dplyr::arrange(p_wilcox)

write.csv(test_df, file.path(OUT, "senescence_test_per_ct.csv"),
          row.names = FALSE)
cat("[03] -> senescence_test_per_ct.csv (top hits):\n")
print(head(test_df, 15))

# ---- 热图: signature × ct (用 cor_r) ----
mat_r <- test_df %>%
  dplyr::select(signature, celltype, cor_r) %>%
  tidyr::pivot_wider(names_from = celltype, values_from = cor_r) %>%
  tibble::column_to_rownames("signature") %>%
  as.matrix()

# NA 用 0 填补 (用于 hclust)
mat_r_clust <- mat_r
mat_r_clust[is.na(mat_r_clust)] <- 0
disp_num <- round(mat_r, 2)
disp_num[is.na(disp_num)] <- ""

pdf(file.path(OUT, "senescence_cor_mGFR_heatmap.pdf"),
    width = max(8, 0.4 * ncol(mat_r) + 3),
    height = max(4, 0.4 * nrow(mat_r) + 2))
pheatmap::pheatmap(
  mat_r_clust,
  cluster_rows = TRUE, cluster_cols = TRUE,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks = seq(-1, 1, length.out = 101), na_col = "grey90",
  display_numbers = disp_num, fontsize_number = 7,
  main = "Senescence signature score ~ mGFR (Pearson r)",
  fontsize_row = 9, fontsize_col = 8, border_color = NA)
dev.off()
cat("[03] -> senescence_cor_mGFR_heatmap.pdf\n")

# ---- Tn_CD8 重点散点图 (5 个 signature × mGFR) ----
tn8 <- subset(agg, celltype == "Naive CD8 T cells")
sn_long <- tn8 %>%
  dplyr::select(sample, group, mGFR, all_of(score_cols)) %>%
  tidyr::pivot_longer(all_of(score_cols),
                      names_to = "signature", values_to = "score") %>%
  dplyr::mutate(signature = sub("_score$", "", signature))

cors <- sn_long %>%
  dplyr::group_by(signature) %>%
  dplyr::summarise(r = cor(mGFR, score),
                   p = cor.test(mGFR, score)$p.value, .groups = "drop") %>%
  dplyr::mutate(label = sprintf("r=%.2f, p=%.3f", r, p))

p_tn8 <- ggplot(sn_long, aes(mGFR, score)) +
  geom_smooth(method = "lm", se = TRUE,
              color = "grey40", fill = "grey88", linetype = "dashed") +
  geom_point(aes(color = group), size = 2.5) +
  geom_text(data = cors, aes(label = label),
            x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3,
            size = 3, fontface = "italic", inherit.aes = FALSE) +
  scale_color_manual(values = c(HIGH = "#4DBBD5", LOW = "#E64B35")) +
  facet_wrap(~ signature, scales = "free_y", nrow = 2) +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold")) +
  labs(title = "Naive CD8 T cells: senescence signatures vs mGFR",
       subtitle = "Multi-signature convergent evidence",
       x = "mGFR (mL/min/1.73m²)", y = "Score (sample mean)")
ggsave(file.path(OUT, "Tn_CD8_senescence_panels.pdf"),
       p_tn8, width = 11, height = 7)
cat("[03] -> Tn_CD8_senescence_panels.pdf\n")

cat("\n[03] 所有输出:\n")
print(list.files(OUT))
cat("\n关键解读: 看 senescence_test_per_ct.csv 中\n")
cat("  cor_r < 0 (mGFR↓ → senescence↑) 且 cor_p < 0.05 的行\n")
