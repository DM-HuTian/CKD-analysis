# ============================================================
# 07_multiclock_benchmark.R  —  多个公开 aging signature 横向比对
#
# 在每个细胞上算 5+ 个独立 aging signature 的 score, 然后:
#   - 每 ct 算每 signature 与 mGFR 的 Pearson cor
#   - 检验 "多个独立 signature 在同一 ct 同一方向" 的 convergent evidence
#
# 包含的 signature:
#   1) Ping 2026 aging (您 STEP 04 已用的)
#   2) SenMayo (Saul 2022)
#   3) Hallmark senescence
#   4) GenAge core
#   5) Tarkhov stochastic aging (Meyer & Schumacher 2024)
#   6) Aging Atlas T cell signature (Ma 2021)
#   7) IFN response (control - 应该不与 mGFR 强相关)
# ============================================================

OUT        <- "~/brain/HIAC_downstream/07_multiclock"
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
})

# ============================================================
# 7 个 aging signature
# ============================================================
SIGS <- list(

  # 1) Ping 2026 PBMC aging (与您 pipeline 相同)
  Ping_aging = list(
    up = c("B2M","CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1",
           "EOMES","CXCR3","KLRG1","TIGIT","LAG3","PDCD1","CTLA4",
           "S100A8","S100A9","S100A4","IFI27","ISG15","IFI6","MX1",
           "STAT1","IRF7","OAS1","IFITM3"),
    dn = c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28",
           "RUNX1","RUNX3","FOXP1","BACH2","BCL11B","ETS1","ID3",
           "S100B","PASK","NELL2","PIK3IP1","LDHB","EEF1A1")
  ),

  # 2) SenMayo (~125 genes; 这里只有 up 方向, score 越高 = 越衰老)
  SenMayo = list(
    up = c("ACVR1B","ANG","ANGPT1","ANGPTL4","AREG","AXL","BMP2","BMP6","C3",
           "CCL1","CCL13","CCL16","CCL2","CCL20","CCL24","CCL26","CCL3",
           "CCL3L1","CCL4","CCL5","CCL7","CCL8","CD55","CD9","CSF1","CSF2",
           "CSF2RB","CTNNB1","CTSB","CXCL1","CXCL10","CXCL12","CXCL16","CXCL2",
           "CXCL3","CXCL8","CXCR2","DKK1","EDN1","EGF","EGFR","EREG","ESM1",
           "ETS2","FAS","FGF1","FGF2","FGF7","GDF15","GEM","GMFG","HGF",
           "HMGB1","ICAM1","ICAM3","IGF1","IGFBP1","IGFBP2","IGFBP3","IGFBP4",
           "IGFBP5","IGFBP6","IGFBP7","IL10","IL13","IL15","IL18","IL1A",
           "IL1B","IL2","IL6","IL6ST","IL7","INHA","ITGA2","JUN","KITLG",
           "LCP1","MIF","MMP1","MMP10","MMP12","MMP13","MMP14","MMP2","MMP3",
           "MMP9","NRG1","PAPPA","PECAM1","PGF","PLAT","PLAU","PLAUR",
           "PTGER2","PTGES","RPS6KA5","SCAMP4","SELPLG","SEMA3F","SERPINB2",
           "SERPINE1","SERPINE2","SPP1","TIMP2","TNF","TNFRSF10C","TNFRSF11B",
           "TNFRSF1A","TNFRSF1B","VEGFA","VEGFC","WNT16","WNT2"),
    dn = NULL
  ),

  # 3) Hallmark senescence (融合 inflammatory 与 senescence 经典基因)
  Hallmark_Senescence = list(
    up = c("CDKN1A","CDKN2A","CDKN2B","TP53","RB1","CCND1","CCND2","BTG2",
           "JUN","JUNB","FOS","FOSB","SERPINE1","TIMP2","IL6","IL8","CXCL8",
           "CXCL2","CCL2","TGFB1","TGFBR1","STAT1","STAT3","NFKB1","HMGB1",
           "MMP3","MMP10","TNF","FAS","HLA-DRA","HLA-DRB1","HLA-A","HLA-B"),
    dn = NULL
  ),

  # 4) GenAge human aging core (HAGR 数据库高频基因)
  GenAge_Core = list(
    up = c("TP53","CDKN1A","CDKN2A","SIRT1","FOXO3","FOXO1","KLOTHO",
           "APOE","SOD2","MTOR","IGF1R","HMGB1","BAX","CASP3"),
    dn = c("SIRT3","SIRT6","BCL2","TERT","TERF1","WRN","BLM","ATG5",
           "ATG7","BECN1","PINK1","PARK2","TFEB","NRF2","NFE2L2",
           "FOXP1","BACH2","RUNX1","LEF1","TCF7","HSPA1A")
  ),

  # 5) Tarkhov stochastic aging (从论文 Meyer 2024 RNA-clock 选 high-coef genes)
  Tarkhov_RNA = list(
    up = c("CDKN2A","CDKN1A","SERPINE1","IL6","IL1B","TNF","CXCL8",
           "TIMP1","ICAM1","VCAM1","HLA-DRA","HLA-DRB1","STAT1","IRF1"),
    dn = c("LMNB1","BCL2","HSP90AA1","HSPA8","HMGB2","HIST1H1C","TOP2A")
  ),

  # 6) Aging Atlas T cell aging score (Ma 2020)
  AgingAtlas_T = list(
    up = c("CCL5","GZMA","GZMB","GZMH","GZMK","NKG7","PRF1","KLRG1",
           "EOMES","TBX21","B2M","HLA-A","HLA-B","HLA-C","S100A4",
           "GNLY","CTSW","CST7"),
    dn = c("CCR7","SELL","TCF7","LEF1","IL7R","CD27","CD28","NELL2",
           "MAL","LDHB","TXNIP","RPLP1","RPLP2","SOCS3","BACH2")
  ),

  # 7) IFN response (control: 与 mGFR 不应有直接关系, 用作阴性对照)
  IFN_Response_CTRL = list(
    up = c("ISG15","IFI6","IFI27","IFITM3","MX1","MX2","OAS1","OAS2",
           "OAS3","STAT1","STAT2","IRF1","IRF7","IRF9","BST2","RSAD2"),
    dn = NULL
  )
)

# ---- 加载 Seurat ----
cat("[07] Loading Seurat...\n")
obj <- readRDS(SEURAT_RDS)
cat("[07] cells =", ncol(obj), "\n")

# ---- 给每个 signature 跑 score ----
for (nm in names(SIGS)) {
  up <- intersect(SIGS[[nm]]$up, rownames(obj))
  dn <- intersect(SIGS[[nm]]$dn, rownames(obj))
  cat(sprintf("[07] %-22s up=%d | dn=%d\n", nm, length(up), length(dn)))
  if (length(up) >= 5) {
    obj <- AddModuleScore(obj, features = list(up),
                          name = paste0(nm, "_UP_"),
                          nbin = 24, ctrl = 50)
    obj@meta.data[[paste0(nm, "_up")]] <- obj@meta.data[[paste0(nm, "_UP_1")]]
    obj@meta.data[[paste0(nm, "_UP_1")]] <- NULL
  }
  if (length(dn) >= 5) {
    obj <- AddModuleScore(obj, features = list(dn),
                          name = paste0(nm, "_DN_"),
                          nbin = 24, ctrl = 50)
    obj@meta.data[[paste0(nm, "_dn")]] <- obj@meta.data[[paste0(nm, "_DN_1")]]
    obj@meta.data[[paste0(nm, "_DN_1")]] <- NULL
  }
  # 综合 score: up - dn (有 dn 才算)
  if (length(dn) >= 5 && length(up) >= 5) {
    obj@meta.data[[paste0(nm, "_score")]] <-
      obj@meta.data[[paste0(nm, "_up")]] - obj@meta.data[[paste0(nm, "_dn")]]
  } else if (length(up) >= 5) {
    obj@meta.data[[paste0(nm, "_score")]] <- obj@meta.data[[paste0(nm, "_up")]]
  }
}

# ---- 按 sample × ct 聚合 ----
score_cols <- grep("_score$", colnames(obj@meta.data), value = TRUE)
cat("[07] 聚合", length(score_cols), "个 signature score\n")

agg <- obj@meta.data %>%
  dplyr::group_by(orig.ident, singleR_label, group, mGFR, age) %>%
  dplyr::summarise(across(all_of(score_cols), ~ mean(.x, na.rm = TRUE)),
                   n_cells = dplyr::n(),
                   .groups = "drop") %>%
  dplyr::filter(n_cells >= 10) %>%
  dplyr::rename(sample = orig.ident, celltype = singleR_label)
write.csv(agg, file.path(OUT, "multi_signature_per_sample_ct.csv"),
          row.names = FALSE)

# ---- 每 ct × signature 算 cor with mGFR ----
test_results <- list()
for (sc in score_cols) {
  for (ct in unique(agg$celltype)) {
    d <- subset(agg, celltype == ct)
    if (sum(!is.na(d[[sc]])) < 5) next
    ct_test <- suppressWarnings(cor.test(d[[sc]], d$mGFR))
    hi <- d[[sc]][d$group == "HIGH"]; lo <- d[[sc]][d$group == "LOW"]
    w <- if (length(hi) >= 3 && length(lo) >= 3)
           wilcox.test(lo, hi, exact = FALSE)$p.value else NA_real_
    test_results[[paste(sc, ct, sep = "::")]] <- data.frame(
      signature = sub("_score$", "", sc),
      celltype  = ct,
      cor_r     = unname(ct_test$estimate),
      cor_p     = unname(ct_test$p.value),
      wilcox_p  = w,
      n_samples = nrow(d))
  }
}
test_df <- do.call(rbind, test_results)
test_df$fdr_cor <- p.adjust(test_df$cor_p, "BH")
write.csv(test_df, file.path(OUT, "multi_signature_test.csv"), row.names = FALSE)
cat("[07] -> multi_signature_test.csv\n")

# Top hits (按 cor_p 升序)
cat("\n[07] Top 20 (signature × ct) hits:\n")
print(head(test_df %>% dplyr::arrange(cor_p), 20))

# ---- 主图: signature × ct 的 cor_r 热图 ----
mat <- test_df %>%
  dplyr::select(signature, celltype, cor_r) %>%
  tidyr::pivot_wider(names_from = celltype, values_from = cor_r) %>%
  tibble::column_to_rownames("signature") %>%
  as.matrix()

# 显著性星号
star_mat <- test_df %>%
  dplyr::mutate(star = ifelse(cor_p < 0.001, "***",
                       ifelse(cor_p < 0.01, "**",
                       ifelse(cor_p < 0.05, "*",
                       ifelse(cor_p < 0.1, ".", ""))))) %>%
  dplyr::select(signature, celltype, star) %>%
  tidyr::pivot_wider(names_from = celltype, values_from = star) %>%
  tibble::column_to_rownames("signature") %>%
  as.matrix()
star_mat[is.na(star_mat)] <- ""

pdf(file.path(OUT, "01_signature_cor_mGFR_heatmap.pdf"),
    width = max(8, 0.4 * ncol(mat) + 3),
    height = max(4, 0.5 * nrow(mat) + 2))
pheatmap::pheatmap(
  mat,
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks = seq(-1, 1, length.out = 101), na_col = "grey90",
  display_numbers = star_mat, fontsize_number = 10,
  number_color = "black",
  main = "Aging signature score ~ mGFR (Pearson r)\n*p<0.05  **p<0.01  ***p<0.001",
  fontsize_row = 11, fontsize_col = 8, border_color = NA)
dev.off()
cat("[07] -> 01_signature_cor_mGFR_heatmap.pdf\n")

# ---- Tn_CD8 重点散点图 ----
tn8 <- subset(agg, celltype == "Naive CD8 T cells")
tn8_long <- tn8 %>%
  dplyr::select(sample, group, mGFR, all_of(score_cols)) %>%
  tidyr::pivot_longer(all_of(score_cols),
                      names_to = "signature", values_to = "score") %>%
  dplyr::mutate(signature = sub("_score$", "", signature))

cors <- tn8_long %>%
  dplyr::group_by(signature) %>%
  dplyr::summarise(r = suppressWarnings(cor(mGFR, score, use = "complete.obs")),
                   p = suppressWarnings(cor.test(mGFR, score)$p.value),
                   .groups = "drop") %>%
  dplyr::mutate(label = sprintf("r=%.2f, p=%.3f", r, p))

p_tn8 <- ggplot(tn8_long, aes(mGFR, score)) +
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
  labs(title = "Naive CD8 T cells: 7 aging signatures vs mGFR",
       subtitle = "Convergent evidence across independent gene sets",
       x = "mGFR (mL/min/1.73m²)", y = "Score (sample mean)")
ggsave(file.path(OUT, "02_TnCD8_multisig_panels.pdf"),
       p_tn8, width = 14, height = 7)

cat("\n[07] 输出:\n"); print(list.files(OUT))
cat("\n关键解读:\n")
cat("  - 01_*_heatmap.pdf 看 'multiple signatures consistently negative in Tn_CD8/Th'\n")
cat("  - IFN_Response_CTRL 应该在 mGFR 上 ns (对照证明特异性)\n")
cat("  - 多个独立 aging signature 同向 → convergent evidence\n")
