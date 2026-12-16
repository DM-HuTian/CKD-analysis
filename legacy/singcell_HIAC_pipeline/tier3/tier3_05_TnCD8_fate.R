# ============================================================
# tier3_05_TnCD8_fate.R
#   Tn_CD8 内部分化潜能 / stemness 分析
#
#   假说: LOW 组的 Naive CD8 不再是真正"幼稚", 已经进入早期分化状态
#         → stemness/potency 下降 → "naive in name only"
#
#   3 个互补 metric:
#     1. CytoTRACE-like score (基于表达基因数; 转录组多样性 ↔ stemness)
#     2. Stem cell signature score (LEF1/TCF7/SELL/CCR7 等)
#     3. Pre-effector signature score (KLRG1/EOMES/GZMK 等; 越高 = 越偏离幼稚)
#
#   适用于其他 ct (Tn_CD4, Bn 等)
#
#   输入: SingleR 注释 Seurat
#   输出: ~/brain/HIAC_downstream/tier3_05_TnCD8_fate/
# ============================================================

OUT        <- "~/brain/HIAC_downstream/tier3_05_TnCD8_fate"
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(tidyr)
  library(ggplot2); library(ggrepel)
})

# ============================================================
# Stemness / fate 基因集
# ============================================================
STEMNESS_NAIVE <- c(
  # 经典 naive CD8 marker
  "CCR7","SELL","LEF1","TCF7","IL7R","CD27","CD28","BACH2",
  "FOXP1","FOXO1","KLF2","S1PR1","CXCR4","NELL2",
  # stemness associated
  "TXNIP","BCL11B","ID3","ETS1","RUNX1"
)

PRE_EFFECTOR <- c(
  # naive→effector 转化早期信号
  "KLRG1","EOMES","TBX21","GZMK","GZMA","NKG7","CCL5",
  "ZEB2","BLIMP1","PRDM1","CXCR3","CX3CR1",
  # exhaustion early
  "TIGIT","LAG3","PDCD1","CTLA4","TOX"
)

CYTOTOXIC <- c(
  "GZMB","GZMH","PRF1","GNLY","FGFBP2","KLRD1","KLRC2",
  "S1PR5","TYROBP"
)

GENE_SETS <- list(
  Stemness_Naive = STEMNESS_NAIVE,
  PreEffector    = PRE_EFFECTOR,
  Cytotoxic      = CYTOTOXIC
)

# ---- 加载 ----
cat("[t3_05] Loading Seurat...\n")
obj <- readRDS(SEURAT_RDS)

# 主分析: Tn_CD8 (也可扩展到 Tn_CD4)
TARGET_CTS <- c("Naive CD8 T cells", "Naive CD4 T cells")

for (target_ct in intersect(TARGET_CTS, unique(obj$singleR_label))) {
  cat("\n[t3_05] === 分析 ct:", target_ct, "===\n")
  obj_sub <- subset(obj, singleR_label == target_ct)
  if (ncol(obj_sub) < 100) {
    cat("  细胞太少跳过\n"); next
  }
  ct_short <- make.names(target_ct)

  # ---- A. 基因集打分 (自动降级 nbin 防 "Insufficient data values") ----
  safe_module_score <- function(o, gs, nm) {
    for (nb in c(10, 5, 3)) {
      r <- tryCatch(
        AddModuleScore(o, features = list(gs), name = paste0(nm, "_"),
                       nbin = nb, ctrl = max(20, nb * 3)),
        error = function(e) NULL)
      if (!is.null(r)) {
        cat(sprintf("    %s: nbin=%d 成功\n", nm, nb)); return(r)
      }
    }
    cat(sprintf("    %s: 所有 nbin 都失败, 跳过\n", nm)); return(o)
  }
  for (nm in names(GENE_SETS)) {
    genes <- intersect(GENE_SETS[[nm]], rownames(obj_sub))
    if (length(genes) < 5) next
    obj_sub <- safe_module_score(obj_sub, genes, nm)
    score_col <- paste0(nm, "_1")
    if (score_col %in% colnames(obj_sub@meta.data)) {
      obj_sub@meta.data[[paste0(nm, "_score")]] <- obj_sub@meta.data[[score_col]]
      obj_sub@meta.data[[score_col]] <- NULL
    }
  }

  # ---- B. CytoTRACE-like: 表达基因数 (gene count) ----
  # 假设 nFeature_RNA 已存在; 否则计算
  if (!"nFeature_RNA" %in% colnames(obj_sub@meta.data)) {
    expr_mat <- if (inherits(obj_sub[["RNA"]], "Assay5"))
                  SeuratObject::LayerData(obj_sub, "RNA", "counts")
                else slot(obj_sub[["RNA"]], "counts")
    obj_sub$nFeature_RNA <- colSums(expr_mat > 0)
  }
  obj_sub$cyto_TRACE_like <- log1p(obj_sub$nFeature_RNA)

  # 综合 fate score: stemness - pre-effector
  if (all(c("Stemness_Naive_score","PreEffector_score") %in% colnames(obj_sub@meta.data)))
    obj_sub$fate_score <- obj_sub$Stemness_Naive_score - obj_sub$PreEffector_score

  # ---- C. 按 sample 聚合, 比较 group ----
  md <- obj_sub@meta.data
  scol <- c("Stemness_Naive_score","PreEffector_score","Cytotoxic_score",
            "cyto_TRACE_like","fate_score")
  scol <- intersect(scol, colnames(md))

  agg <- md %>%
    dplyr::group_by(orig.ident, group, mGFR) %>%
    dplyr::summarise(across(all_of(scol), ~ mean(.x, na.rm = TRUE)),
                     n_cells = dplyr::n(),
                     .groups = "drop") %>%
    dplyr::rename(sample = orig.ident)
  write.csv(agg,
            file.path(OUT, paste0(ct_short, "_fate_score_per_sample.csv")),
            row.names = FALSE)

  # ---- D. 检验 ----
  test_results <- do.call(rbind, lapply(scol, function(s) {
    hi <- agg[[s]][agg$group == "HIGH"]
    lo <- agg[[s]][agg$group == "LOW"]
    if (length(hi) < 3 || length(lo) < 3) return(NULL)
    w  <- wilcox.test(lo, hi, exact = FALSE)
    ct <- suppressWarnings(cor.test(agg[[s]], agg$mGFR))
    data.frame(
      celltype  = target_ct,
      score     = s,
      mean_high = round(mean(hi),  3),
      mean_low  = round(mean(lo),  3),
      delta     = round(mean(lo) - mean(hi), 3),
      p_wilcox  = signif(w$p.value, 3),
      cor_r     = round(unname(ct$estimate), 3),
      cor_p     = signif(ct$p.value, 3))
  }))
  write.csv(test_results,
            file.path(OUT, paste0(ct_short, "_fate_test.csv")),
            row.names = FALSE)
  cat("[t3_05] test results:\n"); print(test_results)

  # ---- E. 可视化 ----
  # E1. 4 个 score per group violin
  long <- agg %>%
    tidyr::pivot_longer(all_of(scol), names_to = "score", values_to = "value") %>%
    dplyr::mutate(score = sub("_score$", "", score))
  p1 <- ggplot(long, aes(x = group, y = value, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = .7) +
    geom_jitter(width = .15, size = 1.5, color = "grey15") +
    facet_wrap(~ score, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = c(HIGH = "#4DBBD5", LOW = "#E64B35")) +
    theme_classic(base_size = 11) +
    theme(strip.background = element_blank(),
          strip.text = element_text(face = "bold")) +
    labs(title = paste(target_ct, "-- fate scores by group"),
         subtitle = "Stemness↓ + PreEffector↑ in LOW = naïve-in-name-only",
         x = NULL, y = "Score (sample mean)", fill = "mGFR group")
  ggsave(file.path(OUT, paste0(ct_short, "_fate_boxplot.pdf")),
         p1, width = 13, height = 4)

  # E2. Tn_CD8 stemness vs mGFR 散点
  p2_data <- agg
  if ("Stemness_Naive_score" %in% colnames(p2_data)) {
    ct_obj <- suppressWarnings(cor.test(p2_data$mGFR,
                                        p2_data$Stemness_Naive_score))
    p2 <- ggplot(p2_data,
                 aes(mGFR, Stemness_Naive_score, color = group)) +
      geom_smooth(method = "lm", se = TRUE,
                  color = "grey40", fill = "grey88", linetype = "dashed") +
      geom_point(size = 3.5) +
      geom_text_repel(aes(label = sample), size = 3, color = "grey20") +
      scale_color_manual(values = c(HIGH = "#4DBBD5", LOW = "#E64B35")) +
      theme_classic(base_size = 12) +
      labs(title = paste(target_ct, "stemness vs mGFR"),
           subtitle = sprintf("Pearson r = %.3f, p = %.3f",
                              ct_obj$estimate, ct_obj$p.value),
           x = "mGFR (mL/min/1.73m²)",
           y = "Stemness/Naive score (mean)",
           color = "Group")
    ggsave(file.path(OUT, paste0(ct_short, "_stemness_vs_mGFR.pdf")),
           p2, width = 7, height = 5.5)
  }

  # E3. Stemness vs PreEffector 散点 (按样本)
  if (all(c("Stemness_Naive_score","PreEffector_score") %in% colnames(agg))) {
    p3 <- ggplot(agg, aes(Stemness_Naive_score, PreEffector_score,
                          color = group)) +
      geom_point(size = 4) +
      geom_text_repel(aes(label = sample), size = 3, color = "grey20") +
      scale_color_manual(values = c(HIGH = "#4DBBD5", LOW = "#E64B35")) +
      theme_classic(base_size = 12) +
      labs(title = paste(target_ct, "naïve vs effector axis"),
           subtitle = "右下 = 真幼稚 | 左上 = 已分化",
           x = "Stemness/Naive score",
           y = "Pre-effector score")
    ggsave(file.path(OUT, paste0(ct_short, "_naive_vs_effector_axis.pdf")),
           p3, width = 7, height = 6)
  }
}

cat("\n[t3_05] 全部完成. 输出:\n")
print(list.files(OUT))
cat("\n关键解读:\n")
cat("  - Stemness_Naive_score 在 LOW 组下降 + PreEffector_score 在 LOW 组上升\n")
cat("    = 'naive in name only', LOW 组 Tn_CD8 已不再真正幼稚\n")
cat("  - cyto_TRACE_like (gene count) 升高 in LOW = transcriptome 多样化 → 失稳定\n")
cat("  - fate_score (= stemness - pre-effector) 负相关 mGFR = LOW 组 fate 偏移\n")
