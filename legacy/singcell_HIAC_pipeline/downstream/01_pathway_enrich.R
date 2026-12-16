# ============================================================
# 01_pathway_enrich.R  —  通路富集 (轻量版, 无需 clusterProfiler)
#
# 用 msigdbr + base R phyper() 做超几何检验,
# 绕过 clusterProfiler 的 ggtree 编译问题.
#
# 输入: 05_DEG_mGFR_low_vs_high_significant.csv
# 输出: ~/brain/HIAC_downstream/01_pathway/
# ============================================================

OUT <- "~/brain/HIAC_downstream/01_pathway"
DEG_CSV <- "~/brain/HIAC_output_singleR/results/05_DEG_mGFR_low_vs_high_significant.csv"
DEG_ALL <- "~/brain/HIAC_output_singleR/results/05_DEG_mGFR_low_vs_high_all.csv"

FOCUS_CTS <- c("Naive CD8 T cells", "Naive CD4 T cells",
               "Th1 cells", "Th2 cells", "Th17 cells",
               "T regulatory cells", "Natural killer cells",
               "Classical monocytes", "Non-Vd2 gd T cells",
               "Vd2 gd T cells", "Terminal effector CD4 T cells",
               "Terminal effector CD8 T cells")

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 装包 (msigdbr 在 CRAN, 一般能装上) ----
if (!requireNamespace("msigdbr", quietly = TRUE))
  install.packages("msigdbr")
suppressPackageStartupMessages({
  library(msigdbr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- 加载 ----
deg_sig <- read.csv(DEG_CSV, stringsAsFactors = FALSE)
deg_all <- read.csv(DEG_ALL, stringsAsFactors = FALSE)
cat("[01] sig DEG:", nrow(deg_sig),
    "| all DEG:", nrow(deg_all), "\n")

# 通用宇宙 (background): 每 ct 测试过的所有基因
universe_per_ct <- deg_all %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(genes = list(unique(gene)), .groups = "drop")

# ---- gene sets (Hallmark + Reactome + GO BP via msigdbr) ----
cat("[01] 下载 MSigDB gene sets...\n")
msig_h <- msigdbr(species = "Homo sapiens", collection = "H") %>%
          dplyr::select(gs_name, gene_symbol)
msig_r <- msigdbr(species = "Homo sapiens", collection = "C2",
                  subcollection = "CP:REACTOME") %>%
          dplyr::select(gs_name, gene_symbol)
msig_g <- msigdbr(species = "Homo sapiens", collection = "C5",
                  subcollection = "GO:BP") %>%
          dplyr::select(gs_name, gene_symbol)
msig_k <- msigdbr(species = "Homo sapiens", collection = "C2",
                  subcollection = "CP:KEGG_LEGACY") %>%
          dplyr::select(gs_name, gene_symbol)
cat("  Hallmark:", length(unique(msig_h$gs_name)),
    "| Reactome:", length(unique(msig_r$gs_name)),
    "| GO BP:", length(unique(msig_g$gs_name)),
    "| KEGG:", length(unique(msig_k$gs_name)), "\n")

# ---- 手动超几何检验 ----
hyper_test <- function(genes, gene_set_db, universe, db_name) {
  N <- length(universe)               # 总基因数
  n <- length(intersect(genes, universe))  # 输入基因 (在 universe 中)
  if (n == 0 || N == 0) return(NULL)

  result <- gene_set_db %>%
    dplyr::filter(gene_symbol %in% universe) %>%
    dplyr::group_by(gs_name) %>%
    dplyr::summarise(
      K = dplyr::n(),                  # gene set 中在 universe 的基因数
      overlap_genes = paste(intersect(unique(gene_symbol), genes),
                            collapse = "/"),
      k = sum(unique(gene_symbol) %in% genes),  # 重叠基因数
      .groups = "drop") %>%
    dplyr::filter(k >= 3, K >= 5, K <= 500) %>%
    dplyr::mutate(
      pvalue = phyper(k - 1, K, N - K, n, lower.tail = FALSE),
      enrichment = (k / n) / (K / N),
      gene_ratio = sprintf("%d/%d", k, n),
      bg_ratio   = sprintf("%d/%d", K, N),
      db = db_name)
  result$padj <- p.adjust(result$pvalue, "BH")
  result %>%
    dplyr::filter(padj < 0.1) %>%
    dplyr::arrange(padj) %>%
    dplyr::select(db, gs_name, k, K, gene_ratio, bg_ratio,
                  enrichment, pvalue, padj, overlap_genes)
}

# ---- 主循环 ----
all_results <- list()
for (ct in intersect(FOCUS_CTS, unique(deg_sig$celltype))) {
  d   <- subset(deg_sig, celltype == ct)
  uni <- universe_per_ct$genes[[which(universe_per_ct$celltype == ct)]]
  if (length(uni) < 100) next

  for (dir in c("UP", "DN")) {
    genes <- if (dir == "UP") d$gene[d$avg_log2FC > 0]
             else            d$gene[d$avg_log2FC < 0]
    if (length(genes) < 10) next
    cat(sprintf("[01] %-30s %s n=%d\n", ct, dir, length(genes)))

    res_h <- hyper_test(genes, msig_h, uni, "Hallmark")
    res_r <- hyper_test(genes, msig_r, uni, "Reactome")
    res_g <- hyper_test(genes, msig_g, uni, "GO_BP")
    res_k <- hyper_test(genes, msig_k, uni, "KEGG")

    combined <- dplyr::bind_rows(res_h, res_r, res_g, res_k)
    if (nrow(combined) == 0) next
    combined$celltype  <- ct
    combined$direction <- paste0(dir, "_in_LOW")
    all_results[[paste0(ct, "::", dir)]] <- combined
  }
}

# ---- 汇总 + 保存 ----
final <- dplyr::bind_rows(all_results)
write.csv(final, file.path(OUT, "all_enrichment.csv"), row.names = FALSE)
cat("\n[01] 总富集条目:", nrow(final), "\n")

# 每个 ct × 方向 一张 dotplot (top 20 by db)
for (key in names(all_results)) {
  d <- all_results[[key]]
  d_top <- d %>%
    dplyr::group_by(db) %>%
    dplyr::slice_min(padj, n = 6) %>%
    dplyr::ungroup()
  if (nrow(d_top) == 0) next
  d_top$short_name <- substr(d_top$gs_name, 1, 55)
  d_top$logp <- -log10(pmax(d_top$padj, 1e-300))
  p <- ggplot(d_top, aes(x = logp, y = reorder(short_name, logp),
                          color = db, size = k)) +
    geom_point() +
    facet_wrap(~ db, scales = "free_y", ncol = 1) +
    theme_classic(base_size = 9) +
    theme(strip.background = element_blank(),
          strip.text = element_text(face = "bold")) +
    labs(title = key, x = "-log10 padj", y = NULL,
         color = "Database", size = "overlap")
  ggsave(file.path(OUT, paste0(make.names(key), "_dotplot.pdf")),
         p, width = 9, height = 11)
}

# 总览: 各 ct × 方向 显著通路数
summary_tbl <- final %>%
  dplyr::group_by(celltype, direction, db) %>%
  dplyr::summarise(n_sig = dplyr::n(), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = c(direction, db),
                     values_from = n_sig, values_fill = 0)
write.csv(summary_tbl, file.path(OUT, "enrichment_summary_table.csv"),
          row.names = FALSE)

cat("\n[01] 输出:\n"); print(list.files(OUT))
cat("\n关键解读:\n")
cat("  - all_enrichment.csv 看 DN_in_LOW 中 'T cell activation', 'antigen presentation'\n")
cat("  - 看 UP_in_LOW 中 'oxidative phos', 'inflammation', 'AP-1' 通路\n")
