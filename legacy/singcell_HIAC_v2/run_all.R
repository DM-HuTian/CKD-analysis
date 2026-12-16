# ============================================================
# run_all.R
#   HIAC v2 主串联. 一键跑全套, 或单独跑某 part.
#
#   用法:
#     source("~/brain/HIAC_v2/run_all.R")               # 跑全套
#     source("~/brain/HIAC_v2/run_all.R"); run_part(1)  # 只跑 Part 1
# ============================================================

source("~/brain/HIAC_v2/00_config.R")

# 每个 part 的脚本列表
PARTS <- list(
  "1_scRNA_standard" = c(
    "01_overview_umap.R",
    "02_composition.R",
    "03_DEG_MAST.R",
    "04_pathway_enrich.R",
    "05_TF_decoupleR.R"
  ),
  "2_clock" = c(
    "10_clock_Ping.R",
    "11_clock_Meyer.R",
    "12_clock_Tarkhov.R",
    "13_clock_scImmuAging.R",
    "14_signature_senescence.R",
    "15_clock_benchmark.R"
  ),
  "3_core_ct" = c(
    "20_core_ct_identify.R",
    "21_TnCD8_subcluster.R",
    "22_TnCD8_pseudotime.R",
    "23_TnCD8_fate.R",
    "24_TnCD8_DEG.R"
  ),
  "4_cellchat" = c(
    "30_cellchat.R"
  ),
  "5_scATAC" = c(
    "40_atac_qc.R",
    "41_atac_normalize.R",
    "42_atac_integration.R",
    "43_atac_label_transfer.R",
    "44_atac_DAR.R",
    "45_atac_motif.R",
    "46_atac_footprint.R",
    "47_atac_RNA_pseudobulk.R",
    "48_atac_LinkPeaks.R"
  ),
  "5b_scATAC_extended" = c(
    "50_atac_chromVAR_donorlevel.R",
    "51_atac_motif_volcano.R",
    "52_atac_DAR_annotate.R",
    "53_atac_RNA_concordance.R",
    "54_atac_footprint_quant.R"
  ),
  "6_figures" = c(
    "90_F1_overview.R",
    "91_F2_clock.R",
    "92_F3_TnCD8.R",
    "93_F4_mechanism.R",
    "94_F5_ATAC.R",
    "95_F6_robustness.R",
    "96_F7_ATAC_extended.R"
  )
)

run_part <- function(i) {
  if (is.numeric(i)) i <- names(PARTS)[i]
  if (!i %in% names(PARTS)) stop("未知 part: ", i)
  cat("\n========================================\n")
  cat("Part: ", i, "\n", sep = "")
  cat("========================================\n")
  for (s in PARTS[[i]]) {
    sp <- file.path("~/brain/HIAC_v2", s)
    if (!file.exists(sp)) {
      cat("  [skip] ", s, " (脚本尚未生成)\n", sep = "")
      next
    }
    cat("\n>>> ", s, "\n", sep = "")
    t0 <- Sys.time()
    tryCatch(source(sp),
             error = function(e) {
               cat("  [ERROR] ", conditionMessage(e), "\n", sep = "")
             })
    cat("  耗时: ", round(as.numeric(Sys.time() - t0, units = "secs"), 1),
        " s\n", sep = "")
  }
}

run_all <- function() {
  for (p in names(PARTS)) run_part(p)
}

cat("[run_all] 用法:\n")
cat("  run_part(1)   # 只跑 scRNA 标准分析\n")
cat("  run_part(2)   # 只跑 aging clock\n")
cat("  run_part(5)   # 只跑 scATAC\n")
cat("  run_all()     # 全部\n")
