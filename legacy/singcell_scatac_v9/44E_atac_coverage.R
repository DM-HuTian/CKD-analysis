suppressPackageStartupMessages({
  library(Signac); library(Seurat); library(SeuratObject)
  library(patchwork); library(ggplot2)
})

OUT_ATAC <- "~/brain/HIAC_v2_output/05_scATAC"
DefaultAssay(atac_merged) <- "ATAC"

# Subset Naive CD8 (pred score > 0.3)
ncd8_cells <- colnames(atac_merged)[
  atac_merged$predicted.id == "Naive CD8 T cells" &
    atac_merged$prediction.score.max > 0.3]
atac_ncd8 <- subset(atac_merged, cells = ncd8_cells)
cat("Naive CD8: ", ncol(atac_ncd8), " cells\n")
print(table(atac_ncd8$sample, atac_ncd8$group))

# 验证 fragments path 可用
frag_list <- Fragments(atac_ncd8[["ATAC"]])
cat("\nfragments paths:\n")
for (f in frag_list) {
  cat("  ", f@path, " | exists: ", file.exists(f@path), "\n", sep="")
}

# 6 个 naive identity genes
GENES_TO_PLOT <- c("TCF7","LEF1","CCR7","IL7R","SELL","KLF2")

for (gene in GENES_TO_PLOT) {
  cat("\n  ", gene, " ... ", sep="")
  ts <- Sys.time()
  
  # 按 group (HIGH vs LOW)
  p_group <- tryCatch({
    CoveragePlot(
      object = atac_ncd8, region = gene,
      group.by = "group",
      extend.upstream = 5000, extend.downstream = 5000,
      annotation = TRUE, peaks = TRUE)
  }, error = function(e) {
    cat("group err: ", conditionMessage(e), "\n"); NULL
  })
  
  # 按 sample (4 个 donor)
  p_sample <- tryCatch({
    CoveragePlot(
      object = atac_ncd8, region = gene,
      group.by = "sample",
      extend.upstream = 5000, extend.downstream = 5000,
      annotation = TRUE, peaks = TRUE)
  }, error = function(e) {
    cat("sample err: ", conditionMessage(e), "\n"); NULL
  })
  
  if (!is.null(p_group)) {
    cairo_pdf(file.path(OUT_ATAC,
                        sprintf("44E_coverage_%s_by_group.pdf", gene)),
              width = 10, height = 4.5)
    print(p_group); dev.off()
  }
  if (!is.null(p_sample)) {
    cairo_pdf(file.path(OUT_ATAC,
                        sprintf("44E_coverage_%s_by_sample.pdf", gene)),
              width = 10, height = 6)
    print(p_sample); dev.off()
  }
  cat(round(as.numeric(Sys.time() - ts, units = "secs"), 0), "s\n", sep="")
}

cat("\n[44E] 完成\n")
print(list.files(OUT_ATAC, pattern = "^44E_coverage"))