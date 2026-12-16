suppressPackageStartupMessages({
  library(Signac); library(Seurat); library(SeuratObject)
  library(JASPAR2020); library(TFBSTools); library(motifmatchr)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(chromVAR)
  library(dplyr); library(ggplot2); library(patchwork)
})

OUT_ATAC <- "~/brain/HIAC_v2_output/05_scATAC"
atac_merged <- readRDS(file.path(OUT_ATAC, "43_atac_labeled.rds"))
DefaultAssay(atac_merged) <- "ATAC"
cat("loaded: ", ncol(atac_merged), " cells\n", sep="")

# ============================================================
# 取 JASPAR2020 vertebrates motif
# ============================================================
cat("\n[44B] 取 JASPAR2020 motif\n")
pfm <- getMatrixSet(
  x = JASPAR2020,
  opts = list(species = 9606, collection = "CORE"))
cat("  motif count: ", length(pfm), "\n", sep="")

# ============================================================
# AddMotifs (慢, 5-10 min: motif × peak 扫描)
# ============================================================
cat("\n[44B] AddMotifs (扫 motif 在 peak 中)\n")
ts <- Sys.time()
atac_merged <- AddMotifs(
  object = atac_merged,
  genome = BSgenome.Hsapiens.UCSC.hg38,
  pfm = pfm)
cat("  耗时: ", round(as.numeric(Sys.time() - ts, units="mins"), 1), " min\n", sep="")

# ============================================================
# RunChromVAR (10-20 min)
# ============================================================
cat("\n[44B] RunChromVAR\n")
ts <- Sys.time()
atac_merged <- RunChromVAR(
  object = atac_merged,
  genome = BSgenome.Hsapiens.UCSC.hg38)
cat("  耗时: ", round(as.numeric(Sys.time() - ts, units="mins"), 1), " min\n", sep="")

# chromVAR 结果是新 assay
DefaultAssay(atac_merged) <- "chromvar"
cat("\n  chromvar assay: ", nrow(atac_merged), " motif × ",
    ncol(atac_merged), " cell\n", sep="")
print(head(rownames(atac_merged), 10))

saveRDS(atac_merged, file.path(OUT_ATAC, "44_atac_with_chromvar.rds"))

# ============================================================
# 44C. 关键 motif 提取 (AP-1 / NF-κB / STAT / IRF / 衰老 TF)
# ============================================================
cat("\n[44C] 提取核心 TF motif\n")

# JASPAR ID → 名字 (motif 名字带 ID 前缀)
get_motif_id <- function(symbol) {
  ids <- name(pfm)
  hits <- names(ids)[grepl(paste0("^", symbol, "(::|$)"),
                           ids, ignore.case = TRUE)]
  if (length(hits) == 0) {
    hits <- names(ids)[grepl(symbol, ids, ignore.case = TRUE)]
  }
  if (length(hits) == 0) return(NA_character_)
  hits[1]
}

AGING_TFS <- c("FOS","JUN","JUNB","JUND","FOSB","FOSL1","FOSL2","ATF3","BATF",
               "NFKB1","NFKB2","RELA","RELB",
               "STAT1","STAT3","STAT5A","STAT5B","STAT6",
               "IRF1","IRF3","IRF4","IRF5","IRF7","IRF8",
               "TP53","MYC","E2F1",
               "FOXO1","FOXO3","FOXO4",
               "TCF7","LEF1","KLF2","KLF4","BCL6","TBX21","EOMES","BACH2")

motif_map <- data.frame(
  symbol = AGING_TFS,
  motif_id = sapply(AGING_TFS, get_motif_id),
  stringsAsFactors = FALSE)
motif_map <- motif_map[!is.na(motif_map$motif_id), ]
cat("  找到 motif: ", nrow(motif_map), "/", length(AGING_TFS), "\n", sep="")
print(motif_map)

cat("\n[44B] 完成 + saved\n")