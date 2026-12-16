# Shared config and helpers. source() this first in every script.

suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Signac); library(Matrix)
  library(dplyr); library(tidyr); library(ggplot2); library(ggrepel)
  library(GenomicRanges)
})

# Paths
PROJ       <- "~/brain"
SEURAT_RDS <- file.path(PROJ, "HIGH_vs_LOW_celltypenew_with_meta_singleR.rds")
ATAC_RDS   <- file.path(PROJ, "HIAC_v2_output/05_scATAC/44G_atac_with_links.rds")
OUT        <- file.path(PROJ, "HIAC_v2_output/05_scATAC")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# Metadata columns
COL_CT     <- "singleR_label"
COL_SAMPLE <- "orig.ident"
FOCUS_CT   <- "Naive CD8 T cells"
MIN_CELLS  <- 20

# Palette / theme
COL_HIGH <- "#4DBBD5"; COL_LOW <- "#E64B35"
GROUP_COL <- c(HIGH = COL_HIGH, LOW = COL_LOW)
theme_paper <- theme_classic(base_size = 11) +
  theme(axis.text = element_text(color = "black"), panel.grid = element_blank(),
        strip.background = element_blank(), strip.text = element_text(face = "bold"))

# TF families of interest
FAM <- list(
  `AP-1` = c("FOS","FOSB","JUN","JUNB","JUND","ATF3","BATF","JDP2"),
  RFX    = c("RFX1","RFX2","RFX3","RFX4","RFX5"),
  RUNX   = c("RUNX1","RUNX2","RUNX3"),
  ctrl   = c("TCF7","LEF1","KLF2"))
FOCUS_TFS   <- c("TCF7","LEF1","FOS","FOSB","JUN","JUNB","JUND","ATF3","BATF","KLF2","STAT1")
NAIVE_GENES <- c("TCF7","LEF1","SELL","CCR7","BACH2","IL7R","KLF2")
fam_of <- function(tf) { tf <- toupper(tf)
  if (grepl("^FOS|^JUN|^ATF3$|^BATF|^JDP2", tf)) "AP-1"
  else if (grepl("^RFX[0-9]", tf)) "RFX"
  else if (grepl("^RUNX[0-9]", tf)) "RUNX" else NA_character_ }

# v5-safe matrix accessor
get_mat <- function(o, assay, layer = "data") {
  a <- o[[assay]]
  if (inherits(a, "Assay5")) SeuratObject::LayerData(SeuratObject::JoinLayers(o, assay = assay), assay = assay, layer = layer)
  else SeuratObject::GetAssayData(o, assay = assay, layer = layer)
}

# Per-donor pseudobulk within a cell type
donor_pb <- function(o, cells, assay, layer, fun = Matrix::rowMeans, sample_col = COL_SAMPLE, min_cells = MIN_CELLS) {
  m <- get_mat(o, assay, layer)[, cells, drop = FALSE]
  meta <- o@meta.data[cells, ]
  s <- unique(meta[[sample_col]])
  s <- s[sapply(s, function(x) sum(meta[[sample_col]] == x) >= min_cells)]
  pb <- sapply(s, function(x) fun(m[, rownames(meta)[meta[[sample_col]] == x], drop = FALSE]))
  as.matrix(pb)
}

ggsave_pdf <- function(p, f, w = 7, h = 5) ggsave(file.path(OUT, f), p, width = w, height = h, useDingbats = FALSE)
