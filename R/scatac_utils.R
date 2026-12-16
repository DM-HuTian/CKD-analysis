# Helpers shared by the scATAC-seq scripts.

# The scATAC libraries: donor label, group and library folder below inputs$scatac_dir (samples.tsv).
# The library folder name is an identifier: it is used to read files only and never written to results.
atac_libraries <- function(cfg) {
  s <- read.delim(hiac_path(cfg, "inputs", "sample_sheet"), colClasses = "character")
  s <- s[s$scatac_library_id != "", ]
  data.frame(donor = s$donor_label, group = s$group, library = s$scatac_library_id,
             dir = file.path(hiac_path(cfg, "inputs", "scatac_dir"), s$scatac_library_id), stringsAsFactors = FALSE)
}

# 16-nt cell barcode with its GEM-well suffix, without library prefixes
atac_bc <- function(x) regmatches(x, regexpr("[ACGT]{16}-[0-9]+", x))

# Cell types of Fig. 1g-j (v9 F1_all.R): transferred SingleR labels collapsed to broad types
atac_coarse <- function(x) {
  x <- as.character(x)
  ifelse(grepl("monocyte", x, ignore.case = TRUE), "Monocytes",
  ifelse(grepl("dendritic", x, ignore.case = TRUE), "Dendritic cells",
  ifelse(grepl("killer", x, ignore.case = TRUE), "NK cells",
  ifelse(grepl("B cells|Plasmablast", x, ignore.case = TRUE), "B cells",
  ifelse(grepl("neutrophil|basophil", x, ignore.case = TRUE), "Granulocytes",
  ifelse(grepl("Progenitor", x, ignore.case = TRUE), "Progenitor",
  ifelse(grepl("CD8", x), "CD8 T cells",
  ifelse(grepl("CD4|Th1|Th2|Th17|regulatory|Follicular|helper", x, ignore.case = TRUE), "CD4 T cells",
  ifelse(grepl("T cells|MAIT|gd T", x, ignore.case = TRUE), "Other T cells", "Other")))))))))
}
ATAC_COARSE_COL <- c("CD8 T cells" = "#3C77AF", "CD4 T cells" = "#8FC0E0", "Other T cells" = "#1F4E79", "NK cells" = "#00A087",
                     "Monocytes" = "#E8802A", "Dendritic cells" = "#F5C26B", "B cells" = "#E64B35", "Granulocytes" = "#C9C9C9",
                     "Progenitor" = "#8E6FB0", "Other" = "#8A8A8A")
# Broad types shared by scRNA (final_celltype) and scATAC (coarse) for the composition comparison (Fig. 1i, j)
RNA_COMMON <- c("T cells" = "T cells", "CD4 Effector Memory T cells" = "T cells", "NKT cells" = "T cells", "NK cells" = "NK cells",
                "Classical monocytes" = "Monocytes", "Non-classical monocytes" = "Monocytes",
                "Myeloid dendritic cells" = "Dendritic cells", "Plasmacytoid dendritic cells" = "Dendritic cells",
                "B cells" = "B cells", "Plasmablasts" = "B cells", "Neutrophils" = "Granulocytes", "Platelets" = "Other")
ATAC_COMMON <- c("CD8 T cells" = "T cells", "CD4 T cells" = "T cells", "Other T cells" = "T cells", "Monocytes" = "Monocytes",
                 "Dendritic cells" = "Dendritic cells", "NK cells" = "NK cells", "B cells" = "B cells",
                 "Granulocytes" = "Granulocytes", "Progenitor" = "Other", "Other" = "Other")
COMMON_LEVELS <- c("T cells", "NK cells", "B cells", "Monocytes", "Dendritic cells", "Granulocytes", "Other")

# The two populations of the accessibility analysis (Fig. 4): transferred label containing CD8, and classical monocytes
ATAC_POPS <- list("CD8 T cells" = function(lab) grepl("CD8", lab),
                  "Classical monocytes" = function(lab) lab == "Classical monocytes")
# Cell classes of the Fig. 4a UMAP
fig4_class <- function(lab) {
  ifelse(grepl("CD8", lab), "CD8 T cells", ifelse(lab == "Classical monocytes", "Classical monocytes",
  ifelse(grepl("CD4|Th1|Th2|Th17|regulatory|Follicular", lab), "CD4 T cells", ifelse(grepl("killer", lab), "NK cells",
  ifelse(grepl("B cells|Plasmablast", lab), "B cells", ifelse(grepl("monocyte|dendritic", lab, ignore.case = TRUE),
         "Other myeloid", "Other"))))))
}
FIG4_COL <- c("CD8 T cells" = "#6A51A3", "Classical monocytes" = "#E6A532", "CD4 T cells" = "#BCBDDC", "NK cells" = "#C7E9C0",
              "B cells" = "#FDD0C3", "Other myeloid" = "#F3E0B5", "Other" = "#E0E0E0")

# Motif families of Fig. 4c and Fig. 5a (factors sharing a core recognition element)
MOTIF_FAMILIES <- list("NF-κB" = c("NFKB1", "NFKB2", "REL", "RELA"), "AP-1 / BACH" = c("FOS", "JUN", "BATF", "BACH2"),
                       "Myeloid" = c("CEBPB", "SPI1"), "Stress" = "ATF4", "Effector" = c("TBX21", "EOMES", "RUNX3"),
                       "Naive" = c("TCF7", "LEF1"))

# Lin's concordance correlation coefficient
lin_ccc <- function(x, y) {
  mx <- mean(x); my <- mean(y)
  2 * mean((x - mx) * (y - my)) / (mean((x - mx)^2) + mean((y - my)^2) + (mx - my)^2)
}
