# supp_table9.R - Supplementary Table 9. Senescence and differentiation markers in pooled CD8 T cells.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scrna/7_pseudobulk_de/senescence_markers_cd8.csv
# Out: results/tables/supplementary/SuppTable9.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppTable9",
  title = "Supplementary Table 9. Senescence and differentiation markers in pooled CD8 T cells",
  sheets = list(
    markers = read_result(cfg, "scrna", "7_pseudobulk_de", "senescence_markers_cd8.csv")),
  about = "DESeq2 log2 fold change with 95% CI (scrna/7_pseudobulk_de.R)")
