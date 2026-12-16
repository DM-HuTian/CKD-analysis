# supp_table1.R - Supplementary Table 1. Cell counts and donor-level quality control.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/tables/SuppTable1_cells_qc.csv
# Out: results/tables/supplementary/SuppTable1.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppTable1",
  title = "Supplementary Table 1. Cell counts and donor-level quality control",
  sheets = list(
    cells_qc = read_result(cfg, "tables", "SuppTable1_cells_qc.csv")),
  about = "Per donor: library, platform, cells at each QC stage, median genes, UMIs and mitochondrial fraction, cells per final cell type (scrna/4_annotate.R)")
