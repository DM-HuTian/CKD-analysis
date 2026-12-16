# supp_note2_data.R - Supplementary Note 2. In silico transcription-factor knockout (CellOracle).
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scrna/15_celloracle/{driver_screen.csv, assignments.csv, max_null.csv}
# Out: results/tables/supplementary/SuppNote2.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppNote2",
  title = "Supplementary Note 2. In silico transcription-factor knockout (CellOracle)",
  sheets = list(
    driver_screen = read_result(cfg, "scrna", "15_celloracle", "driver_screen.csv"),
    assignments = read_result(cfg, "scrna", "15_celloracle", "assignments.csv"),
    max_null = read_result(cfg, "scrna", "15_celloracle", "max_null.csv")),
  about = c(
    "Cosine of each knockout with the observed low - high shift; permutation P over the 56 assignments",
    "Cosine for every TF and assignment",
    "Largest |cosine| per assignment (scrna/15_celloracle.R, .py)"))
