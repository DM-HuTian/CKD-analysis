# supp_table7.R - Supplementary Table 7. Overlap between accessibility and expression.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scatac/6_da_peaks/overlap.csv
# Out: results/tables/supplementary/SuppTable7.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppTable7",
  title = "Supplementary Table 7. Overlap between accessibility and expression",
  sheets = list(
    overlap = read_result(cfg, "scatac", "6_da_peaks", "overlap.csv")),
  about = "Nearest genes of opening or closing peaks vs up- or down-regulated genes: observed, expected, hypergeometric P (scatac/6_da_peaks.R)")
