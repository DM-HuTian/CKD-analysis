# supp_note1_data.R - Supplementary Note 1. Transcriptomic ageing clocks.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scrna/13_clock_check/{clock_calibration.csv, clock_predictions.csv}
# Out: results/tables/supplementary/SuppNote1.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppNote1",
  title = "Supplementary Note 1. Transcriptomic ageing clocks",
  sheets = list(
    calibration = read_result(cfg, "scrna", "13_clock_check", "clock_calibration.csv"),
    predictions = read_result(cfg, "scrna", "13_clock_check", "clock_predictions.csv")),
  about = c(
    "Per clock model: predicted vs chronological age, MAE, bias, correlations",
    "Predicted age per donor (scrna/13_clock_check.R)"))
