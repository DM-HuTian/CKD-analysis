# supp_table12.R - Supplementary Table 12. Transcription-factor activity by population.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scrna/9_tf_activity/tf_activity.csv
# Out: results/tables/supplementary/SuppTable12.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppTable12",
  title = "Supplementary Table 12. Transcription-factor activity by population",
  sheets = list(
    tf_activity = read_result(cfg, "scrna", "9_tf_activity", "tf_activity.csv")),
  about = "decoupleR univariate linear model on the DESeq2 Wald statistic (immediate-early genes removed), CollecTRI network, BH within population (scrna/9_tf_activity.R)")
