# supp_table2.R - Supplementary Table 2. Composition scan of the T-cell subsets and robustness of the naive CD8
# estimate.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scrna/6_composition/{subset_scan.csv, naive_cd8_rank_sensitivity.csv, naive_cd8_leave_one_out.csv}
# Out: results/tables/supplementary/SuppTable2.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppTable2",
  title = "Supplementary Table 2. Composition scan of the T-cell subsets and robustness of the naive CD8 estimate",
  sheets = list(
    subset_scan = read_result(cfg, "scrna", "6_composition", "subset_scan.csv"),
    naive_cd8_sensitivity = read_result(cfg, "scrna", "6_composition", "naive_cd8_rank_sensitivity.csv"),
    naive_cd8_leave_one_out = read_result(cfg, "scrna", "6_composition", "naive_cd8_leave_one_out.csv")),
  about = c(
    "Spearman correlation of each subset's fraction with mGFR, with BH-adjusted P",
    "Naive CD8 fraction vs mGFR under alternative denominators, libraries and adjustments",
    "Spearman rho without each donor (scrna/6_composition.R)"))
