# supp_table5.R - Supplementary Table 5. Module-score screen.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scrna/12_module_scores/module_screen.csv
# Out: results/tables/supplementary/SuppTable5.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppTable5",
  title = "Supplementary Table 5. Module-score screen",
  sheets = list(
    module_screen = read_result(cfg, "scrna", "12_module_scores", "module_screen.csv")),
  about = "AddModuleScore per compartment: score ~ scale(mGFR) + (1 | donor), Spearman of donor means, BH (scrna/12_module_scores.R)")
