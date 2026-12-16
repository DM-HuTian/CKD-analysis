# supp_table13.R - Supplementary Table 13. Donor-level features, regulator evidence and partial correlations (Fig. 5).
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/tables/{SuppTable13a_donor_features.csv, SuppTable13b_partial_correlations.csv,
#      SuppTable13c_regulators.csv, SuppTable13d_signalling.csv}
# Out: results/tables/supplementary/SuppTable13.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppTable13",
  title = "Supplementary Table 13. Donor-level features, regulator evidence and partial correlations (Fig. 5)",
  sheets = list(
    donor_features = read_result(cfg, "tables", "SuppTable13a_donor_features.csv"),
    partial_correlations = read_result(cfg, "tables", "SuppTable13b_partial_correlations.csv"),
    regulators = read_result(cfg, "tables", "SuppTable13c_regulators.csv"),
    signalling = read_result(cfg, "tables", "SuppTable13d_signalling.csv")),
  about = c(
    "Six donor-level features and their batch-adjusted z scores",
    "Partial Spearman correlations with lower mGFR and older age",
    "Evidence for 16 transcription factors in three layers",
    "CellChat probability between classical monocytes and CD8 T cells (integration/1_figure5.R)"))
