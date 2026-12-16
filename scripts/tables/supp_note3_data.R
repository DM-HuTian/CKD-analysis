# supp_note3_data.R - Supplementary Note 3. Ranking metric and depth covariate in gene-set enrichment.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scrna/14_ranking_depth/{ranking_depth.csv, ranking_depth_counts.csv}
# Out: results/tables/supplementary/SuppNote3.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppNote3",
  title = "Supplementary Note 3. Ranking metric and depth covariate in gene-set enrichment",
  sheets = list(
    sets = read_result(cfg, "scrna", "14_ranking_depth", "ranking_depth.csv"),
    counts = read_result(cfg, "scrna", "14_ranking_depth", "ranking_depth_counts.csv")),
  about = c(
    "NES of the named and removed sets under two rankings and two designs, leading-edge composition",
    "Sets at padj < 0.05 per analysis (scrna/14_ranking_depth.R)"))
