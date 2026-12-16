# supp_note3.R - Figure of Supplementary Note 3: ranking metric and depth covariate in gene-set enrichment.
# Assembled from the panels saved by the analysis steps, with its Source Data workbook (run after all steps).
# Panels: scrna/14_ranking_depth.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/NoteS3*.rds, results/source_data/NoteS3*.csv
# Out: results/figures/supplementary/SuppNote3.{pdf,png}, results/source_data/workbooks/SourceData_SuppNote3.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppNote3",
  R(72, NoteS3 = 160))
write_source_data(cfg, "SuppNote3")
