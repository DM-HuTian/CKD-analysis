# figure5.R - Figure 5 assembled from the panels saved by the analysis steps, with its Source Data workbook
# (run after all steps).
# a-e integration/1_figure5.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/Fig5*.rds, results/source_data/Fig5*.csv
# Out: results/figures/main/Figure5.{pdf,png}, results/source_data/workbooks/SourceData_Figure5.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "Figure5",
  R(118, Fig5a = 95, C(88, R(60, Fig5b = 88), R(58, Fig5c = 60))),
  R(72, Fig5d = 110, Fig5e = 73))
write_source_data(cfg, "Figure5")
