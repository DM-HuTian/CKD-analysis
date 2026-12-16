# figure2.R - Figure 2 assembled from the panels saved by the analysis steps, with its Source Data workbook
# (run after all steps).
# a-f scrna/6_composition.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/Fig2*.rds, results/source_data/Fig2*.csv
# Out: results/figures/main/Figure2.{pdf,png}, results/source_data/workbooks/SourceData_Figure2.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "Figure2",
  R(68, Fig2a = 100, Fig2b = 83),
  R(78, Fig2c = 91.5, Fig2d = 91.5),
  R(66, Fig2e = 91.5, Fig2f = 91.5))
write_source_data(cfg, "Figure2")
