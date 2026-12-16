# figure4.R - Figure 4 assembled from the panels saved by the analysis steps, with its Source Data workbook
# (run after all steps).
# a-d scatac/6_da_peaks.R; e scatac/7_coverage.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/Fig4*.rds, results/source_data/Fig4*.csv
# Out: results/figures/main/Figure4.{pdf,png}, results/source_data/workbooks/SourceData_Figure4.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "Figure4",
  R(62, Fig4a = 78, Fig4b = 105),
  R(90, Fig4c = 105, Fig4d = 78),
  R(66, Fig4e_BACH2 = 91.5, Fig4e_IL1B = 91.5))
write_source_data(cfg, "Figure4")
