# supp_figure8.R - Supplementary Figure 8: coverage tracks by donor.
# Assembled from the panels saved by the analysis steps, with its Source Data workbook (run after all steps).
# Panels: a, b scatac/7_coverage.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/FigS8*.rds, results/source_data/FigS8*.csv
# Out: results/figures/supplementary/SuppFig8.{pdf,png}, results/source_data/workbooks/SourceData_SuppFig8.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppFig8",
  R(95, FigS8a = 91.5, FigS8b = 91.5))
write_source_data(cfg, "SuppFig8")
