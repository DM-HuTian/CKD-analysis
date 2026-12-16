# supp_figure4.R - Supplementary Figure 4: within-subset analysis of the CD8 programme.
# Assembled from the panels saved by the analysis steps, with its Source Data workbook (run after all steps).
# Panels: a-c scrna/11_cell_models.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/FigS4*.rds, results/source_data/FigS4*.csv
# Out: results/figures/supplementary/SuppFig4.{pdf,png}, results/source_data/workbooks/SourceData_SuppFig4.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppFig4",
  R(58, FigS4a = 150),
  R(55, FigS4b = 150),
  R(75, FigS4c = 90))
write_source_data(cfg, "SuppFig4")
