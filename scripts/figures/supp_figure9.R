# supp_figure9.R - Supplementary Figure 9: senescence and differentiation markers; BACH2 per donor; age-associated genes; MIF.
# Assembled from the panels saved by the analysis steps, with its Source Data workbook (run after all steps).
# Panels: a, b, d scrna/7_pseudobulk_de.R; c scrna/11_cell_models.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/FigS9*.rds, results/source_data/FigS9*.csv
# Out: results/figures/supplementary/SuppFig9.{pdf,png}, results/source_data/workbooks/SourceData_SuppFig9.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppFig9",
  R(80, FigS9a = 85, FigS9b = 98),
  R(110, FigS9c = 100, C(83, R(72, FigS9d = 83), R(38))))
write_source_data(cfg, "SuppFig9")
