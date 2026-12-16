# supp_figure5.R - Supplementary Figure 5: depth-matched sensitivity analyses.
# Assembled from the panels saved by the analysis steps, with its Source Data workbook (run after all steps).
# Panels: a, b scrna/7_pseudobulk_de.R; c scrna/8_gsea.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/FigS5*.rds, results/source_data/FigS5*.csv
# Out: results/figures/supplementary/SuppFig5.{pdf,png}, results/source_data/workbooks/SourceData_SuppFig5.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppFig5",
  R(64, FigS5a = 70, FigS5b = 113),
  R(65, FigS5c = 85))
write_source_data(cfg, "SuppFig5")
