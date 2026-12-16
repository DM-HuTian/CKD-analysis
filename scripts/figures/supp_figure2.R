# supp_figure2.R - Supplementary Figure 2: sequencing-depth batch.
# Assembled from the panels saved by the analysis steps, with its Source Data workbook (run after all steps).
# Panels: a-c scrna/4_annotate.R; d scrna/7_pseudobulk_de.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/FigS2*.rds, results/source_data/FigS2*.csv
# Out: results/figures/supplementary/SuppFig2.{pdf,png}, results/source_data/workbooks/SourceData_SuppFig2.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppFig2",
  R(60, FigS2a = 91.5, FigS2b = 91.5),
  R(60, FigS2c = 91.5, FigS2d = 91.5))
write_source_data(cfg, "SuppFig2")
