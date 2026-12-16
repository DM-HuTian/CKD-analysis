# supp_figure3.R - Supplementary Figure 3: composition scan of 28 subsets; leave-one-out and rank-based sensitivity.
# Assembled from the panels saved by the analysis steps, with its Source Data workbook (run after all steps).
# Panels: a-c scrna/6_composition.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/FigS3*.rds, results/source_data/FigS3*.csv
# Out: results/figures/supplementary/SuppFig3.{pdf,png}, results/source_data/workbooks/SourceData_SuppFig3.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppFig3",
  R(92, FigS3a = 92, FigS3b = 70),
  R(60, FigS3c = 92))
write_source_data(cfg, "SuppFig3")
