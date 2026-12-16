# supp_figure1.R - Supplementary Figure 1: scRNA-seq QC; the 29 annotated cell types.
# Assembled from the panels saved by the analysis steps, with its Source Data workbook (run after all steps).
# Panels: a-c scrna/4_annotate.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/FigS1*.rds, results/source_data/FigS1*.csv
# Out: results/figures/supplementary/SuppFig1.{pdf,png}, results/source_data/workbooks/SourceData_SuppFig1.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppFig1",
  R(98, FigS1a = 88, FigS1b = 95),
  R(95, FigS1c = 63))
write_source_data(cfg, "SuppFig1")
