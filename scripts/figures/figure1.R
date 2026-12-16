# figure1.R - Figure 1 assembled from the panels saved by the analysis steps, with its Source Data workbook
# (run after all steps).
# a-e scrna/4_annotate.R; f scrna/6_composition.R; g-j scatac/4_annotate.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/Fig1*.rds, results/source_data/Fig1*.csv
# Out: results/figures/main/Figure1.{pdf,png}, results/source_data/workbooks/SourceData_Figure1.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "Figure1",
  R(48, Fig1a = 64, Fig1b = 119),
  R(34, Fig1c = 183),
  R(64, Fig1d = 100, Fig1e = 83),
  R(102, C(121, R(46, Fig1f = 121), R(56, Fig1g = 60, Fig1h = 61)),
         C(62, R(48, Fig1i = 62), R(54, Fig1j = 62))))
write_source_data(cfg, "Figure1")
