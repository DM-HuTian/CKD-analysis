# figure3.R - Figure 3 assembled from the panels saved by the analysis steps, with its Source Data workbook
# (run after all steps).
# a, d, e scrna/7_pseudobulk_de.R; b, c scrna/8_gsea.R; f scrna/9_tf_activity.R; g-i scrna/10_cellchat.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/Fig3*.rds, results/source_data/Fig3*.csv
# Out: results/figures/main/Figure3.{pdf,png}, results/source_data/workbooks/SourceData_Figure3.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "Figure3",
  R(62, Fig3a = 62, Fig3b = 121),
  R(60, Fig3c = 82, Fig3d = 101),
  R(70, Fig3e = 91.5, Fig3f = 91.5),
  R(56, Fig3g = 60, Fig3h = 61, Fig3i = 62))
write_source_data(cfg, "Figure3")
