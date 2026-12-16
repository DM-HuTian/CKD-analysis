# supp_figure7.R - Supplementary Figure 7: ligand and receptor detection; MIF, CD74 and CXCR4 per donor.
# Assembled from the panels saved by the analysis steps, with its Source Data workbook (run after all steps).
# Panels: a scrna/10_cellchat.R; b scrna/7_pseudobulk_de.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/FigS7*.rds, results/source_data/FigS7*.csv
# Out: results/figures/supplementary/SuppFig7.{pdf,png}, results/source_data/workbooks/SourceData_SuppFig7.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppFig7",
  R(75, FigS7a = 70),
  R(62, FigS7b = 170))
write_source_data(cfg, "SuppFig7")
