# supp_figure6.R - Supplementary Figure 6: scATAC-seq QC; chromVAR deviations vs depth.
# Assembled from the panels saved by the analysis steps, with its Source Data workbook (run after all steps).
# Panels: a scatac/2_qc.R; b scatac/3_integrate.R; c scatac/4_annotate.R; d scatac/5_motifs.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/FigS6*.rds, results/source_data/FigS6*.csv
# Out: results/figures/supplementary/SuppFig6.{pdf,png}, results/source_data/workbooks/SourceData_SuppFig6.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppFig6",
  R(60, FigS6a = 150),
  R(60, FigS6b = 61, FigS6c = 61, FigS6d = 61))
write_source_data(cfg, "SuppFig6")
