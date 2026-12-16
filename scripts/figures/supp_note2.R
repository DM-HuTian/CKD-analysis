# supp_note2.R - Figure of Supplementary Note 2: in silico transcription-factor knockout (CellOracle).
# Assembled from the panels saved by the analysis steps, with its Source Data workbook (run after all steps).
# Panels: a, b scrna/15_celloracle.R (+ .py).
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/NoteS2*.rds, results/source_data/NoteS2*.csv
# Out: results/figures/supplementary/SuppNote2.{pdf,png}, results/source_data/workbooks/SourceData_SuppNote2.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppNote2",
  R(105, NoteS2a = 95, C(88, R(58, NoteS2b = 88), R(47))))
write_source_data(cfg, "SuppNote2")
