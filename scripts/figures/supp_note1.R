# supp_note1.R - Figure of Supplementary Note 1: transcriptomic ageing clocks.
# Assembled from the panels saved by the analysis steps, with its Source Data workbook (run after all steps).
# Panels: a, b scrna/13_clock_check.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/NoteS1*.rds, results/source_data/NoteS1*.csv
# Out: results/figures/supplementary/SuppNote1.{pdf,png}, results/source_data/workbooks/SourceData_SuppNote1.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppNote1",
  R(110, NoteS1a = 108, NoteS1b = 75))
write_source_data(cfg, "SuppNote1")
