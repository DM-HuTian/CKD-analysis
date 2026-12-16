# supplementary_figures.R - Supplementary Figures 1-9 and the figures of Supplementary Notes 1-3 assembled from the panels saved by the analysis steps (run after all steps).
# S1, S2a-c scrna/4_annotate.R; S2d, S5a-b, S7b, S9a, b, d scrna/7_pseudobulk_de.R; S3 scrna/6_composition.R; S4, S9c scrna/11_cell_models.R; S5c scrna/8_gsea.R; S6 scatac/2_qc.R-5_motifs.R; S7a scrna/10_cellchat.R; S8 scatac/7_coverage.R; Note S1-S3 scrna/13_clock_check.R, 15_celloracle.R, 14_ranking_depth.R.
# Layout in mm (R = row of given height, items name = width; C = column of given width); see assemble_figure().
# In : results/panels/*.rds; Out: results/figures/supplementary/SuppFig*.{pdf,png}, SuppNote*.{pdf,png}
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "plot_utils.R"))
cfg <- hiac_config(repo)

assemble_figure(cfg, "SuppFig1", R(98, FigS1a = 88, FigS1b = 95), R(95, FigS1c = 63))
assemble_figure(cfg, "SuppFig2", R(60, FigS2a = 91.5, FigS2b = 91.5), R(60, FigS2c = 91.5, FigS2d = 91.5))
assemble_figure(cfg, "SuppFig3", R(92, FigS3a = 92, FigS3b = 70), R(60, FigS3c = 92))
assemble_figure(cfg, "SuppFig4", R(58, FigS4a = 150), R(55, FigS4b = 150), R(75, FigS4c = 90))
assemble_figure(cfg, "SuppFig5", R(64, FigS5a = 70, FigS5b = 113), R(65, FigS5c = 85))
assemble_figure(cfg, "SuppFig6", R(60, FigS6a = 150), R(60, FigS6b = 61, FigS6c = 61, FigS6d = 61))
assemble_figure(cfg, "SuppFig7", R(75, FigS7a = 70), R(62, FigS7b = 170))
assemble_figure(cfg, "SuppFig8", R(95, FigS8a = 91.5, FigS8b = 91.5))
assemble_figure(cfg, "SuppFig9", R(80, FigS9a = 85, FigS9b = 98), R(110, FigS9c = 100, C(83, R(72, FigS9d = 83), R(38))))
assemble_figure(cfg, "SuppNote1", R(110, NoteS1a = 108, NoteS1b = 75))
assemble_figure(cfg, "SuppNote2", R(105, NoteS2a = 95, C(88, R(58, NoteS2b = 88), R(47))))
assemble_figure(cfg, "SuppNote3", R(72, NoteS3 = 160))
