# source_data.R - Source Data files: one workbook per main figure, supplementary figure and supplementary-note figure,
# with one sheet per panel, from the source data that save_panel() writes next to every panel (run after all steps).
# Every sheet is checked against metadata/sensitive_ids.txt before it is written.
# In : results/source_data/<panel>.csv[.gz]
# Out: results/source_data/workbooks/SourceData_{Figure1-5, SuppFig1-9, SuppNote1-3}.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)
d <- file.path(cfg$data_root, cfg$layout$source_data)
f <- list.files(d, "\\.csv(\\.gz)?$", full.names = TRUE)
panel <- sub("\\.csv(\\.gz)?$", "", basename(f))
fig <- ifelse(grepl("^Fig[0-9]", panel), sub("^Fig([0-9]+).*", "Figure\\1", panel),
       ifelse(grepl("^FigS", panel), sub("^FigS([0-9]+).*", "SuppFig\\1", panel), sub("^NoteS([0-9]+).*", "SuppNote\\1", panel)))
for (g in unique(fig)) {
  i <- which(fig == g); i <- i[order(panel[i])]
  sheets <- setNames(lapply(f[i], function(x) read.csv(if (grepl("gz$", x)) gzfile(x) else x, check.names = FALSE)), panel[i])
  check_no_ids(cfg, sheets)
  title <- sprintf("Source data, %s", sub("^Figure", "Figure ", sub("^SuppFig", "Supplementary Figure ", sub("^SuppNote", "Supplementary Note ", g))))
  w <- write_workbook(file.path(d, "workbooks", paste0("SourceData_", g, ".xlsx")), sheets,
                      paste0("Data plotted in panel ", sub("^(Fig|FigS|NoteS)[0-9]+", "", panel[i])), title)
  cat(sprintf("%-10s %2d panels -> %s\n", g, length(i), basename(w)))
}
