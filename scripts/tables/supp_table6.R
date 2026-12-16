# supp_table6.R - Supplementary Table 6. Differentially accessible peaks, nearest genes and motif enrichment.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scatac/6_da_peaks/{summary.csv, dar.csv.gz, nearest_genes.csv, motifs.csv}
# Out: results/tables/supplementary/SuppTable6.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

fig_labels <- cfg$params$scatac$figure_labels
write_supp_workbook(cfg, "SuppTable6",
  title = "Supplementary Table 6. Differentially accessible peaks, nearest genes and motif enrichment",
  sheets = list(
    summary = read_result(cfg, "scatac", "6_da_peaks", "summary.csv"),
    peaks = read_result(cfg, "scatac", "6_da_peaks", "dar.csv.gz"),
    nearest_genes = read_result(cfg, "scatac", "6_da_peaks", "nearest_genes.csv"),
    motifs = read_result(cfg, "scatac", "6_da_peaks", "motifs.csv")),
  about = c(
    paste0("Per population and label set (figures use '", fig_labels, "'; the other set is the sensitivity analysis)"),
    "Pseudobulk log2 fold change (M) and mean accessibility (A) of each peak; opening and closing sets",
    "Nearest gene of each opening or closing peak",
    "Motif enrichment (JASPAR2020 CORE, background: all retained peaks) (scatac/6_da_peaks.R)"))
