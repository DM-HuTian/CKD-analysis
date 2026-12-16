# supp_table3.R - Supplementary Table 3. Pseudobulk differential expression (low vs high mGFR).
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scrna/7_pseudobulk_de/{de_summary.csv, de_results.csv.gz}
# Out: results/tables/supplementary/SuppTable3.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppTable3",
  title = "Supplementary Table 3. Pseudobulk differential expression (low vs high mGFR)",
  sheets = list(
    summary = read_result(cfg, "scrna", "7_pseudobulk_de", "de_summary.csv"),
    results = read_result(cfg, "scrna", "7_pseudobulk_de", "de_results.csv.gz")),
  about = c(
    "Per population and design: donors, genes tested, genes at P < 0.01 up and down, expected under the null",
    "DESeq2 results for every gene, population and design (main: ~ batch + group; group_only; shallow libraries) (scrna/7_pseudobulk_de.R)"))
