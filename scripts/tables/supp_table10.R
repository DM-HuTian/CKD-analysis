# supp_table10.R - Supplementary Table 10. Cell-level estimates for selected genes and modules.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scrna/11_cell_models/{genes.csv, modules.csv, ageing_shift.csv, clock_genes.csv, atlas_genes.csv}
# Out: results/tables/supplementary/SuppTable10.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppTable10",
  title = "Supplementary Table 10. Cell-level estimates for selected genes and modules",
  sheets = list(
    genes = read_result(cfg, "scrna", "11_cell_models", "genes.csv"),
    modules = read_result(cfg, "scrna", "11_cell_models", "modules.csv"),
    ageing_shift = read_result(cfg, "scrna", "11_cell_models", "ageing_shift.csv"),
    clock_genes = read_result(cfg, "scrna", "11_cell_models", "clock_genes.csv"),
    atlas_genes = read_result(cfg, "scrna", "11_cell_models", "atlas_genes.csv")),
  about = c(
    "Named and survival genes: negative binomial mixed model, three arms (all donors + batch; shallow libraries; without LOW5 + batch)",
    "Age-associated, Ma 2020 and metabolic modules",
    "Shift of age-up and age-down gene sets (Welch difference in mean log2FC)",
    "Per-gene estimates for the clock genes and background genes",
    "Aging Atlas gene sets (scrna/11_cell_models.R)"))
