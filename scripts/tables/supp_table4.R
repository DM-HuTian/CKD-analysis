# supp_table4.R - Supplementary Table 4. Gene-set enrichment by population.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scrna/8_gsea/{gsea_results.csv, gsea_shallow.csv, gsea_handling.csv, clock_gene_sets.csv}
# Out: results/tables/supplementary/SuppTable4.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppTable4",
  title = "Supplementary Table 4. Gene-set enrichment by population",
  sheets = list(
    gsea = read_result(cfg, "scrna", "8_gsea", "gsea_results.csv"),
    gsea_shallow_libraries = read_result(cfg, "scrna", "8_gsea", "gsea_shallow.csv"),
    cmono_handling_adjusted = read_result(cfg, "scrna", "8_gsea", "gsea_handling.csv"),
    clock_gene_sets = read_result(cfg, "scrna", "8_gsea", "clock_gene_sets.csv")),
  about = c(
    "fgsea on the DESeq2 Wald statistic (main design) with leading edges",
    "Same in the eight shallow libraries",
    "Classical monocytes with the immediate-early handling score as covariate",
    "Clock gene sets used per population (scrna/8_gsea.R)"))
