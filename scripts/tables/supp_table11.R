# supp_table11.R - Supplementary Table 11. Composition of the CD8 subsets.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scrna/6_composition/{counts_per_donor.csv, cd8_subsets_clr.csv, betabinomial_odds_ratios.csv,
#      naive_cd8_group_tests.csv, cd4_cd8_interaction.csv}
# Out: results/tables/supplementary/SuppTable11.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

counts <- read.csv(file.path(cfg$data_root, cfg$layout$results, "scrna", "6_composition", "counts_per_donor.csv"),
                   row.names = 1, check.names = FALSE)
counts <- data.frame(donor = rownames(counts), counts, check.names = FALSE, row.names = NULL)
write_supp_workbook(cfg, "SuppTable11",
  title = "Supplementary Table 11. Composition of the CD8 subsets",
  sheets = list(
    counts_per_donor = counts,
    cd8_subsets_clr = read_result(cfg, "scrna", "6_composition", "cd8_subsets_clr.csv"),
    betabinomial = read_result(cfg, "scrna", "6_composition", "betabinomial_odds_ratios.csv"),
    naive_cd8_group_tests = read_result(cfg, "scrna", "6_composition", "naive_cd8_group_tests.csv"),
    cd4_cd8_interaction = read_result(cfg, "scrna", "6_composition", "cd4_cd8_interaction.csv")),
  about = c(
    "Cells per donor and SingleR label",
    "Centred-log-ratio values: low - high, permutation P, rho with mGFR",
    "Beta-binomial odds ratios per 10 mL/min/1.73 m2 (with and without batch, shallow libraries)",
    "Naive CD8 fraction: group comparisons",
    "Compartment x mGFR interaction (scrna/6_composition.R)"))
