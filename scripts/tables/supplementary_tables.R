# supplementary_tables.R - Supplementary Tables 1-13 and the data of Supplementary Notes 1-3, compiled from the result
# tables of the analysis steps (run after all steps). One workbook per table; its first sheet lists the sheets.
# Every table is checked against metadata/sensitive_ids.txt before it is written.
# In : results/{scrna,scatac,integration}/<step>/*.csv, results/tables/SuppTable1*.csv, SuppTable13*.csv
# Out: results/tables/supplementary/{SuppTable1-13, SuppNote1-3}.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)
res <- function(...) file.path(cfg$data_root, cfg$layout$results, ...)
rd <- function(...) { f <- res(...); x <- read.csv(if (grepl("gz$", f)) gzfile(f) else f, check.names = FALSE); x }
with_donor <- function(x) data.frame(donor = rownames(x), x, check.names = FALSE, row.names = NULL)
fig_labels <- cfg$params$scatac$figure_labels
out <- file.path(cfg$data_root, cfg$layout$tables, "supplementary")

T <- list(
  SuppTable1 = list(title = "Supplementary Table 1. Cell counts and donor-level quality control",
    sheets = list(cells_qc = rd("tables", "SuppTable1_cells_qc.csv")),
    about = "Per donor: library, platform, cells at each QC stage, median genes, UMIs and mitochondrial fraction, cells per final cell type (scrna/4_annotate.R)"),
  SuppTable2 = list(title = "Supplementary Table 2. Composition scan of the T-cell subsets and robustness of the naive CD8 estimate",
    sheets = list(subset_scan = rd("scrna", "6_composition", "subset_scan.csv"),
                  naive_cd8_sensitivity = rd("scrna", "6_composition", "naive_cd8_rank_sensitivity.csv"),
                  naive_cd8_leave_one_out = rd("scrna", "6_composition", "naive_cd8_leave_one_out.csv")),
    about = c("Spearman correlation of each subset's fraction with mGFR, with BH-adjusted P",
              "Naive CD8 fraction vs mGFR under alternative denominators, libraries and adjustments",
              "Spearman rho without each donor (scrna/6_composition.R)")),
  SuppTable3 = list(title = "Supplementary Table 3. Pseudobulk differential expression (low vs high mGFR)",
    sheets = list(summary = rd("scrna", "7_pseudobulk_de", "de_summary.csv"),
                  results = rd("scrna", "7_pseudobulk_de", "de_results.csv.gz")),
    about = c("Per population and design: donors, genes tested, genes at P < 0.01 up and down, expected under the null",
              "DESeq2 results for every gene, population and design (main: ~ batch + group; group_only; shallow libraries) (scrna/7_pseudobulk_de.R)")),
  SuppTable4 = list(title = "Supplementary Table 4. Gene-set enrichment by population",
    sheets = list(gsea = rd("scrna", "8_gsea", "gsea_results.csv"), gsea_shallow_libraries = rd("scrna", "8_gsea", "gsea_shallow.csv"),
                  cmono_handling_adjusted = rd("scrna", "8_gsea", "gsea_handling.csv"), clock_gene_sets = rd("scrna", "8_gsea", "clock_gene_sets.csv")),
    about = c("fgsea on the DESeq2 Wald statistic (main design) with leading edges", "Same in the eight shallow libraries",
              "Classical monocytes with the immediate-early handling score as covariate", "Clock gene sets used per population (scrna/8_gsea.R)")),
  SuppTable5 = list(title = "Supplementary Table 5. Module-score screen",
    sheets = list(module_screen = rd("scrna", "12_module_scores", "module_screen.csv")),
    about = "AddModuleScore per compartment: score ~ scale(mGFR) + (1 | donor), Spearman of donor means, BH (scrna/12_module_scores.R)"),
  SuppTable6 = list(title = "Supplementary Table 6. Differentially accessible peaks, nearest genes and motif enrichment",
    sheets = list(summary = rd("scatac", "6_da_peaks", "summary.csv"), peaks = rd("scatac", "6_da_peaks", "dar.csv.gz"),
                  nearest_genes = rd("scatac", "6_da_peaks", "nearest_genes.csv"), motifs = rd("scatac", "6_da_peaks", "motifs.csv")),
    about = c(paste0("Per population and label set (figures use '", fig_labels, "'; the other set is the sensitivity analysis)"),
              "Pseudobulk log2 fold change (M) and mean accessibility (A) of each peak; opening and closing sets",
              "Nearest gene of each opening or closing peak", "Motif enrichment (JASPAR2020 CORE, background: all retained peaks) (scatac/6_da_peaks.R)")),
  SuppTable7 = list(title = "Supplementary Table 7. Overlap between accessibility and expression",
    sheets = list(overlap = rd("scatac", "6_da_peaks", "overlap.csv")),
    about = "Nearest genes of opening or closing peaks vs up- or down-regulated genes: observed, expected, hypergeometric P (scatac/6_da_peaks.R)"),
  SuppTable8 = list(title = "Supplementary Table 8. Cell-cell communication (CellChat 2.2.0) and the MIF axis per donor",
    sheets = list(totals = rd("scrna", "10_cellchat", "totals.csv"), pathway_flow = rd("scrna", "10_cellchat", "pathway_flow.csv"),
                  roles = rd("scrna", "10_cellchat", "roles.csv"), mif_roles = rd("scrna", "10_cellchat", "mif_roles.csv"),
                  ligand_detection = rd("scrna", "10_cellchat", "ligand_detection.csv"), communications = rd("scrna", "10_cellchat", "communications.csv.gz"),
                  mif_axis_stats = rd("scrna", "7_pseudobulk_de", "mif_axis_stats.csv"), mif_axis_donor = rd("scrna", "7_pseudobulk_de", "mif_axis_donor.csv")),
    about = c("Number and strength of interactions per group", "Information flow per pathway (HIGH, LOW, paired Wilcoxon P)",
              "Outgoing and incoming strength per cell type", "MIF sent and received per cell type", "Detection of ligands and receptors",
              "All inferred ligand-receptor pairs (scrna/10_cellchat.R)", "MIF, CD74 and CXCR4 per donor vs mGFR, with DESeq2 estimates",
              "Donor-level log2 CPM (scrna/7_pseudobulk_de.R)")),
  SuppTable9 = list(title = "Supplementary Table 9. Senescence and differentiation markers in pooled CD8 T cells",
    sheets = list(markers = rd("scrna", "7_pseudobulk_de", "senescence_markers_cd8.csv")),
    about = "DESeq2 log2 fold change with 95% CI (scrna/7_pseudobulk_de.R)"),
  SuppTable10 = list(title = "Supplementary Table 10. Cell-level estimates for selected genes and modules",
    sheets = list(genes = rd("scrna", "11_cell_models", "genes.csv"), modules = rd("scrna", "11_cell_models", "modules.csv"),
                  ageing_shift = rd("scrna", "11_cell_models", "ageing_shift.csv"), clock_genes = rd("scrna", "11_cell_models", "clock_genes.csv"),
                  atlas_genes = rd("scrna", "11_cell_models", "atlas_genes.csv")),
    about = c("Named and survival genes: negative binomial mixed model, three arms (all donors + batch; shallow libraries; without LOW5 + batch)",
              "Age-associated, Ma 2020 and metabolic modules", "Shift of age-up and age-down gene sets (Welch difference in mean log2FC)",
              "Per-gene estimates for the clock genes and background genes", "Aging Atlas gene sets (scrna/11_cell_models.R)")),
  SuppTable11 = list(title = "Supplementary Table 11. Composition of the CD8 subsets",
    sheets = list(counts_per_donor = with_donor(read.csv(res("scrna", "6_composition", "counts_per_donor.csv"), row.names = 1, check.names = FALSE)),
                  cd8_subsets_clr = rd("scrna", "6_composition", "cd8_subsets_clr.csv"),
                  betabinomial = rd("scrna", "6_composition", "betabinomial_odds_ratios.csv"),
                  naive_cd8_group_tests = rd("scrna", "6_composition", "naive_cd8_group_tests.csv"),
                  cd4_cd8_interaction = rd("scrna", "6_composition", "cd4_cd8_interaction.csv")),
    about = c("Cells per donor and SingleR label", "Centred-log-ratio values: low - high, permutation P, rho with mGFR",
              "Beta-binomial odds ratios per 10 mL/min/1.73 m2 (with and without batch, shallow libraries)",
              "Naive CD8 fraction: group comparisons", "Compartment x mGFR interaction (scrna/6_composition.R)")),
  SuppTable12 = list(title = "Supplementary Table 12. Transcription-factor activity by population",
    sheets = list(tf_activity = rd("scrna", "9_tf_activity", "tf_activity.csv")),
    about = "decoupleR univariate linear model on the DESeq2 Wald statistic (immediate-early genes removed), CollecTRI network, BH within population (scrna/9_tf_activity.R)"),
  SuppTable13 = list(title = "Supplementary Table 13. Donor-level features, regulator evidence and partial correlations (Fig. 5)",
    sheets = list(donor_features = rd("tables", "SuppTable13a_donor_features.csv"), partial_correlations = rd("tables", "SuppTable13b_partial_correlations.csv"),
                  regulators = rd("tables", "SuppTable13c_regulators.csv"), signalling = rd("tables", "SuppTable13d_signalling.csv")),
    about = c("Six donor-level features and their batch-adjusted z scores", "Partial Spearman correlations with lower mGFR and older age",
              "Evidence for 16 transcription factors in three layers", "CellChat probability between classical monocytes and CD8 T cells (integration/1_figure5.R)")),
  SuppNote1 = list(title = "Supplementary Note 1. Transcriptomic ageing clocks",
    sheets = list(calibration = rd("scrna", "13_clock_check", "clock_calibration.csv"), predictions = rd("scrna", "13_clock_check", "clock_predictions.csv")),
    about = c("Per clock model: predicted vs chronological age, MAE, bias, correlations", "Predicted age per donor (scrna/13_clock_check.R)")),
  SuppNote2 = list(title = "Supplementary Note 2. In silico transcription-factor knockout (CellOracle)",
    sheets = list(driver_screen = rd("scrna", "15_celloracle", "driver_screen.csv"), assignments = rd("scrna", "15_celloracle", "assignments.csv"),
                  max_null = rd("scrna", "15_celloracle", "max_null.csv")),
    about = c("Cosine of each knockout with the observed low - high shift; permutation P over the 56 assignments",
              "Cosine for every TF and assignment", "Largest |cosine| per assignment (scrna/15_celloracle.R, .py)")),
  SuppNote3 = list(title = "Supplementary Note 3. Ranking metric and depth covariate in gene-set enrichment",
    sheets = list(sets = rd("scrna", "14_ranking_depth", "ranking_depth.csv"), counts = rd("scrna", "14_ranking_depth", "ranking_depth_counts.csv")),
    about = c("NES of the named and removed sets under two rankings and two designs, leading-edge composition",
              "Sets at padj < 0.05 per analysis (scrna/14_ranking_depth.R)"))
)

for (n in names(T)) {
  check_no_ids(cfg, T[[n]]$sheets)
  f <- write_workbook(file.path(out, paste0(n, ".xlsx")), T[[n]]$sheets, T[[n]]$about, T[[n]]$title)
  cat(sprintf("%-12s %s sheets, %s rows -> %s\n", n, length(T[[n]]$sheets),
              format(sum(sapply(T[[n]]$sheets, nrow)), big.mark = ","), basename(f)))
}
