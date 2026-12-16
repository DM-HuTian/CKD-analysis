# Manuscript items and their sources

Reference version: manuscript v9 (5 main figures, Table 1, 9 supplementary figures, 13 supplementary tables,
3 supplementary notes), plus the clinical items added after v9. Every item below is produced by the workflow
(`workflow/run_all.R`) unless marked **legacy** (still produced by a script in `legacy/`). Panels are drawn by the
analysis step named here and assembled by `scripts/figures/`; the data behind every panel are written next to it and
collected into one Source Data workbook per figure by the script that assembles the figure. Agreement with the v9 values is
printed by each step and summarised in the project notes.

## Main figures and table

| Item | Panels (step that draws them) | Assembled by |
|---|---|---|
| Figure 1 | a–e `scrna/4_annotate.R`; f `scrna/6_composition.R`; g–j `scatac/4_annotate.R` | `figures/figure1.R` |
| Figure 2 | a–f `scrna/6_composition.R` | `figures/figure2.R` |
| Figure 3 | a, d, e `scrna/7_pseudobulk_de.R`; b, c `scrna/8_gsea.R`; f `scrna/9_tf_activity.R`; g–i `scrna/10_cellchat.R` (CellChat 2.2.0: ADGRE5 is named ADGRE, CD22 and ITGB2 are absent, CypA is added) | `figures/figure3.R` |
| Figure 4 | a–d `scatac/6_da_peaks.R`; e `scatac/7_coverage.R` | `figures/figure4.R` |
| Figure 5 | a–e `integration/1_figure5.R` (v9 script not kept; rebuilt from the Methods and checked against the v9 source data) | `figures/figure5.R` |
| Table 1 | Donor characteristics | legacy (`legacy/clinical/ms/scripts/`) |

## Supplementary figures

| Item | Content | Panels (step) |
|---|---|---|
| S1 | scRNA-seq QC; the 29 annotated cell types | a–c `scrna/4_annotate.R` |
| S2 | Sequencing-depth batch | a–c `scrna/4_annotate.R`; d `scrna/7_pseudobulk_de.R` |
| S3 | Composition scan of 28 subsets; leave-one-out and rank-based sensitivity | a–c `scrna/6_composition.R` |
| S4 | Within-subset analysis of the CD8 programme | a–c `scrna/11_cell_models.R` |
| S5 | Depth-matched sensitivity analyses | a, b `scrna/7_pseudobulk_de.R`; c `scrna/8_gsea.R` |
| S6 | scATAC-seq QC; chromVAR deviations vs depth | a `scatac/2_qc.R`; b `scatac/3_integrate.R`; c `scatac/4_annotate.R`; d `scatac/5_motifs.R` |
| S7 | Ligand and receptor detection; MIF, CD74 and CXCR4 per donor | a `scrna/10_cellchat.R`; b `scrna/7_pseudobulk_de.R` |
| S8 | Coverage tracks by donor | a, b `scatac/7_coverage.R` |
| S9 | Senescence and differentiation markers; BACH2 per donor; age-associated genes; MIF | a, b, d `scrna/7_pseudobulk_de.R`; c `scrna/11_cell_models.R` |

Each assembled, with its Source Data workbook, by its own script: `figures/supp_figure1.R` … `supp_figure9.R`
(`SuppFig1`–`SuppFig9`).

## Supplementary tables

One script per table, `tables/supp_table1.R` … `supp_table13.R`, writing `results/tables/supplementary/SuppTable1`–`13.xlsx`.

| Item | Content | Step |
|---|---|---|
| ST1 | Cell counts and donor-level QC | `scrna/4_annotate.R` |
| ST2 | Composition scan, 28 subsets; robustness of the naive CD8 estimate | `scrna/6_composition.R` |
| ST3 | Pseudobulk DE, 11 populations and pooled CD8, all designs | `scrna/7_pseudobulk_de.R` |
| ST4 | Gene-set enrichment with leading edges; shallow libraries; handling-adjusted monocytes | `scrna/8_gsea.R` |
| ST5 | Module-score screen | `scrna/12_module_scores.R` |
| ST6 | DA peaks, nearest genes, motif enrichment (both label sets) | `scatac/6_da_peaks.R` |
| ST7 | Accessibility–expression overlap tests | `scatac/6_da_peaks.R` |
| ST8 | CellChat flow, roles, MIF; donor-level MIF, CD74 and CXCR4 | `scrna/10_cellchat.R`, `scrna/7_pseudobulk_de.R` |
| ST9 | Senescence and differentiation markers, pooled CD8 | `scrna/7_pseudobulk_de.R` |
| ST10 | Cell-level estimates for selected genes and modules | `scrna/11_cell_models.R` |
| ST11 | CD8 subset composition: counts, CLR, beta-binomial, permutation | `scrna/6_composition.R` |
| ST12 | TF activity by population | `scrna/9_tf_activity.R` |
| ST13 | Donor-level features, regulator evidence, partial correlations | `integration/1_figure5.R` |

## Supplementary notes

| Item | Content | Step | Figure and data |
|---|---|---|---|
| Note 1 | Transcriptomic ageing clocks could not be calibrated | `scrna/13_clock_check.R` (Ping 2026 cell-type clocks as in v9 `F3_rerun_clock.R`; scImmuAging lineage clocks as in v9 `run_scImmuAging.R`) | `figures/supp_note1.R`; `tables/supp_note1_data.R` |
| Note 2 | In silico perturbation found no TF driver of the CD8 programme | `scrna/15_celloracle.R` + `.py` (from v9 `V5_clean_perturb.py`, `legacy/singcell_celloracle_v9/`; CellOracle promoter base GRN, not the scATAC data) | `figures/supp_note2.R`; `tables/supp_note2_data.R` |
| Note 3 | Ranking metric and depth covariate in gene-set enrichment | `scrna/14_ranking_depth.R` (design of v9 `F3_figure_v12.R`) | `figures/supp_note3.R`; `tables/supp_note3_data.R` |

## Items added after v9

| Item | Content | Status |
|---|---|---|
| Baseline table (NEJM style) | Characteristics at baseline by measured GFR, incl. Charlson index | legacy (`legacy/clinical/ms/scripts/26_table1_nejm_docx.js`, `28_baseline_raw_workbook.py`) |
| Outcome table | Naive CD8 primary and secondary outcomes | legacy (`legacy/clinical/ms/scripts/27_table2_outcomes_docx.js`, `legacy/clinical/ic/`) |
| Supplementary clinical figures | Clinical characteristics; measured vs estimated GFR; robustness of the naive CD8 association | legacy (`legacy/clinical/ms/fig/`) |
| Frailty-related items | Fried components and related interview items | not in the repository (run interactively) |
| Public PBMC datasets (BACH2 and naive T-cell genes vs kidney function) | Supplementary figures prepared after v9 | not in the repository |
