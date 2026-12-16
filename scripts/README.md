# scripts/

One script per analysis step, numbered in the order they run. Every script states its method, inputs and outputs in
its header, reads paths only through `R/config.R` and `config/config.yaml`, writes only below `processed/` and
`results/` of the data folder, and saves its R session to `sessionInfo.txt` next to its tables. Each step draws the
panels that come from its analysis directly after the analysis code: `results/panels/<panel>.{pdf,rds}` with the plotted
data in `results/source_data/<panel>.csv`. The scripts in `figures/` and `tables/` only assemble saved results and run
last. How to run them: [`workflow/README.md`](../workflow/README.md).

## scRNA-seq (`scrna/`)

| Script | Does | Panels and tables |
|---|---|---|
| `1_v9_reference.R` | Records how the v9 object was built; freezes its cells, donor labels and manual labels into `metadata/` (run once) | - |
| `2_qc.R` | Reads the 12 libraries; QC (≥ 3 cells per gene, 200–6,000 genes, mitochondrial ≤ 12%) | - |
| `3_integrate.R` | SCTransform v1, PCA, Harmony by donor, UMAP, clusters (parameters of the v9 object) | - |
| `4_annotate.R` | Donor labels and clinical data, SingleR (Monaco), v9 manual labels, depth batch, marker expression | Fig. 1a–e; Supp. Fig. 1, 2a–c; ST1 |
| `5_compare_v9.R` | Cell-by-cell agreement with the v9 object | - |
| `6_composition.R` | Lineage and subset composition: beta-binomial, Spearman, permutation, subset scan, CLR | Fig. 1f, 2a–f; Supp. Fig. 3; ST2, ST11 |
| `7_pseudobulk_de.R` | Pseudobulk DESeq2 per population; CD8 markers; MIF axis per donor | Fig. 3a, d, e; Supp. Fig. 2d, 5a–b, 7b, 9a, b, d; ST3, ST8 (part), ST9 |
| `8_gsea.R` | fgsea with clock, ageing and Hallmark sets; handling-adjusted monocytes | Fig. 3b, c; Supp. Fig. 5c; ST4 |
| `9_tf_activity.R` | decoupleR transcription-factor activity (CollecTRI) | Fig. 3f; ST12 |
| `10_cellchat.R` | CellChat 2.2.0 per group: pathway flow, signalling roles, MIF | Fig. 3g–i; Supp. Fig. 7a; ST8 |
| `11_cell_models.R` | Cell-level negative binomial mixed models for genes and modules | Supp. Fig. 4, 9c; ST10 |
| `12_module_scores.R` | Module scores across eight compartments | ST5 |
| `13_clock_check.R` | Transcriptomic ageing clocks (Ping 2026, scImmuAging) per donor | Supp. Note 1 |
| `14_ranking_depth.R` | Ranking metric and depth covariate in gene-set enrichment | Supp. Note 3 |
| `15_celloracle.R` + `.py` | In silico TF knockout with CellOracle against all 56 donor assignments (Python step in the CellOracle environment) | Supp. Note 2 |

## scATAC-seq (`scatac/`)

| Script | Does | Panels and tables |
|---|---|---|
| `1_v9_reference.R` | Freezes the v9 scATAC labels and QC per cell into `metadata/` (run once) | - |
| `2_qc.R` | Per-library Signac objects; QC metrics and thresholds | Supp. Fig. 6a |
| `3_integrate.R` | Common peak set, TF-IDF, LSI, Harmony, UMAP, clusters | Supp. Fig. 6b |
| `4_annotate.R` | Gene activity; label transfer from scRNA-seq (sensitivity analysis); composition vs scRNA-seq | Fig. 1g–j; Supp. Fig. 6c |
| `5_motifs.R` | JASPAR2020 motifs; chromVAR (diagnostic) | Supp. Fig. 6d |
| `6_da_peaks.R` | Pseudobulk differential accessibility, motif enrichment, overlap with expression | Fig. 4a–d; ST6, ST7 |
| `7_coverage.R` | Coverage tracks at BACH2 and IL1B | Fig. 4e; Supp. Fig. 8 |

## Integration, figures and tables

| Script | Does | Output |
|---|---|---|
| `integration/1_figure5.R` | Regulator evidence in three layers, monocyte–CD8 signalling, donor features, partial correlations | Fig. 5a–e; ST13 |
| `figures/figure1.R` … `figure5.R` | One script per main figure: assembles it from the saved panels and writes its Source Data workbook (one sheet per panel) | `results/figures/main/Figure1–5.{pdf,png}`; `results/source_data/workbooks/` |
| `figures/supp_figure1.R` … `supp_figure9.R` | The same for Supplementary Figures 1–9 | `results/figures/supplementary/SuppFig1–9.{pdf,png}`; `results/source_data/workbooks/` |
| `figures/supp_note1.R` … `supp_note3.R` | The same for the figures of Supplementary Notes 1–3 | `results/figures/supplementary/SuppNote1–3.{pdf,png}`; `results/source_data/workbooks/` |
| `tables/supp_table1.R` … `supp_table13.R` | One script per Supplementary Table: collects the result tables of the steps into one workbook | `results/tables/supplementary/SuppTable1–13.xlsx` |
| `tables/supp_note1_data.R` … `supp_note3_data.R` | The same for the data of Supplementary Notes 1–3 | `results/tables/supplementary/SuppNote1–3.xlsx` |

Every workbook is checked against `metadata/sensitive_ids.txt` before it is written; the script stops at a match.

## Clinical (`clinical/`)

The clinical tables added after manuscript v9 (baseline table with the Charlson index, outcome table, supplementary
clinical figures) are still produced by the scripts in `legacy/clinical/`; see `docs/manuscript_items.md`.
