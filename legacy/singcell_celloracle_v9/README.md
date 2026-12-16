# CellOracle in silico perturbation behind manuscript v9 Supplementary Note 2

Copied from the analysis server (home folder and `~/brain/HIAC_v2_output/REBUILD/V2_celloracle`–`V5`), October 2026.
Result tables are kept with the data in `hiac-data/reference/v9_celloracle/outputs` (not in Git).

| Script | What it did |
|---|---|
| `V2b_celloracle_bach2.py` | BACH2 knockout and overexpression, read in naive CD8 T cells, with positive, negative and mirror controls |
| `V2c_permute_grn.py` | Permuted base GRN as a null for V2b |
| `V2d_refit_variance.py` | Variation of the V2b score over refits of the GRN |
| `V2e_pipeline_variance.py` | Variation of the V2b score over the whole pipeline |
| `V3_driver_screen.py` | Knockout screen of all candidate TFs against the observed low - high shift |
| `V4_driver_deep.py` | V3 with relaxed filters, saved shift vectors and a residual cosine |
| `V5_clean_perturb.py` | **Version reported in Supplementary Note 2**: ribosomal, mitochondrial and immediate-early genes removed, eight shallow libraries only, and the observed shift computed for all 56 assignments of 3 of the 8 donors to high (exact permutation null). Rebuilt as `scripts/scrna/15_celloracle.py` |

Input of all versions: CD8 T cells exported by `legacy/singcell_pipeline/V1_export_cd8_for_celloracle.R`.
The `*_log*.txt` files are the console output of each run. Paths in the scripts point to the server.
