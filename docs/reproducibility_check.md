# Reproducibility check: complete run in the container (17 December 2026)

**Run.** Image `hiac.sif` (SHA256 `8e0fce2d…3b903593`, built 17 Dec 2026 from commit 5af3221), workflow code b048a99,
on a Linux JupyterHub server (19 CPU, 46 GB) with Apptainer 1.6.0 (`apptainer exec --unsquash`). `run_all.R` ran the
scRNA-seq steps 2–15 (step 5, the cell-by-cell comparison with v9, needs the v9 objects and was skipped), the
scATAC-seq steps 2–7, the integration (Fig. 5), the figures and the tables. The run was resumed once at scATAC-seq
step 5 after the fix in a9d2682.

**Comparison** with the results of the analysis computer (macOS, 10–16 Dec 2026), table by table with
`tools/compare_results.py` (figures and R objects are not compared; their bytes depend on the platform).
The container's results and the full report are kept in `hiac-data/results/verification/container_run_2026-12-17/`
(`results/`, `compare_report.tsv`).

| Result | Analysis computer | Container |
|---|---|---|
| Naive CD8 / CD8 per 10 mL/min higher mGFR, beta-binomial, batch-adjusted (Fig. 2) | OR 1.265 (1.091–1.468), P = 0.0019 | OR 1.266 (1.091–1.468), P = 0.0019 |
| Same, group (low vs high mGFR), log odds | −0.966 (−1.919 to −0.014), P = 0.047 | −0.968 (−1.920 to −0.016), P = 0.046 |
| Leave-one-out and rank sensitivity of the naive CD8 result | — | identical |
| Fig. 4: differential accessibility, motif enrichment, nearest genes, overlap with expression (v9 labels) | 154,574 peak tests | identical |
| Fig. 5e: partial correlations | — | identical (largest difference 2 × 10⁻¹⁴) |
| scATAC-seq QC, peak set, motifs, chromVAR depth dependence | 633 motifs; median abs. ρ 0.14; 217 of 633 > 0.2 | identical |

**Where the results differ, and why**

1. *Library names of LOW2 and LOW3.* `metadata/samples.tsv` took the v9 library assignment of these two donors on
   16 Dec, after the run on the analysis computer. The library column and the cell names differ; the cells of each
   donor and all donor-level results are the same.
2. *One cell.* The number of naive CD8 T cells of one donor differs by one (SingleR label), so composition values
   differ in the fourth digit (Fig. 2, Supplementary Table 11).
3. *Steps that use random numbers or depend on the order of floating-point operations*, whose results can differ
   between macOS and Linux and their linear-algebra libraries:
   - UMAP coordinates and Seurat cluster numbers (display only; the cell-type labels are the frozen v9 labels);
   - scATAC-seq label transfer, a sensitivity analysis (CD8 T cells with prediction score ≥ 0.30: 817 vs 776);
     the figures use the v9 labels and are identical;
   - gene-set enrichment (fgsea; about 11% of NES, P and adjusted P differ by more than 1%), TF activity (decoupleR,
     follows the DE statistics; 8%), cell-level module scores, CellChat probabilities (< 0.3%), CellOracle
     simulation (Supplementary Note 2).
   Pseudobulk differential expression: 250,047 gene–population results in both runs; 1.4% of the numbers differ
   by more than 1%.

Command: `python3 -I tools/compare_results.py <results of run A> <results of run B> --out report.tsv`.
