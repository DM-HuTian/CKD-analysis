# HIAC RNA -> ATAC pipeline

Donor-level scRNA / scATAC analysis of Naive CD8 in HIGH vs LOW mGFR,
plus in silico TF perturbation.

Edit paths in `00_config.R` first. RNA scripts `source("00_config.R")`;
ATAC scripts `source("04_atac_setup.R")`. Outputs go to `OUT`.

## Order

```
00_config.R                 paths, palette, helpers
01_rna_DEG_pseudobulk.R     donor pseudobulk DEG (edgeR)
02_rna_TF_activity.R        donor TF activity (decoupleR/CollecTRI)
03_rna_naive_program.R      naive/stem/quiescence module scores
04_atac_setup.R             load object, motif <-> TF maps   [before 05-13]
05_atac_chromVAR_donor.R    donor chromVAR, focus TFs
06_atac_motif_volcano.R     genome-wide motif diff
07_atac_DAR_DESeq2.R        donor pseudobulk DAR
08_atac_TF_driver.R         motif enrichment in closing DARs + chromVAR
09_atac_footprint.R         TF footprints
10_link_motif_rna.R         peak-motif-Link-RNA concordance
11_directional_enrichment.R closing-gene rank enrichment in RNA
12_TF_driver_priority.R     merge ATAC + RNA evidence

13_grn_base_from_atac.R     base GRN: TF motif x peak-gene link
14_grn_fit_rna.R            ridge-fit GRN coefficients on scRNA CD8
15_insilico_perturb.R       virtual KO / overexpression / TF screen
```

## In silico perturbation (13-15)

Linear GRN propagation model: base GRN from scATAC, coefficients fitted on
scRNA, perturbation propagated `N_PROP` steps. Readout is the cosine
similarity between the simulated expression shift and the observed
HIGH -> LOW shift in Naive CD8.

- KO reproducing the LOW state: `cos_KO > 0`
- OE rescuing toward HIGH:      `cos_OE < 0`

This is a custom implementation of the CellOracle framework, not the
CellOracle package. Describe it in Methods accordingly. Results prioritize
candidate regulators; they do not establish causality.

## Dependencies

Seurat, Signac, edgeR, DESeq2, decoupleR, lmerTest, fgsea, RANN,
BSgenome.Hsapiens.UCSC.hg38.
