# v9 scATAC scripts (exported from the analysis server, 2026-12-11)

Run interactively in June 2026 to build the v9 scATAC object (`44G_atac_with_links.rds`). Library identifiers are
replaced by donor labels. The label-transfer (43) and peak-gene link (48) scripts were not kept; `43_atac_umap_replot.R`
only redraws the UMAP. Curated replacements: `scripts/scatac/`.

| File | Step |
|---|---|
| `40_atac_qc.R` | Per-library objects, QC metrics and filter |
| `41_42_atac_peaks_lsi_harmony.R` | Common peaks, re-count, merge, TF-IDF, LSI, Harmony, UMAP |
| `42_atac_harmony_fix.R` | Harmony on the LSI matrix and uwot UMAP (the version used) |
| `43_atac_umap_replot.R` | UMAP figure of transferred labels |
| `44B_atac_motifs_chromvar.R` | JASPAR2020 motifs, chromVAR |
| `44BC_atac_chromvar_fix.R` | chromVAR deviations computed directly (the version used) |
| `44E_atac_coverage.R` | Coverage tracks |
