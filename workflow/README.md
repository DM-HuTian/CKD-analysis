# workflow/

| File | Use |
|---|---|
| `preflight.R` | Checks before a full run, within minutes: inputs, writable data folder, memory, CellOracle, and the Monaco and MSigDB references downloaded on first use (run by `run_all.R`) |
| `run_all.R` | Whole analysis in order, then figures and tables: `Rscript workflow/run_all.R [all\|scrna\|scatac\|integration\|figures\|tables] [first step]`; `all` runs each part in its own R process; a part can be resumed from a step, e.g. `Rscript workflow/run_all.R scatac 5_motifs.R` |
| `run_scrna.R` | Interactive use in R: `run_step()`, `run_from()`, `run_panels()` for the scRNA-seq steps (and any script by its path below `scripts/`) |
| `run_scatac.R` | Same for the scATAC-seq steps: `run_atac()`, `run_atac_from()`, `run_atac_panels()` |

Order: scRNA-seq 2-15 → scATAC-seq 2-7 (uses the scRNA-seq object and pseudobulk results) → `integration/1_figure5.R`
→ `figures/` → `tables/`. Steps 1 of both modalities read the v9 objects and are run once (`HIAC_WITH_V9_REFERENCE=1`).

Every step writes its tables to `results/<modality>/<step>/`, its panels (PDF and `.rds`) to `results/panels/`, the data
behind each panel to `results/source_data/`, and its R session to `sessionInfo.txt` next to its tables.
`run_step("<step>", panels_only = TRUE)` redraws a step's panels from its saved tables without rerunning the analysis.
