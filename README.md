# hiac-analysis

Analysis code for the study *Measured kidney function tracks immune ageing in CD8 T cells and monocytes of older
adults* (HIAC): 12 adults aged 70–87 years selected by iohexol-measured GFR (6 high, 6 low), PBMC single-cell RNA-seq
(12 donors) and single-cell ATAC-seq (4 libraries), with clinical data from the MV-FIT study.

The repository holds **code, configuration and documentation only**. All data, including every clinical file, live in
a separate protected folder (`hiac-data/`) that is never committed; a pre-commit check enforces this.

## Status

| Point (request of 10 Dec 2026) | Status |
|---|---|
| 1. Data organization: standard layout for clinical, scRNA-seq and scATAC-seq data; raw, processed and results separated | Done ([`docs/data_organization.md`](docs/data_organization.md)) |
| 2. Git repository with scripts, configuration and documentation; clinical data outside Git | Done |
| 3. Singularity 3.11.3 container: definition file, compiled image, checksum | Done: definition and build script in [`containers/`](containers/); image `hiac.sif` (2.3 GB, built 17 Dec 2026 with Apptainer 1.6.0; all 282 R packages at the recorded versions; the image test loads the main packages and draws plots; `singularity test` passed under SingularityCE 3.11.3 on 18 Dec 2026; distributed separately: [download from Google Drive](https://drive.google.com/file/d/12uk27LJ6jp-idOMc32RX27q_y_b5RogD/view?usp=drive_link)) with its checksum in [`containers/SHA256SUMS`](containers/SHA256SUMS) and build record in [`containers/build-info.txt`](containers/build-info.txt) |
| 4. README with execution instructions; automated workflow reproducing all figures and tables; figure-to-script traceability | Done: [`workflow/run_all.R`](workflow/), [`scripts/README.md`](scripts/README.md), [`docs/manuscript_items.md`](docs/manuscript_items.md); complete run in the container compared with the analysis computer: [`docs/reproducibility_check.md`](docs/reproducibility_check.md) |

All figures, supplementary figures, supplementary tables and supplementary notes of manuscript v9 are produced by the
workflow and were checked against the v9 results; the remaining differences are listed in the project notes
(CellChat database version; label transfer and LinkPeaks of v9 not kept; new UMAP embedding). The clinical tables added
after v9 are still produced by scripts in `legacy/`.

## Layout

```
HIAC_project/
├── hiac-analysis/                 # this repository
│   ├── config/                    # config.yaml (layout and parameters); local.yaml (data location, not committed)
│   ├── R/                         # shared helpers: configuration, plotting, figure assembly, workbooks
│   ├── scripts/                   # one script per step: scrna/, scatac/, integration/, figures/, tables/
│   ├── workflow/                  # run_all.R; run_scrna.R and run_scatac.R for interactive use
│   ├── containers/                # Singularity definition, package list, build script, image checksum
│   ├── envs/                      # Python environment of the CellOracle step
│   ├── docs/                      # data organization, data protection, manuscript items
│   ├── tools/                     # identifier check, raw-data manifests, package recorder
│   └── legacy/                    # scripts as they were before this repository (read-only)
├── hiac-data/                     # protected data, NOT in Git
│   ├── metadata/                  # samples.tsv (identifier -> donor label), frozen v9 cell sets, sensitive_ids.txt
│   ├── raw/                       # data as received (read-only, SHA-256 manifests): clinical/, scrna/, scatac/
│   ├── reference/                 # external reference files, with sources and checksums in VERSIONS.tsv
│   ├── processed/                 # objects written by the workflow; per-donor clinical tables
│   ├── results/                   # tables, panels, source data, figures, clinical tables, verification runs
│   └── archive/                   # transfers, backups and superseded versions (not read by the code)
└── container/                     # hiac.sif (downloaded or built), SHA256SUMS, build-info.txt
```

## Setup

```bash
cd HIAC_project/hiac-analysis
cp config/local.yaml.example config/local.yaml      # data_root: ../hiac-data (edit if the data are elsewhere)
sh tools/install_hooks.sh                            # pre-commit check for data files and identifiers
sh tools/verify_raw.sh                               # every raw file against its SHA-256 manifest
```

Software: R 4.5.1 with Bioconductor 3.21 and the packages in [`containers/r-packages.tsv`](containers/r-packages.tsv);
Python 3.10 with CellOracle 0.20.0 for one step ([`envs/celloracle.txt`](envs/celloracle.txt)). The container provides
both.

## Run

**In the container** (as used for the reproduction; see [`containers/README.md`](containers/README.md)):

```bash
cd HIAC_project
singularity exec --bind "$PWD":/project \
  --env HIAC_REPO=/project/hiac-analysis,HIAC_DATA_ROOT=/project/hiac-data \
  container/hiac.sif Rscript /project/hiac-analysis/workflow/run_all.R
```

`container/hiac.sif` is the image downloaded from [Google Drive](https://drive.google.com/file/d/12uk27LJ6jp-idOMc32RX27q_y_b5RogD/view?usp=drive_link) (2.3 GB; check it first: `cd container && sha256sum -c SHA256SUMS`, with
`SHA256SUMS` copied from `hiac-analysis/containers/`); an image built with `containers/build.sh` is at
`hiac-analysis/containers/hiac.sif` instead.

**In R** (for example RStudio), from the repository folder:

```r
source("workflow/run_scatac.R")              # loads the scRNA-seq and scATAC-seq runners
run_from("2_qc.R")                           # scRNA-seq steps 2-15
run_atac_from("2_qc.R")                      # scATAC-seq steps 2-7
run_step("integration/1_figure5.R")
run_step("figures/figure1.R")                # ... figure2-5.R, supp_figure1-9.R, supp_note1-3.R (with Source Data)
run_step("tables/supp_table1.R")             # ... supp_table2-13.R, supp_note1-3_data.R
run_step("8_gsea.R", panels_only = TRUE)     # redraw one step's panels from its saved tables
```

The full run takes several hours (most of it SCTransform, Signac and CellChat); peak memory is about 24 GB. Without a
CellOracle environment, `scrna/15_celloracle.R` exports its input and prints the Python command to run.

## Outputs (below `hiac-data/results/`)

| Folder | Contents |
|---|---|
| `scrna/<step>/`, `scatac/<step>/`, `integration/<step>/` | Result tables of each step and its `sessionInfo.txt` |
| `panels/` | Every panel as PDF (to view) and `.rds` (for assembly) |
| `figures/main/`, `figures/supplementary/` | Figures 1–5, Supplementary Figures 1–9 and Note figures (PDF and PNG, 183 mm wide) |
| `tables/supplementary/` | Supplementary Tables 1–13 and Note data (`.xlsx`, first sheet lists the contents) |
| `source_data/` | Data behind each panel (CSV) and one Source Data workbook per figure (`workbooks/`) |

Clinical results (Table 1, Supplementary Table 15, Table 2, Supplementary Figures 12–14, Supplementary Table 16 and
exploratory clinical analyses) are in `results/clinical/`, made by the scripts in `legacy/clinical/`; the folder's
README maps each result to its scripts. `results/verification/` holds the complete run in the container and its
comparison.

Which script produces which panel and table: [`docs/manuscript_items.md`](docs/manuscript_items.md) and
[`scripts/README.md`](scripts/README.md).

## Reproducing manuscript v9

Doublet calls, three clusters removed after integration and the cell-level manual labels (`final_celltype`) of the v9
object cannot be regenerated from the raw data, so the first step of each modality freezes the v9 cell sets and
labels into `metadata/` (run once, from the v9 objects); every later step starts from the raw matrices. The scRNA-seq
library of donors LOW2 and LOW3 follows the v9 object, which the blood counts support (the clinical table's
Sample-ID column swaps the two; see `docs/data_organization.md`).

## Data protection

Donors appear only as HIGH1–HIGH6 and LOW1–LOW7. Identifiers, birth dates and examination dates stay in
`hiac-data/metadata/` and `hiac-data/raw/`. `tools/check_sensitive.py` runs before every commit and can scan the whole
history (`--history`); the figure and table scripts check every workbook against `metadata/sensitive_ids.txt`. Details:
[`docs/data_protection.md`](docs/data_protection.md).

## Publishing

The repository is published from the branch `github`, which holds the same files as `main` without its development
history (an early commit on `main` contained participant birth dates, removed in a later commit). After committing on
`main`: `sh tools/sync_github_branch.sh` (checks the files for identifiers, adds one commit to `github`), then
`git push origin github:main`.

## Legacy scripts

`legacy/` is a read-only snapshot of the scripts that produced manuscript v9 and the clinical analyses, copied unchanged
(apart from identifiers) from where they were found, and kept for traceability. Hard-coded paths in them refer to the
original machines. The curated scripts in `scripts/` replace them; their headers name the v9 script they follow
where one was found.
