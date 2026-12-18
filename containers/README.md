# containers/

Analysis environment as a Singularity image (version 3.11.3).

| File | Purpose |
|---|---|
| `hiac.def` | Definition file: R 4.5.1 (rocker/r-ver) with the recorded R packages, and Python 3.10 with CellOracle 0.20.0 |
| `r-packages.tsv` | Every R package the analysis loads, with the version and source used to produce the results (written by `tools/record_r_packages.R`) |
| `install_r_packages.R` | Installs `r-packages.tsv` at those versions during the build (Bioconductor 3.21, CRAN snapshot, r-universe, GitHub) |
| `build.sh` | Builds `hiac.sif`, runs its tests and writes `SHA256SUMS` |
| `SHA256SUMS` | Checksum of the compiled image (the image itself is distributed separately, not through Git: [Google Drive](https://drive.google.com/file/d/12uk27LJ6jp-idOMc32RX27q_y_b5RogD/view?usp=drive_link)) |
| `build-info.txt` | Builder, version, flags, commit and image size of that build |

The image holds the software only. Code and data stay outside and are bound at run time, so the image does not need
to be rebuilt when the code changes.

## Build

On a Linux machine with Singularity 3.11.3 and network access, from the repository folder:

```bash
sh containers/build.sh        # singularity build --fakeroot containers/hiac.sif containers/hiac.def, test, checksum
```

Without `--fakeroot` rights, build as root (`BUILD_FLAGS="" sudo sh containers/build.sh`) or on a machine where you
have them and copy the image.

Where Singularity is not installed but user namespaces are allowed (for example a JupyterHub server without
`newuidmap`), build with Apptainer, the successor of Singularity, in a conda environment; its SIF images run under
Singularity 3.11.3:

```bash
mamba create -y -p /tmp/apptainer -c conda-forge apptainer squashfs-tools
export PATH=/tmp/apptainer/bin:$PATH APPTAINER_TMPDIR=/tmp/apptmp APPTAINER_CACHEDIR=/tmp/appcache
mkdir -p $APPTAINER_TMPDIR $APPTAINER_CACHEDIR
SINGULARITY=apptainer BUILD_FLAGS="--fakeroot --ignore-subuid" TEST_FLAGS=--unsquash sh containers/build.sh
```

Without `/dev/fuse` (as in such containers), an unprivileged Apptainer cannot mount the image; `--unsquash` unpacks it
to a temporary folder first, for the test and for every run (`apptainer exec --unsquash ...`).

`containers/build-info.txt` records the builder and its version, the flags, the commit and the image size. The build compiles Bioconductor packages from source and takes a few hours. Afterwards
`r-packages-installed.tsv` inside the image (`/opt/hiac/`) lists the installed version of every package next to the
recorded one; the build stops if a package cannot be installed.

## Run

```bash
cd /path/to/HIAC_project
singularity exec --bind "$PWD":/project \
  --env HIAC_REPO=/project/hiac-analysis,HIAC_DATA_ROOT=/project/hiac-data \
  container/hiac.sif \
  Rscript /project/hiac-analysis/workflow/run_all.R          # or: ... run_all.R preflight | figures | tables | scrna | scatac
```

`container/hiac.sif` is the downloaded image placed next to `hiac-analysis/` and `hiac-data/` (an image built with
`build.sh` is `hiac-analysis/containers/hiac.sif`). `HIAC_CELLORACLE_PYTHON` is set inside the image, so `scrna/15_celloracle.R` runs its Python step directly. Two
references are downloaded on first use and cached below the home folder (`~/.cache/R`): the Monaco immune reference
(celldex 1.18, through gypsum) and MSigDB 2026.1 (msigdbr 26.1.0, from Zenodo). `workflow/preflight.R`, which
`run_all.R` runs first, fetches both and checks the inputs, memory and CellOracle within minutes. Without network
access, run the preflight once where there is network, copy `~/.cache/R/gypsum` and `~/.cache/R/msigdbr`, and set
`R_USER_CACHE_DIR` to the folder that holds them.

The full run needs the output of step 1 (`results/scrna/1_v9_reference/`, `results/scatac/1_v9_reference/`), which
comes with the data because the v9 objects behind step 1 are not distributed; without it, step 5 skips the cell-by-cell
comparison with v9.
