# containers/

Analysis environment as a Singularity image (version 3.11.3).

| File | Purpose |
|---|---|
| `hiac.def` | Definition file: R 4.5.1 (rocker/r-ver) with the recorded R packages, and Python 3.10 with CellOracle 0.20.0 |
| `r-packages.tsv` | Every R package the analysis loads, with the version and source used to produce the results (written by `tools/record_r_packages.R`) |
| `install_r_packages.R` | Installs `r-packages.tsv` at those versions during the build (Bioconductor 3.21, CRAN snapshot, r-universe, GitHub) |
| `build.sh` | Builds `hiac.sif`, runs its tests and writes `SHA256SUMS` |
| `SHA256SUMS` | Checksum of the compiled image (the image itself is distributed separately, not through Git) |

The image holds the software only. Code and data stay outside and are bound at run time, so the image does not need
to be rebuilt when the code changes.

## Build

On a Linux machine with Singularity 3.11.3 and network access, from the repository folder:

```bash
sh containers/build.sh        # singularity build --fakeroot containers/hiac.sif containers/hiac.def, test, checksum
```

Without `--fakeroot` rights, build as root (`sudo singularity build ...`) or on a machine where you have them and copy
the image. The build compiles Bioconductor packages from source and takes a few hours. Afterwards
`r-packages-installed.tsv` inside the image (`/opt/hiac/`) lists the installed version of every package next to the
recorded one; the build stops if a package cannot be installed.

## Run

```bash
cd /path/to/HIAC_project
singularity exec --bind "$PWD":/project \
  --env HIAC_REPO=/project/hiac-analysis,HIAC_DATA_ROOT=/project/hiac-data \
  hiac-analysis/containers/hiac.sif \
  Rscript /project/hiac-analysis/workflow/run_all.R          # or: ... run_all.R figures | tables | scrna | scatac
```

`HIAC_CELLORACLE_PYTHON` is set inside the image, so `scrna/15_celloracle.R` runs its Python step directly. SingleR
downloads the Monaco reference through ExperimentHub on first use; without network access, copy an ExperimentHub cache
into the data folder and set `EXPERIMENT_HUB_CACHE` to it.
