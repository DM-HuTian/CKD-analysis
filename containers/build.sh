#!/bin/sh
# Build the analysis image and record its checksum (run from the repository folder, Singularity 3.11.3).
#   sh containers/build.sh            # needs --fakeroot rights, or run as root
set -e
[ -f containers/r-packages.tsv ] || { echo "containers/r-packages.tsv missing: run Rscript tools/record_r_packages.R first"; exit 1; }
singularity --version
singularity build --fakeroot containers/hiac.sif containers/hiac.def
singularity test containers/hiac.sif
sha256sum containers/hiac.sif | sed 's#containers/##' > containers/SHA256SUMS
cat containers/SHA256SUMS
