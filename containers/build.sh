#!/bin/sh
# Build the analysis image, test it and record its checksum and how it was built (run from the repository folder).
#   sh containers/build.sh
#       Singularity 3.11.3 with --fakeroot rights (or run as root with BUILD_FLAGS="")
#   SINGULARITY=apptainer BUILD_FLAGS="--fakeroot --ignore-subuid" TEST_FLAGS=--unsquash sh containers/build.sh
#       Apptainer where Singularity is not installed and newuidmap is missing (e.g. a JupyterHub server); without
#       /dev/fuse an unprivileged installation cannot mount the image, so --unsquash unpacks it to a temporary folder
# Writes containers/hiac.sif (not in Git), containers/SHA256SUMS and containers/build-info.txt.
set -e
SING=${SINGULARITY:-singularity}
FLAGS=${BUILD_FLAGS---fakeroot}
[ -f containers/r-packages.tsv ] || { echo "containers/r-packages.tsv missing: run Rscript tools/record_r_packages.R first"; exit 1; }
$SING --version
# Build without the test, then test the saved image, so that an image that fails its test is kept for diagnosis
$SING build --notest $FLAGS containers/hiac.sif containers/hiac.def
$SING test ${TEST_FLAGS:-} containers/hiac.sif
sha256sum containers/hiac.sif | sed 's#containers/##' > containers/SHA256SUMS
{
  echo "built:   $(date -u +%Y-%m-%dT%H:%MZ)"
  echo "builder: $($SING --version)"
  echo "flags:   $FLAGS ${TEST_FLAGS:+(test: $TEST_FLAGS)}"
  echo "commit:  $(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
  echo "size:    $(du -h containers/hiac.sif | cut -f1)"
} > containers/build-info.txt
cat containers/SHA256SUMS containers/build-info.txt
