#!/bin/sh
# Write MANIFEST.sha256 for every file below a raw-data folder.
# Usage: sh tools/make_manifest.sh <data_root>/raw/<modality>
set -e
dir=${1:?usage: make_manifest.sh <folder>}
cd "$dir"
if command -v sha256sum >/dev/null 2>&1; then H="sha256sum"; else H="shasum -a 256"; fi
find . -type f ! -name MANIFEST.sha256 ! -name .DS_Store ! -name README.md | LC_ALL=C sort | while IFS= read -r f; do $H "$f"; done > MANIFEST.sha256
echo "$(wc -l < MANIFEST.sha256 | tr -d ' ') files -> $dir/MANIFEST.sha256"
