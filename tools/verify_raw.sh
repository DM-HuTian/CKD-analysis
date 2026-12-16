#!/bin/sh
# Verify every raw file against its SHA-256 manifest.
# Usage: sh tools/verify_raw.sh [data_root]   (default: data_root from config/local.yaml, else ../hiac-data)
set -e
cd "$(dirname "$0")/.."
root=${1:-$(sed -n 's/^[[:space:]]*data_root[[:space:]]*:[[:space:]]*//p' config/local.yaml 2>/dev/null | tr -d "\"'")}
root=${root:-../hiac-data}
if command -v sha256sum >/dev/null 2>&1; then H="sha256sum"; else H="shasum -a 256"; fi
status=0
for m in "$root"/raw/*/MANIFEST.sha256; do
  [ -e "$m" ] || continue
  d=$(dirname "$m")
  if (cd "$d" && $H -c --quiet MANIFEST.sha256); then
    echo "OK   $(basename "$d") ($(wc -l < "$m" | tr -d ' ') files)"
  else
    echo "FAIL $(basename "$d")"; status=1
  fi
done
exit $status
