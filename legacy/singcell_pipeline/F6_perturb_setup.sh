#!/usr/bin/env bash
# ============================================================
# Geneformer environment, CPU only
#
# Run this NOW, in the RStudio Terminal tab (not the R console). It downloads
# ~2.5 GB and takes about an hour, so it should run while F6_perturb_precheck.R
# is being checked. Nothing here commits you to the perturbation: if the
# pre-check fails, the same environment still produces the descriptive ranking.
#
# The old F6_setup_env.sh hardcoded /opt/conda/bin/python3.11. Conda is gone
# after the server rebuild (see 异常记录 A-005), so this discovers python.
#
#   bash F6_perturb_setup.sh
#
# Re-runnable: every step is skipped if already done.
# ============================================================
set -euo pipefail

ENVDIR="$HOME/envs/gf"
GFDIR="$HOME/Geneformer"
MODEL="gf-12L-95M-i4096"        # V2 104M-parameter model directory inside the repo

echo "=== 1/5  find a python 3.10-3.12 ==="
PY=""
for c in python3.12 python3.11 python3.10 python3 \
         /usr/bin/python3.12 /usr/bin/python3.11 /usr/bin/python3.10 /usr/bin/python3; do
  if command -v "$c" >/dev/null 2>&1; then
    v=$("$c" -c 'import sys;print("%d.%d"%sys.version_info[:2])' 2>/dev/null || echo "")
    case "$v" in 3.10|3.11|3.12) PY=$(command -v "$c"); break;; esac
  fi
done
if [ -z "$PY" ]; then
  echo "No python 3.10-3.12 found. Available:"; ls -1 /usr/bin/python3* 2>/dev/null || true
  echo "Install one first, e.g.: sudo apt-get install -y python3.11-venv"; exit 1
fi
echo "using $PY ($("$PY" --version 2>&1))"

echo "=== 2/5  create venv at $ENVDIR ==="
if [ ! -x "$ENVDIR/bin/python" ]; then
  "$PY" -m venv "$ENVDIR" || { echo "venv failed - you may need python3-venv installed"; exit 1; }
fi
# shellcheck disable=SC1091
source "$ENVDIR/bin/activate"
python -m pip install --quiet --upgrade pip wheel

echo "=== 3/5  torch (CPU wheels only - no CUDA, ~200 MB instead of ~2.5 GB) ==="
python - <<'PY' || pip install --quiet torch --index-url https://download.pytorch.org/whl/cpu
import importlib.util, sys
sys.exit(0 if importlib.util.find_spec("torch") else 1)
PY
python -c "import torch; print('torch', torch.__version__, '| threads', torch.get_num_threads())"

echo "=== 4/5  transformers, datasets, and Geneformer ==="
pip install --quiet "transformers>=4.38" datasets loompy scikit-learn pandas pyarrow tdigest
if [ ! -d "$GFDIR/.git" ]; then
  # the model weights live in the repo via git-lfs
  command -v git-lfs >/dev/null 2>&1 || { echo "git-lfs missing: sudo apt-get install -y git-lfs"; exit 1; }
  git lfs install --skip-repo
  git clone https://huggingface.co/ctheodoris/Geneformer "$GFDIR"
fi
cd "$GFDIR" && git lfs pull --include "$MODEL/*" --include "geneformer/gene_dictionaries_*/*" || true
pip install --quiet -e "$GFDIR"

echo "=== 5/5  verify ==="
cd "$HOME"
python - <<PY
import os, glob, pickle, torch
from transformers import AutoModel
gf = os.path.expanduser("$GFDIR"); m = os.path.join(gf, "$MODEL")
print("model dir exists:", os.path.isdir(m))
if os.path.isdir(m):
    print("  files:", sorted(os.listdir(m))[:8])
    mod = AutoModel.from_pretrained(m); mod.eval()
    nl = mod.config.num_hidden_layers; hd = mod.config.hidden_size
    print(f"  loaded: {nl} layers, hidden {hd}, {sum(p.numel() for p in mod.parameters())/1e6:.0f}M params")
    print("  max input length:", mod.config.max_position_embeddings)
# the two dictionaries the rank-value encoding needs
for pat in ("**/token_dictionary*.pkl", "**/gene_median_dictionary*.pkl", "**/ensembl_mapping_dict*.pkl"):
    hits = glob.glob(os.path.join(gf, pat), recursive=True)
    print(f"  {pat}: {len(hits)} found" + (f" -> {os.path.relpath(hits[0], gf)}" if hits else "  <-- MISSING"))
print("\ntorch threads:", torch.get_num_threads(), "(CPU inference will use these)")
PY

cat <<'EOF'

done. To use it later:
    source ~/envs/gf/bin/activate

Paste the verify block's output back. Two things must be true before the
perturbation run: the model loads, and all three dictionaries are found.
If a dictionary is missing, the rank-value encoding cannot be reproduced and
the run is blocked - do not substitute a different dictionary version, because
the token ordering is what the model was trained on.
EOF
