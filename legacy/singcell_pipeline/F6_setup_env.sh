#!/usr/bin/env bash
# ============================================================
# F6 — build a Geneformer environment on the server
#
# The failures on the first attempt were:
#   1. `conda` is not on PATH, so the active pip belonged to pixi's Python
#      3.14; torch publishes no cu121 wheels for 3.14, hence "no matching
#      distribution". /opt/conda has a 3.11 that works, so build a venv on it.
#   2. `pip install git+https://huggingface.co/...` fails because HuggingFace
#      does not serve git partial clones (--filter=blob:none). Use the HTTP
#      snapshot API instead of git.
#   3. pixi's Python 3.14 pulled transformers 5.x / datasets 5.x, which
#      Geneformer does not run on. Pin below 5.
#
# Run with:  bash F6_setup_env.sh
# ============================================================
set -euo pipefail

BASE_PY=/opt/conda/bin/python3.11
ENV_DIR="$HOME/envs/gf"
GF_HOME="$HOME/Geneformer"

echo "== 0. what hardware =="
if command -v nvidia-smi >/dev/null 2>&1; then
  nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
  TORCH_INDEX="https://download.pytorch.org/whl/cu121"
else
  echo "  no nvidia-smi -> CPU build; the gate step will take roughly an hour"
  TORCH_INDEX="https://download.pytorch.org/whl/cpu"
fi

echo "== 1. base interpreter =="
if [ ! -x "$BASE_PY" ]; then
  echo "  $BASE_PY missing; looking for another 3.10/3.11/3.12"
  BASE_PY=$(ls /opt/conda/bin/python3.1[012] /usr/bin/python3.1[012] 2>/dev/null | head -1 || true)
  [ -n "$BASE_PY" ] || { echo "  FAIL: no Python 3.10-3.12 found. Geneformer will not run on 3.14."; exit 1; }
fi
"$BASE_PY" -V

echo "== 2. venv =="
"$BASE_PY" -m venv "$ENV_DIR"
# shellcheck disable=SC1091
source "$ENV_DIR/bin/activate"
python -V
pip install --quiet --upgrade pip setuptools wheel

echo "== 3. pinned deps =="
# numpy<2 and transformers<5 are the two pins that matter; the rest follow
pip install --quiet torch --index-url "$TORCH_INDEX"
pip install --quiet "numpy<2" "transformers>=4.40,<5" "datasets>=2.18,<4" \
                    "anndata<0.11" "scanpy<1.11" scipy pandas pyarrow huggingface_hub

echo "== 4. fetch Geneformer over HTTP, not git =="
python - <<PY
import os
from huggingface_hub import snapshot_download
dest = os.path.expanduser("$GF_HOME")
p = snapshot_download(
    "ctheodoris/Geneformer",
    local_dir=dest,
    # the package plus the V2-104M weights only; skip the other checkpoints
    allow_patterns=["*.py", "*.toml", "*.cfg", "*.txt", "*.md",
                    "geneformer/**", "Geneformer-V2-104M/**"],
)
print("downloaded ->", p)
for r, d, f in os.walk(dest):
    if "Geneformer-V2-104M" in r or r.rstrip("/").endswith("geneformer"):
        print(" ", r, "->", sorted(f)[:8])
PY

echo "== 5. install the package =="
pip install --quiet -e "$GF_HOME"

echo "== 6. verify =="
python - <<'PY'
import glob, os, torch, transformers, datasets, geneformer
print("torch       ", torch.__version__, "| cuda:", torch.cuda.is_available())
print("transformers", transformers.__version__)
print("datasets    ", datasets.__version__)
print("geneformer  ", getattr(geneformer, "__version__", "?"),
      "|", os.path.dirname(geneformer.__file__))
gd = os.path.dirname(geneformer.__file__)
for pat in ("*gene_median*", "*token_dictionary*", "*gene_name_id*"):
    hits = glob.glob(os.path.join(gd, "**", pat), recursive=True)
    print(f"  {pat:24s}", [os.path.basename(h) for h in hits] or "MISSING")
    for h in hits:                       # LFS pointer files are ~130 bytes
        if os.path.getsize(h) < 1000:
            print(f"    WARNING {os.path.basename(h)} is {os.path.getsize(h)} B "
                  "- looks like an unfetched LFS pointer")
from geneformer import TranscriptomeTokenizer
print("TranscriptomeTokenizer imported ok")
PY

echo
echo "done. every later session needs:  source $ENV_DIR/bin/activate"
echo "then:  GF_HOME=$GF_HOME python F6_step0_gate.py"
