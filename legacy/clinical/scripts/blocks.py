"""Usage: python3 -I blocks.py <csv> <module-regex>  -> block-level summary of one module (prefix before first digit group)."""
import sys, re, pandas as pd
CSV, MODRE = sys.argv[1:3]
df = pd.read_csv(CSV, dtype=str, keep_default_na=False)
SAS = {"", ".A", ".B", ".K", ".P", ".Y", ".Z", ".N", ".M", ".", ".D", ".R", ".W"}
blocks = {}
for c in df.columns:
    if c.startswith("working_files/") or c == "pseudo_id": continue
    path, var = c.rsplit("/", 1)
    if not re.search(MODRE, path): continue
    v = var
    v = re.sub(r"^t_[a-z0-9]+?_(mvfit_)?(int_|saq_)?", "", v) if len(sys.argv) < 4 else v
    m = re.match(r"([a-z]+(?:_[a-z]+)*?)(?:_?\d.*)?$", v)
    key = m.group(1) if m else v
    n = int((~df[c].isin(SAS)).sum())
    blocks.setdefault(key, []).append((var, n))
for k, items in blocks.items():
    ns = [n for _, n in items]
    print(f"{k[:34]:34s} vars={len(items):3d}  n_max={max(ns):2d}  complete12={sum(n == 12 for n in ns):3d}  empty={sum(n == 0 for n in ns):3d}")
