"""Print the variables of one or more modules of the complete clinical table, donors in manuscript order.
Usage: python3 -I show.py <csv> <xlsx> <module-regex> [variable-regex] [maxwidth]"""
import sys, re, pandas as pd
from openpyxl import load_workbook
CSV, XLSX, MODRE = sys.argv[1:4]; VARRE = sys.argv[4] if len(sys.argv) > 4 else "."; W = int(sys.argv[5]) if len(sys.argv) > 5 else 11
df = pd.read_csv(CSV, dtype=str, keep_default_na=False)
rows = [r for r in load_workbook(XLSX, read_only=True, data_only=True).active.iter_rows(values_only=True) if r[0] and str(r[0]).startswith("8000")]
order = [str(r[0]) for r in rows]; lab = {str(r[0]): f"{'H' if r[8] == 'HIGH' else 'L'}{i + 1 if r[8] == 'HIGH' else i - 5}" for i, r in enumerate(rows)}
df = df.set_index("pseudo_id").reindex([o for o in order if o in set(df.pseudo_id)])
print("donor order:", " ".join(lab[i] for i in df.index))
for c in df.columns:
    if c.startswith("working_files/"): continue
    path, var = c.rsplit("/", 1)
    if not re.search(MODRE, path) or not re.search(VARRE, var): continue
    v = df[c].tolist(); n = sum(x != "" for x in v)
    print(f"{var[:46]:46s} n={n:2d} | " + " | ".join((x.replace("\n", " ")[:W]).rjust(min(W, 11)) for x in v))
