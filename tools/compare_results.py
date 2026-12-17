#!/usr/bin/env python3
"""compare_results.py - Compare two results folders, e.g. a run in the container with the run on the analysis computer.

    python3 -I tools/compare_results.py REFERENCE_RESULTS OTHER_RESULTS [--rtol 1e-6] [--out report.tsv]

Tables (.csv, .csv.gz, .tsv, .xlsx) are compared cell by cell in the order they are written: numbers within a relative
tolerance (default 1e-6), text exactly. Figures (PDF, PNG) and R objects are not compared: their bytes depend on the
platform. Only file names, column names and the size of numeric differences are printed, never cell contents.
"""
import argparse, os, sys, hashlib
import numpy as np, pandas as pd

TABLE = (".csv", ".csv.gz", ".tsv", ".tsv.gz", ".xlsx")
SKIP = ("sessionInfo.txt",)

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def read(p):
    if p.endswith(".xlsx"):
        return {s: d for s, d in pd.read_excel(p, sheet_name=None, header=None, dtype=object).items()}
    sep = "\t" if ".tsv" in p else ","
    return {"": pd.read_csv(p, sep=sep, dtype=object, keep_default_na=False)}

def num(s):
    return pd.to_numeric(s.replace("", np.nan), errors="coerce")

def compare_frame(a, b, rtol):
    if a.shape != b.shape: return "shape", f"{a.shape} vs {b.shape}", None
    if list(a.columns) != list(b.columns): return "columns", "column names differ", None
    worst, cols, text = 0.0, [], 0
    for j in range(a.shape[1]):
        x, y = a.iloc[:, j].astype(str), b.iloc[:, j].astype(str)
        if (x.values == y.values).all(): continue
        xn, yn = num(x), num(y)
        both = xn.notna() & yn.notna()
        nonnum = ~both & (x.values != y.values)
        if nonnum.any():
            text += int(nonnum.sum()); cols.append(str(a.columns[j])); continue
        d = (xn[both] - yn[both]).abs() / np.maximum(np.maximum(xn[both].abs(), yn[both].abs()), 1e-12)
        if d.max() > rtol: cols.append(str(a.columns[j]))
        worst = max(worst, float(d.max()))
    if text: return "text", f"{text} text cells differ in {', '.join(cols[:6])}", worst
    if cols: return "numeric", f"max relative difference {worst:.2g} in {', '.join(cols[:6])}", worst
    return "equal", f"numbers equal within {rtol:g} (max {worst:.1g})", worst

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("ref"); ap.add_argument("other")
    ap.add_argument("--rtol", type=float, default=1e-6); ap.add_argument("--out")
    a = ap.parse_args()
    files = lambda root: {os.path.relpath(os.path.join(d, f), root) for d, _, fs in os.walk(root) for f in fs
                          if f.endswith(TABLE) and f not in SKIP}
    fr, fo = files(a.ref), files(a.other)
    rows = []
    for f in sorted(fr & fo):
        p, q = os.path.join(a.ref, f), os.path.join(a.other, f)
        if sha(p) == sha(q): rows.append((f, "identical", "")); continue
        try:
            A, B = read(p), read(q)
        except Exception as e:
            rows.append((f, "unreadable", type(e).__name__)); continue
        if set(A) != set(B): rows.append((f, "sheets", "sheet names differ")); continue
        res = [(s,) + compare_frame(A[s].fillna(""), B[s].fillna(""), a.rtol) for s in A]
        order = ["shape", "columns", "text", "numeric", "equal"]
        res.sort(key=lambda r: order.index(r[1]))
        s, st, det, _ = res[0]
        rows.append((f, st, (f"[{s}] " if s else "") + det))
    rows += [(f, "only in reference", "") for f in sorted(fr - fo)] + [(f, "only in other", "") for f in sorted(fo - fr)]
    rep = pd.DataFrame(rows, columns=["file", "status", "detail"])
    if a.out: rep.to_csv(a.out, sep="\t", index=False)
    print(rep["status"].value_counts().to_string())
    for st in ["shape", "columns", "sheets", "text", "numeric", "unreadable"]:
        for _, r in rep[rep.status == st].iterrows(): print(f"{st:9s} {r.file}  {r.detail}")

if __name__ == "__main__":
    sys.exit(main())
