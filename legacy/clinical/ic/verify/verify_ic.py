# Independent recomputation (Python) of the immune-clinical correlation table written by 31_assoc.R.
# Spearman rho, partial rho given measured GFR and given batch, leave-one-out, Benjamini-Hochberg adjustment;
# P values: exact enumeration of all distinct orderings where the clinical variable has few of them, otherwise a separate Monte Carlo run with another random generator.
import numpy as np, pandas as pd, math, sys
from collections import Counter
from scipy.stats import rankdata
D = pd.read_csv('immune_clinical_donor_table.csv'); R = pd.read_csv('immune_clinical_correlations.csv')
deep = (D.batch == 'Deep').astype(float).values
def rho(x, y): return np.corrcoef(rankdata(x), rankdata(y))[0, 1]
def partial(x, y, z):
    ok = ~(np.isnan(x) | np.isnan(y) | np.isnan(z)); rx, ry, rz = rankdata(x[ok]), rankdata(y[ok]), rankdata(z[ok]); A = np.column_stack([np.ones(ok.sum()), rz])
    res = lambda v: v - A @ np.linalg.lstsq(A, v, rcond=None)[0]; return np.corrcoef(res(rx), res(ry))[0, 1]
def distinct_orderings(v):
    v = sorted(v); out = [tuple(v)]; a = list(v); n = len(a)
    while True:                                                    # next lexicographic permutation of a multiset
        i = n - 2
        while i >= 0 and a[i] >= a[i + 1]: i -= 1
        if i < 0: break
        j = n - 1
        while a[j] <= a[i]: j -= 1
        a[i], a[j] = a[j], a[i]; a[i + 1:] = reversed(a[i + 1:]); out.append(tuple(a))
    return np.array(out, dtype=float)
rng = np.random.default_rng(7); bad = []; n_exact = n_mc = 0; maxd = dict(rho=0, pm=0, pb=0, loo=0); worst_z = 0; cache = {}
for r in R.itertuples():
    x = D[r.immune].values.astype(float); y = D[r.clinical].values.astype(float); ok = ~(np.isnan(x) | np.isnan(y)); xs, ys = x[ok], y[ok]; n = ok.sum()
    r0 = rho(xs, ys); maxd['rho'] = max(maxd['rho'], abs(r0 - r.rho))
    if n != r.n: bad.append((r.immune, r.clinical, 'n'))
    if r.clinical not in ('mGFR', 'eGFR'): maxd['pm'] = max(maxd['pm'], abs(partial(x, y, D.mGFR.values.astype(float)) - r.rho_given_mGFR))
    elif not (pd.isna(r.rho_given_mGFR)): bad.append((r.immune, r.clinical, 'partial should be empty'))
    maxd['pb'] = max(maxd['pb'], abs(partial(x, y, deep) - r.rho_given_batch))
    idx = np.where(ok)[0]; v = np.array([rho(np.delete(xs, k), np.delete(ys, k)) for k in range(n)]); k = int(np.argmin(np.sign(r0) * v))
    maxd['loo'] = max(maxd['loo'], abs(v[k] - r.rho_leave_one_out_weakest))
    if D.donor[idx[k]] != r.donor_left_out and abs(np.sort(np.sign(r0) * v)[1] - np.sign(r0) * v[k]) > 1e-9: bad.append((r.immune, r.clinical, 'leave-one-out donor'))
    rx = rankdata(xs); ry = rankdata(ys); zx = (rx - rx.mean()) / np.sqrt(((rx - rx.mean()) ** 2).sum()); cnt = Counter(ry); nd = math.factorial(n) // math.prod(math.factorial(c) for c in cnt.values())
    if nd <= 600000:                                               # exact
        key = tuple(ry.tolist() if False else sorted(ry.tolist())); P = cache.get(key)
        if P is None: P = cache[key] = distinct_orderings(ry.tolist())
        null = ((P - ry.mean()) / np.sqrt(((ry - ry.mean()) ** 2).sum())) @ zx; pe = np.mean(np.abs(null) >= abs(r0) - 1e-12); n_exact += 1
        se = math.sqrt(max(pe * (1 - pe), 1e-9) / r.permutations); zz = abs(r.P - pe) / se; worst_z = max(worst_z, zz)
        if zz > 4.5: bad.append((r.immune, r.clinical, f'P: R {r.P:.5f} vs exact {pe:.5f}'))
        if (r.P < 0.05) != (pe < 0.05): bad.append((r.immune, r.clinical, f'side of 0.05: R {r.P:.5f} vs exact {pe:.5f}'))
        R.loc[r.Index, 'P_python'] = pe; R.loc[r.Index, 'python_method'] = f'exact, {nd} orderings'
    else:                                                          # Monte Carlo, 200,000 permutations
        B = 200000; perm = rng.permuted(np.tile(ry, (B, 1)), axis=1); null = ((perm - ry.mean()) / np.sqrt(((ry - ry.mean()) ** 2).sum())) @ zx
        pm = (1 + np.sum(np.abs(null) >= abs(r0) - 1e-12)) / (B + 1); n_mc += 1; se = math.sqrt(max(pm * (1 - pm), 1e-9) * (1 / B + 1 / r.permutations)); zz = abs(r.P - pm) / se; worst_z = max(worst_z, zz)
        if zz > 4.5: bad.append((r.immune, r.clinical, f'P: R {r.P:.5f} vs Python {pm:.5f}'))
        R.loc[r.Index, 'P_python'] = pm; R.loc[r.Index, 'python_method'] = 'Monte Carlo, 200000'
# Benjamini-Hochberg
p = R.P.values; o = np.argsort(p); q = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; fdr = np.empty_like(p); fdr[o] = np.minimum(q, 1)
print(f'pairs: {len(R)} | max abs difference: rho {maxd["rho"]:.2e}, partial given mGFR {maxd["pm"]:.2e}, partial given batch {maxd["pb"]:.2e}, leave-one-out {maxd["loo"]:.2e}, FDR {np.max(np.abs(fdr - R.FDR.values)):.2e}')
print(f'P values: {n_exact} pairs checked by exact enumeration, {n_mc} by a second Monte Carlo run; largest standardised difference {worst_z:.2f}')
print(f'pairs with P < 0.05: R {int((R.P < 0.05).sum())}, Python {int((R.P_python < 0.05).sum())}; pairs on different sides of 0.05: {int(((R.P < 0.05) != (R.P_python < 0.05)).sum())}')
d = R[(R.P_python - 0.05).abs() < 0.004][['immune', 'clinical', 'n', 'rho', 'P', 'P_python', 'python_method']]; print(d.round(5).to_string(index=False))
R[['immune', 'clinical', 'P', 'P_python', 'python_method']].to_csv('verify/P_values_R_vs_python.csv', index=False)
if bad or max(maxd.values()) > 1e-9: print('PROBLEMS:', bad); sys.exit(1)
print('all checks passed')
