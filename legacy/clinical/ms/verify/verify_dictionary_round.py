# Independent recomputation (Python, scipy) of the statistics added after the dictionary check.
import numpy as np, pandas as pd, itertools
from scipy.special import betaln, gammaln, expit
from scipy.optimize import minimize
from scipy.stats import fisher_exact, rankdata
OUT = '/home/claude/clin/ms/out'; FIG = '/home/claude/clin/ms/fig'
M = pd.read_csv(f'{OUT}/donor_master.csv'); I = pd.read_csv(f'{OUT}/interview_decoded.csv'); assert list(M.donor) == list(I.donor)
D = pd.concat([M, I.drop(columns=['donor', 'group'])], axis=1); D['shallow'] = (D.batch == 'Shallow').astype(float); D['low'] = (D.group == 'LOW').astype(float)
def bb(dat, cov=None):
    y = dat.nN8.values.astype(float); n = dat.nCD8.values.astype(float); X = [np.ones(len(dat)), dat.mGFR.values / 10, dat.shallow.values]
    if cov is not None:
        c = dat[cov].values.astype(float); X.append(c if len(np.unique(c)) == 2 else (c - c.mean()) / c.std(ddof=1))
    X = np.column_stack(X)
    def nll(p):
        mu = expit(X @ p[:-1]); phi = np.exp(p[-1]); a = mu * phi; b = (1 - mu) * phi
        return -np.sum(gammaln(n + 1) - gammaln(y + 1) - gammaln(n - y + 1) + betaln(y + a, n - y + b) - betaln(a, b))
    best = None
    for s0 in [np.r_[-2, 0.2, np.zeros(X.shape[1] - 2), 1.0], np.r_[-3, 0.3, np.zeros(X.shape[1] - 2), 2.0], np.r_[-1, 0.1, np.zeros(X.shape[1] - 2), 0.5]]:
        r = minimize(nll, s0, method='BFGS', options={'gtol': 1e-9, 'maxiter': 5000})
        r = minimize(nll, r.x, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 40000})
        if best is None or r.fun < best.fun: best = r
    p = best.x; k = len(p); h = 1e-4; H = np.zeros((k, k))
    for i in range(k):
        for j in range(k):
            e_i = np.zeros(k); e_j = np.zeros(k); e_i[i] = h; e_j[j] = h
            H[i, j] = (nll(p + e_i + e_j) - nll(p + e_i - e_j) - nll(p - e_i + e_j) + nll(p - e_i - e_j)) / (4 * h * h)
    se = np.sqrt(np.diag(np.linalg.inv(H)))
    out = [np.exp(p[1]), np.exp(p[1] - 1.96 * se[1]), np.exp(p[1] + 1.96 * se[1])]
    if cov is not None: out += [np.exp(p[3]), np.exp(p[3] - 1.96 * se[3]), np.exp(p[3] + 1.96 * se[3])]
    return np.array(out)
S = pd.read_csv(f'{FIG}/SuppFig14_statistics.csv'); sh = lambda x: x.replace('HIGH', 'H').replace('LOW', 'L'); D['lab'] = D.donor.map(sh)
checks = [('mGFR and depth batch', None, None), ('Group (low vs high mGFR)', 'low', None), ('Hypertension, treated', 'htn_rx', None), ('Diabetes', 'dm_dx', None), ('Cardiovascular disease', 'cvd', None),
          ('Atrial fibrillation', 'af', None), ('Cardiac catheterisation‡', 'cath', None), ('Cardiometabolic diagnoses, number', 'cardiomet_n', None), ('Four or more drugs', 'drugs_ge4', None),
          ('Ever smoker', 'smoke_ever', None), ('Alcohol ≥ 4 times a week', 'alcohol_4wk', None), ('COVID-19 reported', 'covid_ever', None), ('Depressive symptoms (GDS-15)', 'gds15', None),
          ('H6, L6 (acute illness within 6 weeks†)', None, ['H6', 'L6']), ('H1 (cancer†)', None, ['H1']), ('H1, L4 (rheumatoid arthritis†)', None, ['H1', 'L4']), ('H5, H6 (current smokers†)', None, ['H5', 'H6']),
          ('L2, L5 (diabetes†)', None, ['L2', 'L5']), ('H6, L2 (HbA1c ≥ 6.5%)', None, ['H6', 'L2'])]
worst = 0
for name, cov, ex in checks:
    dat = D if ex is None else D[~D.lab.isin(ex)]
    if cov is not None: dat = dat[dat[cov].notna()]
    r = bb(dat, cov); g = S[S.analysis == name].iloc[0]; ref = [g.odds_ratio, g.ci95_low, g.ci95_high] + ([g.covariate_odds_ratio, g.covariate_ci95_low, g.covariate_ci95_high] if cov else [])
    rel = np.max(np.abs(r / np.array(ref) - 1)); worst = max(worst, rel)
    print(f"{name[:40]:40s} n={len(dat):2d} python {r[0]:.4f} ({r[1]:.4f}-{r[2]:.4f}) | R {ref[0]:.4f} ({ref[1]:.4f}-{ref[2]:.4f}) | max rel diff {rel:.1e}")
print('largest relative difference:', f'{worst:.1e}')
# Fisher and exact permutation tests of the new table rows
T = pd.read_csv(f'{OUT}/SuppTable_clinical_characteristics.csv', dtype=str).fillna('').set_index('variable')
hi = (D.group == 'HIGH').values; lo = ~hi
def perm(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float); r = rankdata(np.r_[x, y]); n1 = len(x); N = len(r); obs = abs(r[:n1].sum() - n1 * (N + 1) / 2)
    s = [abs(r[list(c)].sum() - n1 * (N + 1) / 2) for c in itertools.combinations(range(N), n1)]; return np.mean(np.array(s) >= obs - 1e-9)
for v in ['htn_rx', 'cvd', 'mi', 'hf', 'af', 'cath', 'kidney_dx', 'cancer', 'ra', 'drugs_ge4', 'alcohol_4wk', 'acute_6wk', 'covid_ever', 'hosp_12m', 'dm_interview']:
    ok = D[v].notna().values; a = int(D[v][hi & ok].sum()); b = int((hi & ok).sum()) - a; c = int(D[v][lo & ok].sum()); d_ = int((lo & ok).sum()) - c
    p = fisher_exact([[a, b], [c, d_]])[1]; print(f"{v:12s} {a}/{a + b} vs {c}/{c + d_}  Fisher P {p:.4f} | table {T.loc[v, 'high']} vs {T.loc[v, 'low']} P {T.loc[v, 'P']}")
for v in ['gds15', 'cardiomet_n']: print(f"{v:12s} exact permutation P {perm(D[v][hi], D[v][lo]):.4f} | table P {T.loc[v, 'P']}")
# smoking 3 x 2 Fisher (Freeman-Halton) by enumeration
from math import comb
tab = pd.crosstab(D.smoking, D.group).reindex(['never', 'former', 'current']); rows = tab.sum(axis=1).values; n_hi = int(tab['HIGH'].sum())
def prob(k): return np.prod([comb(int(rows[i]), k[i]) for i in range(3)]) / comb(int(rows.sum()), n_hi)
obs = prob(tab['HIGH'].values); tot = sum(prob(k) for k in itertools.product(*[range(int(r) + 1) for r in rows]) if sum(k) == n_hi and prob(k) <= obs * (1 + 1e-9))
print('smoking', tab.values.tolist(), f'Fisher-Freeman-Halton P {tot:.4f} | table P', T.loc['smoking', 'P'])
# what-if for the measured GFR of LOW5
Wf = pd.read_csv(f'{OUT}/low5_mgfr_whatif.csv')
for g_ in (25, 35):
    d2 = D.copy(); d2.loc[d2.donor == 'LOW5', 'mGFR'] = g_; r = bb(d2); ref = Wf[Wf.mGFR_LOW5 == g_].iloc[0]
    print(f'LOW5 set to {g_}: python {r[0]:.4f} ({r[1]:.4f}-{r[2]:.4f}) | R {ref.OR:.4f} ({ref.lo:.4f}-{ref.hi:.4f})'); assert np.max(np.abs(r[:3] / np.array([ref.OR, ref.lo, ref.hi]) - 1)) < 1e-3
