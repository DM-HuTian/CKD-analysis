# Independent check (Python, scipy) of the beta-binomial models in composition_models_beta_binomial.csv: maximum likelihood with a logit link for the mean and a log link for the dispersion.
import numpy as np, pandas as pd, sys
from scipy.optimize import minimize
from scipy.special import betaln, gammaln, expit
D = pd.read_csv('immune_clinical_donor_table.csv'); R = pd.read_csv('composition_models_beta_binomial.csv')
FEAT = dict(T_cells=('n_T', 'n_cells'), B_cells=('n_B', 'n_cells'), NK_cells=('n_NK', 'n_cells'), Monocytes=('n_mono', 'n_cells'), naive_CD8=('n_naiveCD8', 'n_CD8'), naive_CD4=('n_naiveCD4', 'n_CD4'))
BIN = ['female', 'hypertension', 'atrial_fibrillation', 'cardiovascular_disease']
def fit(k, n, X):
    def nll(t):
        mu = expit(X @ t[:-1]); phi = np.exp(t[-1]); a, b = mu * phi, (1 - mu) * phi
        return -np.sum(gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1) + betaln(k + a, n - k + b) - betaln(a, b))
    t0 = np.r_[np.log((k.sum() + .5) / (n.sum() - k.sum() + .5)), np.zeros(X.shape[1] - 1), 2.0]; best = None
    for start in (t0, np.r_[t0[:-1], 4.0], np.r_[t0[:-1], 0.5]):
        o = minimize(nll, start, method='BFGS', options=dict(gtol=1e-9, maxiter=5000)); o = minimize(nll, o.x, method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-12, maxiter=20000))
        if best is None or o.fun < best.fun - 1e-9: best = o
    t = best.x; p = len(t); H = np.zeros((p, p)); h = 1e-4                                   # numerical Hessian
    for i in range(p):
        for j in range(p):
            e1 = np.zeros(p); e2 = np.zeros(p); e1[i] = h; e2[j] = h
            H[i, j] = (nll(t + e1 + e2) - nll(t + e1 - e2) - nll(t - e1 + e2) + nll(t - e1 - e2)) / (4 * h * h)
    se = np.sqrt(np.diag(np.linalg.inv(H))); return t[1], se[1]
worst = 0; bad = []
for r in R.itertuples():
    d = D[D[r.clinical].notna()]; k = d[FEAT[r.feature][0]].values.astype(float); n = d[FEAT[r.feature][1]].values.astype(float)
    x = d[r.clinical].values.astype(float); x = x if r.clinical in BIN else (x - x.mean()) / x.std(ddof=1)
    X = np.column_stack([np.ones(len(d)), x, (d.batch == 'Shallow').astype(float)]); b, se = fit(k, n, X)
    rel = max(abs(np.exp(b) / r.OR - 1), abs(np.exp(b - 1.96 * se) / r.CI_low - 1), abs(np.exp(b + 1.96 * se) / r.CI_high - 1)); worst = max(worst, rel)
    if rel > 0.01: bad.append((r.feature, r.clinical, round(float(np.exp(b)), 4), round(r.OR, 4), round(float(np.exp(b - 1.96 * se)), 4), round(r.CI_low, 4)))
print(f'models compared: {len(R)}; largest relative difference in odds ratio or confidence limit: {worst:.2e}')
if bad: print('DIFFER by more than 1%:', bad); sys.exit(1)
print('all models agree within 1%')
