# Independent check (Python) of the numbers behind the additional figures: the per-variable chance test (strongest of 26 immune correlations per clinical variable),
# the whole-map count, the number of partial correlations with P < 0.05 and the agreement of the monocyte-to-lymphocyte ratio between blood count and single-cell data.
import numpy as np, pandas as pd, sys
from scipy.stats import rankdata, t as tdist
D = pd.read_csv('immune_clinical_donor_table.csv'); R = pd.read_csv('immune_clinical_correlations.csv'); V = pd.read_csv('immune_clinical_per_variable_test.csv'); G = pd.read_csv('immune_clinical_whole_map_test.csv').set_index('quantity')['value']
IMM = list(dict.fromkeys(R.immune)); CLI = list(dict.fromkeys(R.clinical)); I = D[IMM].values.astype(float); C = D[CLI].values.astype(float)
def stat(Cm):
    out_n = 0; mx = np.zeros(Cm.shape[1])
    for j in range(Cm.shape[1]):
        y = Cm[:, j]
        for i in range(I.shape[1]):
            x = I[:, i]; ok = ~(np.isnan(x) | np.isnan(y)); n = ok.sum(); rx = rankdata(x[ok]); ry = rankdata(y[ok])
            if rx.std() == 0 or ry.std() == 0: continue
            r = np.corrcoef(rx, ry)[0, 1]; mx[j] = max(mx[j], abs(r))
            if abs(r) < 1: out_n += 2 * tdist.sf(abs(r) * np.sqrt((n - 2) / (1 - r * r)), n - 2) < 0.05
            else: out_n += 1
    return out_n, mx
obs_n, obs_mx = stat(C); rng = np.random.default_rng(99); NP = 600; nn = np.zeros(NP); nm = np.zeros((NP, len(CLI)))
for b in range(NP): nn[b], nm[b] = stat(C[rng.permutation(12)])
p_py = (1 + (nm >= obs_mx - 1e-12).sum(0)) / (NP + 1); q95 = np.quantile(nm, .95, axis=0); bad = []
V = V.set_index('clinical').loc[CLI].reset_index()                 # same order of clinical variables as in the correlation table
if np.max(np.abs(np.abs(V.rho.values) - obs_mx)) > 1e-9: bad.append('strongest rho')
se = np.sqrt(np.maximum(V.P_strongest_of_26 * (1 - V.P_strongest_of_26), 1e-6) * (1 / NP + 1 / 10000)); z = np.abs(p_py - V.P_strongest_of_26) / se
print('per-variable test: largest standardised difference of P between R (10,000 shuffles) and Python (600 shuffles):', round(float(z.max()), 2), '| largest absolute difference:', round(float(np.abs(p_py - V.P_strongest_of_26).max()), 3))
print('chance 95th percentile: largest absolute difference:', round(float(np.abs(q95 - V.chance_95th_percentile).max()), 3), '| smallest per-variable P: R', round(float(V.P_strongest_of_26.min()), 3), 'Python', round(float(p_py.min()), 3))
if z.max() > 4: bad.append('per-variable P')
if np.abs(q95 - V.chance_95th_percentile).max() > 0.05: bad.append('chance percentile')
print('whole map: observed', int(obs_n), '(R:', G['pairs with nominal P < 0.05 (t approximation)'], ') | chance median Python', np.median(nn), '(R:', G['expected by chance: median of permutations'], ') | P Python', round((1 + (nn >= obs_n).sum()) / (NP + 1), 3), '(R:', G['permutation P for the number of pairs with P < 0.05'], ')')
if int(obs_n) != int(G['pairs with nominal P < 0.05 (t approximation)']) or abs(np.median(nn) - float(G['expected by chance: median of permutations'])) > 2: bad.append('whole map')
Q = R[~R.clinical.isin(['mGFR', 'eGFR'])]; print('partial map: pairs', len(Q), '| P < 0.05:', int((Q.P_given_mGFR < 0.05).sum()))
ok = D.MLR.notna(); sc = (D.n_mono / (D.n_T + D.n_B + D.n_NK))[ok]; print('monocyte:lymphocyte ratio, blood count vs scRNA: rho =', round(float(np.corrcoef(rankdata(D.MLR[ok]), rankdata(sc))[0, 1]), 3), 'n =', int(ok.sum()))
if bad: print('PROBLEMS:', bad); sys.exit(1)
print('all checks passed')
