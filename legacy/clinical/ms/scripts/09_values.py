# Collect every number quoted in the manuscript text and the notes from the statistics files (single source for the documents).
import pandas as pd, numpy as np, json
OUT = '/home/claude/clin/ms/out'; FIG = '/home/claude/clin/ms/fig'; MIN = '−'
def f(v, d=2): return ('%.*f' % (d, v)).replace('-', MIN)
def sg(v, d=1): return ('+' if v >= 0 else MIN) + '%.*f' % (d, abs(v))
def fp(p):
    import math
    if p >= 0.995: return '1.0'
    if p >= 0.001: q = float('%.2g' % p); return '%.*f' % (1 - math.floor(math.log10(q)), q)
    m, e = ('%.1e' % p).split('e'); return f'{m} × 10^{MIN}{abs(int(e))}^'
def ci(r): return f"{f(r.odds_ratio)}, {f(r.ci95_low)} to {f(r.ci95_high)}"
V = {}
S = pd.read_csv(f'{FIG}/SuppFig14_statistics.csv'); gr = S[S.panel == 'design'].iloc[0]; V['grp'] = ci(gr); V['grp_p'] = fp(gr.p); a = S[S.panel == 'a'].set_index('analysis'); b = S[S.panel == 'b'].reset_index(drop=True); pr = S[S.panel == 'primary'].iloc[0]; c = S[S.panel == 'c'].reset_index(drop=True)
V['primary'] = ci(pr); V['primary_p'] = fp(pr.p)
PER = 'Examination period‡'; CATH = 'Cardiac catheterisation‡'; GDS = 'Depressive symptoms (GDS-15)'
hx = a[a.domain == 'History']; a_all = a; a = a[a.domain != 'History']                 # a: measured characteristics and sampling conditions; hx: items of the study interview
V['n_cov'] = len(a); V['n_hx'] = len(hx); V['n_cov_all'] = len(a_all)
V['adj_min'] = f(a.odds_ratio.min()); V['adj_max'] = f(a.odds_ratio.max())
chg = (a.odds_ratio - a.unadjusted_same_donors_odds_ratio); V['chg_max_excl_dbp'] = f(chg.drop('Diastolic blood pressure').abs().max()); V['chg_max_cov'] = chg.drop('Diastolic blood pressure').abs().idxmax()
V['dbp'] = ci(a.loc['Diastolic blood pressure']); V['dbp_chg'] = sg(chg['Diastolic blood pressure'], 2)
V['hb'] = ci(a.loc['Haemoglobin']); V['hb_unadj'] = f"{f(a.loc['Haemoglobin'].unadjusted_same_donors_odds_ratio)}, {f(a.loc['Haemoglobin'].unadjusted_same_donors_ci95_low)} to {f(a.loc['Haemoglobin'].unadjusted_same_donors_ci95_high)}"
V['period'] = ci(a.loc[PER]); V['ci_incl_one'] = sorted(a_all.index[a_all.ci95_low <= 1].tolist())
V['perf_cov'] = f"{f(a.loc['Physical performance score'].covariate_odds_ratio)}, {f(a.loc['Physical performance score'].covariate_ci95_low)} to {f(a.loc['Physical performance score'].covariate_ci95_high)}"
V['nlr_cov'] = f"{f(a.loc['Neutrophil-to-lymphocyte ratio'].covariate_odds_ratio)}, {f(a.loc['Neutrophil-to-lymphocyte ratio'].covariate_ci95_low)} to {f(a.loc['Neutrophil-to-lymphocyte ratio'].covariate_ci95_high)}"
V['nlr_cov_p'] = fp(a.loc['Neutrophil-to-lymphocyte ratio'].covariate_p); V['nlr_adj'] = ci(a.loc['Neutrophil-to-lymphocyte ratio']); V['cov_p_lt05'] = a_all.index[a_all.covariate_p < 0.05].tolist()
V['cov_p_min'] = fp(a.covariate_p.min()); V['cov_p_max'] = fp(a.covariate_p.max())
# items of the study interview
hx2 = hx.drop(CATH); chh = hx2.odds_ratio - hx2.unadjusted_same_donors_odds_ratio
V['hx_min'] = f(hx2.odds_ratio.min()); V['hx_max'] = f(hx2.odds_ratio.max()); V['hx_chg_max'] = f(chh.abs().max()); V['hx_chg_max_cov'] = chh.abs().idxmax(); V['hx_incl_one'] = sorted(hx2.index[hx2.ci95_low <= 1].tolist())
V['cath'] = ci(hx.loc[CATH]); V['cath_cov'] = f"{f(hx.loc[CATH].covariate_odds_ratio, 1)}, {f(hx.loc[CATH].covariate_ci95_low, 1)} to {f(hx.loc[CATH].covariate_ci95_high, 0)}"; V['cath_cov_p'] = fp(hx.loc[CATH].covariate_p)
V['gds'] = ci(hx.loc[GDS]); V['gds_p'] = fp(hx.loc[GDS].p); V['gds_cov'] = f"{f(hx.loc[GDS].covariate_odds_ratio)}, {f(hx.loc[GDS].covariate_ci95_low)} to {f(hx.loc[GDS].covariate_ci95_high)}"
V['covid'] = ci(hx.loc['COVID-19 reported']); V['covid_unadj'] = f(hx.loc['COVID-19 reported'].unadjusted_same_donors_odds_ratio); V['covid_low'] = '%.4f' % hx.loc['COVID-19 reported'].ci95_low
V['hx_cov_p_min'] = fp(hx2.covariate_p.min()); V['hx_cov_p_max'] = fp(hx2.covariate_p.max())
for k, lab in [('hx_htn', 'Hypertension, treated'), ('hx_dm', 'Diabetes'), ('hx_cvd', 'Cardiovascular disease'), ('hx_af', 'Atrial fibrillation'), ('hx_n', 'Cardiometabolic diagnoses, number'), ('hx_drugs', 'Four or more drugs'),
               ('hx_smoke', 'Ever smoker'), ('hx_alc', 'Alcohol ≥ 4 times a week')]: V[k] = ci(hx.loc[lab])
flag = b[~b.analysis.str.contains('lowest mGFR|early examination')]; V['n_flag_rows'] = len(flag); V['excl_min'] = f(flag.odds_ratio.min()); V['excl_max'] = f(flag.odds_ratio.max()); V['excl_all_excl_one'] = bool((flag.ci95_low > 1).all())
late = b[b.analysis.str.contains('early examination')].iloc[0]; V['late'] = ci(late); V['late_n'] = int(late.n_donors); V['late_p'] = fp(late.p)
l5 = b[b.analysis.str.contains('lowest mGFR')].iloc[0]; V['l5'] = ci(l5); V['l5_p'] = fp(l5.p)
assert not b.analysis.str.contains('antibiotic').any()
for k, pat in [('ex_acute', 'acute illness'), ('ex_cancer', 'cancer'), ('ex_ra', 'rheumatoid'), ('ex_smoke', 'current smokers'), ('ex_hba1c', 'HbA1c'), ('ex_dm', 'diabetes'), ('ex_h5', '57 days'), ('ex_l1', 'performance')]:
    r = b[b.analysis.str.contains(pat)]; assert len(r) == 1, pat; V[k] = ci(r.iloc[0])
V['abs_rho'] = f(c.spearman_rho[0]); V['abs_p'] = fp(c.spearman_p[0]); V['frac_rho_same'] = f(c.spearman_rho[1]); V['abs_n'] = int(c.n_donors[0])
A = pd.read_csv(f'{OUT}/absolute_counts_vs_mgfr.csv').set_index('variable')
V['abs_min'] = f(A.loc['abs_naive_cd8', 'min'], 0); V['abs_max'] = f(A.loc['abs_naive_cd8', 'max'], 0); V['abs_median'] = f(A.loc['abs_naive_cd8', 'median'], 0)
V['abs_cd8_rho'] = f(A.loc['abs_cd8', 'rho_mGFR']); V['abs_cd8_p'] = fp(A.loc['abs_cd8', 'rho_P']); V['lymph_rho'] = f(A.loc['lymph', 'rho_mGFR']); V['lymph_p'] = fp(A.loc['lymph', 'rho_P'])
V['abs_fold'] = f"{f(A.loc['abs_naive_cd8', 'fold_per_10'])} ({f(A.loc['abs_naive_cd8', 'fold_lo'])} to {f(A.loc['abs_naive_cd8', 'fold_hi'])})"
G = pd.read_csv(f'{FIG}/SuppFig13_statistics.csv'); g9, g21, mm, me, me21 = [G.iloc[i] for i in range(5)]
V['eg_n'] = int(g9.n_donors); V['eg_rho'] = f(g9.spearman_rho); V['eg_bias'] = sg(g9.bias_mean); V['eg_sd'] = f(g9.bias_sd, 1); V['eg_loa'] = f"{sg(g9.loa_low)} to {sg(g9.loa_high)}"
V['eg_p30'] = int(g9.n_within_30pct); V['eg_same'] = int(g9.n_same_kdigo_category); V['eg_above'] = int(g9.n_estimated_above_measured); V['eg_bias_low'] = sg(g9.bias_mean_low_mGFR); V['eg_bias_high'] = sg(g9.bias_mean_high_mGFR)
V['eg21_bias'] = sg(g21.bias_mean); V['eg21_same'] = int(g21.n_same_kdigo_category); V['eg21_p30'] = int(g21.n_within_30pct)
V['m_mgfr'] = ci(mm); V['m_mgfr_p'] = fp(mm.p); V['m_egfr'] = ci(me); V['m_egfr_p'] = fp(me.p); V['m_egfr21'] = ci(me21); V['rho_mgfr11'] = f(mm.spearman_rho); V['rho_egfr11'] = f(me.spearman_rho)
J = pd.read_csv(f'{OUT}/naive_cd8_mgfr_vs_egfr.csv'); V['aic_mgfr'] = f(J.AIC[0], 1); V['aic_egfr'] = f(J.AIC[1], 1)
V['joint_mgfr'] = f"{f(J.OR[3])} ({f(J.lo[3])} to {f(J.hi[3])})"; V['joint_egfr'] = f"{f(J.OR[4])} ({f(J.lo[4])} to {f(J.hi[4])})"
D = pd.read_csv('/home/claude/clin/ms/deliver/tables/eGFR_vs_mGFR_per_donor.csv'); lo = D[D.group == 'LOW']
V['eg_low_all_above'] = bool((lo.difference_2009_minus_mGFR > 0).all()); V['eg_low_n'] = len(lo); V['eg_low_max'] = f(lo.difference_2009_minus_mGFR.max(), 0); V['eg_low_min'] = sg(lo.difference_2009_minus_mGFR.min())
V['eg_changed'] = ', '.join(f"{r.donor} {r.kdigo_by_mGFR}→{r.kdigo_by_eGFR2009}" for r in D.itertuples() if r.kdigo_by_mGFR != r.kdigo_by_eGFR2009)
V['eg_out30'] = ', '.join(f"{r.donor} {sg(r.percent_difference_2009, 0)}%" for r in D.itertuples() if abs(r.percent_difference_2009) > 30)
Q = pd.read_csv(f'{OUT}/egfr_overestimation_correlates.csv').set_index('variable'); V['over_lean'] = f(Q.loc['lean_kg', 'rho_pct_overestimation']); V['over_grip'] = f(Q.loc['grip_z', 'rho_pct_overestimation']); V['over_mgfr'] = f(Q.loc['mGFR', 'rho_pct_overestimation'])
T = pd.read_csv(f'{OUT}/SuppTable_clinical_characteristics.csv', dtype=str).fillna('').set_index('variable')
for k in T.index: V[f't_{k}_hi'] = T.loc[k, 'high']; V[f't_{k}_lo'] = T.loc[k, 'low']; V[f't_{k}_p'] = T.loc[k, 'P']; V[f't_{k}_nlo'] = T.loc[k, 'n_low']
M = pd.read_csv(f'{OUT}/donor_master.csv'); sp = lambda x, y: pd.concat([x, y], axis=1).dropna().corr(method='spearman').iloc[0, 1]
V['perf_age'] = f(sp(M.perf, M.age)); V['perf_mgfr'] = f(sp(M.perf, M.mGFR)); V['uacr_min'] = f(M.uacr.min(), 1); V['uacr_max'] = f(M.uacr.max(), 1); V['a1'] = int((M.kdigo_a == 'A1').sum()); V['a2'] = int((M.kdigo_a == 'A2').sum()); V['a3'] = int((M.kdigo_a == 'A3').sum())
V['mono_rho'] = f(sp(M.mono_frac_cbc, M.mono_frac_sc)); V['mono_diff'] = sg((M.mono_frac_sc - M.mono_frac_cbc).median()); V['cd8_share'] = f((100 * M.nCD8 / M.n_cells).median(), 1); V['cd8_lt100'] = int((M.nCD8 < 100).sum())
V['vacc_min'] = int(M.vacc_days.min()); V['vacc_n'] = int(M.vacc_days.notna().sum()); V['meal_min'] = f(M.meal_h.min(), 1); V['meal_max'] = f(M.meal_h.max(), 1)
I = pd.read_csv(f'{OUT}/interview_decoded.csv').set_index('donor'); hi = I.group == 'HIGH'; lo = I.group == 'LOW'; sh = lambda idx: ', '.join(x.replace('HIGH', 'H').replace('LOW', 'L') for x in idx)
for k in ['htn_rx', 'dm_dx', 'cvd', 'mi', 'hf', 'af', 'cath', 'kidney_dx', 'ckd_dx', 'cancer', 'ra', 'drugs_ge4', 'smoke_now', 'smoke_ever', 'alcohol_4wk', 'acute_6wk', 'covid_ever', 'hosp_12m', 'dm_insulin']:
    V[f'i_{k}_hi'] = int(I.loc[hi, k].sum()); V[f'i_{k}_lo'] = int(I.loc[lo, k].sum()); V[f'i_{k}_who'] = sh(I.index[I[k] == 1])
V['i_low_no_kidney_dx'] = sh(I.index[lo & (I.kidney_dx == 0)]); V['i_htn_untreated_high_bp'] = sh(M.donor[(I.htn_dx.values == 0) & (M.sbp >= 140)]); V['i_gds_hi'] = sorted(I.loc[hi, 'gds15'].astype(int).tolist()); V['i_gds_lo'] = sorted(I.loc[lo, 'gds15'].astype(int).tolist())
V['i_covid_unknown'] = sh(I.index[I.covid_ever.isna()]); V['i_vacc_nocard'] = sh(I.index[I.vacc_card == 0])
M['frac'] = M.nN8 / M.nCD8; V['rho_within_hi'] = f(sp(M.frac[M.group == 'HIGH'], M.mGFR[M.group == 'HIGH'])); V['rho_within_lo'] = f(sp(M.frac[M.group == 'LOW'], M.mGFR[M.group == 'LOW']))
WI = pd.read_csv(f'{OUT}/low5_mgfr_whatif.csv')
for g_ in (15, 20, 25, 30, 35): r_ = WI[WI.mGFR_LOW5 == g_].iloc[0]; V[f'wi_{g_}'] = f"{f(r_.OR)} ({f(r_.lo)} to {f(r_.hi)})"; V[f'wi_{g_}_p'] = fp(r_.P); V[f'wi_{g_}_rho'] = f(r_.spearman_rho); V[f'wi_{g_}_rho_p'] = fp(r_.spearman_P)
PB = pd.read_csv(f'{OUT}/period_and_label_batch_models.csv'); V['labelbatch'] = f"{f(PB.OR[1])} ({f(PB.lo[1])} to {f(PB.hi[1])})"; V['labelbatch_p'] = fp(PB.P[1])
S3 = pd.read_csv(f'{OUT}/sensitivity_naive_cd8.csv').set_index('variable'); V['label_int'] = f"{f(S3.loc['label_interval_days', 'OR'])} ({f(S3.loc['label_interval_days', 'lo'])} to {f(S3.loc['label_interval_days', 'hi'])})"
V['label_int_unadj'] = f"{f(S3.loc['label_interval_days', 'OR_unadj_same_n'])} ({f(S3.loc['label_interval_days', 'lo_unadj'])} to {f(S3.loc['label_interval_days', 'hi_unadj'])})"; V['recalc'] = f"{f(S3.loc['mGFR_recalc', 'OR'])} ({f(S3.loc['mGFR_recalc', 'lo'])} to {f(S3.loc['mGFR_recalc', 'hi'])})"
SS = pd.read_csv(f'{OUT}/followup_sample_size_correlation.csv'); V['ss'] = {f"{r.rho}_{int(r.covariates)}": (int(r.n_power80), int(r.n_power90)) for r in SS.itertuples()}
S12 = pd.read_csv(f'{FIG}/SuppFig12_statistics.csv'); V['s12_rows'] = len(S12) - 1; V['s12_sig'] = S12[(S12.p_exact < 0.05) & (S12.column != 'mGFR')].measure.tolist()
json.dump(V, open(f'{OUT}/values_for_text.json', 'w'), ensure_ascii=False, indent=1)
for k, v in V.items():
    if not k.startswith('t_'): print(f'{k:22s} {v}')
