# Formatted tables for the supplement and the de-identified donor-level tables (no participant IDs, sample labels or dates).
import pandas as pd, numpy as np, shutil, glob, os
OUT = '/home/claude/clin/ms/out'; FIG = '/home/claude/clin/ms/fig'; D = '/home/claude/clin/ms/deliver'
M = pd.read_csv(f'{OUT}/donor_master.csv')
I = pd.read_csv(f'{OUT}/interview_decoded.csv'); assert list(I.donor) == list(M.donor) and (I.dm_dx == M.dm_interview).all()      # interview items decoded with the data dictionary
M = pd.concat([M, I.drop(columns=['donor', 'group'])], axis=1)
MIN = '−'
def f(v, d=2): return ('%.*f' % (d, v)).replace('-', MIN)
def fp(p):
    if pd.isna(p): return ''
    if p >= 0.995: return '1.0'
    if p >= 0.001:
        q = float('%.2g' % p); import math
        return '%.*f' % (1 - math.floor(math.log10(q)), q)      # two significant digits, trailing zero kept
    m, e = ('%.1e' % p).split('e'); return f'{m} × 10^{MIN}{abs(int(e))}'
def ci(o, l, h): return '' if pd.isna(o) else f'{f(o)} ({f(l)} to {f(h)})'

# ---- Supplementary Table 15: clinical characteristics
t = pd.read_csv(f'{OUT}/SuppTable_clinical_characteristics.csv', dtype=str).fillna('')
t = t.rename(columns={'domain': 'Domain', 'characteristic': 'Characteristic', 'n_high': 'n, high mGFR', 'high': 'High mGFR', 'n_low': 'n, low mGFR', 'low': 'Low mGFR'})
assert not t['Characteristic'].str.contains('codebook').any()
t[['Domain', 'Characteristic', 'n, high mGFR', 'High mGFR', 'n, low mGFR', 'Low mGFR', 'P']].to_csv(f'{D}/tables/SuppTable15_clinical_characteristics.csv', index=False)

# ---- Supplementary Table 16: sensitivity analyses of the primary association
s = pd.read_csv(f'{FIG}/SuppFig14_statistics.csv')
r = s[s.panel.isin(['primary', 'a', 'design', 'b'])].copy()
T16 = pd.DataFrame({
    'Analysis': [{'primary': 'Primary model', 'design': 'Group added', 'b': 'Donors left out'}.get(pn, 'One item of the study interview added' if dm == 'History' else 'One covariate added') for pn, dm in zip(r.panel, r.domain)],
    'Covariate or donors left out': r.analysis, 'Donors': r.n_donors.astype(int),
    'Odds ratio per 10 mL/min/1.73 m2 higher mGFR (95% CI)': [ci(a, b, c) for a, b, c in zip(r.odds_ratio, r.ci95_low, r.ci95_high)], 'P': r.p.map(fp),
    'Unadjusted odds ratio in the same donors (95% CI)': [ci(a, b, c) for a, b, c in zip(r.unadjusted_same_donors_odds_ratio, r.unadjusted_same_donors_ci95_low, r.unadjusted_same_donors_ci95_high)],
    'Odds ratio for the covariate, per SD or category (95% CI)': [ci(a, b, c) for a, b, c in zip(r.covariate_odds_ratio, r.covariate_ci95_low, r.covariate_ci95_high)], 'P, covariate': r.covariate_p.map(fp)})
T16.to_csv(f'{D}/tables/SuppTable16_sensitivity_naive_CD8.csv', index=False)

# ---- eGFR versus mGFR per donor, absolute counts
kd = lambda g: pd.cut(g, [0, 15, 30, 45, 60, 90, np.inf], labels=['G5', 'G4', 'G3b', 'G3a', 'G2', 'G1'], right=False).astype(str)
e = M[M.eGFR09.notna()]
pd.DataFrame({'donor': e.donor, 'group': e.group, 'mGFR': e.mGFR, 'eGFR_ckdepi2009': e.eGFR09.astype(int), 'eGFR_ckdepi2021': e.eGFR21.astype(int), 'difference_2009_minus_mGFR': (e.eGFR09 - e.mGFR).round(1),
              'percent_difference_2009': (100 * (e.eGFR09 / e.mGFR - 1)).round(1), 'kdigo_by_mGFR': kd(e.mGFR), 'kdigo_by_eGFR2009': kd(e.eGFR09), 'kdigo_by_eGFR2021': kd(e.eGFR21)}).to_csv(f'{D}/tables/eGFR_vs_mGFR_per_donor.csv', index=False)
for a, b in [('absolute_counts_vs_mgfr.csv', 'absolute_counts_vs_mGFR.csv'), ('egfr_overestimation_correlates.csv', 'eGFR_difference_vs_body_composition.csv'), ('naive_cd8_mgfr_vs_egfr.csv', 'naive_CD8_mGFR_vs_eGFR_models.csv'),
             ('followup_sample_size_correlation.csv', 'followup_sample_size_correlation.csv'), ('followup_precision_by_cd8_cells.csv', 'followup_precision_by_CD8_cells.csv'),
             ('followup_functional_tests_behaviour.csv', 'followup_functional_tests_in_12_donors.csv'), ('period_and_label_batch_models.csv', 'provisional_period_and_label_batch_models.csv'), ('low5_mgfr_whatif.csv', 'LOW5_mGFR_what_if.csv')]:
    shutil.copy(f'{OUT}/{a}', f'{D}/tables/{b}')

# ---- donor-level tables
pub = pd.DataFrame({'donor': M.donor, 'group': M.group.map({'HIGH': 'High mGFR', 'LOW': 'Low mGFR'}), 'mGFR_ml_min_1.73m2': M.mGFR.round(1), 'kdigo_gfr_category': M.kdigo_g, 'age_years': M.age, 'sex': M.sex, 'bmi_kg_m2': M.bmi,
                    'scRNA_cells': M.n_cells, 'depth_batch': M.batch})
pub.to_csv(f'{D}/tables/donor_metadata_public.csv', index=False)
cols = [('donor', 'donor', '', 'Donor label used in the manuscript'), ('group', 'group', '', 'HIGH or LOW measured GFR'), ('sex', 'sex', '', ''), ('age', 'age_years', 'years', 'Age as in manuscript Table 1'),
        ('mGFR', 'mGFR', 'mL/min/1.73 m2', 'Iohexol plasma clearance, indexed (manuscript value)'), ('kdigo_g', 'kdigo_gfr_category', '', 'KDIGO GFR category by measured GFR'),
        ('crea', 'creatinine', 'umol/L', 'Serum'), ('eGFR09', 'eGFR_ckdepi2009', 'mL/min/1.73 m2', 'CKD-EPI 2009 creatinine equation'), ('eGFR21', 'eGFR_ckdepi2021', 'mL/min/1.73 m2', 'CKD-EPI 2021 creatinine equation'),
        ('urea', 'urea', 'mmol/L', 'Serum'), ('uric', 'uric_acid', 'umol/L', 'Serum'), ('uacr', 'uacr', 'mg/g', 'Urinary albumin-to-creatinine ratio'), ('kdigo_a', 'kdigo_albuminuria_category', '', 'A1 < 30, A2 30-300, A3 > 300 mg/g'),
        ('hgb', 'haemoglobin', 'g/dL', ''), ('wbc', 'leukocytes', '10^9/L', ''), ('neut', 'neutrophils', '10^9/L', ''), ('lymph', 'lymphocytes', '10^9/L', ''), ('mono_cbc', 'monocytes', '10^9/L', ''),
        ('plt', 'platelets', '10^9/L', ''), ('hba1c', 'hba1c', '%', ''), ('chol', 'total_cholesterol', 'mmol/L', ''), ('ldl', 'ldl_cholesterol', 'mmol/L', ''), ('hdl', 'hdl_cholesterol', 'mmol/L', ''),
        ('tg', 'triglycerides', 'mmol/L', 'Non-fasting'), ('sbp', 'systolic_bp', 'mmHg', 'Mean of readings 1-3'), ('dbp', 'diastolic_bp', 'mmHg', 'Mean of readings 1-3'), ('hr', 'heart_rate', 'per min', 'Mean of readings 1-3'),
        ('pwv', 'pulse_wave_velocity', 'm/s', ''), ('height', 'height', 'cm', ''), ('weight', 'weight', 'kg', ''), ('bmi', 'bmi', 'kg/m2', ''), ('waist', 'waist', 'cm', ''), ('fat_pct', 'body_fat', '%', 'DXA'),
        ('lean_kg', 'lean_mass', 'kg', 'DXA'), ('phase_angle', 'phase_angle', 'degrees', 'Bioimpedance'), ('gait', 'gait_speed', 'm/s', 'Usual pace; recorded in cm/s for five donors and converted'),
        ('tug', 'timed_up_and_go', 's', 'Faster of two trials'), ('chair5', 'chair_rise_5x', 's', ''), ('grip', 'grip_strength', 'kg', 'Highest of three trials per hand'),
        ('tinetti', 'tinetti', 'points', '0-28; derived from the 16 items for five donors'), ('mmse', 'mmse', 'points', '0-30'), ('perf', 'physical_performance_score', 'z', 'Mean of z scores of gait speed, -TUG, -chair rise, sex-standardized grip'),
        ('blood_clock_h', 'clock_time_blood', 'h', 'Decimal hours'), ('meal_h', 'hours_since_meal', 'h', ''), ('vacc_days', 'days_since_last_vaccination', 'days', 'Last recorded vaccination of any kind'),
        ('exam_period', 'examination_period', '', 'early = examined in the first part of recruitment'), ('hba1c_ge65', 'hba1c_ge_6.5', '0/1', ''),
        ('dm_dx', 'diabetes', '0/1', 'Interview: diabetes ever diagnosed or confirmed by a physician'), ('dm_insulin', 'diabetes_insulin', '0/1', 'Interview: treated with insulin'),
        ('htn_dx', 'hypertension', '0/1', 'Interview: high blood pressure ever found by a physician'), ('htn_rx', 'hypertension_treated', '0/1', 'Interview: antihypertensive drugs prescribed in the previous 12 months (asked if hypertension was diagnosed)'),
        ('mi', 'myocardial_infarction', '0/1', 'Interview: ever diagnosed by a physician'), ('hf', 'heart_failure', '0/1', 'Interview: ever diagnosed by a physician'), ('af', 'atrial_fibrillation', '0/1', 'Interview: ever diagnosed by a physician'),
        ('stroke', 'stroke', '0/1', 'Interview: ever diagnosed by a physician'), ('pad', 'peripheral_arterial_disease', '0/1', 'Interview: ever diagnosed by a physician'), ('cabg', 'coronary_bypass', '0/1', 'Interview: ever'),
        ('cath', 'cardiac_catheterisation', '0/1', 'Interview: diagnostic or interventional, ever'), ('cvd', 'cardiovascular_disease', '0/1', 'Myocardial infarction, heart failure, stroke, peripheral arterial disease or coronary bypass'),
        ('cardiomet_n', 'cardiometabolic_diagnoses', 'number', 'Hypertension, diabetes, myocardial infarction, heart failure, atrial fibrillation, stroke, peripheral arterial disease (0-7)'),
        ('kidney_dx', 'kidney_disease_diagnosed', '0/1', 'Interview: any kidney disease ever diagnosed'), ('ckd_dx', 'chronic_kidney_insufficiency_diagnosed', '0/1', 'Interview: chronic renal insufficiency named'),
        ('cancer', 'cancer', '0/1', 'Interview: malignant disease ever diagnosed'), ('ra', 'rheumatoid_arthritis', '0/1', 'Interview: named by the donor'),
        ('drugs_ge4', 'four_or_more_drugs', '0/1', 'Interview: currently taking four or more different drugs'), ('smoking', 'smoking', '', 'Interview: never, former or current cigarette smoking'),
        ('alcohol_4wk', 'alcohol_4_per_week', '0/1', 'Interview: alcohol four times a week or more often'), ('acute_6wk', 'acute_illness_6_weeks', '0/1', 'Interview: acute illness in the previous 6 weeks'),
        ('covid_ever', 'covid19_reported', '0/1', 'Interview: COVID-19 confirmed by laboratory or rapid test; missing = not known'), ('hosp_12m', 'hospital_stay_12_months', '0/1', 'Interview: in-patient stay in the previous 12 months'),
        ('gds15', 'gds15', 'points', 'Geriatric Depression Scale, 15 items (0-15)')]
acc = pd.DataFrame({new: M[old] for old, new, _, _ in cols}); acc['physical_performance_score'] = acc['physical_performance_score'].round(2)
for c in ['eGFR_ckdepi2009', 'eGFR_ckdepi2021']: acc[c] = acc[c].round(0)
acc.to_csv(f'{D}/tables/donor_clinical_controlled_access.csv', index=False)
pd.DataFrame([{'variable': new, 'unit': u, 'note': n, 'n_available': int(M[old].notna().sum())} for old, new, u, n in cols]).to_csv(f'{D}/tables/donor_clinical_controlled_access_dictionary.csv', index=False)
for fn in glob.glob(f'{FIG}/SuppFig1[234]_*'): shutil.copy(fn, f'{D}/figures/')
print(T16.to_string(index=False)); print(pub.to_string(index=False)); print(sorted(os.listdir(f'{D}/tables')), len(os.listdir(f'{D}/figures')))
bad = [c for c in list(pub.columns) + list(acc.columns) if any(k in c.lower() for k in ['proband', 'sample_id', 'date', 'birth', 'pseudo'])]; assert not bad, bad
