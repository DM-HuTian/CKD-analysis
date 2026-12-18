# Table 1 and Supplementary Table 15 (NEJM style), 17 December 2026
# Code cells exactly as they were run in the analysis session (cells 213-267 of the session notebook), in order.
# Not a standalone script: paths point to the cloud workspace where it ran; inputs were
#   processed/clinical/Baseline_characteristics_complete_2026-12-07.xlsx and
#   processed/clinical/donor_clinical_controlled_access.csv (donor labels only).
# Word files were written with make_table_docx.js from Table1_main.json and SuppTable15_full.json.
# Statistics: exact Mann-Whitney (enumerating all group assignments), Fisher / Freeman-Halton by enumeration,
# quantiles R type 6, round half up; standardized differences after Austin (2009), Mahalanobis form
# (Yang & Dalton) for variables with more than two categories.


# ---- Inspect the per-participant baseline workbook (labels only)
# [cell 213]
import pandas as pd
f = "/mnt/user-data/outputs/baseline_raw_r1/Baseline_characteristics_complete_2026-12-07.xlsx"
x = pd.ExcelFile(f); print(x.sheet_names)
d = pd.read_excel(f, sheet_name="Data", header=None, nrows=4)
print(d.iloc[:4, :6].to_string())
v = pd.read_excel(f, sheet_name="Variables")
print(v.shape); print(v.columns.tolist())
print(v.iloc[:, :3].to_string(max_colwidth=60))

# ---- Inspect Table 1 source files (structure only)
# [cell 215]
import pandas as pd, numpy as np, re
wb = "/mnt/user-data/outputs/baseline_raw_r1/Baseline_characteristics_complete_2026-12-07.xlsx"
x = pd.ExcelFile(wb); print(x.sheet_names)
raw = pd.read_excel(wb, sheet_name="Data", header=None)
print(raw.shape)
for i in range(5): print(i, list(raw.iloc[i,:8]))
var = pd.read_excel(wb, sheet_name="Variables")
print(var.shape, list(var.columns))
dc = pd.read_csv("/mnt/user-data/outputs/Clinical_dict_2026-11-19_r2/tables/donor_clinical_controlled_access.csv")
print(dc.shape); print(list(dc.columns))
t7 = pd.read_csv("/mnt/user-data/outputs/table1_nejm_r7/Table1_baseline_NEJM_style_2026-12-07.csv")
print(t7.shape)

# ---- List workbook variables and the 12-07 table rows
# [cell 217]
d = raw.iloc[3:].copy(); d.columns = raw.iloc[2]; d = d.reset_index(drop=True)
print(list(d.columns))
print(d['donor'].tolist(), d['group'].tolist())
pd.set_option('display.width',250, 'display.max_colwidth',60, 'display.max_rows',200)
print(t7[['kind','label','level','high','low','P_value','test']].to_string())

# ---- Show the first half of the 12-07 table and footnotes
# [cell 219]
print(t7.loc[:51,['kind','label','level','high','low','P_shown','test']].to_string())
print(t7['footnote'].dropna().unique()[:20])

# ---- Merge workbook with clinical file and check agreement
# [cell 221]
d = d.apply(lambda s: pd.to_numeric(s, errors='ignore') if s.name not in ('donor','group','sex','smoking_status','albuminuria_category','kdigo_gfr_category') else s)
m = d.merge(dc, on='donor', how='left', suffixes=('','_dc'))
pairs = [('age_years','age_years_dc'),('bmi','bmi_dc'),('creatinine_umol_l','creatinine'),('egfr_ckdepi2009','eGFR_ckdepi2009'),
         ('leukocytes_1e9_l','leukocytes'),('lymphocytes_1e9_l','lymphocytes'),('haemoglobin_g_dl','haemoglobin'),('mgfr_indexed_manuscript','mGFR'),
         ('mmse_total','mmse'),('gds15_total','gds15'),('sbp_mean','systolic_bp'),('uacr_mg_g','uacr'),('hba1c_pct','hba1c'),('ldl_cholesterol_mmol_l','ldl_cholesterol'),
         ('gait_usual_m_s','gait_speed'),('chair_rise_5x_s','chair_rise_5x'),('tug_best_s','timed_up_and_go'),('grip_max_kg','grip_strength')]
for a,b in pairs:
    x1 = pd.to_numeric(m[a], errors='coerce'); x2 = pd.to_numeric(m[b], errors='coerce')
    same = np.isclose(x1, x2, atol=0.051, equal_nan=True)
    print(f"{a:28s} vs {b:20s} all_equal={same.all()}  n_missing wb={x1.isna().sum()} dc={x2.isna().sum()}", "" if same.all() else f"differ: {m.loc[~same,'donor'].tolist()}")
print(m[['donor','sex','sex_dc','group','group_dc']].assign(eq=lambda t:(t.sex==t.sex_dc)).eq.all())
for c in ['neutrophils','monocytes','eGFR_ckdepi2021','platelets']:
    print(c, 'missing in', m.loc[m[c].isna(),'donor'].tolist())
print('lab-missing donor (wb leukocytes):', m.loc[m['leukocytes_1e9_l'].isna(),'donor'].tolist())

# ---- Merge workbook with clinical file and check agreement
# [cell 223]
txt = {'donor','group','sex','smoking_status','albuminuria_category','kdigo_gfr_category'}
for c in d.columns:
    if c not in txt:
        conv = pd.to_numeric(d[c], errors='coerce')
        nonnum = d[c].notna() & conv.isna()
        if nonnum.any(): print('non-numeric values kept as text in', c, sorted(set(d.loc[nonnum,c].astype(str)))[:5])
        else: d[c] = conv
m = d.merge(dc, on='donor', how='left', suffixes=('','_dc'))
pairs = [('age_years','age_years_dc'),('bmi','bmi_dc'),('creatinine_umol_l','creatinine'),('egfr_ckdepi2009','eGFR_ckdepi2009'),
         ('leukocytes_1e9_l','leukocytes'),('lymphocytes_1e9_l','lymphocytes'),('haemoglobin_g_dl','haemoglobin'),('mgfr_indexed_manuscript','mGFR'),
         ('mmse_total','mmse'),('gds15_total','gds15'),('sbp_mean','systolic_bp'),('uacr_mg_g','uacr'),('hba1c_pct','hba1c'),('ldl_cholesterol_mmol_l','ldl_cholesterol'),
         ('gait_usual_m_s','gait_speed'),('chair_rise_5x_s','chair_rise_5x'),('tug_best_s','timed_up_and_go'),('grip_max_kg','grip_strength')]
for a,b in pairs:
    x1 = pd.to_numeric(m[a], errors='coerce'); x2 = pd.to_numeric(m[b], errors='coerce')
    same = np.isclose(x1, x2, atol=0.051, equal_nan=True)
    print(f"{a:28s} vs {b:20s} all_equal={same.all()}  missing wb={x1.isna().sum()} dc={x2.isna().sum()}", "" if same.all() else f"differ: {m.loc[~same,'donor'].tolist()}")
print('sex equal:', (m.sex==m.sex_dc).all())
for c in ['neutrophils','monocytes','eGFR_ckdepi2021','platelets']:
    print(c, 'missing in', m.loc[m[c].isna(),'donor'].tolist())
print('lab-missing donor (wb leukocytes):', m.loc[m['leukocytes_1e9_l'].isna(),'donor'].tolist())

# ---- Recompute CKD-EPI eGFR and check derived variables
# [cell 225]
scr = m['creatinine_umol_l']/88.4; fem = m['sex'].eq('F'); age = m['age_years']
k = np.where(fem,0.7,0.9)
e21 = 142*np.minimum(scr/k,1)**np.where(fem,-0.241,-0.302)*np.maximum(scr/k,1)**-1.200*0.9938**age*np.where(fem,1.012,1)
e09 = 141*np.minimum(scr/k,1)**np.where(fem,-0.329,-0.411)*np.maximum(scr/k,1)**-1.209*0.993**age*np.where(fem,1.018,1)
print('2021 max abs diff vs file:', np.nanmax(np.abs(e21-m['eGFR_ckdepi2021'])).round(2))
print('2009 max abs diff vs file:', np.nanmax(np.abs(e09-m['egfr_ckdepi2009'])).round(2))
# glucose-lowering drugs, BMI>=30
print(m[['insulin','oral_glucose_lowering_drugs','type2_diabetes','hba1c_ge_6.5','diabetes']].notna().sum().to_dict())
print(pd.crosstab(m['group'], (m['insulin'].eq(1)|m['oral_glucose_lowering_drugs'].eq(1))))
print('smoking levels', m['smoking_status'].value_counts().to_dict())
print('kdigo', m['kdigo_gfr_category'].value_counts().to_dict(), 'alb', m['albuminuria_category'].value_counts(dropna=False).to_dict())

# ---- Define exact tests, HL and Newcombe intervals, formatters
# [cell 227]
from itertools import combinations
from math import comb
from scipy.stats import rankdata, norm

m['female'] = m['sex'].eq('F').astype(int)
m['bmi_ge30'] = (m['bmi'] >= 30).astype(int)
m['glucose_lowering_any'] = (m['insulin'].eq(1) | m['oral_glucose_lowering_drugs'].eq(1)).astype(int)
m['egfr2021'] = m['eGFR_ckdepi2021']; m['neut'] = m['neutrophils']; m['mono'] = m['monocytes']
HI = m['group'].eq('High mGFR').values

def q6(x): return np.quantile(x, [.5,.25,.75], method='weibull')

def exact_mw(xh, xl):
    v = np.r_[xh, xl]; n1 = len(xh); N = len(v); r = rankdata(v)
    E = n1*(N+1)/2; obs = abs(r[:n1].sum()-E)
    W = np.array([r[list(c)].sum() for c in combinations(range(N), n1)])
    return np.mean(np.abs(W-E) >= obs - 1e-9)

def freeman_halton(codes_h, codes_l):
    v = np.r_[codes_h, codes_l]; n1 = len(codes_h); N = len(v)
    cats = np.unique(v); tot = {c:(v==c).sum() for c in cats}
    def prob(sel):
        a = [(sel==c).sum() for c in cats]
        return np.prod([comb(tot[c], ai) for c,ai in zip(cats,a)])/comb(N,n1)
    p_obs = prob(np.asarray(codes_h))
    ps = np.array([prob(v[list(c)]) for c in combinations(range(N), n1)])
    return np.mean(ps <= p_obs*(1+1e-7))

def hl_ci(xh, xl, conf=0.95):
    D = np.sort((np.asarray(xl)[:,None]-np.asarray(xh)[None,:]).ravel()); n1,n2=len(xh),len(xl); M=n1*n2
    # null distribution of U (no ties) by enumeration of ranks
    N=n1+n2; U = np.array([sum(c)-n1*(n1-1)/2 for c in combinations(range(N), n1)])
    cdf = lambda k: np.mean(U <= k)
    k = 0
    while cdf(k) <= (1-conf)/2: k += 1   # k = smallest with P(U<=k) > alpha/2 -> use D[k-1+1]? set below
    # largest k0 with P(U<=k0-1) <= alpha/2 is k0=k
    if k == 0: return np.median(D), np.nan, np.nan, np.nan
    lo, hi = D[k-1+0], D[M-k]  # 0-based: D_(k) and D_(M-k+1)
    ach = 1-2*cdf(k-1)
    return np.median(D), lo, hi, ach

def wilson(x, n, z=norm.ppf(.975)):
    p=x/n; den=1+z*z/n; c=(p+z*z/(2*n))/den; h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den; return c-h, c+h
def newcombe(xh, nh, xl, nl):
    p1,p2=xh/nh, xl/nl; l1,u1=wilson(xh,nh); l2,u2=wilson(xl,nl); d=p2-p1
    return 100*d, 100*(d-np.sqrt((p2-l2)**2+(u1-p1)**2)), 100*(d+np.sqrt((u2-p2)**2+(p1-l1)**2))

MINUS='\u2212'
def fnum(v, dec): 
    s = f"{v:.{dec}f}"; 
    if s.startswith('-') and float(s)!=0: s = MINUS+s[1:]
    elif s.startswith('-'): s = s[1:]
    return s
def fmed(x, dec):
    md,a,b = q6(x)
    sep = ' to ' if (a<0 or b<0) else '\u2013'
    return f"{fnum(md,dec)} ({fnum(a,dec)}{sep}{fnum(b,dec)})"
def fcount(k, n, frac=False):
    if frac: return f"{k}/{n} ({100*k/n:.1f})"
    return "0" if k==0 else f"{k} ({100*k/n:.1f})"
def fp(p):
    if p is None or np.isnan(p): return ""
    if p < 0.001: return "<0.001"
    if p < 0.01: return f"{p:.3f}"
    if 0.045 <= p < 0.055: return f"{p:.3f}"
    return f"{p:.2f}"
def fdiff(est, lo, hi, dec):
    if np.isnan(lo): return f"{fnum(est,dec)}"
    return f"{fnum(est,dec)} ({fnum(lo,dec)} to {fnum(hi,dec)})"
print(fp(0.0539), fp(0.0045), fp(0.79), fp(1.0), fp(0.0004))
# check HL CI on a known case against 12-07 (age)
xh = m.loc[HI,'age_years'].values; xl = m.loc[~HI,'age_years'].values
print(hl_ci(xh, xl), exact_mw(xh,xl))

# ---- Define the full table specification
# [cell 229]
m = m.copy()
S=lambda label, fn=None: dict(kind='section', label=label, fn=fn)
C=lambda key, var, label, dec=1, fn=None, noP=False, sub=None, indent=0: dict(kind='cont', key=key, var=var, label=label, dec=dec, fn=fn, noP=noP, sub=sub, indent=indent)
B=lambda key, var, label, fn=None, noP=False, indent=0: dict(kind='bin', key=key, var=var, label=label, fn=fn, noP=noP, indent=indent)
K=lambda key, var, label, levels, fn=None, noP=False, frac=False: dict(kind='cat', key=key, var=var, label=label, levels=levels, fn=fn, noP=noP, frac=frac)
H=lambda key, label, fn=None: dict(kind='header', key=key, label=label, fn=fn)
G = 'ml/min/1.73 m\u00b2'
full = [
 S('Demographic characteristic'),
 C('age','age_years','Median age (IQR) \u2014 yr'),
 B('age80','age_80_or_older','Age \u226580 yr \u2014 no. (%)'),
 B('female','female','Female sex \u2014 no. (%)'),
 C('weight','weight_kg','Median body weight (IQR) \u2014 kg'),
 C('bmi','bmi','Median body-mass index (IQR)', fn='bmi'),
 B('bmi30','bmi_ge30','Body-mass index \u226530 \u2014 no. (%)', fn='bmi'),
 K('smoking','smoking_status','Smoking status \u2014 no. (%)', [('never','Never'),('former','Former'),('current','Current')], fn='self'),
 B('alcohol','alcohol_4_per_week_x' if 'alcohol_4_per_week_x' in m else 'alcohol_4_per_week','Alcohol consumption \u22654 times per week \u2014 no. (%)', fn='self'),
 B('alone','living_alone','Living alone \u2014 no. (%)', fn='self'),
 S('Kidney function'),
 C('mgfr','mgfr_indexed_manuscript',f'Median measured GFR (IQR) \u2014 {G}', fn='mgfr', noP=True),
 K('kdigo','kdigo_gfr_category','KDIGO GFR category \u2014 no. (%)', [('G1',f'G1, \u226590 {G}'),('G2',f'G2, 60\u201389 {G}'),('G3a',f'G3a, 45\u201359 {G}'),('G3b',f'G3b, 30\u201344 {G}'),('G4',f'G4, 15\u201329 {G}'),('G5',f'G5, <15 {G}')], fn='kdigo', noP=True),
 C('creat','creatinine_umol_l','Median serum creatinine level (IQR) \u2014 \u00b5mol/liter', fn='lab'),
 C('egfr21','egfr2021',f'Median eGFR, 2021 CKD-EPI equation (IQR) \u2014 {G}', fn='lab'),
 C('egfr09','egfr_ckdepi2009',f'Median eGFR, 2009 CKD-EPI equation (IQR) \u2014 {G}', fn='lab'),
 C('urea','urea_mmol_l','Median serum urea level (IQR) \u2014 mmol/liter', fn='lab'),
 C('uric','uric_acid_umol_l','Median serum uric acid level (IQR) \u2014 \u00b5mol/liter', fn='lab'),
 C('uacr','uacr_mg_g','Median urinary albumin-to-creatinine ratio (IQR) \u2014 mg/g', fn='lab'),
 K('alb','albuminuria_category','KDIGO albuminuria category \u2014 no./total no. (%)', [('A1','A1, <30 mg/g'),('A2','A2, 30\u2013300 mg/g'),('A3','A3, >300 mg/g')], fn='kdigo', frac=True),
 S('Vital sign'),
 C('sbp','sbp_mean','Median systolic blood pressure (IQR) \u2014 mm Hg', fn='bp'),
 C('dbp','dbp_mean','Median diastolic blood pressure (IQR) \u2014 mm Hg', fn='bp'),
 C('hr','hr_mean','Median heart rate (IQR) \u2014 beats/min', fn='bp'),
 C('pwv','pwv_m_s','Median pulse-wave velocity (IQR) \u2014 m/sec', fn='bp'),
 S('Medical history', fn='self'),
 B('htn','hypertension','Hypertension \u2014 no. (%)'),
 B('t2d','type2_diabetes','Type 2 diabetes \u2014 no. (%)'),
 B('dyslip','dyslipidaemia','Dyslipidemia \u2014 no. (%)'),
 B('cvd','cardiovascular_disease','Cardiovascular disease \u2014 no. (%)'),
 B('mi','myocardial_infarction','Myocardial infarction', noP=True, indent=1),
 B('hf','heart_failure','Heart failure', noP=True, indent=1),
 B('stroke','stroke','Stroke', noP=True, indent=1),
 B('pad','peripheral_arterial_disease','Peripheral arterial disease', noP=True, indent=1),
 B('cabg','coronary_bypass_surgery','Coronary-artery bypass grafting', noP=True, indent=1),
 B('af','atrial_fibrillation','Atrial fibrillation \u2014 no. (%)'),
 B('cath','cardiac_catheterisation','Previous cardiac catheterization \u2014 no. (%)'),
 B('kd','known_kidney_disease','Known kidney disease \u2014 no. (%)'),
 B('lung','chronic_lung_disease','Chronic lung disease \u2014 no. (%)'),
 B('cancer','cancer','Cancer \u2014 no. (%)'),
 B('ra','rheumatoid_arthritis','Rheumatoid arthritis \u2014 no. (%)'),
 B('gout','gout_or_hyperuricaemia','Gout or hyperuricemia \u2014 no. (%)'),
 S('Charlson Comorbidity Index', fn='cci'),
 C('cci','cci_score','Median score (IQR)'),
 C('cciage','cci_age_adjusted','Median age-adjusted score (IQR)'),
 H('ccih','Scored conditions \u2014 no. (%)'),
 B('c_mi','cci_myocardial_infarction','Myocardial infarction (1 point)', noP=True, indent=1),
 B('c_hf','cci_heart_failure','Congestive heart failure (1 point)', noP=True, indent=1),
 B('c_pv','cci_peripheral_vascular','Peripheral vascular disease (1 point)', noP=True, indent=1),
 B('c_cv','cci_cerebrovascular','Cerebrovascular disease (1 point)', noP=True, indent=1),
 B('c_cp','cci_chronic_pulmonary','Chronic pulmonary disease (1 point)', noP=True, indent=1),
 B('c_ct','cci_connective_tissue','Connective-tissue disease (1 point)', noP=True, indent=1),
 B('c_du','cci_diabetes_uncomplicated','Diabetes without end-organ damage (1 point)', noP=True, indent=1),
 B('c_de','cci_diabetes_end_organ','Diabetes with end-organ damage (2 points)', noP=True, indent=1),
 B('c_rn','cci_renal','Moderate or severe renal disease (2 points)', noP=True, indent=1),
 S('Medication', fn='self'),
 B('aht','antihypertensive_drugs','Antihypertensive drugs \u2014 no. (%)'),
 B('glu','glucose_lowering_any','Any glucose-lowering drug \u2014 no. (%)'),
 B('ins','insulin','Insulin', indent=1),
 B('oral','oral_glucose_lowering_drugs','Oral glucose-lowering drugs', indent=1),
 B('poly','four_or_more_drugs','\u22654 drugs \u2014 no. (%)'),
 S('Biochemical feature', fn='lab'),
 C('hb','haemoglobin_g_dl','Median hemoglobin level (IQR) \u2014 g/dl'),
 C('leuk','leukocytes_1e9_l','Median leukocyte count (IQR) \u2014 \u00d710\u2079/liter'),
 C('neut','neut','Median neutrophil count (IQR) \u2014 \u00d710\u2079/liter', dec=2),
 C('lymph','lymphocytes_1e9_l','Median lymphocyte count (IQR) \u2014 \u00d710\u2079/liter'),
 C('mono','mono','Median monocyte count (IQR) \u2014 \u00d710\u2079/liter', dec=2),
 C('k','potassium_mmol_l','Median potassium level (IQR) \u2014 mmol/liter'),
 C('hba1c','hba1c_pct','Median glycated hemoglobin level (IQR) \u2014 %'),
 C('tc','total_cholesterol_mmol_l','Median total cholesterol level (IQR) \u2014 mmol/liter'),
 C('ldl','ldl_cholesterol_mmol_l','Median LDL cholesterol level (IQR) \u2014 mmol/liter'),
 C('hdl','hdl_cholesterol_mmol_l','Median HDL cholesterol level (IQR) \u2014 mmol/liter'),
 C('tg','triglycerides_mmol_l','Median triglyceride level (IQR) \u2014 mmol/liter'),
 S('Physical function', fn='phys'),
 C('gait','gait_usual_m_s','Median usual gait speed (IQR) \u2014 m/sec', dec=2),
 C('tug','tug_best_s','Median Timed Up and Go time (IQR) \u2014 sec'),
 C('chair','chair_rise_5x_s','Median time for five chair rises (IQR) \u2014 sec'),
 H('griph','Median grip strength (IQR) \u2014 kg'),
 C('gripw','grip_women_kg','Women', indent=1),
 C('gripm','grip_men_kg','Men', indent=1),
 C('jump','jump_height_max_cm','Median jump height (IQR) \u2014 cm'),
 C('tin','tinetti_total','Median Tinetti score (IQR)'),
 B('aid','walking_aid','Use of a walking aid \u2014 no. (%)'),
 B('ltc','long_term_care_grade','Long-term care grade \u2014 no. (%)'),
 S('Body composition and bone density', fn='dxa'),
 C('fat','dxa_fat_pct','Median body fat (IQR) \u2014 %'),
 C('lean','dxa_lean_kg','Median lean mass (IQR) \u2014 kg'),
 C('hipt','dxa_hip_t_lower','Median hip T-score (IQR)'),
 S('Cognition and mood', fn='cog'),
 C('mmse','mmse_total','Median Mini\u2013Mental State Examination score (IQR)'),
 C('gds','gds15_total','Median Geriatric Depression Scale score (IQR)'),
]
for r in full:
    if 'var' in r and r['var'] not in m.columns: print('MISSING VAR', r['var'])
print(m['long_term_care_grade'].unique(), m['walking_aid'].unique())
print(len(full))

# ---- Compute every row of the full baseline table
# [cell 231]
for r in full:
    if r.get('key') in ('ins','oral'): r['noP']=True
def compute(r):
    out=[]
    if r['kind'] in ('section','header'):
        return [dict(key=r.get('key'), kind=r['kind'], label=r['label'], indent=0, fn=r.get('fn'))]
    v = m[r['var']]
    if r['kind']=='cont':
        x = pd.to_numeric(v, errors='coerce'); ok = x.notna().values
        xa, xh, xl = x[ok].values, x[HI&ok].values, x[~HI&ok].values
        p = np.nan if r['noP'] else exact_mw(xh, xl)
        est, lo, hi, ach = hl_ci(xh, xl)
        out.append(dict(key=r['key'], kind='cont', label=r['label'], indent=r['indent'], fn=r['fn'],
            all=fmed(xa,r['dec']), high=fmed(xh,r['dec']), low=fmed(xl,r['dec']), diff=fdiff(est,lo,hi,r['dec']),
            P=p, P_shown=fp(p), n_all=len(xa), n_high=len(xh), n_low=len(xl), test='' if r['noP'] else 'Mann-Whitney (exact)',
            diff_est=est, diff_lo=lo, diff_hi=hi, achieved_conf=ach))
    elif r['kind']=='bin':
        x = pd.to_numeric(v, errors='coerce'); ok = x.notna().values
        kh, nh = int(x[HI&ok].sum()), int((HI&ok).sum()); kl, nl = int(x[~HI&ok].sum()), int((~HI&ok).sum())
        p = np.nan if r['noP'] else freeman_halton(x[HI&ok].values.astype(int), x[~HI&ok].values.astype(int))
        d_, lo, hi = newcombe(kh,nh,kl,nl)
        out.append(dict(key=r['key'], kind='bin', label=r['label'], indent=r['indent'], fn=r['fn'],
            all=fcount(kh+kl,nh+nl), high=fcount(kh,nh), low=fcount(kl,nl), diff=fdiff(d_,lo,hi,1),
            P=p, P_shown=fp(p), n_all=nh+nl, n_high=nh, n_low=nl, test='' if r['noP'] else "Fisher's exact", diff_est=d_, diff_lo=lo, diff_hi=hi))
    elif r['kind']=='cat':
        ok = v.notna().values; codes = v[ok]; h = v[HI&ok].values; l = v[~HI&ok].values
        p = np.nan if r['noP'] else freeman_halton(h, l)
        out.append(dict(key=r['key'], kind='cat', label=r['label'], indent=0, fn=r['fn'], P=p, P_shown=fp(p),
                        n_all=len(codes), n_high=len(h), n_low=len(l), test='' if r['noP'] else "Fisher's exact (Freeman-Halton)"))
        for code, lab in r['levels']:
            kh, kl = int((h==code).sum()), int((l==code).sum())
            d_, lo, hi = newcombe(kh,len(h),kl,len(l))
            out.append(dict(key=f"{r['key']}:{code}", kind='level', label=lab, indent=1,
                all=fcount(kh+kl,len(codes),r['frac']), high=fcount(kh,len(h),r['frac']), low=fcount(kl,len(l),r['frac']),
                diff=fdiff(d_,lo,hi,1), diff_est=d_, diff_lo=lo, diff_hi=hi, n_all=len(codes), n_high=len(h), n_low=len(l)))
    return out
rows = pd.DataFrame([o for r in full for o in compute(r)])
print(rows.shape)
print(rows[['label','all','high','low','diff','P_shown']].to_string(max_colwidth=48))

# ---- Round half up and compare every overlapping row with the 12-07 table
# [cell 233]
from decimal import Decimal, ROUND_HALF_UP
def fnum(v, dec):
    q = Decimal(1).scaleb(-dec)
    dv = Decimal(repr(round(float(v), 10))).quantize(q, rounding=ROUND_HALF_UP)
    s = format(dv, 'f')
    if s.startswith('-'):
        s = s[1:] if Decimal(s) == 0 else MINUS + s[1:]
    return s
def fcount(k, n, frac=False):
    pct = fnum(100*k/n, 1)
    if frac: return f"{k}/{n} ({pct})"
    return "0" if k==0 else f"{k} ({pct})"
rows = pd.DataFrame([o for r in full for o in compute(r)])
# compare with 12-07 table by label
t7c = t7.copy(); t7c['label2'] = t7c['label'].replace({f'Median estimated GFR (IQR) \u2014 {G}': f'Median eGFR, 2009 CKD-EPI equation (IQR) \u2014 {G}'})
mine = rows.copy()
seen = {}
def keyed(df, col):
    out=[]; cnt={}
    for lab in df[col]:
        cnt[lab]=cnt.get(lab,0)+1; out.append(f"{lab}#{cnt[lab]}")
    return out
t7c['k'] = keyed(t7c,'label2'); mine['k'] = keyed(mine,'label')
j = t7c.merge(mine, on='k', how='left', suffixes=('_7','_new'))
print('12-07 rows not matched:', j.loc[j['kind_new'].isna(),'label_7'].tolist())
def norm(s): return '' if pd.isna(s) else str(s)
bad=[]
for _,r in j.iterrows():
    if pd.isna(r['kind_new']): continue
    for a,b in [('high_7','high_new'),('low_7','low_new'),('difference_low_minus_high_95CI','diff')]:
        if norm(r[a]) != norm(r[b]): bad.append((r['label_7'][:45], a, norm(r[a]), norm(r[b])))
    p7 = '' if pd.isna(r['P_unrounded']) else fp(r['P_unrounded'])
    pn = norm(r['P_shown_new'])
    if p7 != pn and not (r['label_7'] in ('Insulin \u2014 no. (%)','Oral glucose-lowering drugs \u2014 no. (%)')): bad.append((r['label_7'][:45],'P',p7,pn))
    if not pd.isna(r['P_unrounded']) and not pd.isna(r['P_new']) and abs(r['P_unrounded']-r['P_new'])>1e-9: bad.append((r['label_7'][:45],'Praw',r['P_unrounded'],r['P_new']))
print(len(bad)); [print(b) for b in bad]

# ---- Compare overlapping rows with the 12-07 table
# [cell 235]
print([c for c in j.columns if c.startswith('P')])
bad=[]
for _,r in j.iterrows():
    if pd.isna(r['kind_new']): continue
    for a,b in [('high_7','high_new'),('low_7','low_new'),('difference_low_minus_high_95CI','diff')]:
        if norm(r[a]) != norm(r[b]): bad.append((r['label_7'][:45], a, norm(r[a]), norm(r[b])))
    p7 = '' if pd.isna(r['P_unrounded']) else fp(r['P_unrounded'])
    if p7 != norm(r['P_shown_new']): bad.append((r['label_7'][:45],'P',p7,norm(r['P_shown_new'])))
    if not pd.isna(r['P_unrounded']) and abs(r['P_unrounded']-r['P'])>1e-9: bad.append((r['label_7'][:45],'Praw',r['P_unrounded'],r['P']))
print(len(bad)); [print(b) for b in bad]
# the two unmatched 12-07 rows vs new indented rows
print(t7.loc[t7.label.str.startswith(('Insulin','Oral glucose')), ['label','high','low','difference_low_minus_high_95CI']].to_string())
print(rows.loc[rows.key.isin(['ins','oral']), ['label','high','low','diff']].to_string())

# ---- Independently re-check quantiles, exact P values and counts
# [cell 237]
from scipy.stats import permutation_test, fisher_exact
def type6(x, p):
    x = np.sort(np.asarray(x, float)); n=len(x); h=(n+1)*p; f=int(np.floor(h))
    if f < 1: return x[0]
    if f >= n: return x[-1]
    return x[f-1] + (h-f)*(x[f]-x[f-1])
spec = {r['key']: r for r in full if 'key' in r}
issues = 0
for _, row in rows.iterrows():
    r = spec.get(row['key'])
    if r is None or row['kind'] not in ('cont','bin'): continue
    x = pd.to_numeric(m[r['var']], errors='coerce'); ok = x.notna().values
    xa, xh, xl = x[ok].values, x[HI&ok].values, x[~HI&ok].values
    if row['kind']=='cont':
        for col, arr in [('all',xa),('high',xh),('low',xl)]:
            md,a,b = type6(arr,.5), type6(arr,.25), type6(arr,.75)
            sep = ' to ' if (a<0 or b<0) else '\u2013'
            exp = f"{fnum(md,r['dec'])} ({fnum(a,r['dec'])}{sep}{fnum(b,r['dec'])})"
            if exp != row[col]: issues += 1; print('quantile mismatch', row['label'], col, exp, row[col])
        if not r['noP']:
            pv = permutation_test((xh, xl), lambda u, v: np.sum(rankdata(np.r_[u, v])[:len(u)]), permutation_type='independent',
                                  n_resamples=np.inf, alternative='two-sided').pvalue
            if abs(pv-row['P'])>1e-9: issues += 1; print('P mismatch', row['label'], pv, row['P'])
    else:
        t = [[int(xh.sum()), len(xh)-int(xh.sum())],[int(xl.sum()), len(xl)-int(xl.sum())]]
        if not r['noP']:
            pv = fisher_exact(t).pvalue
            if abs(pv-row['P'])>1e-9: issues += 1; print('Fisher mismatch', row['label'], pv, row['P'])
        exp = fcount(int(xa.sum()), len(xa))
        if exp != row['all']: issues += 1; print('count mismatch', row['label'], exp, row['all'])
print('issues:', issues)
print(rows.loc[rows.key.isin(['bmi30','egfr21','egfr09','neut','mono','glu']), ['label','all','high','low','diff','P_shown','n_high','n_low']].to_string())

# ---- List rows with missing data for the footnotes
# [cell 239]
spec['neut']['dec'] = 1
rows = pd.DataFrame([o for r in full for o in compute(r)])
inc = rows[(rows.kind.isin(['cont','bin','cat'])) & ((rows.n_high<6)|(rows.n_low<6))]
print(inc[['key','label','n_high','n_low']].to_string())
miss_low5 = {c: m.loc[m[c].isna(),'donor'].tolist() for c in ['uacr_mg_g','gait_usual_m_s','pwv_m_s','jump_height_max_cm','dxa_hip_t_lower','potassium_mmol_l']}
print({k: [('L' if d.startswith('LOW') else 'H') for d in v] for k,v in miss_low5.items()})
print('hours since meal range:', m['hours_since_meal'].min(), m['hours_since_meal'].max())
print(rows.loc[rows.key=='neut',['all','high','low','diff','P_shown']].to_string())

# ---- Write the footnote texts for both tables
# [cell 241]
import json, os, string
nlab = lambda k: rows.loc[rows.key==k]
FN = {
 'gen_main': ("Participants came from the two ends of the measured GFR distribution (high-mGFR group, \u226560 ml/min/1.73 m\u00b2; low-mGFR group, <40 ml/min/1.73 m\u00b2). "
   "Data were available for all participants unless otherwise noted. Percentages may not total 100 because of rounding. Medians and interquartile ranges (IQRs) were calculated with the weighted-average method. "
   "P values are two-sided and were calculated with Fisher\u2019s exact test for categorical variables (Freeman\u2013Halton extension for variables with more than two categories) and with the exact Mann\u2013Whitney U test for continuous variables; "
   "they are descriptive and were not adjusted for multiple comparisons. P values are not shown for measured GFR and the KDIGO GFR category, which define the groups. "
   "Race or ethnic group, the coded medication list (e.g., renin\u2013angiotensin system inhibitors, diuretics, and statins), and levels of cystatin C, C-reactive protein, serum albumin, and natriuretic peptides were not part of the data available for this analysis. "
   "Further characteristics, with between-group differences and 95% confidence intervals, are shown in Supplementary Table 15. "
   "CKD-EPI denotes Chronic Kidney Disease Epidemiology Collaboration, eGFR estimated GFR, GFR glomerular filtration rate, KDIGO Kidney Disease: Improving Global Outcomes, LDL low-density lipoprotein, and mGFR measured GFR."),
 'gen_supp': ("This table extends Table 1. Participants came from the two ends of the measured GFR distribution (high-mGFR group, \u226560 ml/min/1.73 m\u00b2; low-mGFR group, <40 ml/min/1.73 m\u00b2). "
   "Data were available for all participants unless otherwise noted. Percentages may not total 100 because of rounding. Medians and interquartile ranges (IQRs) were calculated with the weighted-average method. "
   "P values are two-sided and were calculated with Fisher\u2019s exact test for categorical variables (Freeman\u2013Halton extension for variables with more than two categories) and with the exact Mann\u2013Whitney U test for continuous variables; "
   "they are descriptive and were not adjusted for multiple comparisons. P values are not shown for measured GFR and the KDIGO GFR category, which define the groups, for the individual conditions listed under cardiovascular disease and under the Charlson Comorbidity Index, "
   "or for insulin and oral glucose-lowering drugs listed under any glucose-lowering drug. "
   "CKD-EPI denotes Chronic Kidney Disease Epidemiology Collaboration, eGFR estimated GFR, GFR glomerular filtration rate, HDL high-density lipoprotein, KDIGO Kidney Disease: Improving Global Outcomes, LDL low-density lipoprotein, and mGFR measured GFR."),
 'diff': ("Differences are the low-mGFR group minus the high-mGFR group, in the units of each row (percentage points for counts). For continuous variables, the Hodges\u2013Lehmann estimate (the median of all pairwise differences between participants of the two groups, "
   "which can differ from the difference between the group medians) is shown with an exact confidence interval from the Mann\u2013Whitney distribution (achieved confidence {lo} to {hi}%); for grip strength, with 2 to 4 participants per sex and group, no 95% confidence interval can be computed. "
   "For categorical variables, the difference in proportions is shown with a Newcombe hybrid score interval. The groups were selected on measured GFR and were not randomized; differences in measures of kidney function reflect the design."),
 'bmi': "The body-mass index is the weight in kilograms divided by the square of the height in meters; weight and height were measured.",
 'self_main': ("Reported by the participants in the study interview. Smoking status refers to cigarettes. Medical history comprises conditions ever diagnosed by a physician; cardiovascular disease denotes myocardial infarction, heart failure, stroke, peripheral arterial disease, or coronary-artery bypass grafting. "
   "Antihypertensive drugs denote a prescription in the previous 12 months, glucose-lowering drugs the current treatment of diabetes with insulin or oral drugs, and \u22654 drugs the number of different drugs taken at the time of the interview."),
 'self_supp': ("Reported by the participants in the study interview. Smoking status refers to cigarettes. Medical history comprises conditions ever diagnosed by a physician and procedures ever performed; cardiovascular disease denotes any of the five conditions listed below it. "
   "Antihypertensive drugs denote a prescription in the previous 12 months, insulin and oral glucose-lowering drugs the current treatment of diabetes, and \u22654 drugs the number of different drugs taken at the time of the interview."),
 'mgfr': "GFR was measured by plasma clearance of iohexol and indexed to a body-surface area of 1.73 m\u00b2.",
 'kdigo': "KDIGO GFR categories were applied to measured GFR, and KDIGO albuminuria categories to the urinary albumin-to-creatinine ratio.",
 'lab': ("Laboratory results were not available for one participant in the low-mGFR group; data were available for 6 participants (100%) in the high-mGFR group and 5 (83.3%) in the low-mGFR group. "
   "Estimated GFR was calculated with the 2021 (race-free) and 2009 CKD-EPI creatinine equations. Neutrophil, lymphocyte, and monocyte counts are from the differential blood count. "
   "Blood was drawn 1.8 to 4.2 hours after the last meal, so lipid values are nonfasting."),
 'bp_main': "Blood pressure and heart rate are the means of three consecutive seated readings.",
 'bp_supp': ("Blood pressure and heart rate are the means of three consecutive seated readings. Data for pulse-wave velocity were available for 6 participants (100%) in the high-mGFR group and 5 (83.3%) in the low-mGFR group."),
 'cci_main': ("The Charlson Comorbidity Index was calculated from the study interview with the original weights; higher scores indicate a greater burden of coexisting conditions. The scored conditions are listed in Supplementary Table 15."),
 'cci_supp': ("The Charlson Comorbidity Index was calculated from the study interview with the original weights (points in parentheses); the age-adjusted score adds 1 point for each decade of age from 50 years (4 points at \u226580 years). "
   "The renal item was scored for a serum creatinine level above 265 \u00b5mol/liter (3 mg/dl) or, for the participant without laboratory results, a measured GFR below 15 ml/min/1.73 m\u00b2. "
   "No participant had dementia, peptic ulcer disease, mild liver disease, any solid tumor, or leukemia or lymphoma. Hemiplegia, moderate or severe liver disease, metastatic solid tumor, and AIDS were not recorded in the interview and were scored as absent, "
   "as was a \u201cdon\u2019t know\u201d answer; skin cancer of unrecorded type was not counted."),
 'phys_main': ("Gait speed was measured at usual pace; data were available for 6 participants (100%) in the high-mGFR group and 5 (83.3%) in the low-mGFR group. The Timed Up and Go result is the faster of two trials, and chair-rise time was measured on a force plate. "
   "Grip strength is the highest of three measurements with each hand and is shown by sex (women: 3 and 2 participants, men: 3 and 4, in the high- and low-mGFR groups)."),
 'phys_supp': ("Gait speed was measured at usual pace; data were available for 6 participants (100%) in the high-mGFR group and 5 (83.3%) in the low-mGFR group. The Timed Up and Go result is the faster of two trials. "
   "Grip strength is the highest of three measurements with each hand and is shown by sex (women: 3 and 2 participants, men: 3 and 4, in the high- and low-mGFR groups). Chair-rise time and jump height were measured on a force plate; jump height is the highest of three two-leg jumps, "
   "with data available for 5 participants (83.3%) in each group. Scores on the Tinetti test range from 0 to 28, with higher scores indicating better gait and balance. "
   "A walking aid denotes a cane or wheeled walker, and a long-term care grade a grade assigned under the German long-term care insurance."),
 'dxa': ("Body fat and lean mass were measured by whole-body dual-energy x-ray absorptiometry (DXA). The hip T-score is the lower of the DXA values for the left and right hip; data were available for 5 participants (83.3%) in the high-mGFR group and 6 (100%) in the low-mGFR group."),
 'cog': ("Scores range from 0 to 30 on the Mini\u2013Mental State Examination (higher scores indicate better cognitive function) and from 0 to 15 on the 15-item Geriatric Depression Scale (higher scores indicate more depressive symptoms)."),
}
ach = rows.loc[rows.kind=='cont','achieved_conf'].dropna()
print('achieved confidence range:', round(ach.min()*100,1), round(ach.max()*100,1))
FN['diff'] = FN['diff'].format(lo=f"{ach.min()*100:.1f}", hi=f"{ach.max()*100:.1f}")

# ---- Assemble main and supplementary table layouts as JSON
# [cell 243]
R = {r['key']: r for _, r in rows.iterrows()}
def sec(label, fn=None): return dict(kind='section', label=label, fn=fn)
def item(key, label=None, fn=None, P=True):
    r = R[key]; d = dict(kind=r['kind'], key=key, label=label or r['label'], fn=fn, level=int(r['indent']),
         all=r.get('all'), high=r.get('high'), low=r.get('low'), diff=r.get('diff'), P=(r['P_shown'] if P and isinstance(r.get('P_shown'), str) else ''))
    out=[d]
    if r['kind']=='cat':
        for k2, r2 in R.items():
            if k2.startswith(key+':'): out.append(dict(kind='level', key=k2, label=r2['label'], fn=None, level=1, all=r2['all'], high=r2['high'], low=r2['low'], diff=r2['diff'], P=''))
    return out
main_spec = [sec('Demographic characteristic'), *item('age'), *item('age80'), *item('female'), *item('bmi', fn='bmi'), *item('bmi30', fn='bmi'), *item('smoking', fn='self_main'),
  sec('Kidney function'), *item('mgfr', fn='mgfr'), *item('kdigo', fn='kdigo'), *item('creat', fn='lab'), *item('egfr21', fn='lab'), *item('egfr09', fn='lab'), *item('uacr', fn='lab'), *item('alb', fn='kdigo'),
  sec('Vital sign'), *item('sbp', fn='bp_main'), *item('dbp', fn='bp_main'), *item('hr', fn='bp_main'),
  sec('Medical history', fn='self_main'), *item('htn'), *item('t2d'), *item('cvd'), *item('af'), *item('lung'), *item('cancer'),
     *item('cci', label='Median Charlson Comorbidity Index score (IQR)', fn='cci_main'),
  sec('Medication', fn='self_main'), *item('aht'), *item('glu', label='Glucose-lowering drugs \u2014 no. (%)'), *item('poly'),
  sec('Biochemical feature', fn='lab'), *[x for k in ['hb','leuk','neut','lymph','mono','hba1c','ldl'] for x in item(k)],
  sec('Physical function', fn='phys_main'), *item('gait'), *item('tug'), *item('chair'), dict(kind='header', key='griph', label=R['griph']['label'], fn=None, level=0), *item('gripw'), *item('gripm'),
  sec('Cognition and mood', fn='cog'), *item('mmse'), *item('gds')]
fnmap_supp = {'self':'self_supp','bp':'bp_supp','cci':'cci_supp','phys':'phys_supp'}
supp_spec = []
for _, r in rows.iterrows():
    fn = r['fn'] if isinstance(r.get('fn'), str) else None
    fn = fnmap_supp.get(fn, fn)
    if r['kind'] in ('section','header'):
        supp_spec.append(dict(kind=r['kind'], key=r.get('key'), label=r['label'], fn=fn, level=0)); continue
    if r['kind']=='level':
        supp_spec.append(dict(kind='level', key=r['key'], label=r['label'], fn=None, level=1, all=r['all'], high=r['high'], low=r['low'], diff=r['diff'], P='')); continue
    supp_spec.append(dict(kind=r['kind'], key=r['key'], label=r['label'], fn=fn, level=int(r['indent']), all=r['all'], high=r['high'], low=r['low'], diff=r['diff'],
                          P=r['P_shown'] if isinstance(r['P_shown'], str) else ''))
def letter(spec, first_fns):
    order = list(first_fns)
    for r in spec:
        if r.get('fn') and r['fn'] not in order: order.append(r['fn'])
    L = {f: string.ascii_lowercase[i] for i, f in enumerate(order)}
    for r in spec:
        if r.get('fn'): r['label'] = r['label'] + f"^{L[r['fn']]}^"
    return L, [[L[f], FN[f]] for f in order]
Lm, notes_m = letter(main_spec, ['gen_main'])
Ls, notes_s = letter(supp_spec, ['gen_supp','diff'])
n_rows_main = sum(1 for r in main_spec); print('main rows', n_rows_main, 'supp rows', len(supp_spec)); print(Lm); print(Ls)
OUT = 'table1_2026-12-17'; os.makedirs(OUT, exist_ok=True)
main_json = dict(title=f"Table 1. Characteristics of the Participants at Baseline, According to Measured GFR.^{Lm['gen_main']}^",
  columns=[[['Characteristic']], [['All Participants'],['(N = 12)']], [['High mGFR'],['(N = 6)']], [['Low mGFR'],['(N = 6)']], [['P Value']]],
  fields=['label','all','high','low','P'], widths=[4138,1400,1400,1400,1300], landscape=False,
  footer='Table 1: baseline characteristics of the 12 participants, NEJM-style layout (data as of 20 November 2026)  |  for internal use  |  page ',
  rows=main_spec, footnotes=notes_m)
supp_json = dict(title=f"Supplementary Table 15. Characteristics of the Participants at Baseline, According to Measured GFR (Full Version).^{Ls['gen_supp']}^",
  columns=[[['Characteristic']], [['All Participants'],['(N = 12)']], [['High mGFR'],['(N = 6)']], [['Low mGFR'],['(N = 6)']], [[f"Difference (95% CI)^{Ls['diff']}^"],['low minus high mGFR', True]], [['P Value']]],
  fields=['label','all','high','low','diff','P'], widths=[5070,1900,1900,1900,2700,1100], landscape=True,
  footer='Supplementary Table 15: baseline characteristics of the 12 participants, full version (data as of 20 November 2026)  |  for internal use  |  page ',
  rows=supp_spec, footnotes=notes_s)
print(sum(main_json['widths']), sum(supp_json['widths']))
for name, J in [('Table1_main', main_json), ('SuppTable15_full', supp_json)]:
    json.dump(J, open(f"{OUT}/{name}.json",'w'), ensure_ascii=False, indent=1, default=lambda o: None if (isinstance(o,float) and np.isnan(o)) else (o.item() if hasattr(o,'item') else str(o)))
print(os.path.abspath(OUT))

# ---- Assemble main and supplementary table layouts as JSON
# [cell 245]
R = {r['key']: r for _, r in rows.iterrows() if isinstance(r['key'], str)}
exec(open('/dev/null').read())
main_spec = [sec('Demographic characteristic'), *item('age'), *item('age80'), *item('female'), *item('bmi', fn='bmi'), *item('bmi30', fn='bmi'), *item('smoking', fn='self_main'),
  sec('Kidney function'), *item('mgfr', fn='mgfr'), *item('kdigo', fn='kdigo'), *item('creat', fn='lab'), *item('egfr21', fn='lab'), *item('egfr09', fn='lab'), *item('uacr', fn='lab'), *item('alb', fn='kdigo'),
  sec('Vital sign'), *item('sbp', fn='bp_main'), *item('dbp', fn='bp_main'), *item('hr', fn='bp_main'),
  sec('Medical history', fn='self_main'), *item('htn'), *item('t2d'), *item('cvd'), *item('af'), *item('lung'), *item('cancer'),
     *item('cci', label='Median Charlson Comorbidity Index score (IQR)', fn='cci_main'),
  sec('Medication', fn='self_main'), *item('aht'), *item('glu', label='Glucose-lowering drugs \u2014 no. (%)'), *item('poly'),
  sec('Biochemical feature', fn='lab'), *[x for k in ['hb','leuk','neut','lymph','mono','hba1c','ldl'] for x in item(k)],
  sec('Physical function', fn='phys_main'), *item('gait'), *item('tug'), *item('chair'), dict(kind='header', key='griph', label=R['griph']['label'], fn=None, level=0), *item('gripw'), *item('gripm'),
  sec('Cognition and mood', fn='cog'), *item('mmse'), *item('gds')]
supp_spec = []
for _, r in rows.iterrows():
    fn = r['fn'] if isinstance(r.get('fn'), str) else None
    fn = fnmap_supp.get(fn, fn)
    key = r['key'] if isinstance(r['key'], str) else None
    if r['kind'] in ('section','header'):
        supp_spec.append(dict(kind=r['kind'], key=key, label=r['label'], fn=fn, level=0)); continue
    if r['kind']=='level':
        supp_spec.append(dict(kind='level', key=key, label=r['label'], fn=None, level=1, all=r['all'], high=r['high'], low=r['low'], diff=r['diff'], P='')); continue
    supp_spec.append(dict(kind=r['kind'], key=key, label=r['label'], fn=fn, level=int(r['indent']), all=r['all'], high=r['high'], low=r['low'], diff=r['diff'],
                          P=r['P_shown'] if isinstance(r['P_shown'], str) else ''))
Lm, notes_m = letter(main_spec, ['gen_main'])
Ls, notes_s = letter(supp_spec, ['gen_supp','diff'])
print('main rows', len(main_spec), 'supp rows', len(supp_spec)); print(Lm); print(Ls)
OUT = 'table1_2026-12-17'; os.makedirs(OUT, exist_ok=True)
main_json = dict(title=f"Table 1. Characteristics of the Participants at Baseline, According to Measured GFR.^{Lm['gen_main']}^",
  columns=[[['Characteristic']], [['All Participants'],['(N = 12)']], [['High mGFR'],['(N = 6)']], [['Low mGFR'],['(N = 6)']], [['P Value']]],
  fields=['label','all','high','low','P'], widths=[4138,1400,1400,1400,1300], landscape=False,
  footer='Table 1: baseline characteristics of the 12 participants, NEJM-style layout (data as of 20 November 2026)  |  for internal use  |  page ',
  rows=main_spec, footnotes=notes_m)
supp_json = dict(title=f"Supplementary Table 15. Characteristics of the Participants at Baseline, According to Measured GFR (Full Version).^{Ls['gen_supp']}^",
  columns=[[['Characteristic']], [['All Participants'],['(N = 12)']], [['High mGFR'],['(N = 6)']], [['Low mGFR'],['(N = 6)']], [[f"Difference (95% CI)^{Ls['diff']}^"],['low minus high mGFR', True]], [['P Value']]],
  fields=['label','all','high','low','diff','P'], widths=[5070,1900,1900,1900,2700,1100], landscape=True,
  footer='Supplementary Table 15: baseline characteristics of the 12 participants, full version (data as of 20 November 2026)  |  for internal use  |  page ',
  rows=supp_spec, footnotes=notes_s)
print(sum(main_json['widths']), sum(supp_json['widths']))
clean = lambda o: None if (isinstance(o,float) and np.isnan(o)) else (o.item() if hasattr(o,'item') else str(o))
for name, J in [('Table1_main', main_json), ('SuppTable15_full', supp_json)]:
    json.dump(J, open(f"{OUT}/{name}.json",'w'), ensure_ascii=False, indent=1, default=clean)
print(os.path.abspath(OUT))

# ---- Assemble main and supplementary table layouts as JSON
# [cell 247]
fnmap_supp = {'self':'self_supp','bp':'bp_supp','cci':'cci_supp','phys':'phys_supp'}
def letter(spec, first_fns):
    order = list(first_fns)
    for r in spec:
        if r.get('fn') and r['fn'] not in order: order.append(r['fn'])
    L = {f: string.ascii_lowercase[i] for i, f in enumerate(order)}
    for r in spec:
        if r.get('fn'): r['label'] = r['label'] + f"^{L[r['fn']]}^"
    return L, [[L[f], FN[f]] for f in order]
supp_spec = []
for _, r in rows.iterrows():
    fn = r['fn'] if isinstance(r.get('fn'), str) else None
    fn = fnmap_supp.get(fn, fn)
    key = r['key'] if isinstance(r['key'], str) else None
    if r['kind'] in ('section','header'):
        supp_spec.append(dict(kind=r['kind'], key=key, label=r['label'], fn=fn, level=0)); continue
    if r['kind']=='level':
        supp_spec.append(dict(kind='level', key=key, label=r['label'], fn=None, level=1, all=r['all'], high=r['high'], low=r['low'], diff=r['diff'], P='')); continue
    supp_spec.append(dict(kind=r['kind'], key=key, label=r['label'], fn=fn, level=int(r['indent']), all=r['all'], high=r['high'], low=r['low'], diff=r['diff'],
                          P=r['P_shown'] if isinstance(r['P_shown'], str) else ''))
Lm, notes_m = letter(main_spec, ['gen_main'])
Ls, notes_s = letter(supp_spec, ['gen_supp','diff'])
print('main rows', len(main_spec), 'supp rows', len(supp_spec)); print(Lm); print(Ls)
OUT = 'table1_2026-12-17'; os.makedirs(OUT, exist_ok=True)
main_json = dict(title=f"Table 1. Characteristics of the Participants at Baseline, According to Measured GFR.^{Lm['gen_main']}^",
  columns=[[['Characteristic']], [['All Participants'],['(N = 12)']], [['High mGFR'],['(N = 6)']], [['Low mGFR'],['(N = 6)']], [['P Value']]],
  fields=['label','all','high','low','P'], widths=[4138,1400,1400,1400,1300], landscape=False,
  footer='Table 1: baseline characteristics of the 12 participants, NEJM-style layout (data as of 20 November 2026)  |  for internal use  |  page ',
  rows=main_spec, footnotes=notes_m)
supp_json = dict(title=f"Supplementary Table 15. Characteristics of the Participants at Baseline, According to Measured GFR (Full Version).^{Ls['gen_supp']}^",
  columns=[[['Characteristic']], [['All Participants'],['(N = 12)']], [['High mGFR'],['(N = 6)']], [['Low mGFR'],['(N = 6)']], [[f"Difference (95% CI)^{Ls['diff']}^"],['low minus high mGFR', True]], [['P Value']]],
  fields=['label','all','high','low','diff','P'], widths=[5070,1900,1900,1900,2700,1100], landscape=True,
  footer='Supplementary Table 15: baseline characteristics of the 12 participants, full version (data as of 20 November 2026)  |  for internal use  |  page ',
  rows=supp_spec, footnotes=notes_s)
print(sum(main_json['widths']), sum(supp_json['widths']))
clean = lambda o: None if (isinstance(o,float) and np.isnan(o)) else (o.item() if hasattr(o,'item') else str(o))
for name, J in [('Table1_main', main_json), ('SuppTable15_full', supp_json)]:
    json.dump(J, open(f"{OUT}/{name}.json",'w'), ensure_ascii=False, indent=1, default=clean)
print(os.path.abspath(OUT))

# ---- Write clean JSON and the CSV versions of both tables
# [cell 249]
def nanfix(o):
    if isinstance(o, dict): return {k: nanfix(v) for k, v in o.items()}
    if isinstance(o, list): return [nanfix(v) for v in o]
    if isinstance(o, float) and np.isnan(o): return ''
    if hasattr(o, 'item'): return o.item()
    return o
for name, J in [('Table1_main', main_json), ('SuppTable15_full', supp_json)]:
    json.dump(nanfix(J), open(f"{OUT}/{name}.json",'w'), ensure_ascii=False, indent=1, allow_nan=False)
# CSVs (one row per table line; P unrounded kept for the record)
def to_csv(spec, path, has_diff):
    recs=[]
    for r in spec:
        k = r.get('key'); src = R.get(k) if isinstance(k,str) else None
        rec = dict(kind=r['kind'], label=r['label'].replace('^',''), indent=r.get('level',0), all=r.get('all',''), high=r.get('high',''), low=r.get('low',''))
        if has_diff: rec['difference_low_minus_high_95CI'] = r.get('diff','')
        rec['P_value'] = r.get('P','')
        if src is not None:
            rec.update(P_unrounded=('' if (not r.get('P')) else src['P']), test=(src['test'] if r.get('P') else ''), n_all=src['n_all'], n_high=src['n_high'], n_low=src['n_low'])
        recs.append(nanfix(rec))
    pd.DataFrame(recs).to_csv(path, index=False, encoding='utf-8-sig')
to_csv(main_spec, f"{OUT}/Table1_main_NEJM_2026-12-17.csv", False)
to_csv(supp_spec, f"{OUT}/SuppTable15_full_NEJM_2026-12-17.csv", True)
print(pd.read_csv(f"{OUT}/Table1_main_NEJM_2026-12-17.csv").shape, pd.read_csv(f"{OUT}/SuppTable15_full_NEJM_2026-12-17.csv").shape)

# ---- Rewrite CSVs with footnote letters in their own column
# [cell 251]
import re as _re
def to_csv(spec, path, has_diff):
    recs=[]
    for r in spec:
        k = r.get('key'); src = R.get(k) if isinstance(k,str) else None
        mk = _re.findall(r'\^([a-z])\^$', r['label'])
        rec = dict(kind=r['kind'], label=_re.sub(r'\^[a-z]\^$', '', r['label']), footnote=(mk[0] if mk else ''), indent=r.get('level',0),
                   all=r.get('all',''), high=r.get('high',''), low=r.get('low',''))
        if has_diff: rec['difference_low_minus_high_95CI'] = r.get('diff','')
        rec['P_value'] = r.get('P','')
        if src is not None:
            rec.update(P_unrounded=('' if (not r.get('P')) else src['P']), test=(src['test'] if r.get('P') else ''),
                       n_all=int(src['n_all']), n_high=int(src['n_high']), n_low=int(src['n_low']))
        recs.append(nanfix(rec))
    df = pd.DataFrame(recs)
    for c in ['n_all','n_high','n_low']: df[c] = df[c].astype('Int64')
    df.to_csv(path, index=False, encoding='utf-8-sig')
    return df
a = to_csv(main_spec, f"{OUT}/Table1_main_NEJM_2026-12-17.csv", False)
b = to_csv(supp_spec, f"{OUT}/SuppTable15_full_NEJM_2026-12-17.csv", True)
print(a.loc[:6, ['label','footnote','n_all']].to_string())

# ---- Rewrite CSVs with footnote letters in their own column
# [cell 253]
def to_csv(spec, path, has_diff):
    recs=[]
    for r in spec:
        k = r.get('key'); src = R.get(k) if isinstance(k,str) else None
        mk = _re.findall(r'\^([a-z])\^$', r['label'])
        rec = dict(kind=r['kind'], label=_re.sub(r'\^[a-z]\^$', '', r['label']), footnote=(mk[0] if mk else ''), indent=r.get('level',0),
                   all=r.get('all',''), high=r.get('high',''), low=r.get('low',''))
        if has_diff: rec['difference_low_minus_high_95CI'] = r.get('diff','')
        rec['P_value'] = r.get('P','')
        if src is not None and not pd.isna(src.get('n_all')):
            rec.update(P_unrounded=('' if (not r.get('P')) else src['P']), test=(src['test'] if r.get('P') else ''),
                       n_all=int(src['n_all']), n_high=int(src['n_high']), n_low=int(src['n_low']))
        recs.append(nanfix(rec))
    df = pd.DataFrame(recs)
    for c in ['n_all','n_high','n_low']: df[c] = df[c].astype('Int64')
    df.to_csv(path, index=False, encoding='utf-8-sig')
    return df
a = to_csv(main_spec, f"{OUT}/Table1_main_NEJM_2026-12-17.csv", False)
b = to_csv(supp_spec, f"{OUT}/SuppTable15_full_NEJM_2026-12-17.csv", True)
print(a.loc[:6, ['label','footnote','n_all']].to_string(), a.shape, b.shape)

# ---- Widen the value columns of the main table
# [cell 255]
main_json['widths'] = [3738,1700,1700,1700,800]
json.dump(nanfix(main_json), open(f"{OUT}/Table1_main.json",'w'), ensure_ascii=False, indent=1, allow_nan=False)
print(sum(main_json['widths']))

# ---- (new Python process from here)

# ---- Remove the difference column from the supplementary table
# [cell 258]
import json, re, pandas as pd
D = 'table1_2026-12-17'
S = json.load(open(f'{D}/SuppTable15_full.json')); M = json.load(open(f'{D}/Table1_main.json'))
# supplementary: drop the difference column and its footnote, re-letter the remaining footnotes
j = S['fields'].index('diff'); dl = [n for n in S['footnotes'] if n[1].startswith('Differences are the low-mGFR')][0][0]
for k in ('fields','columns','widths'): S[k].pop(j)
S['footnotes'] = [n for n in S['footnotes'] if n[0] != dl]
remap = lambda c: chr(ord(c)-1) if c > dl else c
S['footnotes'] = [[remap(a), t] for a, t in S['footnotes']]
sub = lambda s: re.sub(r'\^([a-z])\^', lambda mm: f'^{remap(mm.group(1))}^', s)
S['title'] = sub(S['title'])
for r in S['rows']:
    r['label'] = sub(r['label']); r.pop('diff', None)
S['widths'] = [3738,1700,1700,1700,800]; S['landscape'] = False
# main table: footnote a no longer promises differences in the supplement
old = 'Further characteristics, with between-group differences and 95% confidence intervals, are shown in Supplementary Table 15.'
assert any(old in t for _, t in M['footnotes'])
M['footnotes'] = [[a, t.replace(old, 'Further characteristics are shown in Supplementary Table 15.')] for a, t in M['footnotes']]
json.dump(S, open(f'{D}/SuppTable15_full.json','w'), ensure_ascii=False, indent=1)
json.dump(M, open(f'{D}/Table1_main.json','w'), ensure_ascii=False, indent=1)
c = pd.read_csv(f'{D}/SuppTable15_full_NEJM_2026-12-17.csv', dtype=str, keep_default_na=False, encoding='utf-8-sig')
c = c.drop(columns=['difference_low_minus_high_95CI']); c['footnote'] = c['footnote'].map(lambda x: remap(x) if x else x)
c.to_csv(f'{D}/SuppTable15_full_NEJM_2026-12-17.csv', index=False, encoding='utf-8-sig')
print([a for a,_ in S['footnotes']], S['columns'][-1], len(S['rows']), c.shape)
print(sorted(set(re.findall(r'\^([a-z])\^', ' '.join(r['label'] for r in S['rows'])))))

# ---- (new Python process from here)

# ---- Compute standardized differences between the two groups
# [cell 261]
import pandas as pd, numpy as np, json, re
wb = "/mnt/user-data/outputs/baseline_raw_r1/Baseline_characteristics_complete_2026-12-07.xlsx"
raw = pd.read_excel(wb, sheet_name="Data", header=None)
d = raw.iloc[3:].copy(); d.columns = raw.iloc[2]; d = d.reset_index(drop=True)
txt = {'donor','group','sex','smoking_status','albuminuria_category','kdigo_gfr_category'}
for c in d.columns:
    if c not in txt:
        conv = pd.to_numeric(d[c], errors='coerce')
        if not (d[c].notna() & conv.isna()).any(): d[c] = conv
dc = pd.read_csv("/mnt/user-data/outputs/Clinical_dict_2026-11-19_r2/tables/donor_clinical_controlled_access.csv")
m = d.merge(dc[['donor','eGFR_ckdepi2021','neutrophils','monocytes']], on='donor', how='left').copy()
m['female'] = m['sex'].eq('F').astype(int); m['bmi_ge30'] = (m['bmi'] >= 30).astype(int)
m['glu_any'] = (m['insulin'].eq(1) | m['oral_glucose_lowering_drugs'].eq(1)).astype(int)
LOW = m['group'].eq('Low mGFR').values
VAR = dict(age='age_years', age80='age_80_or_older', female='female', weight='weight_kg', bmi='bmi', bmi30='bmi_ge30', smoking='smoking_status',
  alcohol='alcohol_4_per_week', alone='living_alone', creat='creatinine_umol_l', egfr21='eGFR_ckdepi2021', egfr09='egfr_ckdepi2009',
  urea='urea_mmol_l', uric='uric_acid_umol_l', uacr='uacr_mg_g', alb='albuminuria_category', sbp='sbp_mean', dbp='dbp_mean', hr='hr_mean', pwv='pwv_m_s',
  htn='hypertension', t2d='type2_diabetes', dyslip='dyslipidaemia', cvd='cardiovascular_disease', mi='myocardial_infarction', hf='heart_failure', stroke='stroke',
  pad='peripheral_arterial_disease', cabg='coronary_bypass_surgery', af='atrial_fibrillation', cath='cardiac_catheterisation', kd='known_kidney_disease',
  lung='chronic_lung_disease', cancer='cancer', ra='rheumatoid_arthritis', gout='gout_or_hyperuricaemia', cci='cci_score', cciage='cci_age_adjusted',
  c_mi='cci_myocardial_infarction', c_hf='cci_heart_failure', c_pv='cci_peripheral_vascular', c_cv='cci_cerebrovascular', c_cp='cci_chronic_pulmonary',
  c_ct='cci_connective_tissue', c_du='cci_diabetes_uncomplicated', c_de='cci_diabetes_end_organ', c_rn='cci_renal', aht='antihypertensive_drugs', glu='glu_any',
  ins='insulin', oral='oral_glucose_lowering_drugs', poly='four_or_more_drugs', hb='haemoglobin_g_dl', leuk='leukocytes_1e9_l', neut='neutrophils',
  lymph='lymphocytes_1e9_l', mono='monocytes', k='potassium_mmol_l', hba1c='hba1c_pct', tc='total_cholesterol_mmol_l', ldl='ldl_cholesterol_mmol_l',
  hdl='hdl_cholesterol_mmol_l', tg='triglycerides_mmol_l', gait='gait_usual_m_s', tug='tug_best_s', chair='chair_rise_5x_s', gripw='grip_women_kg',
  gripm='grip_men_kg', jump='jump_height_max_cm', tin='tinetti_total', aid='walking_aid', ltc='long_term_care_grade', fat='dxa_fat_pct', lean='dxa_lean_kg',
  hipt='dxa_hip_t_lower', mmse='mmse_total', gds='gds15_total')
CAT = {'smoking','alb'}; BIN_KINDS = {'bin'}
def smd_cont(v):
    x = pd.to_numeric(v, errors='coerce'); ok = x.notna().values; a, b = x[LOW & ok], x[~LOW & ok]
    return (a.mean() - b.mean()) / np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
def smd_bin(v):
    x = pd.to_numeric(v, errors='coerce'); ok = x.notna().values; p2, p1 = x[LOW & ok].mean(), x[~LOW & ok].mean()
    den = np.sqrt((p1*(1-p1) + p2*(1-p2)) / 2)
    return 0.0 if p1 == p2 else (p2 - p1) / den
def smd_cat(v):   # multivariate (Mahalanobis) standardized difference, Yang & Dalton
    ok = v.notna().values; a, b = v[LOW & ok], v[~LOW & ok]
    levels = [l for l in sorted(v[ok].unique()) if ((a == l).any() or (b == l).any())]
    P2 = np.array([(a == l).mean() for l in levels]); P1 = np.array([(b == l).mean() for l in levels])
    T = (P2 - P1)[1:]; p1, p2 = P1[1:], P2[1:]
    S = -(np.outer(p1, p1) + np.outer(p2, p2)) / 2; np.fill_diagonal(S, (p1*(1-p1) + p2*(1-p2)) / 2)
    return float(np.sqrt(T @ np.linalg.solve(S, T)))
S = json.load(open('table1_2026-12-17/SuppTable15_full.json'))
res = {}
for r in S['rows']:
    k = r.get('key')
    if k in VAR:
        v = m[VAR[k]]
        res[k] = smd_cat(v) if k in CAT else (smd_bin(v) if r['kind'] == 'bin' else smd_cont(v))
# independent spot checks: binary via 2-level Mahalanobis form, continuous via statistics module
import statistics as st
x = m['sbp_mean']; a, b = list(x[LOW]), list(x[~LOW])
print('sbp', round(res['sbp'], 4), round((st.mean(a)-st.mean(b))/((st.variance(a)+st.variance(b))/2)**0.5, 4))
print('htn bin vs cat-form', round(res['htn'], 4), round(smd_cat(m['hypertension'].map({0:'n',1:'y'})), 4))
print({k: round(v, 2) for k, v in res.items() if k in ('creat','egfr21','sbp','dbp','gds','cath','smoking','alb','age','female','bmi','mmse','gait','ldl')})
print('max |SMD|:', max(res, key=lambda k: abs(res[k])), round(max(abs(v) for v in res.values()), 2), ' n rows with SMD:', len(res))

# ---- Add the standardized difference column to the supplementary table
# [cell 263]
assert 'res' in globals() and len(res) == 77, 'kernel was reset; rerun the SMD cell'
from decimal import Decimal, ROUND_HALF_UP
def f2(v):
    s = format(Decimal(repr(round(float(v), 10))).quantize(Decimal('0.01'), rounding=ROUND_HALF_UP), 'f')
    return (s[1:] if Decimal(s) == 0 else '\u2212' + s[1:]) if s.startswith('-') else s
D = 'table1_2026-12-17'
S = json.load(open(f'{D}/SuppTable15_full.json'))
assert 'smd' not in S['fields']
shift = lambda c: chr(ord(c) + 1) if c >= 'b' else c
sub = lambda s: re.sub(r'\^([a-z])\^', lambda mm: f'^{shift(mm.group(1))}^', s)
S['title'] = sub(S['title'])
for r in S['rows']:
    r['label'] = sub(r['label']); k = r.get('key')
    r['smd'] = f2(res[k]) if k in res else ''
S['footnotes'] = [[shift(a), t] for a, t in S['footnotes']]
SMD_NOTE = ("The standardized difference is the difference between the low-mGFR and the high-mGFR group in means (continuous variables) or proportions (categorical variables), "
  "divided by the pooled standard deviation of the two groups; positive values indicate a higher value or proportion in the low-mGFR group. For variables with more than two categories, "
  "the multivariate (Mahalanobis) standardized difference is shown, which has no sign. Values of 0.2, 0.5, and 0.8 are conventionally regarded as small, medium, and large differences. "
  "Unlike P values, standardized differences do not depend on the number of participants. They are not shown for measured GFR and the KDIGO GFR category, which define the groups.")
S['footnotes'].insert(1, ['b', SMD_NOTE])
iP = S['fields'].index('P')
S['fields'].insert(iP, 'smd'); S['columns'].insert(iP, [['Standardized'], ['Difference^b^']])
S['widths'] = [3138, 1650, 1650, 1650, 850, 700]; assert sum(S['widths']) == 9638
json.dump(S, open(f'{D}/SuppTable15_full.json', 'w'), ensure_ascii=False, indent=1)
c = pd.read_csv(f'{D}/SuppTable15_full_NEJM_2026-12-17.csv', dtype=str, keep_default_na=False, encoding='utf-8-sig')
assert len(c) == len(S['rows'])
c['footnote'] = c['footnote'].map(lambda x: shift(x) if x else x)
c.insert(c.columns.get_loc('P_value'), 'standardized_difference', [r['smd'] for r in S['rows']])
c['standardized_difference_unrounded'] = [('' if not r.get('key') in res else res[r['key']]) for r in S['rows']]
c.to_csv(f'{D}/SuppTable15_full_NEJM_2026-12-17.csv', index=False, encoding='utf-8-sig')
print([a for a, _ in S['footnotes']], S['columns'][iP])
big = sorted(((abs(v), k, f2(v)) for k, v in res.items() if k not in ('creat','egfr21','egfr09','urea','uric')), reverse=True)[:10]
print(big)
print(sum(abs(v) >= 0.8 for v in res.values()), 'rows with |SMD| >= 0.8 of', len(res))

# ---- Reword the standardized-difference footnote for small groups
# [cell 265]
S = json.load(open(f'{D}/SuppTable15_full.json'))
old = "Unlike P values, standardized differences do not depend on the number of participants. "
new = "With six participants per group, standardized differences are imprecise and large values can arise from one or two participants. "
assert S['footnotes'][1][1].count(old) == 1
S['footnotes'][1][1] = S['footnotes'][1][1].replace(old, new)
json.dump(S, open(f'{D}/SuppTable15_full.json', 'w'), ensure_ascii=False, indent=1)
print(S['footnotes'][1][1][-260:])

# ---- Switch the supplementary table to landscape for the new column
# [cell 267]
S = json.load(open(f'{D}/SuppTable15_full.json'))
S['landscape'] = True; S['widths'] = [5570, 1900, 1900, 1900, 2200, 1100]; assert sum(S['widths']) == 14570
S['columns'][S['fields'].index('smd')] = [['Standardized Difference^b^']]
json.dump(S, open(f'{D}/SuppTable15_full.json', 'w'), ensure_ascii=False, indent=1)
print(S['columns'])
