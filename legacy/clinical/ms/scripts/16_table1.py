# Table 1 in the layout of a clinical baseline table: one row per characteristic, high- and low-mGFR group, no P column in the printed table.
# Every row is computed here from the donor master table, the decoded interview and the raw export (donor labels only).
# Rows that already exist in Supplementary Table 15 or in the manuscript's Table 1 are asserted to reproduce those values.
import sys, json, re; sys.path.insert(0, '/home/claude/clin/dd/scripts')
from itertools import combinations
from scipy.stats import rankdata, fisher_exact
from math import comb
from decimal import Decimal, ROUND_HALF_UP
from load import *
import warnings; warnings.simplefilter('ignore', pd.errors.PerformanceWarning)
OUT = '/home/claude/clin/ms/out'
M = pd.read_csv(f'{OUT}/donor_master.csv').set_index('donor'); I = pd.read_csv(f'{OUT}/interview_decoded.csv', index_col=0)
S15 = pd.read_csv(f'{OUT}/SuppTable_clinical_characteristics.csv').set_index('variable')
assert list(M.index) == list(I.index) == list(raw.index) and (M.group == I.group).all()
D = M.join(I.drop(columns='group'))
hi = D.group == 'HIGH'; lo = D.group == 'LOW'; assert hi.sum() == 6 and lo.sum() == 6

# ---- variables that are new in this table (each checked against the dictionary label where the module is documented)
def lab(v, must):
    e = dd(v); assert e is not None and must.lower() in e['label'].lower(), (v, e and e['label']); return e
lab('k_s', 'Kalium'); assert '[mmol/l]' in dd('k_s')['label']
D['potassium'] = pd.to_numeric(raw['LAB/t_lab_k_s'].replace('', np.nan))
def item(v, must):
    lab('mvfit_int_' + v, must); return raw['INT/t_int_mvfit_int_' + v]
hh = pd.to_numeric(item('sozio_5', 'Personen leben in Ihrem Haushalt')); assert hh.notna().all() and hh.between(1, 6).all()
D['living_alone'] = (hh == 1).astype(float)
aid = item('hilf_1', 'medizinischen Hilfsmittel'); cane = item('hilf_1_1', 'Gehstock'); roll = item('hilf_1_4', 'Rollator')
assert set(aid) <= {'0.0', '1.0'} and all((cane[d] == '') == (aid[d] == '0.0') for d in raw.index)
assert dd('mvfit_int_hilf_1_1')['values'][0] == ['1', 'Ja'] and dd('mvfit_int_hilf_1_4')['values'][0] == ['1', 'Ja']
D['walking_aid'] = ((cane == '1.0') | (roll == '1.0')).astype(float)
dtype = item('diab_3', 'Welcher Diabetestyp'); assert dd('mvfit_int_diab_3')['values'][1] == ['2', 'Altersdiabetes (Typ 2)']
assert all((dtype[d] == '2.0') == (D.dm_dx[d] == 1) for d in raw.index)          # every reported diabetes is type 2
D['t2dm'] = D.dm_dx
Wd = W.set_index('donor')
jh = pd.DataFrame({i: pd.to_numeric(raw['MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_jumpheight' + ('' if i == 1 else f'_{i}')].replace('', np.nan), errors='coerce') for i in (1, 2, 3)})
D['jump_cm'] = jh.max(axis=1); assert np.allclose(D.jump_cm, Wd['jump_s2lj_height_max_cm'], equal_nan=True)
tl = pd.to_numeric(raw['MEX/DXA_HIP/t_dxa_hip_dxa_hip_t_score'].replace('', np.nan), errors='coerce'); tr = pd.to_numeric(raw['MEX/DXA_HIP/t_dxa_hip_dxa_hip_t_score_right'].replace('', np.nan), errors='coerce')
D['hip_t'] = pd.concat([tl, tr], axis=1).min(axis=1); assert (tl.isna() == tr.isna()).all(); D['hip_t_left'] = tl; D['hip_t_right'] = tr
assert np.allclose(D.weight / (D.height / 100) ** 2, D.bmi, atol=0.051)             # BMI in the master table is weight / height^2
assert (D.htn_dx == D.htn_rx).all()

# ---- formatting and tests
def f(v, d):                   # rounded half up on the decimal value (a mean of exactly 38.55 prints as 38.6), independent of binary floating point
    s = format(Decimal(repr(round(float(v), 10))).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP), 'f')
    return (s.lstrip('-') if float(s) == 0 else s).replace('-', '−')
def msd(x, d, dr=None): x = x.dropna(); dr = d if dr is None else dr; return f'{f(x.mean(), d)} ± {f(x.std(ddof=1), d)} ({f(x.min(), dr)} to {f(x.max(), dr)})'
def med(x, d=None):               # d given: all three numbers with d decimals; otherwise integer scores without decimals and a half-integer median with one
    x = x.dropna(); m = x.median()
    if d is not None: return f'{f(m, d)} ({f(x.min(), d)} to {f(x.max(), d)})'
    assert (x == x.round()).all(); return f'{f(m, 0 if float(m).is_integer() else 1)} ({f(x.min(), 0)} to {f(x.max(), 0)})'
def perm_p(x, y):
    x = np.asarray(x.dropna(), float); y = np.asarray(y.dropna(), float); n1 = len(x); N = n1 + len(y)
    if n1 < 2 or N - n1 < 2: return np.nan
    r = rankdata(np.concatenate([x, y])); e = n1 * (N + 1) / 2; obs = abs(r[:n1].sum() - e)
    return float(np.mean(np.array([abs(r[list(c)].sum() - e) for c in combinations(range(N), n1)]) >= obs - 1e-9))
def fisher_rx2(a, b):          # Freeman-Halton exact test for a 2 x k table, by enumeration (a, b: counts per category in the two groups)
    a = list(map(int, a)); b = list(map(int, b)); col = [x + y for x, y in zip(a, b)]; n1 = sum(a); N = sum(col)
    def prob(v): return np.prod([comb(c, x) for c, x in zip(col, v)]) / comb(N, n1)
    def tables(k, left):
        if k == len(col) - 1:
            if 0 <= left <= col[k]: yield (left,)
            return
        for x in range(0, min(col[k], left) + 1):
            for rest in tables(k + 1, left - x): yield (x,) + rest
    p0 = prob(a); return float(sum(p for p in map(prob, tables(0, n1)) if p <= p0 * (1 + 1e-9)))
def fp(p):
    if p is None or (isinstance(p, float) and np.isnan(p)): return ''
    if p > 0.995: return '1.0'
    e = int(np.floor(np.log10(float(f'{p:.1e}')))); return f'{float(f"{p:.1e}"):.{max(1 - e, 1)}f}'

R = []                         # rows of the table
def head(section, label, note=''): R.append(dict(section=section, label=label, level=0, kind='section' if label == section else 'group', key='', note=note))
def cont(section, key, label, d, dr=None, how='msd', level=0, sub=None, note=''):
    x = D[key] if sub is None else D[key].where(sub); fn = (lambda s: msd(s, d, dr)) if how == 'msd' else (lambda s: med(s, d))
    R.append(dict(section=section, label=label, level=level, kind=how, key=key if sub is None else note or key, n_high=int(x[hi].notna().sum()), high=fn(x[hi]), n_low=int(x[lo].notna().sum()), low=fn(x[lo]),
                  n_all=int(x.notna().sum()), all=fn(x), P=fp(perm_p(x[hi], x[lo])), test='exact permutation rank-sum'))
def count(section, key, label, level=0, x=None, test=True):
    x = D[key] if x is None else x; nh = int(x[hi].notna().sum()); nl = int(x[lo].notna().sum()); kh = int(x[hi].sum()); kl = int(x[lo].sum())
    c = lambda k, n, N: str(k) if n == N else f'{k}/{n}'
    p = fisher_exact([[kh, nh - kh], [kl, nl - kl]])[1] if test else np.nan
    R.append(dict(section=section, label=label, level=level, kind='count', key=key, n_high=nh, high=c(kh, nh, 6), n_low=nl, low=c(kl, nl, 6), n_all=nh + nl, all=c(kh + kl, nh + nl, 12), P=fp(p), test="Fisher's exact" if test else ''))
def levels(section, key, label, lev, names, x=None):
    x = D[key] if x is None else x; ok = x.notna(); a = [int((x[hi] == l).sum()) for l in lev]; b = [int((x[lo] == l).sum()) for l in lev]
    keep = [i for i in range(len(lev)) if a[i] + b[i] > 0]; p = fisher_rx2([a[i] for i in keep], [b[i] for i in keep]) if len(keep) > 1 else np.nan
    R.append(dict(section=section, label=label, level=0, kind='group', key=key, n_high=int(ok[hi].sum()), high='', n_low=int(ok[lo].sum()), low='', n_all=int(ok.sum()), all='', P=fp(p), test="Fisher's exact (Freeman-Halton)"))
    for l, nm, i, j in zip(lev, names, a, b):
        R.append(dict(section=section, label=nm, level=1, kind='count', key=f'{key}:{l}', n_high=int(ok[hi].sum()), high=str(i), n_low=int(ok[lo].sum()), low=str(j), n_all=int(ok.sum()), all=str(i + j), P='', test=''))

S = 'Demographic characteristics and body size'; head(S, S)
cont(S, 'age', 'Age, years', 1, 0)
count(S, 'women', 'Female sex, no.', x=(D.sex == 'F').astype(float))
cont(S, 'weight', 'Body weight, kg', 1)
cont(S, 'bmi', 'Body-mass index, kg/m²', 1)
levels(S, 'smoking', 'Smoking status, no.', ['never', 'former', 'current'], ['Never smoked', 'Former smoker', 'Current smoker'])
count(S, 'alcohol_4wk', 'Alcohol four or more times a week, no.')
count(S, 'living_alone', 'Living alone, no.')
S = 'Kidney function'; head(S, S)
cont(S, 'mGFR', 'Measured GFR, mL/min/1.73 m²', 1)
levels(S, 'kdigo_g', 'KDIGO GFR category, no.', ['G1', 'G2', 'G3a', 'G3b', 'G4', 'G5'], ['G1 (≥ 90)', 'G2 (60 to 89)', 'G3a (45 to 59)', 'G3b (30 to 44)', 'G4 (15 to 29)', 'G5 (< 15)'])
cont(S, 'crea', 'Serum creatinine, µmol/L', 0)
cont(S, 'eGFR09', 'Estimated GFR (CKD-EPI 2009), mL/min/1.73 m²', 0)
cont(S, 'urea', 'Serum urea, mmol/L', 1)
cont(S, 'uric', 'Serum uric acid, µmol/L', 0)
cont(S, 'uacr', 'Urinary albumin-to-creatinine ratio, mg/g, median (range)', 1, how='med')
levels(S, 'kdigo_a', 'KDIGO albuminuria category, no.', ['A1', 'A2', 'A3'], ['A1 (< 30 mg/g)', 'A2 (30 to 300 mg/g)', 'A3 (> 300 mg/g)'])
S = 'Blood pressure and heart rate'; head(S, S)
cont(S, 'sbp', 'Systolic blood pressure, mmHg', 0); cont(S, 'dbp', 'Diastolic blood pressure, mmHg', 0); cont(S, 'hr', 'Heart rate, beats/min', 0); cont(S, 'pwv', 'Pulse-wave velocity, m/s', 1)
S = 'Coexisting conditions, no.'; head(S, S)
count(S, 'htn_dx', 'Hypertension'); count(S, 't2dm', 'Type 2 diabetes'); count(S, 'dyslip', 'Dyslipidaemia')
count(S, 'cvd', 'Cardiovascular disease')
for k, l in [('mi', 'Myocardial infarction'), ('hf', 'Heart failure'), ('stroke', 'Stroke'), ('pad', 'Peripheral arterial disease'), ('cabg', 'Coronary bypass surgery')]: count(S, k, l, level=1)
for k, l in [('af', 'Atrial fibrillation'), ('cath', 'Previous cardiac catheterisation'), ('kidney_dx', 'Known kidney disease'), ('lung', 'Chronic lung disease'), ('cancer', 'Cancer'), ('ra', 'Rheumatoid arthritis'), ('gout', 'Gout or hyperuricaemia')]: count(S, k, l)
S = 'Medication, no.'; head(S, S)
count(S, 'htn_rx', 'Antihypertensive drugs'); count(S, 'dm_insulin', 'Insulin'); count(S, 'dm_tablets', 'Oral glucose-lowering drugs'); count(S, 'drugs_ge4', 'Four or more drugs')
S = 'Laboratory values'; head(S, S)
cont(S, 'hgb', 'Haemoglobin, g/dL', 1); cont(S, 'wbc', 'Leukocytes, 10⁹/L', 2); cont(S, 'lymph', 'Lymphocytes, 10⁹/L', 2); cont(S, 'potassium', 'Potassium, mmol/L', 1); cont(S, 'hba1c', 'HbA1c, %', 1)
cont(S, 'chol', 'Total cholesterol, mmol/L', 2); cont(S, 'ldl', 'LDL cholesterol, mmol/L', 2); cont(S, 'hdl', 'HDL cholesterol, mmol/L', 2); cont(S, 'tg', 'Triglycerides, mmol/L', 2)
S = 'Physical function'; head(S, S)
cont(S, 'gait', 'Usual gait speed, m/s', 2); cont(S, 'tug', 'Timed up-and-go, s', 1); cont(S, 'chair5', 'Five-times chair rise, s', 1)
head(S, 'Grip strength, kg')
cont(S, 'grip', 'Women', 1, level=1, sub=D.sex == 'F', note='grip_F'); cont(S, 'grip', 'Men', 1, level=1, sub=D.sex == 'M', note='grip_M')
cont(S, 'jump_cm', 'Jump height, cm', 0)
cont(S, 'tinetti', 'Tinetti score, median (range)', None, how='med')
count(S, 'walking_aid', 'Walking aid, no.'); count(S, 'care_level', 'Long-term care grade, no.')
S = 'Body composition and bone density'; head(S, S)
cont(S, 'fat_pct', 'Body fat, %', 1); cont(S, 'lean_kg', 'Lean mass, kg', 1); cont(S, 'hip_t', 'Hip T-score', 1)
S = 'Cognition and mood'; head(S, S)
cont(S, 'mmse', 'Mini-Mental State Examination score, median (range)', None, how='med'); cont(S, 'gds15', 'Geriatric Depression Scale score, median (range)', None, how='med')
T = pd.DataFrame(R)
for c in ('n_high', 'n_low', 'n_all'): T[c] = T[c].map(lambda v: '' if pd.isna(v) else str(int(v)))
T = T.fillna(''); T.insert(0, 'row', range(1, len(T) + 1))

# ---- rows shared with earlier tables must reproduce them
nums = lambda s: [float(x.replace('−', '-')) for x in re.findall(r'[−-]?\d+(?:\.\d+)?', str(s))]
def same(key, s15key=None, exact=True):
    r = T[T.key == key].iloc[0]; s = S15.loc[s15key or key]
    for a, b in ((r.high, s.high), (r.low, s.low)):
        assert (a == b) if exact else (nums(a) == nums(b)), (key, a, b)
    assert (int(r.n_high), int(r.n_low)) == (int(s.n_high), int(s.n_low)), key
    if r.P != '' and not pd.isna(s.P): assert abs(float(r.P) - float(s.P)) < 1e-12, (key, r.P, s.P)
for k in ['mGFR', 'crea', 'eGFR09', 'urea', 'uric', 'hgb', 'wbc', 'lymph', 'hba1c', 'chol', 'ldl', 'hdl', 'tg', 'sbp', 'dbp', 'hr', 'pwv', 'fat_pct', 'lean_kg', 'grip_F', 'grip_M', 'gait', 'tug', 'chair5',
          'cvd', 'mi', 'hf', 'af', 'cath', 'kidney_dx', 'cancer', 'ra', 'drugs_ge4', 'alcohol_4wk', 'htn_rx', 'uacr']: same(k)
for k in ['tinetti', 'mmse', 'gds15']: same(k, exact=False)
same('t2dm', 'dm_interview'); same('htn_dx', 'htn_rx')
def cat(key, lev): return '/'.join(T[T.key == f'{key}:{l}'].iloc[0].high for l in lev), '/'.join(T[T.key == f'{key}:{l}'].iloc[0].low for l in lev)
assert cat('kdigo_g', ['G1', 'G2', 'G3b', 'G4', 'G5']) == (S15.loc['kdigo_g', 'high'], S15.loc['kdigo_g', 'low'])
assert cat('kdigo_a', ['A1', 'A2', 'A3']) == (S15.loc['kdigo_a', 'high'], S15.loc['kdigo_a', 'low']) and cat('smoking', ['never', 'former', 'current']) == (S15.loc['smoking', 'high'], S15.loc['smoking', 'low'])
for k in ['kdigo_a', 'smoking']: assert abs(float(T[T.key == k].iloc[0].P) - float(S15.loc[k, 'P'])) < 1e-12, k
g = lambda k: (T[T.key == k].iloc[0].high, T[T.key == k].iloc[0].low, T[T.key == k].iloc[0].P)
assert g('age') == ('76.5 ± 6.2 (70 to 85)', '78.3 ± 7.2 (70 to 87)', '0.79') and g('bmi') == ('29.3 ± 6.9 (22.5 to 39.7)', '28.6 ± 3.8 (22.1 to 33.3)', '0.94') and g('women') == ('3', '2', '1.0')   # manuscript Table 1
assert g('mGFR')[2] == '0.0022'
T.to_csv(f'{OUT}/Table1_baseline_characteristics.csv', index=False, encoding='utf-8')
# the per-participant values behind every row of the table (donor labels only), for the workbook version
PD = ['group', 'sex', 'age', 'weight', 'height', 'bmi', 'smoking', 'alcohol_4wk', 'living_alone', 'mGFR', 'kdigo_g', 'crea', 'eGFR09', 'urea', 'uric', 'uacr', 'kdigo_a', 'sbp', 'dbp', 'hr', 'pwv',
      'htn_dx', 't2dm', 'dyslip', 'cvd', 'mi', 'hf', 'stroke', 'pad', 'cabg', 'af', 'cath', 'kidney_dx', 'lung', 'cancer', 'ra', 'gout', 'htn_rx', 'dm_insulin', 'dm_tablets', 'drugs_ge4',
      'hgb', 'wbc', 'lymph', 'potassium', 'hba1c', 'chol', 'ldl', 'hdl', 'tg', 'gait', 'tug', 'chair5', 'grip', 'jump_cm', 'tinetti', 'walking_aid', 'care_level', 'fat_pct', 'lean_kg', 'hip_t_left', 'hip_t_right', 'hip_t', 'mmse', 'gds15']
D[PD].to_csv(f'{OUT}/table1_per_donor.csv', encoding='utf-8')
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 62); pd.set_option('display.max_rows', 200)
print(T[['row', 'level', 'label', 'n_high', 'high', 'n_low', 'low', 'all', 'P']].to_string(index=False))
print('rows:', len(T), '| data rows:', int((T.high != '').sum()))
