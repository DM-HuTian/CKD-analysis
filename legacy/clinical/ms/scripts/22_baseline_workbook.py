# Workbook version of the baseline table, in the layout of the per-participant sheet the user works with:
# sheet Data   - one row per participant, all characteristics of Table 1 (band row, label row, variable-name row, 12 data rows);
# sheet Table1 - the baseline table itself (characteristic, high mGFR, low mGFR), every cell a formula over sheet Data.
import json, sys, pandas as pd, numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
from openpyxl.comments import Comment
OUT = '/home/claude/clin/ms/out'; OUTFILE = sys.argv[1]
P = pd.read_csv(f'{OUT}/table1_per_donor.csv', index_col=0); T = pd.read_csv(f'{OUT}/Table1_baseline_characteristics.csv', dtype=str, keep_default_na=False)
FX = pd.DataFrame(json.load(open(f'{OUT}/function_gfr_content.json', encoding='utf-8'))['rows']).set_index('donor'); assert list(FX.index) == list(P.index)
# Lean mass is kept at one decimal, the precision of the published source data, so that the table statistics can be recomputed exactly from this sheet
assert np.allclose(FX.dxa_lean_kg.round(1), P.lean_kg, atol=0.051); P['mgfr_print'] = P.mGFR.round(1)                       # measured GFR as printed in the manuscript (31.2 for LOW6; the source data hold 31.19)
YN = '(1 = yes, 0 = no)'
# (variable name, band, label, source column in P or None for a formula, decimals, kind)
V = [('donor', 'Participant', 'Participant', '@index', None, 't'), ('group', 'Participant', 'Group', '@group', None, 't'), ('sex', 'Participant', 'Sex (F/M)', 'sex', None, 't'), ('age_years', 'Participant', 'Age (years)', 'age', 0, 'v'),
 ('weight_kg', 'Body size and lifestyle', 'Body weight (kg)', 'weight', 1, 'v'), ('height_cm', 'Body size and lifestyle', 'Height (cm)', 'height', 1, 'v'), ('bmi', 'Body size and lifestyle', 'Body-mass index (kg/m²) [calc.]', None, 1, 'f'),
 ('smoking_status', 'Body size and lifestyle', 'Smoking status (never, former, current)', 'smoking', None, 't'), ('alcohol_4_per_week', 'Body size and lifestyle', f'Alcohol four or more times a week {YN}', 'alcohol_4wk', 0, 'v'),
 ('living_alone', 'Body size and lifestyle', f'Living alone {YN}', 'living_alone', 0, 'v'),
 ('mgfr_indexed_manuscript', 'Kidney function', 'Measured GFR (mL/min/1.73 m²)', 'mgfr_print', 1, 'v'), ('kdigo_gfr_category', 'Kidney function', 'KDIGO GFR category [calc.]', None, None, 'f'),
 ('creatinine_umol_l', 'Kidney function', 'Serum creatinine (µmol/L)', 'crea', 0, 'v'), ('egfr_ckdepi2009', 'Kidney function', 'Estimated GFR (CKD-EPI 2009) (mL/min/1.73 m²)', 'eGFR09', 0, 'v'),
 ('urea_mmol_l', 'Kidney function', 'Serum urea (mmol/L)', 'urea', 1, 'v'), ('uric_acid_umol_l', 'Kidney function', 'Serum uric acid (µmol/L)', 'uric', 0, 'v'),
 ('uacr_mg_g', 'Kidney function', 'Urinary albumin-to-creatinine ratio (mg/g)', 'uacr', 1, 'v'), ('albuminuria_category', 'Kidney function', 'KDIGO albuminuria category [calc.]', None, None, 'f'),
 ('sbp_mean', 'Blood pressure and heart rate', 'Systolic blood pressure, mean of three readings (mmHg)', 'sbp', 1, 'v'), ('dbp_mean', 'Blood pressure and heart rate', 'Diastolic blood pressure, mean of three readings (mmHg)', 'dbp', 1, 'v'),
 ('hr_mean', 'Blood pressure and heart rate', 'Heart rate, mean of three readings (beats/min)', 'hr', 1, 'v'), ('pwv_m_s', 'Blood pressure and heart rate', 'Pulse-wave velocity (m/s)', 'pwv', 1, 'v'),
 ('hypertension', f'Coexisting conditions {YN}', 'Hypertension', 'htn_dx', 0, 'v'), ('type2_diabetes', f'Coexisting conditions {YN}', 'Type 2 diabetes', 't2dm', 0, 'v'), ('dyslipidaemia', f'Coexisting conditions {YN}', 'Dyslipidaemia', 'dyslip', 0, 'v'),
 ('cardiovascular_disease', f'Coexisting conditions {YN}', 'Cardiovascular disease (any of the next five) [calc.]', None, 0, 'f'), ('myocardial_infarction', f'Coexisting conditions {YN}', 'Myocardial infarction', 'mi', 0, 'v'),
 ('heart_failure', f'Coexisting conditions {YN}', 'Heart failure', 'hf', 0, 'v'), ('stroke', f'Coexisting conditions {YN}', 'Stroke', 'stroke', 0, 'v'), ('peripheral_arterial_disease', f'Coexisting conditions {YN}', 'Peripheral arterial disease', 'pad', 0, 'v'),
 ('coronary_bypass_surgery', f'Coexisting conditions {YN}', 'Coronary bypass surgery', 'cabg', 0, 'v'), ('atrial_fibrillation', f'Coexisting conditions {YN}', 'Atrial fibrillation', 'af', 0, 'v'),
 ('cardiac_catheterisation', f'Coexisting conditions {YN}', 'Previous cardiac catheterisation', 'cath', 0, 'v'), ('known_kidney_disease', f'Coexisting conditions {YN}', 'Known kidney disease', 'kidney_dx', 0, 'v'),
 ('chronic_lung_disease', f'Coexisting conditions {YN}', 'Chronic lung disease', 'lung', 0, 'v'), ('cancer', f'Coexisting conditions {YN}', 'Cancer', 'cancer', 0, 'v'), ('rheumatoid_arthritis', f'Coexisting conditions {YN}', 'Rheumatoid arthritis', 'ra', 0, 'v'),
 ('gout_or_hyperuricaemia', f'Coexisting conditions {YN}', 'Gout or hyperuricaemia', 'gout', 0, 'v'),
 ('antihypertensive_drugs', f'Medication {YN}', 'Antihypertensive drugs', 'htn_rx', 0, 'v'), ('insulin', f'Medication {YN}', 'Insulin', 'dm_insulin', 0, 'v'), ('oral_glucose_lowering_drugs', f'Medication {YN}', 'Oral glucose-lowering drugs', 'dm_tablets', 0, 'v'),
 ('four_or_more_drugs', f'Medication {YN}', 'Four or more drugs', 'drugs_ge4', 0, 'v'),
 ('haemoglobin_g_dl', 'Laboratory values', 'Haemoglobin (g/dL)', 'hgb', 1, 'v'), ('leukocytes_1e9_l', 'Laboratory values', 'Leukocytes (10⁹/L)', 'wbc', 2, 'v'), ('lymphocytes_1e9_l', 'Laboratory values', 'Lymphocytes (10⁹/L)', 'lymph', 2, 'v'),
 ('potassium_mmol_l', 'Laboratory values', 'Potassium (mmol/L)', 'potassium', 1, 'v'), ('hba1c_pct', 'Laboratory values', 'HbA1c (%)', 'hba1c', 1, 'v'), ('total_cholesterol_mmol_l', 'Laboratory values', 'Total cholesterol (mmol/L)', 'chol', 2, 'v'),
 ('ldl_cholesterol_mmol_l', 'Laboratory values', 'LDL cholesterol (mmol/L)', 'ldl', 2, 'v'), ('hdl_cholesterol_mmol_l', 'Laboratory values', 'HDL cholesterol (mmol/L)', 'hdl', 2, 'v'), ('triglycerides_mmol_l', 'Laboratory values', 'Triglycerides (mmol/L)', 'tg', 2, 'v'),
 ('gait_usual_m_s', 'Physical function', 'Usual gait speed (m/s)', 'gait', 3, 'v'), ('tug_best_s', 'Physical function', 'Timed up-and-go, faster of two trials (s)', 'tug', 0, 'v'), ('chair_rise_5x_s', 'Physical function', 'Five-times chair rise (s)', 'chair5', 2, 'v'),
 ('grip_max_kg', 'Physical function', 'Grip strength, highest value (kg)', 'grip', 1, 'v'), ('grip_women_kg', 'Physical function', 'Grip strength, women (kg) [calc.]', None, 1, 'f'), ('grip_men_kg', 'Physical function', 'Grip strength, men (kg) [calc.]', None, 1, 'f'),
 ('jump_height_max_cm', 'Physical function', 'Jump height, highest of three jumps (cm)', 'jump_cm', 0, 'v'), ('tinetti_total', 'Physical function', 'Tinetti score (0 to 28)', 'tinetti', 0, 'v'),
 ('walking_aid', 'Physical function', f'Walking aid (cane or wheeled walker) {YN}', 'walking_aid', 0, 'v'), ('long_term_care_grade', 'Physical function', f'Long-term care grade {YN}', 'care_level', 0, 'v'),
 ('dxa_fat_pct', 'Body composition and bone density', 'Body fat (%)', 'fat_pct', 1, 'v'), ('dxa_lean_kg', 'Body composition and bone density', 'Lean mass (kg)', 'lean_kg', 1, 'v'),
 ('dxa_hip_left_t', 'Body composition and bone density', 'Hip T-score, left', 'hip_t_left', 1, 'v'), ('dxa_hip_right_t', 'Body composition and bone density', 'Hip T-score, right', 'hip_t_right', 1, 'v'),
 ('dxa_hip_t_lower', 'Body composition and bone density', 'Hip T-score, lower side [calc.]', None, 1, 'f'),
 ('mmse_total', 'Cognition and mood', 'Mini-Mental State Examination score (0 to 30)', 'mmse', 0, 'v'), ('gds15_total', 'Cognition and mood', 'Geriatric Depression Scale score, 15 items (0 to 15)', 'gds15', 0, 'v')]
names = [v[0] for v in V]; assert len(set(names)) == len(names); col = {n: get_column_letter(i + 1) for i, n in enumerate(names)}
A = 'Arial'; F = lambda **k: Font(name=A, size=k.pop('size', 10), **k)
GREY = PatternFill('solid', fgColor='D9D9D9'); YEL = PatternFill('solid', fgColor='FFF2CC'); HEAD = PatternFill('solid', fgColor='F2F2F2'); thin = Side(style='thin', color='808080')
BAND = {'Participant': 'DDDDDD', 'Body size and lifestyle': 'D9EAD3', 'Kidney function': 'CFE2F3', 'Blood pressure and heart rate': 'F4CCCC', f'Coexisting conditions {YN}': 'FCE5CD', f'Medication {YN}': 'FFF2CC',
        'Laboratory values': 'D9D2E9', 'Physical function': 'D0E0E3', 'Body composition and bone density': 'E6E6E6', 'Cognition and mood': 'EAD1DC'}
wrap = Alignment(wrap_text=True, vertical='center', horizontal='center')
wb = Workbook(); ws = wb.active; ws.title = 'Data'; R0, RL, RN, RD = 1, 2, 3, 4
i = 0
while i < len(V):
    j = i
    while j + 1 < len(V) and V[j + 1][1] == V[i][1]: j += 1
    c = ws.cell(row=R0, column=i + 1, value=V[i][1]); c.font = F(bold=True); c.alignment = wrap
    if j > i: ws.merge_cells(start_row=R0, start_column=i + 1, end_row=R0, end_column=j + 1)
    for k in range(i, j + 1): ws.cell(row=R0, column=k + 1).fill = PatternFill('solid', fgColor=BAND[V[i][1]])
    i = j + 1
for i, v in enumerate(V, 1):
    c = ws.cell(row=RL, column=i, value=v[2]); c.font = F(bold=True, size=9); c.alignment = wrap; c.fill = HEAD; c.border = Border(bottom=thin)
    c = ws.cell(row=RN, column=i, value=v[0]); c.font = F(size=8, color='595959'); c.alignment = wrap; c.border = Border(bottom=thin)
    ws.column_dimensions[get_column_letter(i)].width = (11 if i <= 2 else 9) if i <= 4 else min(max(15, len(v[0]) + 3), 28)
ws.row_dimensions[R0].height = 18; ws.row_dimensions[RL].height = 66; ws.row_dimensions[RN].height = 24
fmt = {0: '0', 1: '0.0', 2: '0.00', 3: '0.000'}
def formula(name, r):
    g = lambda n: f'{col[n]}{r}'; m = g('mgfr_indexed_manuscript')
    return {'bmi': f"=ROUND({g('weight_kg')}/({g('height_cm')}/100)^2,1)",
            'kdigo_gfr_category': f'=IF({m}>=90,"G1",IF({m}>=60,"G2",IF({m}>=45,"G3a",IF({m}>=30,"G3b",IF({m}>=15,"G4","G5")))))',
            'albuminuria_category': f'=IF(ISNUMBER({g("uacr_mg_g")}),IF({g("uacr_mg_g")}<30,"A1",IF({g("uacr_mg_g")}<=300,"A2","A3")),"")',
            'cardiovascular_disease': f"=MAX({g('myocardial_infarction')},{g('heart_failure')},{g('stroke')},{g('peripheral_arterial_disease')},{g('coronary_bypass_surgery')})",
            'grip_women_kg': f'=IF({g("sex")}="F",{g("grip_max_kg")},"")', 'grip_men_kg': f'=IF({g("sex")}="M",{g("grip_max_kg")},"")',
            'dxa_hip_t_lower': f'=IF(COUNT({g("dxa_hip_left_t")},{g("dxa_hip_right_t")})=0,"",MIN({g("dxa_hip_left_t")},{g("dxa_hip_right_t")}))'}[name]
row_of = {}
for k, d in enumerate(P.index):
    r = RD + k; row_of[d] = r
    for i, v in enumerate(V, 1):
        c = ws.cell(row=r, column=i); c.font = F(bold=(i == 1)); c.alignment = Alignment(horizontal='left' if i <= 2 else 'center', vertical='center')
        if v[5] == 'f': c.value = formula(v[0], r)
        elif v[3] == '@index': c.value = d
        elif v[3] == '@group': c.value = {'HIGH': 'High mGFR', 'LOW': 'Low mGFR'}[P.loc[d, 'group']]
        else:
            x = P.loc[d, v[3]]
            if pd.isna(x): c.fill = GREY
            else: c.value = x if isinstance(x, str) else (int(x) if v[4] == 0 else float(x))
        if v[4] is not None: c.number_format = fmt[v[4]]
    if d == 'HIGH6':
        for i in range(1, len(V) + 1): ws.cell(row=r, column=i).border = Border(bottom=Side(style='thin', color='BFBFBF'))
# cells whose formula has no input: shown as missing
for d, n in [('LOW5', 'albuminuria_category'), ('HIGH2', 'dxa_hip_t_lower')]: ws[f'{col[n]}{row_of[d]}'].fill = GREY
def note(d, n, text):
    c = ws[f'{col[n]}{row_of[d]}']; c.fill = YEL; cm = Comment(text, 'Note'); cm.width = 320; cm.height = 110; c.comment = cm
note('LOW5', 'mgfr_indexed_manuscript', 'To be checked against the iohexol report: there is no serum creatinine for this participant, and the participant reported that kidney disease had never been diagnosed.')
note('HIGH4', 'mgfr_indexed_manuscript', 'The manuscript uses 88.2; the absolute value stored in the database (116.2 mL/min) with the measured height and weight gives 89.6.')
note('HIGH3', 'chair_rise_5x_s', 'Implausibly short for five rises; to be checked against the force-plate record.')
note('LOW1', 'potassium_mmol_l', 'High value; the export contains no haemolysis index, so the laboratory report should be checked.')
ws.freeze_panes = ws[f'E{RD}']

# ---- sheet Table1: every value is a formula over sheet Data (high-mGFR group rows 4 to 9, low-mGFR group rows 10 to 15)
KEYCOL = {'age': 'age_years', 'weight': 'weight_kg', 'bmi': 'bmi', 'mGFR': 'mgfr_indexed_manuscript', 'crea': 'creatinine_umol_l', 'eGFR09': 'egfr_ckdepi2009', 'urea': 'urea_mmol_l', 'uric': 'uric_acid_umol_l', 'uacr': 'uacr_mg_g',
          'sbp': 'sbp_mean', 'dbp': 'dbp_mean', 'hr': 'hr_mean', 'pwv': 'pwv_m_s', 'hgb': 'haemoglobin_g_dl', 'wbc': 'leukocytes_1e9_l', 'lymph': 'lymphocytes_1e9_l', 'potassium': 'potassium_mmol_l', 'hba1c': 'hba1c_pct',
          'chol': 'total_cholesterol_mmol_l', 'ldl': 'ldl_cholesterol_mmol_l', 'hdl': 'hdl_cholesterol_mmol_l', 'tg': 'triglycerides_mmol_l', 'gait': 'gait_usual_m_s', 'tug': 'tug_best_s', 'chair5': 'chair_rise_5x_s',
          'grip_F': 'grip_women_kg', 'grip_M': 'grip_men_kg', 'jump_cm': 'jump_height_max_cm', 'tinetti': 'tinetti_total', 'fat_pct': 'dxa_fat_pct', 'lean_kg': 'dxa_lean_kg', 'hip_t': 'dxa_hip_t_lower', 'mmse': 'mmse_total', 'gds15': 'gds15_total',
          'alcohol_4wk': 'alcohol_4_per_week', 'living_alone': 'living_alone', 'htn_dx': 'hypertension', 't2dm': 'type2_diabetes', 'dyslip': 'dyslipidaemia', 'cvd': 'cardiovascular_disease', 'mi': 'myocardial_infarction', 'hf': 'heart_failure',
          'stroke': 'stroke', 'pad': 'peripheral_arterial_disease', 'cabg': 'coronary_bypass_surgery', 'af': 'atrial_fibrillation', 'cath': 'cardiac_catheterisation', 'kidney_dx': 'known_kidney_disease', 'lung': 'chronic_lung_disease',
          'cancer': 'cancer', 'ra': 'rheumatoid_arthritis', 'gout': 'gout_or_hyperuricaemia', 'htn_rx': 'antihypertensive_drugs', 'dm_insulin': 'insulin', 'dm_tablets': 'oral_glucose_lowering_drugs', 'drugs_ge4': 'four_or_more_drugs',
          'walking_aid': 'walking_aid', 'care_level': 'long_term_care_grade', 'smoking': 'smoking_status', 'kdigo_g': 'kdigo_gfr_category', 'kdigo_a': 'albuminuria_category'}
DIG = {'age': (1, 0), 'weight': (1, 1), 'bmi': (1, 1), 'mGFR': (1, 1), 'crea': (0, 0), 'eGFR09': (0, 0), 'urea': (1, 1), 'uric': (0, 0), 'sbp': (0, 0), 'dbp': (0, 0), 'hr': (0, 0), 'pwv': (1, 1), 'hgb': (1, 1), 'wbc': (2, 2), 'lymph': (2, 2),
       'potassium': (1, 1), 'hba1c': (1, 1), 'chol': (2, 2), 'ldl': (2, 2), 'hdl': (2, 2), 'tg': (2, 2), 'gait': (2, 2), 'tug': (1, 1), 'chair5': (1, 1), 'grip_F': (1, 1), 'grip_M': (1, 1), 'jump_cm': (0, 0), 'fat_pct': (1, 1), 'lean_kg': (1, 1), 'hip_t': (1, 1)}
# Numbers are turned into text without decimal format codes, because the decimal separator in TEXT() format codes depends on the language
# settings of the program that recalculates the workbook; built this way the strings always carry a decimal point.
def num(X, d):
    if d == 0: return f'SUBSTITUTE(TEXT(ROUND({X},0),"0"),"-","−")'
    R = f'ROUND({X},{d})'
    return f'IF({R}<0,"−","")&INT(ABS({R}))&"."&TEXT(ROUND((ABS({R})-INT(ABS({R})))*{10 ** d},0),"{"0" * d}")'
def rng(key, hi): return f"Data!{col[KEYCOL[key]]}{4 if hi else 10}:{col[KEYCOL[key]]}{9 if hi else 15}"
def cellformula(row, hi):
    key, kind = row.key, row.kind
    if kind == 'msd':
        r = rng(key, hi); d, dr = DIG[key]
        return f'={num(f"AVERAGE({r})", d)}&" ± "&{num(f"STDEV({r})", d)}&" ("&{num(f"MIN({r})", dr)}&" to "&{num(f"MAX({r})", dr)}&")"'
    if kind == 'med':
        r = rng(key, hi); m = f'MEDIAN({r})'
        if key == 'uacr': return f'={num(m, 1)}&" ("&{num(f"MIN({r})", 1)}&" to "&{num(f"MAX({r})", 1)}&")"'
        return f'=IF({m}=INT({m}),{num(m, 0)},{num(m, 1)})&" ("&{num(f"MIN({r})", 0)}&" to "&{num(f"MAX({r})", 0)}&")"'
    if kind == 'count':
        if key == 'women': return f'=COUNTIF(Data!{col["sex"]}{4 if hi else 10}:{col["sex"]}{9 if hi else 15},"F")'
        if ':' in key: k, lev = key.split(':'); return f'=COUNTIF({rng(k, hi)},"{lev}")'
        return f'=COUNTIF({rng(key, hi)},1)'
    return None
wt = wb.create_sheet('Table1')
for i, t in enumerate(['Characteristic', 'High mGFR (n = 6)', 'Low mGFR (n = 6)'], 1):
    c = wt.cell(row=1, column=i, value=t); c.font = F(bold=True); c.alignment = Alignment(horizontal='left' if i == 1 else 'center', vertical='center', wrap_text=True); c.border = Border(top=Side(style='medium'), bottom=thin)
for k, row in enumerate(T.itertuples(), 2):
    a = wt.cell(row=k, column=1, value=row.label); a.alignment = Alignment(horizontal='left', vertical='center', indent=(0 if row.kind == 'section' else 1 + int(row.level)), wrap_text=False)
    a.font = F(bold=(row.kind == 'section'))
    if row.kind == 'section':
        for i in (1, 2, 3): wt.cell(row=k, column=i).fill = HEAD
    for i, hi in ((2, True), (3, False)):
        fml = cellformula(row, hi); c = wt.cell(row=k, column=i); c.font = F(); c.alignment = Alignment(horizontal='center', vertical='center')
        if fml: c.value = fml
last = len(T) + 1
for i in (1, 2, 3): wt.cell(row=last, column=i).border = Border(bottom=Side(style='medium'))
wt.column_dimensions['A'].width = 58; wt.column_dimensions['B'].width = 30; wt.column_dimensions['C'].width = 30; wt.freeze_panes = 'A2'
wb.properties.title = 'Baseline characteristics by participant and by group'; wb.properties.creator = ''
wb.save(OUTFILE)
json.dump(dict(names=names, source={v[0]: v[3] for v in V}, kind={v[0]: v[5] for v in V}), open(f'{OUT}/baseline_workbook_map.json', 'w'))
print('saved', OUTFILE, '| Data:', len(P), 'x', len(V), '| Table1 rows:', len(T), '| formulas in Data:', 12 * sum(v[5] == 'f' for v in V), '| formulas in Table1:', 2 * int((T.high != '').sum()))
