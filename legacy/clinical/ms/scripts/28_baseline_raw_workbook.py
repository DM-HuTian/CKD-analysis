# Complete per-participant data behind the NEJM-style baseline table (Table1_baseline_NEJM_style_2026-12-07):
# sheet Data      - one row per participant (HIGH1-LOW6), every characteristic of the table, including the Charlson items and scores;
#                   band row, label row, variable-name row, 12 data rows. Missing = grey; cells with a note = yellow. Derived columns are formulas.
# sheet Variables - one row per column: band, label, value or formula, definition, number of participants with a value in each group (formulas).
# Built from the same sources as 22_baseline_workbook.py plus the Charlson table the user ran on his computer (charlson_with_group_statistics.csv).
import json, sys, pandas as pd, numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
from openpyxl.comments import Comment
OUT = '/home/claude/clin/ms/out'; OUTFILE, CCIFILE = sys.argv[1], sys.argv[2]
P = pd.read_csv(f'{OUT}/table1_per_donor.csv', index_col=0)
FX = pd.DataFrame(json.load(open(f'{OUT}/function_gfr_content.json', encoding='utf-8'))['rows']).set_index('donor'); assert list(FX.index) == list(P.index)
assert np.allclose(FX.dxa_lean_kg.round(1), P.lean_kg, atol=0.051)
P['mgfr_print'] = P.mGFR    # full precision as used in all analyses and in Table 1 (LOW6 holds 31.19, shown as 31.2 by the 0.0 format, as printed in the manuscript)
U = pd.read_csv(CCIFILE, dtype=str).set_index('donor'); U = U.loc[list(P.index)].astype(int)                     # the user's Charlson table (12 participant rows)
for k in ['myocardial_infarction', 'heart_failure', 'peripheral_arterial', 'cerebrovascular', 'dementia', 'chronic_pulmonary', 'connective_tissue', 'peptic_ulcer',
          'mild_liver', 'diabetes', 'diabetes_end_organ', 'solid_tumour', 'leukaemia_lymphoma']:
    P['cci_' + k] = U[k]
YN = '(1 = yes, 0 = no)'; CCI = f'Charlson Comorbidity Index {YN}; points in parentheses'
V = [('donor', 'Participant', 'Participant', '@index', None, 't'), ('group', 'Participant', 'Group', '@group', None, 't'), ('sex', 'Participant', 'Sex (F/M)', 'sex', None, 't'),
 ('age_years', 'Participant', 'Age (years)', 'age', 0, 'v'), ('age_80_or_older', 'Participant', f'Age 80 years or older {YN} [calc.]', None, 0, 'f'),
 ('weight_kg', 'Body size and lifestyle', 'Body weight (kg)', 'weight', 1, 'v'), ('height_cm', 'Body size and lifestyle', 'Height (cm)', 'height', 1, 'v'), ('bmi', 'Body size and lifestyle', 'Body-mass index (kg/m²) [calc.]', None, 1, 'f'),
 ('smoking_status', 'Body size and lifestyle', 'Smoking status (never, former, current)', 'smoking', None, 't'), ('alcohol_4_per_week', 'Body size and lifestyle', f'Alcohol four or more times a week {YN}', 'alcohol_4wk', 0, 'v'),
 ('living_alone', 'Body size and lifestyle', f'Living alone {YN}', 'living_alone', 0, 'v'),
 ('mgfr_indexed_manuscript', 'Kidney function', 'Measured GFR (mL/min/1.73 m²)', 'mgfr_print', 1, 'v'), ('kdigo_gfr_category', 'Kidney function', 'KDIGO GFR category [calc.]', None, None, 'f'),
 ('creatinine_umol_l', 'Kidney function', 'Serum creatinine (µmol/L)', 'crea', 0, 'v'), ('egfr_ckdepi2009', 'Kidney function', 'Estimated GFR (CKD-EPI 2009) (mL/min/1.73 m²)', 'eGFR09', 0, 'v'),
 ('urea_mmol_l', 'Kidney function', 'Serum urea (mmol/L)', 'urea', 1, 'v'), ('uric_acid_umol_l', 'Kidney function', 'Serum uric acid (µmol/L)', 'uric', 0, 'v'),
 ('uacr_mg_g', 'Kidney function', 'Urinary albumin-to-creatinine ratio (mg/g)', 'uacr', 1, 'v'), ('albuminuria_category', 'Kidney function', 'KDIGO albuminuria category [calc.]', None, None, 'f'),
 ('sbp_mean', 'Blood pressure and heart rate', 'Systolic blood pressure, mean of three readings (mmHg)', 'sbp', 1, 'v'), ('dbp_mean', 'Blood pressure and heart rate', 'Diastolic blood pressure, mean of three readings (mmHg)', 'dbp', 1, 'v'),
 ('hr_mean', 'Blood pressure and heart rate', 'Heart rate, mean of three readings (beats/min)', 'hr', 1, 'v'), ('pwv_m_s', 'Blood pressure and heart rate', 'Pulse-wave velocity (m/s)', 'pwv', 1, 'v'),
 ('hypertension', f'Medical history {YN}', 'Hypertension', 'htn_dx', 0, 'v'), ('type2_diabetes', f'Medical history {YN}', 'Type 2 diabetes', 't2dm', 0, 'v'), ('dyslipidaemia', f'Medical history {YN}', 'Dyslipidaemia', 'dyslip', 0, 'v'),
 ('cardiovascular_disease', f'Medical history {YN}', 'Cardiovascular disease (any of the next five) [calc.]', None, 0, 'f'), ('myocardial_infarction', f'Medical history {YN}', 'Myocardial infarction', 'mi', 0, 'v'),
 ('heart_failure', f'Medical history {YN}', 'Heart failure', 'hf', 0, 'v'), ('stroke', f'Medical history {YN}', 'Stroke', 'stroke', 0, 'v'), ('peripheral_arterial_disease', f'Medical history {YN}', 'Peripheral arterial disease', 'pad', 0, 'v'),
 ('coronary_bypass_surgery', f'Medical history {YN}', 'Coronary bypass surgery', 'cabg', 0, 'v'), ('atrial_fibrillation', f'Medical history {YN}', 'Atrial fibrillation', 'af', 0, 'v'),
 ('cardiac_catheterisation', f'Medical history {YN}', 'Previous cardiac catheterisation', 'cath', 0, 'v'), ('known_kidney_disease', f'Medical history {YN}', 'Known kidney disease', 'kidney_dx', 0, 'v'),
 ('chronic_lung_disease', f'Medical history {YN}', 'Chronic lung disease', 'lung', 0, 'v'), ('cancer', f'Medical history {YN}', 'Cancer', 'cancer', 0, 'v'), ('rheumatoid_arthritis', f'Medical history {YN}', 'Rheumatoid arthritis', 'ra', 0, 'v'),
 ('gout_or_hyperuricaemia', f'Medical history {YN}', 'Gout or hyperuricaemia', 'gout', 0, 'v'),
 ('cci_myocardial_infarction', CCI, 'Myocardial infarction (1)', 'cci_myocardial_infarction', 0, 'v'), ('cci_heart_failure', CCI, 'Congestive heart failure (1)', 'cci_heart_failure', 0, 'v'),
 ('cci_peripheral_vascular', CCI, 'Peripheral vascular disease (1)', 'cci_peripheral_arterial', 0, 'v'), ('cci_cerebrovascular', CCI, 'Cerebrovascular disease (1)', 'cci_cerebrovascular', 0, 'v'),
 ('cci_dementia', CCI, 'Dementia (1)', 'cci_dementia', 0, 'v'), ('cci_chronic_pulmonary', CCI, 'Chronic pulmonary disease (1)', 'cci_chronic_pulmonary', 0, 'v'),
 ('cci_connective_tissue', CCI, 'Connective-tissue disease (1)', 'cci_connective_tissue', 0, 'v'), ('cci_peptic_ulcer', CCI, 'Peptic ulcer disease (1)', 'cci_peptic_ulcer', 0, 'v'),
 ('cci_mild_liver', CCI, 'Mild liver disease (1)', 'cci_mild_liver', 0, 'v'), ('cci_diabetes_any', CCI, 'Diabetes, any (not scored itself)', 'cci_diabetes', 0, 'v'),
 ('cci_diabetes_end_organ', CCI, 'Diabetes with end-organ damage (2)', 'cci_diabetes_end_organ', 0, 'v'), ('cci_diabetes_uncomplicated', CCI, 'Diabetes without end-organ damage (1) [calc.]', None, 0, 'f'),
 ('cci_solid_tumour', CCI, 'Any solid tumour (2)', 'cci_solid_tumour', 0, 'v'), ('cci_leukaemia_lymphoma', CCI, 'Leukaemia or lymphoma (2)', 'cci_leukaemia_lymphoma', 0, 'v'),
 ('cci_renal', CCI, 'Moderate or severe renal disease (2) [calc.]', None, 0, 'f'), ('cci_score', CCI, 'Charlson Comorbidity Index, points [calc.]', None, 0, 'f'),
 ('cci_age_points', CCI, 'Age points (50–59: 1, 60–69: 2, 70–79: 3, ≥80: 4) [calc.]', None, 0, 'f'), ('cci_age_adjusted', CCI, 'Age-adjusted Charlson index, points [calc.]', None, 0, 'f'),
 ('antihypertensive_drugs', f'Medication {YN}', 'Antihypertensive drugs', 'htn_rx', 0, 'v'), ('insulin', f'Medication {YN}', 'Insulin', 'dm_insulin', 0, 'v'), ('oral_glucose_lowering_drugs', f'Medication {YN}', 'Oral glucose-lowering drugs', 'dm_tablets', 0, 'v'),
 ('four_or_more_drugs', f'Medication {YN}', 'Four or more drugs', 'drugs_ge4', 0, 'v'),
 ('haemoglobin_g_dl', 'Laboratory values', 'Haemoglobin (g/dL)', 'hgb', 1, 'v'), ('leukocytes_1e9_l', 'Laboratory values', 'Leukocytes (10^9/L)', 'wbc', 2, 'v'), ('lymphocytes_1e9_l', 'Laboratory values', 'Lymphocytes (10^9/L)', 'lymph', 2, 'v'),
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
BAND = {'Participant': 'DDDDDD', 'Body size and lifestyle': 'D9EAD3', 'Kidney function': 'CFE2F3', 'Blood pressure and heart rate': 'F4CCCC', f'Medical history {YN}': 'FCE5CD', CCI: 'F9CB9C',
        f'Medication {YN}': 'FFF2CC', 'Laboratory values': 'D9D2E9', 'Physical function': 'D0E0E3', 'Body composition and bone density': 'E6E6E6', 'Cognition and mood': 'EAD1DC'}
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
ws.row_dimensions[R0].height = 30; ws.row_dimensions[RL].height = 66; ws.row_dimensions[RN].height = 24
fmt = {0: '0', 1: '0.0', 2: '0.00', 3: '0.000'}
def formula(name, r):
    g = lambda n: f'{col[n]}{r}'; m = g('mgfr_indexed_manuscript'); a = g('age_years')
    w1 = ['cci_myocardial_infarction', 'cci_heart_failure', 'cci_peripheral_vascular', 'cci_cerebrovascular', 'cci_dementia', 'cci_chronic_pulmonary', 'cci_connective_tissue',
          'cci_peptic_ulcer', 'cci_mild_liver', 'cci_diabetes_uncomplicated']
    w2 = ['cci_diabetes_end_organ', 'cci_solid_tumour', 'cci_leukaemia_lymphoma', 'cci_renal']
    return {'age_80_or_older': f'=IF({a}>=80,1,0)',
            'bmi': f"=ROUND({g('weight_kg')}/({g('height_cm')}/100)^2,1)",
            'kdigo_gfr_category': f'=IF({m}>=90,"G1",IF({m}>=60,"G2",IF({m}>=45,"G3a",IF({m}>=30,"G3b",IF({m}>=15,"G4","G5")))))',
            'albuminuria_category': f'=IF(ISNUMBER({g("uacr_mg_g")}),IF({g("uacr_mg_g")}<30,"A1",IF({g("uacr_mg_g")}<=300,"A2","A3")),"")',
            'cardiovascular_disease': f"=MAX({g('myocardial_infarction')},{g('heart_failure')},{g('stroke')},{g('peripheral_arterial_disease')},{g('coronary_bypass_surgery')})",
            'cci_diabetes_uncomplicated': f"=IF(AND({g('cci_diabetes_any')}=1,{g('cci_diabetes_end_organ')}=0),1,0)",
            'cci_renal': f"=IF(ISNUMBER({g('creatinine_umol_l')}),IF({g('creatinine_umol_l')}>265,1,0),IF({m}<15,1,0))",
            'cci_score': '=' + '+'.join(g(n) for n in w1) + '+2*(' + '+'.join(g(n) for n in w2) + ')',
            'cci_age_points': f'=IF({a}>=80,4,IF({a}>=70,3,IF({a}>=60,2,IF({a}>=50,1,0))))',
            'cci_age_adjusted': f"={g('cci_score')}+{g('cci_age_points')}",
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
for d, n in [('LOW5', 'albuminuria_category'), ('HIGH2', 'dxa_hip_t_lower')]: ws[f'{col[n]}{row_of[d]}'].fill = GREY     # formula without input: missing
def note(d, n, text):
    c = ws[f'{col[n]}{row_of[d]}']; c.fill = YEL; cm = Comment(text, 'Note'); cm.width = 320; cm.height = 110; c.comment = cm
note('HIGH3', 'chair_rise_5x_s', 'Implausibly short for five rises; to be checked against the force-plate record.')
note('LOW1', 'potassium_mmol_l', 'High value; the export contains no haemolysis index, so the laboratory report should be checked.')
note('HIGH4', 'cci_connective_tissue', 'Answered "don\'t know" to the question on rheumatological disease; scored 0.')
note('LOW5', 'cci_renal', 'No serum creatinine; the renal item is scored from measured GFR below 15 mL/min/1.73 m².')
ws.freeze_panes = ws[f'E{RD}']

# ---- sheet Variables: one row per column of Data
DEF = {'donor': 'Participant label used in all analyses (HIGH1-6, LOW1-6)', 'group': 'High mGFR: measured GFR 60 or more; low mGFR: below 40 mL/min/1.73 m²',
 'age_80_or_older': 'From age', 'bmi': 'Weight in kg divided by the square of height in m', 'smoking_status': 'Cigarettes; study interview',
 'alcohol_4_per_week': 'Study interview', 'living_alone': 'Study interview', 'mgfr_indexed_manuscript': 'Plasma clearance of iohexol, indexed to 1.73 m²; values as in the manuscript',
 'kdigo_gfr_category': 'KDIGO GFR category applied to measured GFR', 'egfr_ckdepi2009': 'CKD-EPI 2009 creatinine equation', 'albuminuria_category': 'KDIGO A1 <30, A2 30-300, A3 >300 mg/g',
 'sbp_mean': 'Mean of three consecutive seated readings', 'dbp_mean': 'Mean of three consecutive seated readings', 'hr_mean': 'Mean of three consecutive seated readings',
 'cardiovascular_disease': 'Any of myocardial infarction, heart failure, stroke, peripheral arterial disease, coronary bypass surgery',
 'cci_myocardial_infarction': 'Interview item mi_1', 'cci_heart_failure': 'Interview item herz_1', 'cci_peripheral_vascular': 'Interview item khk_10', 'cci_cerebrovascular': 'Stroke or other cerebrovascular disease (stroke_1, neuro_1_1)',
 'cci_dementia': 'Interview item neuro_1_15', 'cci_chronic_pulmonary': 'Bronchiectasis, COPD, emphysema or asthma (lunge_1_2, 1_4, 1_5, 1_6)',
 'cci_connective_tissue': 'Rheumatoid arthritis, SLE, polymyositis/dermatomyositis, scleroderma, mixed connective tissue disease (rheum_1_1, 1_5, 1_6, 1_7, 1_9)',
 'cci_peptic_ulcer': 'Interview items gastro_1_5, 1_6', 'cci_mild_liver': 'Chronic hepatitis or cirrhosis (gastro_2_2, 2_8)', 'cci_diabetes_any': 'Interview item diab_1',
 'cci_diabetes_end_organ': 'Diabetes with retinopathy, nephropathy or foot or leg damage (diab_6, 7, 8)', 'cci_diabetes_uncomplicated': 'Diabetes without end-organ damage',
 'cci_solid_tumour': 'Cancer items krebs_1_1 to 1_15 except skin cancer (item 4, type not recorded) and leukaemia (item 9)', 'cci_leukaemia_lymphoma': 'blut_1_2, blut_1_3, krebs_1_9',
 'cci_renal': 'Serum creatinine above 265 µmol/L (3 mg/dL), or measured GFR below 15 where creatinine is missing (original Charlson definition)',
 'cci_score': 'Original weights (Charlson 1987): 1 point for each item marked (1), 2 points for each item marked (2); hemiplegia, moderate or severe liver disease, metastatic solid tumour and AIDS not recorded, scored 0',
 'cci_age_points': 'Charlson 1994', 'cci_age_adjusted': 'Charlson index plus age points', 'four_or_more_drugs': 'Number of different drugs at the interview',
 'antihypertensive_drugs': 'Prescription in the previous 12 months', 'insulin': 'Current treatment of diabetes', 'oral_glucose_lowering_drugs': 'Current treatment of diabetes',
 'total_cholesterol_mmol_l': 'Non-fasting (blood drawn 1.8 to 4.2 hours after the last meal)', 'ldl_cholesterol_mmol_l': 'Non-fasting', 'hdl_cholesterol_mmol_l': 'Non-fasting', 'triglycerides_mmol_l': 'Non-fasting',
 'tug_best_s': 'Faster of two trials', 'chair_rise_5x_s': 'Force plate', 'grip_max_kg': 'Highest of three measurements with each hand', 'jump_height_max_cm': 'Highest of three two-leg jumps on a force plate',
 'tinetti_total': 'Higher is better gait and balance', 'walking_aid': 'Cane or wheeled walker', 'long_term_care_grade': 'Care grade under the German long-term care insurance',
 'dxa_fat_pct': 'Whole-body DXA', 'dxa_lean_kg': 'Whole-body DXA', 'dxa_hip_t_lower': 'Lower of left and right hip T-score', 'mmse_total': 'Higher is better cognitive function',
 'gds15_total': 'Higher is more depressive symptoms'}
wv = wb.create_sheet('Variables')
wv['A1'] = 'Complete per-participant data behind Table 1 (NEJM-style baseline table, 7 December 2026). Internal use.'; wv['A1'].font = F(bold=True, size=11)
wv['A2'] = 'Sheet Data: one row per participant. Grey = missing. Yellow = cell with a note (hover to read). [calc.] = calculated by a formula from other columns. Binary items: 1 = yes, 0 = no.'
wv['A2'].font = F(size=9)
H = ['Column', 'Variable name', 'Band', 'Label', 'Value or formula', 'Definition or source', 'With a value, high mGFR (of 6)', 'With a value, low mGFR (of 6)']
for i, h in enumerate(H, 1):
    c = wv.cell(row=4, column=i, value=h); c.font = F(bold=True, size=9); c.fill = HEAD; c.alignment = Alignment(wrap_text=True, vertical='center'); c.border = Border(bottom=thin)
for k, v in enumerate(V, 5):
    L = col[v[0]]
    vals = [L, v[0], v[1], v[2], 'formula' if v[5] == 'f' else 'value', DEF.get(v[0], ''),
            f'=SUMPRODUCT(--(LEN(Data!{L}4:{L}9)>0))', f'=SUMPRODUCT(--(LEN(Data!{L}10:{L}15)>0))']
    for i, x in enumerate(vals, 1):
        c = wv.cell(row=k, column=i, value=x); c.font = F(size=9); c.alignment = Alignment(wrap_text=i in (3, 4, 6), vertical='top', horizontal='center' if i in (1, 5, 7, 8) else 'left')
for L, w in zip('ABCDEFGH', [8, 28, 26, 40, 10, 70, 12, 12]): wv.column_dimensions[L].width = w
wv.freeze_panes = 'A5'
wb.properties.title = 'Baseline characteristics: complete per-participant data'; wb.properties.creator = ''
wb.save(OUTFILE)
json.dump(dict(names=names, col=col, source={v[0]: v[3] for v in V}, kind={v[0]: v[5] for v in V}, row_of=row_of), open(f'{OUT}/baseline_raw_workbook_map.json', 'w'))
print('saved', OUTFILE, '| Data:', len(P), 'x', len(V), '| formulas in Data:', 12 * sum(v[5] == 'f' for v in V))
