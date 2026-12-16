# Checks the baseline workbook after recalculation: every cell of sheet Data against the per-participant values behind Table 1,
# and every formula result of sheet Table1 against the delivered table (same strings as the Word version).
import json, sys, pandas as pd, numpy as np
from openpyxl import load_workbook
p = sys.argv[1]; OUT = '/home/claude/clin/ms/out'
P = pd.read_csv(f'{OUT}/table1_per_donor.csv', index_col=0); T = pd.read_csv(f'{OUT}/Table1_baseline_characteristics.csv', dtype=str, keep_default_na=False)
FX = pd.DataFrame(json.load(open(f'{OUT}/function_gfr_content.json', encoding='utf-8'))['rows']).set_index('donor')
mp = json.load(open(f'{OUT}/baseline_workbook_map.json')); names = mp['names']
wv = load_workbook(p, data_only=True); wf = load_workbook(p); ws = wv['Data']; wsf = wf['Data']
assert [ws.cell(row=3, column=i).value for i in range(1, ws.max_column + 1)] == names and ws.max_row == 15 and wf.sheetnames == ['Data', 'Table1']
exp = {'bmi': P.bmi, 'kdigo_gfr_category': P.kdigo_g, 'albuminuria_category': P.kdigo_a, 'cardiovascular_disease': P.cvd, 'grip_women_kg': P.grip.where(P.sex == 'F'), 'grip_men_kg': P.grip.where(P.sex == 'M'), 'dxa_hip_t_lower': P.hip_t,
       'mgfr_indexed_manuscript': P.mGFR.round(1), 'group': P.group.map({'HIGH': 'High mGFR', 'LOW': 'Low mGFR'}), 'donor': pd.Series(P.index, index=P.index)}
bad = 0; nform = 0; nmiss = 0
for k, d in enumerate(P.index):
    for i, n in enumerate(names, 1):
        v = ws.cell(row=4 + k, column=i).value; f = wsf.cell(row=4 + k, column=i); nform += isinstance(f.value, str) and str(f.value).startswith('=')
        e = exp[n][d] if n in exp else P.loc[d, mp['source'][n]]
        if pd.isna(e):
            nmiss += 1
            na = n in ('grip_women_kg', 'grip_men_kg')                      # not applicable to the other sex: empty, without the grey fill of a missing value
            if v not in (None, '') or (f.fill.fgColor.rgb != '00D9D9D9') != na: bad += 1; print('missing-cell problem', n, d, repr(v), f.fill.fgColor.rgb)
        elif isinstance(e, str):
            if v != e: bad += 1; print('DIFF', n, d, repr(v), repr(e))
        elif v is None or v == '' or abs(float(v) - float(e)) > 1e-9: bad += 1; print('DIFF', n, d, repr(v), repr(e))
print(f'Data: {12 * len(names)} cells, {nform} formulas, {nmiss} missing, problems {bad}')
wt = wv['Table1']; wtf = wf['Table1']; bad2 = 0; n2 = 0
assert [wt.cell(row=1, column=i).value for i in (1, 2, 3)] == ['Characteristic', 'High mGFR (n = 6)', 'Low mGFR (n = 6)']
for k, row in enumerate(T.itertuples(), 2):
    assert wt.cell(row=k, column=1).value == row.label
    for i, e in ((2, row.high), (3, row.low)):
        v = wt.cell(row=k, column=i).value
        if e == '':
            if v is not None: bad2 += 1; print('unexpected value', row.label, v)
            continue
        n2 += 1; s = str(int(v)) if isinstance(v, (int, float)) else v
        if s != e: bad2 += 1; print('DIFF', row.label, '| workbook:', repr(s), '| table:', repr(e))
        assert isinstance(wtf.cell(row=k, column=i).value, str) and wtf.cell(row=k, column=i).value.startswith('=')
print(f'Table1: {n2} formula cells compared with the delivered table, problems {bad2}')
print('fonts:', {c.font.name for s_ in wf for r in s_.iter_rows() for c in r if c.value is not None}, '| notes:', sum(1 for r in wsf.iter_rows() for c in r if c.comment), '| freeze:', wsf.freeze_panes, wtf.freeze_panes)
sys.exit(1 if bad + bad2 else 0)
