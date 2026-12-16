# Print version of Baseline_characteristics_2026-11-20.xlsx: reads both sheets (cached values, number formats, grey fill = missing, cell notes)
# and writes the content of the Word file as JSON. Run with python3 -I; the workbook path is passed as an argument.
import sys, json, re, openpyxl
from decimal import Decimal, ROUND_HALF_UP
XLSX, OUT = sys.argv[1], sys.argv[2]
wb = openpyxl.load_workbook(XLSX, data_only=True); wf = openpyxl.load_workbook(XLSX)
D, DF, T = wb['Data'], wf['Data'], wb['Table1']
GREY = {'FFD9D9D9', '00D9D9D9'}
def fmt(v, nf):
    if v is None or v == '': return ''
    if isinstance(v, str): return v
    m = re.fullmatch(r'0(?:\.(0+))?', nf or '')
    d = len(m.group(1) or '') if m else (0 if float(v).is_integer() else None)
    s = str(v) if d is None else format(Decimal(repr(round(float(v), 10))).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP), 'f')
    return s.replace('-', '−')

# ---- per-participant sheet: one row per variable (transposed), grouped by the bands of row 1
donors = [D.cell(r, 1).value for r in range(4, 16)]; assert donors == [f'HIGH{i}' for i in range(1, 7)] + [f'LOW{i}' for i in range(1, 7)], donors
assert [D.cell(r, 2).value for r in range(4, 16)] == ['High mGFR'] * 6 + ['Low mGFR'] * 6
band_of = {}
for rng in D.merged_cells.ranges:
    if rng.min_row == 1:
        for c in range(rng.min_col, rng.max_col + 1): band_of[c] = D.cell(1, rng.min_col).value
BAND_RENAME = {'Participant': 'Sex and age'}
# cell notes become footnotes; measured GFR is not flagged (the values were checked: the differences came from units)
SYMBOLS = ['*', '†', '‡', '§']; notes = []; flag = {}
for c in range(5, D.max_column + 1):
    for r in range(4, 16):
        cm = DF.cell(r, c).comment
        if cm and D.cell(3, c).value != 'mgfr_indexed_manuscript':
            s = SYMBOLS[len(notes)]; notes.append([s, f"{D.cell(r, 1).value}, {re.sub(r' *\\[calc\\.\\]', '', D.cell(2, c).value)}: {cm.text.strip()}"]); flag[(r, c)] = s
bands, n_missing = [], 0
for c in range(3, D.max_column + 1):                                   # column 1 = participant, column 2 = group (shown in the header)
    label = re.sub(r' *\[calc\.\]', '', D.cell(2, c).value)
    if band_of[c] in ('Coexisting conditions (1 = yes, 0 = no)', 'Medication (1 = yes, 0 = no)'): pass
    vals, miss = [], []
    for r in range(4, 16):
        cell = D.cell(r, c); v = fmt(cell.value, cell.number_format); grey = cell.fill is not None and cell.fill.fill_type == 'solid' and cell.fill.fgColor.rgb in GREY
        is_missing = v == '' and grey; n_missing += is_missing
        vals.append(v + (('^' + flag[(r, c)] + '^') if (r, c) in flag else '')); miss.append(is_missing)
        assert v != '' or grey or D.cell(3, c).value in ('grip_women_kg', 'grip_men_kg'), (label, r)   # an empty cell is either missing (grey) or grip strength of the other sex
    b = BAND_RENAME.get(band_of[c], band_of[c])
    if not bands or bands[-1]['band'] != b: bands.append({'band': b, 'rows': []})
    bands[-1]['rows'].append({'label': label, 'values': vals, 'missing': miss})

# ---- group summary sheet (Table 1): label, indent level, section heading or not
t1 = []
for r in range(2, T.max_row + 1):
    lab, hi, lo = (T.cell(r, c).value for c in (1, 2, 3)); lvl = int(T.cell(r, 1).alignment.indent or 0)
    sec = bool(T.cell(r, 1).font.bold) and hi is None and lo is None
    t1.append({'label': lab, 'level': 0 if sec else lvl, 'kind': 'section' if sec else ('header' if hi is None else 'row'),
               'high': '' if hi is None else str(hi), 'low': '' if lo is None else str(lo)})
# number of participants with a value, for the footnote of Table 1 (variables with fewer than six in a group)
counts = []
for c in range(5, D.max_column + 1):
    key = D.cell(3, c).value
    if key in ('grip_women_kg', 'grip_men_kg', 'dxa_hip_left_t', 'dxa_hip_right_t', 'albuminuria_category', 'kdigo_gfr_category', 'bmi'): continue
    nh = sum(D.cell(r, c).value not in (None, '') for r in range(4, 10)); nl = sum(D.cell(r, c).value not in (None, '') for r in range(10, 16))
    if nh < 6 or nl < 6: counts.append([re.sub(r' *\[calc\.\]', '', D.cell(2, c).value), nh, nl])
C = {'t1_title': 'Table 1. Baseline characteristics of the participants, by measured GFR group', 't1_columns': [T.cell(1, 1).value, T.cell(1, 2).value, T.cell(1, 3).value], 't1_rows': t1,
     'counts': counts, 'data_title': 'Baseline characteristics of each participant', 'donors': donors, 'bands': bands, 'notes': notes, 'n_missing': n_missing}
json.dump(C, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('Table 1 rows:', len(t1), '| per-participant variables:', sum(len(b['rows']) for b in bands), 'in', len(bands), 'bands | missing cells:', n_missing, '| notes:', [n[0] + ' ' + n[1][:60] for n in notes])
print('variables with fewer than six values in a group:'); [print('  ', x) for x in counts]
