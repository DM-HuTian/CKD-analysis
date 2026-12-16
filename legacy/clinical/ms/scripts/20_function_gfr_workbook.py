# Workbook for the per-participant extract: sheet Data (one row per participant; derived columns are formulas), sheet Missing, sheet Variables.
# All content comes from out/function_gfr_content.json (written by 19_function_gfr_extract.py).
import json, sys
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
from openpyxl.comments import Comment
C = json.load(open('/home/claude/clin/ms/out/function_gfr_content.json', encoding='utf-8')); OUTFILE = sys.argv[1]
V = C['variables']; names = [v['name'] for v in V]; col = {n: get_column_letter(i + 1) for i, n in enumerate(names)}
A = 'Arial'; F = lambda **k: Font(name=A, size=k.pop('size', 10), **k)
GREY = PatternFill('solid', fgColor='D9D9D9'); YEL = PatternFill('solid', fgColor='FFF2CC'); HEAD = PatternFill('solid', fgColor='F2F2F2')
BAND = {'Participant': 'DDDDDD', 'GFR': 'CFE2F3', 'Blood pressure': 'F4CCCC', 'Body size': 'D9EAD3', 'Walking and gait': 'FCE5CD', 'Timed up-and-go': 'FFF2CC', 'Grip strength': 'D9D2E9',
        'Five-times chair rise': 'D0E0E3', 'Tinetti': 'EAD1DC', 'Jump': 'C9DAF8', 'DXA': 'E6E6E6'}
thin = Side(style='thin', color='808080'); wrap = Alignment(wrap_text=True, vertical='center', horizontal='center'); left = Alignment(wrap_text=True, vertical='top', horizontal='left')
wb = Workbook(); ws = wb.active; ws.title = 'Data'
ws['A1'] = 'Function tests, body size, blood pressure and GFR, by participant'; ws['A1'].font = F(bold=True, size=12)
ws['A2'] = ('Source: MV-FIT baseline export of the 12 participants (received November 2026); participant labels as in the manuscript; no study IDs or dates. '
            'Grey cells: not available (reasons in sheet Missing). Yellow cells: value to be checked (see the cell note and sheet Missing). Columns marked "calc." are formulas.')
ws['A2'].font = F(size=9, italic=True); ws['A2'].alignment = Alignment(wrap_text=False)
R0, RL, RN, RD = 4, 5, 6, 7                                    # domain band, label, variable name, first data row
# domain bands
i = 0
while i < len(V):
    j = i
    while j + 1 < len(V) and V[j + 1]['domain'] == V[i]['domain']: j += 1
    c = ws.cell(row=R0, column=i + 1, value=V[i]['domain']); c.font = F(bold=True); c.alignment = wrap
    if j > i: ws.merge_cells(start_row=R0, start_column=i + 1, end_row=R0, end_column=j + 1)
    for k in range(i, j + 1): ws.cell(row=R0, column=k + 1).fill = PatternFill('solid', fgColor=BAND[V[i]['domain']])
    i = j + 1
for i, v in enumerate(V, 1):
    lab = v['label'] + (f" ({v['unit']})" if v['unit'] else '') + (' [calc.]' if v['kind'] == 'f' else '')
    c = ws.cell(row=RL, column=i, value=lab); c.font = F(bold=True, size=9); c.alignment = wrap; c.fill = HEAD; c.border = Border(bottom=thin)
    c = ws.cell(row=RN, column=i, value=v['name']); c.font = F(size=8, color='595959'); c.alignment = wrap; c.border = Border(bottom=thin)
    ws.column_dimensions[get_column_letter(i)].width = (11 if i <= 2 else 9) if i <= 4 else min(max(15, len(v['name']) + 3), 28)
ws.row_dimensions[RL].height = 66; ws.row_dimensions[RN].height = 24; ws.row_dimensions[R0].height = 18
fmt = {0: '0', 1: '0.0', 2: '0.00', 3: '0.000', 4: '0.0000'}
def formula(name, r):
    g = lambda n: f'{col[n]}{r}'
    return {'bsa_dubois_m2': f"=0.007184*{g('weight_kg')}^0.425*{g('height_cm')}^0.725",
            'mgfr_indexed_recalculated': f"=ROUND({g('mgfr_absolute')}*1.73/{g('bsa_dubois_m2')},1)",
            'kdigo_gfr_category': f'=IF({g("mgfr_indexed_manuscript")}>=90,"G1",IF({g("mgfr_indexed_manuscript")}>=60,"G2",IF({g("mgfr_indexed_manuscript")}>=45,"G3a",IF({g("mgfr_indexed_manuscript")}>=30,"G3b",IF({g("mgfr_indexed_manuscript")}>=15,"G4","G5")))))',
            'sbp_mean': f"=ROUND(AVERAGE({g('sbp1')},{g('sbp2')},{g('sbp3')}),1)", 'dbp_mean': f"=ROUND(AVERAGE({g('dbp1')},{g('dbp2')},{g('dbp3')}),1)", 'hr_mean': f"=ROUND(AVERAGE({g('hr1')},{g('hr2')},{g('hr3')}),1)",
            'bmi': f"=ROUND({g('weight_kg')}/({g('height_cm')}/100)^2,1)", 'tug_best_s': f"=MIN({g('tug_trial1_s')},{g('tug_trial2_s')})", 'grip_max_kg': f"=MAX({g('grip_max_left_kg')},{g('grip_max_right_kg')})"}[name]
assert sorted(v['name'] for v in V if v['kind'] == 'f') == sorted(['bsa_dubois_m2', 'mgfr_indexed_recalculated', 'kdigo_gfr_category', 'sbp_mean', 'dbp_mean', 'hr_mean', 'bmi', 'tug_best_s', 'grip_max_kg'])
row_of = {}
for k, rec in enumerate(C['rows']):
    r = RD + k; row_of[rec['donor']] = r
    for i, v in enumerate(V, 1):
        c = ws.cell(row=r, column=i); c.font = F(bold=(i == 1)); c.alignment = Alignment(horizontal='left' if i <= 2 else 'center', vertical='center')
        if v['kind'] == 'f': c.value = formula(v['name'], r)
        elif rec[v['name']] is None: c.fill = GREY
        else: c.value = rec[v['name']]
        if v['decimals'] is not None: c.number_format = fmt[v['decimals']]
    if rec['donor'] == 'HIGH6':
        for i in range(1, len(V) + 1): ws.cell(row=r, column=i).border = Border(bottom=Side(style='thin', color='BFBFBF'))
def note(donor, var, text):
    c = ws[f'{col[var]}{row_of[donor]}']; c.fill = YEL; cm = Comment(text, 'Note'); cm.width = 320; cm.height = 110; c.comment = cm
t5 = 'To be checked against the iohexol report: there is no serum creatinine for this participant, and the participant reported that kidney disease had never been diagnosed.'
for vname in ('mgfr_indexed_manuscript', 'mgfr_absolute', 'mgfr_indexed_recalculated'): note('LOW5', vname, t5)
t4 = 'The manuscript uses 88.2; the absolute value with the measured height and weight gives 89.6. For all other participants the two agree to within 0.1.'
for vname in ('mgfr_indexed_manuscript', 'mgfr_indexed_recalculated'): note('HIGH4', vname, t4)
note('HIGH3', 'chair_rise_5x_s', 'Implausibly short for five rises; to be checked against the force-plate record.')
note('HIGH2', 'dxa_spine_t', 'The sign is probably reversed: a BMD of 1.339 g/cm² corresponds to a T-score of about +1.0.')
ws.freeze_panes = ws[f'E{RD}']
ws.page_setup.orientation = 'landscape'; ws.page_setup.fitToWidth = 1; ws.page_setup.fitToHeight = 0; ws.sheet_properties.pageSetUpPr.fitToPage = True

# ---- sheet Missing
wm = wb.create_sheet('Missing'); r = 1
def title(text):
    global r
    wm.cell(row=r, column=1, value=text).font = F(bold=True, size=11); r += 1
def header(cols):
    global r
    for i, t in enumerate(cols, 1):
        c = wm.cell(row=r, column=i, value=t); c.font = F(bold=True); c.fill = HEAD; c.border = Border(bottom=thin); c.alignment = left
    r += 1
def line(vals):
    global r
    for i, t in enumerate(vals, 1):
        c = wm.cell(row=r, column=i, value=t); c.font = F(); c.alignment = left
    r += 1
lab = {v['name']: v['label'] for v in V}
title('1. Missing values (16 empty cells in sheet Data)'); header(['Domain', 'Variables', 'Participant', 'Status as recorded', 'Recorded reason or comment'])
for m in C['missing']: line([m['domain'], '; '.join(lab[x] for x in m['variables']), m['donor'], m['status'], m['reason']])
r += 1; title('2. Complete for all 12 participants')
line(['Measured GFR (absolute and indexed); blood pressure and heart rate (three readings each); body weight, height and waist circumference; timed up-and-go (two trials); grip strength (three measurements with each hand); '
      'five-times chair rise; Tinetti test; whole-body DXA (body fat, lean mass and bone mineral content).']); wm.merge_cells(start_row=r - 1, start_column=1, end_row=r - 1, end_column=5); wm.row_dimensions[r - 1].height = 44
r += 1; title('3. Values present but to be read with caution'); header(['Participant', 'Item', 'Comment'])
for p, it, cm in C['caution']:
    line([p, it, cm]); wm.merge_cells(start_row=r - 1, start_column=3, end_row=r - 1, end_column=5)
r += 1; title('4. Requested items that the export does not contain'); header(['Item', 'Comment'])
for it, cm in C['notavail']:
    line([it, cm]); wm.merge_cells(start_row=r - 1, start_column=2, end_row=r - 1, end_column=5); wm.row_dimensions[r - 1].height = 44
for i, w in enumerate([24, 44, 22, 44, 62], 1): wm.column_dimensions[get_column_letter(i)].width = w
for rr in range(1, r):
    if wm.row_dimensions[rr].height is None and wm.cell(row=rr, column=1).font.size == 10 and not wm.cell(row=rr, column=1).font.bold: wm.row_dimensions[rr].height = 30

# ---- sheet Variables
wv = wb.create_sheet('Variables'); hd = ['Variable', 'Domain', 'Label', 'Unit', 'Source (module: field)', 'Derivation or comment', 'Described in the data dictionary of 19 Nov 2026', 'In this workbook']
for i, t in enumerate(hd, 1):
    c = wv.cell(row=1, column=i, value=t); c.font = F(bold=True); c.fill = HEAD; c.border = Border(bottom=thin); c.alignment = left
for k, v in enumerate(V, 2):
    for i, t in enumerate([v['name'], v['domain'], v['label'], v['unit'], v['source'], v['derivation'], v['documented'], {'f': 'formula', 'v': 'value', 't': 'text'}[v['kind']]], 1):
        c = wv.cell(row=k, column=i, value=t); c.font = F(); c.alignment = left
for i, w in enumerate([28, 20, 46, 18, 44, 70, 22, 14], 1): wv.column_dimensions[get_column_letter(i)].width = w
wv.row_dimensions[1].height = 42; wv.freeze_panes = 'A2'
wb.properties.title = 'Function tests, body size, blood pressure and GFR by participant'; wb.properties.creator = ''
wb.save(OUTFILE); print('saved', OUTFILE, '|', len(C['rows']), 'participants x', len(V), 'variables | missing rows', len(C['missing']))
