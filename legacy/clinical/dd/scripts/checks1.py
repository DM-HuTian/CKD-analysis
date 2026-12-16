# Systematic checks of the export against the dictionary: codes outside the value lists, year/age fields, filter questions.
import sys; sys.path.insert(0, '/home/claude/clin/dd/scripts')
from load import *
import collections
short = lambda d: d.replace('HIGH', 'H').replace('LOW', 'L')
birth_year = pd.to_datetime(val('INT', 'mvfit_int_ident_05a'), format='%d.%m.%Y', errors='coerce').dt.year; assert birth_year.notna().all()
exam = pd.to_datetime(W.set_index('donor')['exam_date']); exam_year = exam.dt.year; age_now = W.set_index('donor')['age_exam']
covered = [c for c in raw.columns if c.split('/')[0] in ('INT', 'LAB') or c.split('/')[1] in ('SOMATOM', 'BLOODPRE', 'HANDGRIP', 'BIA')]
# ---- 1. coded values outside the dictionary's value list
print('1) values outside the dictionary code list')
n_coded = 0; bad = []
for c in covered:
    mod = '/'.join(c.split('/')[:-1]); v = c.split('/')[-1].replace('t_' + c.split('/')[-2].lower() + '_', '') if '/' in c else c
    e = dd(v)
    if not e or not e['values']: continue
    codes = {a for a, _ in e['values']}
    if not all(re.fullmatch(r'-?\d+', a) for a in codes): continue
    n_coded += 1
    for d, x in raw[c].items():
        if x == '' or MISS.match(x): continue
        k = x[:-2] if re.fullmatch(r'-?\d+\.0', x) else x
        if k not in codes: bad.append((v, short(d), x, sorted(codes, key=int)))
print(f'   coded variables checked: {n_coded}; values outside the list: {len(bad)}')
for b in bad[:40]: print('   ', b)
# ---- 2. "year or age" fields
print('\n2) year-or-age fields (label mentions Jahr / Alter / Seit wann)')
n = 0; odd = []; forms = collections.Counter()
for c in [c for c in raw.columns if c.startswith('INT/')]:
    v = c.split('/')[-1][len('t_int_'):]; e = dd(v)
    if not e or e['values'] or not re.search(r'Jahr|wie alt|Seit wann|Alter an|aufgehört', e['label']): continue
    for d, x in raw[c].items():
        if x == '' or MISS.match(x): continue
        try: f = float(x)
        except ValueError:
            odd.append((v.replace('mvfit_int_', ''), short(d), x, 'not a number')); continue
        n += 1; by = birth_year[d]; ey = exam_year[d]; a = age_now[d]
        if f >= 1900:
            forms['year'] += 1
            if f < by or f > ey: odd.append((v.replace('mvfit_int_', ''), short(d), x, f'year outside lifetime (born {"" if True else by}…exam)'))
        elif f <= 110:
            forms['age'] += 1
            if f > a: odd.append((v.replace('mvfit_int_', ''), short(d), x, f'age above current age {a}'))
        else: odd.append((v.replace('mvfit_int_', ''), short(d), x, 'neither a year nor an age'))
print(f'   values checked: {n} ({dict(forms)}); implausible: {len(odd)}')
for o in odd: print('   ', o)
# ---- 3. filter questions: parent "no" but follow-up answered / parent "yes" without any follow-up
print('\n3) filter questions')
vals = {}
for c in [c for c in raw.columns if c.startswith('INT/')]: vals[c.split('/')[-1][len('t_int_mvfit_int_'):]] = raw[c]
issues = []
for name, s in vals.items():
    m = re.fullmatch(r'([a-z]+_\d+)[a-z]?_(\d+)', name)
    if not m or m.group(1) not in vals: continue
    par = vals[m.group(1)]
    for d in s.index:
        p = par[d]; x = s[d]
        if p in ('0', '0.0') and x not in ('', '.A') and not MISS.match(x) and x not in ('0', '0.0'): issues.append((m.group(1), name, short(d), f'parent=no, child={x}'))
print('   parent "no" but follow-up filled:', len(issues))
for i in issues[:30]: print('   ', i)
