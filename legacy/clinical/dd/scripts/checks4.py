import sys; sys.path.insert(0, '/home/claude/clin/dd/scripts')
from load import *
short = lambda d: d.replace('HIGH', 'H').replace('LOW', 'L')
def cols(prefix): return [c for c in raw.columns if c.startswith(prefix)]
def g(c):
    s = raw[c].copy(); s[(s == '') | s.str.match(MISS)] = np.nan; return s
pd.set_option('display.width', 330); pd.set_option('display.max_columns', 80); pd.set_option('display.max_colwidth', 60)
mods = sorted({'/'.join(c.split('/')[:2]) for c in raw.columns if c.startswith('MEX/')}); print(mods)
for m in [x for x in mods if re.search(r'IOH|IHOX|MGFR', x)]:
    cs = cols(m + '/'); print('\n', m, len(cs)); print([c.split('/')[-1] for c in cs])
def sas(s):
    x = pd.to_numeric(s, errors='coerce'); x[x < -9e9] = np.nan; return pd.Timestamp('1960-01-01') + pd.to_timedelta(x, unit='s')
def hm(t): return t.dt.strftime('%H:%M')
exam = pd.to_datetime(W.set_index('donor')['exam_date']); iox = pd.to_datetime(W.set_index('donor')['iohexol_date'])
I0 = 'MEX/IHOXOL_0/t_ihoxol_0_'; I2 = 'MEX/IOHEX_2/t_iohex_2_'; MG = 'MEX/MGFR/t_mgfr_'
st = sas(g(I0 + 'ihoxol_0_start')); en = sas(g(I0 + 'iohex_0_end')); cm = sas(g(I0 + 'commitdate'))
inj_raw = g(I0 + 'iohex_0_time'); print('raw form of injection time (first chars masked):', inj_raw.str.replace(r'\d', '9', regex=True).unique()[:5])
inj = sas(inj_raw)
d = pd.DataFrame({'day_vs_exam': (st.dt.normalize() - exam).dt.days, 'start': hm(st), 'inject': hm(inj), 'end': hm(en), 'commit': hm(cm),
                  'inj_day_vs_start': (inj.dt.normalize() - st.dt.normalize()).dt.days,
                  'inj-start_min': ((inj - st).dt.total_seconds() / 60).round(1), 'end-inj_min': ((en - inj).dt.total_seconds() / 60).round(1),
                  'allergy_yn': g(I0 + 'allergy_yn'), 'allergy_note': g(I0 + 'allergy_note'), 'excl': g(I0 + 'iohex_0_excl'), 'paracet': g(I0 + 'iohex_0_paracetamol'), 'status': g(I0 + 'iohex_0_status'),
                  'compl': g(I0 + 'iohex_0_compl_yn'), 'timer': g(I0 + 'iohex_0_timer'), 'notes_yn': g(I0 + 'iohex_0_notes_yn'), 'note': g(I0 + 'iohex_0_note')})
d.index = [short(i) for i in d.index]; print(d.to_string())
s2 = sas(g(I2 + 'iohex_2_start')); e2 = sas(g(I2 + 'iohex_2_end'))
d2 = pd.DataFrame({'day_vs_inj': (s2.dt.normalize() - inj.dt.normalize()).dt.days, 'start2': hm(s2), 'end2': hm(e2), 'min_after_inj(start2)': ((s2 - inj).dt.total_seconds() / 60).round(0), 'status2': g(I2 + 'iohex_2_status'),
                   'drink': g(I2 + 'iohex_2_drink'), 'compl2': g(I2 + 'iohex_2_compl_yn'), 'tube': g(I2 + 'iohex2_tube'), 'notes_yn': g(I2 + 'iohex_2_notes_yn'), 'note': g(I2 + 'iohex_2_note'), 'st0_in_2': g(I2 + 'iohex_0_status')})
d2.index = [short(i) for i in d2.index]; print(d2.to_string())
md = sas(g(MG + 'mgfr_date'))
d3 = pd.DataFrame({'mgfr_recorded': g(MG + 'mgfr_mgfr'), 'status': g(MG + 'mgfr_status'), 'note_yn': g(MG + 'mgfr_note_yn'), 'note': g(MG + 'mgfr_note'), 'mgfr_entry_days_after_inj': (md.dt.normalize() - inj.dt.normalize()).dt.days})
d3.index = [short(i) for i in d3.index]; print(d3.to_string())
