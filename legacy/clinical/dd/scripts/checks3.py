import sys; sys.path.insert(0, '/home/claude/clin/dd/scripts')
from load import *
short = lambda d: d.replace('HIGH', 'H').replace('LOW', 'L')
def cols(prefix): return [c for c in raw.columns if c.startswith(prefix)]
def g(c):
    s = raw[c].copy(); s[(s == '') | s.str.match(MISS)] = np.nan; return s
def tab(cs, names=None):
    df = pd.DataFrame({(names[i] if names else c.split('/')[-1].replace('t_bloodpre_', '')): g(c) for i, c in enumerate(cs)}); df.index = [short(i) for i in df.index]; return df
pd.set_option('display.width', 320); pd.set_option('display.max_columns', 80); pd.set_option('display.max_colwidth', 70)
P = 'MEX/BLOODPRE/t_bloodpre_'
bp = [c for c in cols('MEX/BLOODPRE') if not re.search(r'start|end|commit|date|examiner|visit_id|obs_id|measure_id|time|zeit', c)]
t = tab(bp); print(t.T.to_string())
print('\nL5 schellong note:', raw.loc['LOW5', 'MEX/SCHELLONG/t_schellong_schellong_note'])
for v in ['rr_mansch', 'rr_armu', 'rr_arm', 'rr_avgrr', 'rr_ps1', 'rr_ps4']:
    e = dd(v); print(v, '->', (e['label'], e['values'][:6]) if e else 'not in dictionary')
