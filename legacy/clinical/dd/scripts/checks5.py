import sys; sys.path.insert(0, '/home/claude/clin/dd/scripts')
from load import *
short = lambda d: d.replace('HIGH', 'H').replace('LOW', 'L')
def cols(prefix): return [c for c in raw.columns if c.startswith(prefix)]
def g(c):
    s = raw[c].copy(); s[(s == '') | s.str.match(MISS)] = np.nan; return s
def tab(cs, strip):
    df = pd.DataFrame({c.split('/')[-1].replace(strip, ''): g(c) for c in cs}); df.index = [short(i) for i in df.index]; return df
pd.set_option('display.width', 330); pd.set_option('display.max_columns', 80); pd.set_option('display.max_colwidth', 80); pd.set_option('display.max_rows', 300)
skip = r'start|end$|commit|date|examiner|visit_id|obs_id|measure_id|barcode'
so = [c for c in cols('MEX/SOMATOM/') if not re.search(skip, c.split('/')[-1])]
print(tab(so, 't_somatom_').T.to_string())
for c in so:
    v = c.split('/')[-1].replace('t_somatom_', ''); e = dd(v); print(f"  {v}: {(e['label'][:90], e['values'][:4]) if e else 'NOT IN DICTIONARY'}")
