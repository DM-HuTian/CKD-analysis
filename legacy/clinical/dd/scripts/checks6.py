import sys; sys.path.insert(0, '/home/claude/clin/dd/scripts')
from load import *
short = lambda d: d.replace('HIGH', 'H').replace('LOW', 'L')
def cols(prefix): return [c for c in raw.columns if c.startswith(prefix)]
def g(c):
    s = raw[c].copy(); s[(s == '') | s.str.match(MISS)] = np.nan; return s
pd.set_option('display.width', 330); pd.set_option('display.max_columns', 80); pd.set_option('display.max_colwidth', 90); pd.set_option('display.max_rows', 300)
skip = r'_start$|_end$|commit|date|examiner|visit_id|obs_id|measure_id|barcode|device'
# free-text notes of every MEX module (no identifiers expected; shown by donor label)
print('== free-text notes in examination modules')
for c in [c for c in raw.columns if c.startswith('MEX/') and re.search(r'note|bemerk|cause_notes|comment|text', c.split('/')[-1]) and not re.search(r'_yn$', c)]:
    s = g(c).dropna()
    s = s[~s.str.fullmatch(r'-?\d+(\.\d+)?')]
    if len(s): print(' ', c.split('/', 1)[1], '|', '; '.join(f"{short(i)}: {v[:120]}" for i, v in s.items()))
print('\n== numeric-only entries in note fields')
for c in [c for c in raw.columns if c.startswith('MEX/') and re.search(r'note', c.split('/')[-1]) and not re.search(r'_yn$', c)]:
    s = g(c).dropna(); s = s[s.str.fullmatch(r'-?\d+(\.\d+)?')]
    if len(s): print(' ', c.split('/', 1)[1], '|', '; '.join(f"{short(i)}: {v}" for i, v in s.items()))
