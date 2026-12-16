# Re-verification of each flagged anomaly straight from the raw export. Prints donor labels and values only (no IDs, no dates).
import sys; sys.path.insert(0, '/home/claude/clin/dd/scripts')
from load import *
short = lambda d: d.replace('HIGH', 'H').replace('LOW', 'L')
def cols(prefix): return [c for c in raw.columns if c.startswith(prefix)]
def g(c):
    s = raw[c].copy(); s[(s == '') | s.str.match(MISS)] = np.nan; return s
def gn(c): return pd.to_numeric(g(c), errors='coerce')
def tab(cs, names=None):
    df = pd.DataFrame({(names[i] if names else c.split('/')[-1]): g(c) for i, c in enumerate(cs)}); df.index = [short(i) for i in df.index]; return df
pd.set_option('display.width', 320); pd.set_option('display.max_columns', 60); pd.set_option('display.max_colwidth', 60)

print('== 1. SCHELLONG: all systolic / diastolic / pulse columns')
sc = [c for c in cols('MEX/SCHELLONG') if re.search(r'sys|dia|puls|hr|ps|pd', c.split('/')[-1])]
print([c.split('/')[-1] for c in cols('MEX/SCHELLONG')][:60])
S = 'MEX/SCHELLONG/t_schellong_'
order = ['schellong_rr_lying_1', 'schellong_rr_dias_lying_1', 'pulse_lying_1', 'schellong_rr_lying_2', 'schellong_rr_dias_lying_2', 'pulse_lying_2', 'schellong_rr_lying_3', 'schellong_rr_dias_lying_3', 'pulse_lying_3',
         'schellong_rr_standing1', 'schellong_rr_pd_standing_1', 'schellong_puls_standing1', 'schellong_rr_standing2', 'schellong_rr_pd_standing2', 'schellong_puls_standing2', 'schellong_rr_standing3', 'schellong_rr_pd_standing3', 'schellong_puls_standing3']
nm = ['L1s', 'L1d', 'L1p', 'L2s', 'L2d', 'L2p', 'L3s', 'L3d', 'L3p', 'S1s', 'S1d', 'S1p', 'S2s', 'S2d', 'S2p', 'S3s', 'S3d', 'S3p']
T = tab([S + o for o in order], nm).apply(pd.to_numeric, errors='coerce'); print(T.to_string())
for k in ['L1', 'L2', 'L3', 'S1', 'S2', 'S3']:
    bad = T.index[(T[k + 's'] <= T[k + 'd'])].tolist()
    if bad: print('   systolic <= diastolic in', k, bad)
print('   orthostatic change (standing1 - mean lying) systolic:', (T['S1s'] - T[['L1s', 'L2s', 'L3s']].mean(axis=1)).round(0).to_dict())
print('   status/excl/note_yn:', tab([S + 'schellong_status', S + 'schellong_excl', S + 'schellong_note_yn']).T.to_string())

print('\n== 2. BIA: reactance, resistance, recorded phase angle, implied phase angle')
B = 'MEX/BIAMES/t_biames_'
b = tab([B + 'bia_widerstand50', B + 'bia_reaktanz50', B + 'bia_phasenwinkel'], ['R', 'Xc', 'PA']).apply(pd.to_numeric, errors='coerce')
b['PA_implied'] = np.degrees(np.arctan(b['Xc'] / b['R'])).round(2); b['Xc_implied'] = (b['R'] * np.tan(np.radians(b['PA']))).round(1); print(b.to_string())

print('\n== 3. BP cuff')
P = 'MEX/BLOODPRE/t_bloodpre_'
e = dd('rr_mansch'); print('   dictionary:', e['label'] if e else None, e['values'] if e else None)
print('  ', tab([P + 'rr_mansch']).T.to_string())
