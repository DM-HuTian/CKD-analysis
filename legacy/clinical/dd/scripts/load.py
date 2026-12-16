# Shared loader: raw export (12 donors, labelled HIGH1..LOW6), dictionary, helpers. No identifiers are printed.
import pandas as pd, json, re, numpy as np
RAW = '/mnt/user-data/attachments/c2335a87-aafc-565f-af88-e47be54d66d6/bedc049b-filtered_patients.csv'
W = pd.read_csv('/home/claude/clin/out/MVFIT_clinical_function_wide.csv', dtype={'probanden_id': str})
raw = pd.read_csv(RAW, dtype=str, keep_default_na=False); raw = raw[[c for c in raw.columns if not c.startswith('working_files/')]]
raw = raw.set_index('pseudo_id').loc[W['probanden_id']].reset_index(drop=True); raw.index = W['donor'].values
DD = json.load(open('/home/claude/clin/dd/out/dd_parsed.json')); D0 = {x['variable']: x for x in DD if x['wave'] == 'MVFIT-0'}; D1 = {x['variable']: x for x in DD if x['wave'] == 'MVFIT-1'}
def dd(v): return D0.get(v) or D1.get(v)
MISS = re.compile(r'^\.[A-Z_]?$')
def col(module, var):
    c = [x for x in raw.columns if x.startswith(module + '/') and (x.endswith('_' + var) and x.split('/')[-1] == 't_' + module.split('/')[-1].lower() + '_' + var)]
    return c[0] if c else None
def val(module, var):
    c = col(module, var); s = raw[c].copy(); s[(s == '') | s.str.match(MISS)] = np.nan; return s
def num(module, var): return pd.to_numeric(val(module, var), errors='coerce')
