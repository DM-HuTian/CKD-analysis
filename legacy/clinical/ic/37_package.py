# Final checks before delivery: no study identifiers or dates in any deliverable; consistency with the numbers reported on 18 November; copy to a fresh staging folder.
import pandas as pd, numpy as np, re, os, shutil, subprocess, hashlib, sys
SRC = 'deliver'; STG = sys.argv[1]
W = pd.read_csv('/home/claude/clin/out/MVFIT_clinical_function_wide.csv', dtype=str); ids = set(W['probanden_id'].dropna().astype(str))
raw = pd.read_csv('/mnt/user-data/attachments/c2335a87-aafc-565f-af88-e47be54d66d6/bedc049b-filtered_patients.csv', dtype=str, keep_default_na=False)
for c in raw.columns:
    if 'pseudo' in c.lower() or c.lower().endswith('_id'): ids |= set(v for v in raw[c].astype(str) if len(v) >= 5)
ids = {i for i in ids if len(i) >= 5}; assert len(ids) >= 12
files = sorted(os.listdir(SRC)); print(files); problems = []
for f in files:
    p = os.path.join(SRC, f)
    if f.endswith('.pdf'): txt = subprocess.run(['pdftotext', '-layout', p, '-'], capture_output=True, text=True).stdout
    elif f.endswith('.png'): txt = ''
    else: txt = open(p, encoding='utf-8').read()
    if any(re.search(r'(?<![0-9A-Za-z.])' + re.escape(i) + r'(?![0-9A-Za-z.])', txt) for i in ids): problems.append((f, 'study identifier'))   # whole tokens only: five digits inside the decimals of a number are not an identifier
    dates = set(re.findall(r'\b(?:19|20)\d{2}-\d{2}-\d{2}\b|\b\d{1,2}\.\d{1,2}\.(?:19|20)\d{2}\b', txt)) - {'2026-11-23', '2026-11-20', '2026-11-18', '2026-11-19'}
    if dates: problems.append((f, f'{len(dates)} date-like strings'))
    if re.search(r'probanden|pseudo_id|geburt|birth', txt, re.I): problems.append((f, 'identifier field name'))
    raw_bytes = open(p, 'rb').read()
    if f.endswith(('.pdf', '.png')) and any(i.encode() in raw_bytes for i in ids): problems.append((f, 'study identifier in bytes'))
R = pd.read_csv(f'{SRC}/immune_clinical_correlations.csv'); g = lambda i, k: R[(R.immune == i) & (R.clinical == k)].iloc[0]
chk = [('naive_CD8', 'performance_score', 'rho', 0.40), ('naive_CD8', 'performance_score', 'rho_given_mGFR', 0.13), ('TE_CD8', 'performance_score', 'rho', -0.43), ('Monocytes', 'age', 'rho', 0.56), ('Monocytes', 'performance_score', 'rho', -0.46),
       ('naive_CD8', 'mGFR', 'rho', 0.69), ('naive_CD4', 'mGFR', 'rho', 0.62), ('naive_CD8', 'age', 'rho', -0.38), ('naive_CD8', 'mGFR', 'rho_leave_one_out_weakest', 0.59)]
for i, k, c, v in chk:
    if abs(g(i, k)[c] - v) > 0.0051: problems.append((i, k, c, round(float(g(i, k)[c]), 3), 'differs from the value reported earlier', v))
print('checks against earlier reports:', len(chk), '| problems:', problems)
if problems: sys.exit(1)
assert not os.path.exists(STG), 'staging folder exists already'; os.makedirs(STG)
for f in files: shutil.copy(os.path.join(SRC, f), os.path.join(STG, f)); print(hashlib.md5(open(os.path.join(STG, f), 'rb').read()).hexdigest(), os.path.getsize(os.path.join(STG, f)), f)
