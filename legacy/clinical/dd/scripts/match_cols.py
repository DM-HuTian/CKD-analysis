# Match the columns of the clinical export against the dictionary variables.
import pandas as pd, json, re, collections
RAW = '/mnt/user-data/attachments/c2335a87-aafc-565f-af88-e47be54d66d6/bedc049b-filtered_patients.csv'
raw = pd.read_csv(RAW, dtype=str, keep_default_na=False)
cols = [c for c in raw.columns if not c.startswith('working_files/') and c != 'pseudo_id']
dd = json.load(open('out/dd_parsed.json')); names = collections.defaultdict(set)
for x in dd: names[x['variable']].add(x['wave'])
rows = []
for c in cols:
    parts = c.split('/'); last = parts[-1]; mod = '/'.join(parts[:-1])
    table = parts[-2].lower() if len(parts) >= 2 else ''
    var = last[len('t_' + table + '_'):] if last.startswith('t_' + table + '_') else re.sub(r'^t_[a-z0-9]+_', '', last)
    rows.append({'column': c, 'module': mod, 'variable': var, 'in_dd': ','.join(sorted(names.get(var, []))), 'n_nonempty': int((raw[c] != '').sum())})
m = pd.DataFrame(rows); m.to_csv('out/columns_vs_dictionary.csv', index=False)
print('data columns:', len(m), '| matched to a dictionary variable:', int((m.in_dd != '').sum()))
g = m.groupby('module').agg(n=('column', 'size'), matched=('in_dd', lambda s: int((s != '').sum())), with_data=('n_nonempty', lambda s: int((s > 0).sum()))); print(g.to_string())
ddv = set(names); datav = set(m.variable)
print('\ndictionary variables not in the export:', len(ddv - datav), '| MVFIT-0 only:', sum(1 for v in ddv - datav if names[v] == {'MVFIT-0'}), '| MVFIT-1 only:', sum(1 for v in ddv - datav if names[v] == {'MVFIT-1'}))
print('waves of matched variables:', collections.Counter(m.in_dd[m.in_dd != '']))
