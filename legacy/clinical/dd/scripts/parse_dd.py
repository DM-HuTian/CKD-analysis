# Parse the MV-FIT data dictionaries (pdftotext -layout) into variable / label / value-label tables.
import re, sys, json, csv
def parse(path, wave):
    lines = open(path, encoding='utf-8').read().replace('\x0c', '').split('\n')
    # skip the cover and table of contents: start at the first "Bereich/Variable" header
    start = next(i for i, l in enumerate(lines) if l.startswith('Bereich/Variable'))
    entries = []; cur = None; module = []; label_col = None
    foot = re.compile(r'^MVFIT-\d\s+\d+\s*$')
    for raw in lines[start + 1:]:
        line = raw.replace('\x0c', '')
        if not line.strip() or foot.match(line.strip()) or line.startswith('Bereich/Variable'): continue
        m = re.match(r'^(\S+)(\s{2,})(\S.*)?$', line) if not line.startswith(' ') else None
        if m or (not line.startswith(' ') and re.match(r'^\S+\s*$', line)):
            name = line.split()[0]; rest = (m.group(3) or '') if m else ''
            if m and m.group(3): label_col = len(m.group(1)) + len(m.group(2))
            if re.fullmatch(r'[A-Z][A-Z0-9_]*', name):                 # module / section heading
                module = [x for x in module if x[0] != name][:3] + [(name, rest.strip())]; cur = None; continue
            # value label on the same line as the variable? split at a run of >= 3 spaces followed by "code - "
            vm = re.search(r'\s{3,}(-?\d+|[A-Za-z0-9.]+)\s+-\s+(\S.*)$', rest)
            vals = []
            if vm: vals.append([vm.group(1), vm.group(2).strip()]); rest = rest[:vm.start()]
            cur = {'wave': wave, 'module': ' > '.join(x[0] for x in module), 'variable': name, 'label': rest.strip(), 'values': vals, 'label_col': label_col}
            entries.append(cur); continue
        if cur is None: continue
        ind = len(line) - len(line.lstrip()); txt = line.strip()
        vm = re.match(r'^(-?\d+|[A-Za-z0-9.]{1,6})\s+-\s+(\S.*)$', txt)
        if ind >= (cur['label_col'] or 20) + 18:                         # right-hand column
            if vm: cur['values'].append([vm.group(1), vm.group(2).strip()])
            elif cur['values']: cur['values'][-1][1] += ' ' + txt       # wrapped value label
            else: cur['label'] += ' ' + txt
        else:
            # label continuation; a value label may follow on the same line
            vm2 = re.search(r'\s{3,}(-?\d+|[A-Za-z0-9.]{1,6})\s+-\s+(\S.*)$', line[ind:])
            if vm2: cur['values'].append([vm2.group(1), vm2.group(2).strip()]); txt = line[ind:][:vm2.start()].strip()
            cur['label'] += (' ' if cur['label'] else '') + txt
    for e in entries: e['label'] = re.sub(r'\s+', ' ', e['label']).strip(); e.pop('label_col')
    return entries
if __name__ == '__main__':
    out = []
    for wave, f in [('MVFIT-0', 'out/dd0.txt'), ('MVFIT-1', 'out/dd1.txt')]:
        e = parse(f, wave); out += e
        print(wave, 'entries:', len(e), '| with value labels:', sum(bool(x['values']) for x in e), '| modules:', sorted({x['module'] for x in e})[:12])
    json.dump(out, open('out/dd_parsed.json', 'w'), ensure_ascii=False, indent=0)
    with open('out/dd_parsed.csv', 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh); w.writerow(['wave', 'module', 'variable', 'label', 'values'])
        for x in out: w.writerow([x['wave'], x['module'], x['variable'], x['label'], '; '.join(f'{a}={b}' for a, b in x['values'])])
