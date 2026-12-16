# Decode interview answers with the dictionary; group donors by answer. Usage: decode_int.py block1 block2 ...
import sys; sys.path.insert(0, '/home/claude/clin/dd/scripts')
from load import *
import collections
short = lambda d: d.replace('HIGH', 'H').replace('LOW', 'L')
def show(blocks, maxlab=170):
    for c in [c for c in raw.columns if c.startswith('INT/')]:
        v = c.split('/')[-1][len('t_int_'):]; b = re.split(r'_|\d', re.sub(r'^mvfit_int_', '', v))[0]
        if b not in blocks: continue
        e = dd(v); s = raw[c]; lab = e['label'] if e else '(not in dictionary)'; vl = dict(e['values']) if e else {}
        groups = collections.OrderedDict()
        for d, x in s.items():
            if x == '': key = '∅'
            elif MISS.match(x): key = x
            else:
                k = x[:-2] if re.fullmatch(r'-?\d+\.0', x) else x
                key = f"{k}={vl[k]}" if k in vl else k
            groups.setdefault(key, []).append(short(d))
        if set(groups) <= {'∅'}: continue
        txt = ' | '.join(f"[{k[:60]}] {' '.join(ds)}" for k, ds in groups.items())
        print(f"{v.replace('mvfit_int_', '')}: {lab[:maxlab]}\n      {txt}")
if __name__ == '__main__': show(set(sys.argv[1:]))
