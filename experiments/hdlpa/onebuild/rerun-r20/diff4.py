#!/usr/bin/env python3
"""diff4.py <diff of the 33acca4 rerun> <diff new (analyze.py + analyze_ep.py)> <out>:
paper, 5b25732, 33acca4 and the new build side by side, with the change of
the new value against 5b25732 and against 33acca4 (relative change of the
means, and whether the ranges overlap)."""
import csv, re, sys
old, new, outp = sys.argv[1:4]
def parse(s):
    s = (s or '').strip()
    m = re.match(r'^([-+0-9.eE]+|nan)(?: \[([-+0-9.eE]+), ([-+0-9.eE]+)\])?$', s)
    if not m: return None
    v = float(m[1]); return (v, float(m[2]) if m[2] else v, float(m[3]) if m[3] else v)
O = {(r['where'], r['row'], r['column']): r for r in csv.DictReader(open(old))}
out = []
for r in csv.DictReader(open(new)):
    k = (r['where'], r['row'], r['column']); o = O.get(k, {})
    a, b, n = parse(o.get('5b25732')), parse(o.get('rerun')), parse(r['new'])
    def cmp(x):
        if x is None or n is None: return '', ''
        rel = (n[0] - x[0]) / x[0] if x[0] else (0.0 if n[0] == 0 else float('inf'))
        dis = 'disjoint' if (n[2] < x[1] or n[1] > x[2]) else ('overlap' if (x[1] != x[2] or n[1] != n[2]) else 'single')
        return '%.4f' % rel, dis
    ra, da = cmp(a); rb, db = cmp(b)
    flag = ''
    for rel, dis in ((ra, da), (rb, db)):
        if rel and (abs(float(rel)) > 0.01 or (dis == 'disjoint' and '[' in (r['new'] + str(o.get('rerun'))))):
            flag = 'CHANGED'
    out.append(dict(where=k[0], row=k[1], column=k[2], paper=r['old'], **{'5b25732': o.get('5b25732', ''), '33acca4': o.get('rerun', '')},
                    new=r['new'], rel_vs_5b25732=ra, ranges_vs_5b25732=da, rel_vs_33acca4=rb, ranges_vs_33acca4=db, flag=flag))
w = csv.DictWriter(open(outp, 'w'), list(out[0].keys())); w.writeheader(); w.writerows(out)
print(len(out), sum(1 for x in out if x['flag']))
