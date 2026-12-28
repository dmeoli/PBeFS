#!/usr/bin/env python3
"""coalescing.py [--fix]: the rows "coalescing merged/sent %" of
rerun-r20/diff-dynamic.csv, rerun-33acca4/dynamic/diff-dynamic.csv and
rerun-r20/README-diff.md against the share recomputed from the three
dynamic.csv (5b25732: dynamic/, 33acca4: rerun-33acca4/dynamic/, new:
rerun-r20/). At 05aad4f HDLPAStar::Worker::send() counts sent before the
outbox merges a Relax, so sent includes the merged messages and the share
is merged / sent. Per repetition, the geometric mean over the
configurations of the class in which LPA* (D* Lite) expands at least 5
states per episode, as analyze.py; then the mean and range over the
repetitions. Without --fix it fails on any row that differs."""
import csv, math, collections, os, re, sys

H = os.path.dirname(os.path.abspath(__file__))
OB = os.path.dirname(H)
COL = 'coalescing merged/sent %'

def share(path):
    R = list(csv.DictReader(open(path)))
    for r in R:
        for k in r:
            try: r[k] = float(r[k])
            except ValueError: pass
    seq = {(r['world'], r['protocol'], r['changes'], r['algo']): r
           for r in R if r['threads'] == 1}
    par = collections.defaultdict(dict)
    for r in R:
        if r['threads'] > 1:
            par[int(r['rep'])][(r['world'], r['protocol'], r['changes'],
                                r['algo'], int(r['threads']))] = r
    out = {}
    for cls in ('near', 'far'):
        for p in (4, 16):
            vals = []
            for rep in sorted(par):
                v = []
                for (w, pr, ch, a), s in seq.items():
                    if w in ('fig8', 'fig9') or \
                       a != ('lpa' if pr == 'fixed' else 'dstarlite'):
                        continue
                    if cls not in ch or s['expanded'] < 5:
                        continue
                    h = par[rep].get((w, pr, ch, 'hdlpa' if pr == 'fixed'
                                      else 'hddstarlite', p))
                    if h is None or (w, pr, ch, 'hda', p) not in par[rep]:
                        continue
                    v.append(h['merged'] / h['sent'])
                if v:
                    vals.append(100 * math.exp(sum(map(math.log, v)) / len(v)))
            out['%s p=%d' % (cls, p)] = (sum(vals) / len(vals), min(vals),
                                         max(vals))
    return out

def txt(m):
    return '%.4g [%.4g, %.4g]' % m

def num(s):
    return [float(x) for x in re.findall(r'[-+]?[0-9.]+(?:e[-+]?[0-9]+)?', s)]

def rel(n, o):
    return '%.4f' % ((n[0] - o[0]) / o[0])

def ranges(n, o):
    return 'disjoint' if (n[2] < o[1] or n[1] > o[2]) else 'overlap'

S = {k: share(os.path.join(OB, d, 'dynamic.csv')) for k, d in
     (('5b25732', 'dynamic'), ('33acca4', 'rerun-33acca4/dynamic'),
      ('new', 'rerun-r20'))}
fix = '--fix' in sys.argv[1:]
bad = []

def csvfile(path, cols):
    rows = list(csv.DictReader(open(path, newline='')))
    names = list(rows[0].keys())
    for r in rows:
        if r['column'] != COL:
            continue
        want = {c: txt(S[k][r['row']]) for c, k in cols.items()}
        if '5b25732' in want and 'new' in cols.values():
            o, b, n = (S[k][r['row']] for k in ('5b25732', '33acca4', 'new'))
            want.update(rel_vs_5b25732=rel(n, o), ranges_vs_5b25732=ranges(n, o),
                        rel_vs_33acca4=rel(n, b), ranges_vs_33acca4=ranges(n, b))
        elif 'rerun_in_5b25732_range' in r:
            o, b = S['5b25732'][r['row']], S['33acca4'][r['row']]
            want['rerun_in_5b25732_range'] = 'NO' if ranges(b, o) == 'disjoint' \
                else 'yes'
        for c, v in want.items():
            if r[c] != v:
                bad.append('%s: %s %s: %s, not %s' % (os.path.relpath(path, OB),
                                                     r['row'], c, r[c], v))
                r[c] = v
    if fix:
        with open(path, 'w', newline='') as f:
            w = csv.DictWriter(f, names, lineterminator='\r\n')
            w.writeheader(); w.writerows(rows)

csvfile(os.path.join(H, 'diff-dynamic.csv'),
        {'5b25732': '5b25732', '33acca4': '33acca4', 'new': 'new'})
csvfile(os.path.join(OB, 'rerun-33acca4', 'dynamic', 'diff-dynamic.csv'),
        {'5b25732': '5b25732', 'rerun': '33acca4'})

md = os.path.join(H, 'README-diff.md')
L = open(md).read().split('\n')
for i, l in enumerate(L):
    c = [x.strip() for x in l.split('|')]
    if len(c) > 8 and c[3] == COL:
        o, b, n = (S[k][c[2]] for k in ('5b25732', '33acca4', 'new'))
        c[5], c[6], c[7] = txt(o), txt(b), txt(n)
        c[8] = '%+.1f%%' % (100 * (n[0] - b[0]) / b[0])
        new = '| ' + ' | '.join(c[1:-1]) + ' |'
        if new != l:
            bad.append('README-diff.md: %s' % c[2])
            L[i] = new
if fix:
    open(md, 'w').write('\n'.join(L))

for b in bad:
    print(b)
for k in ('near p=4', 'near p=16', 'far p=4', 'far p=16'):
    print(k, ' '.join('%s %s' % (s, txt(S[s][k])) for s in S))
sys.exit(1 if bad and not fix else 0)
