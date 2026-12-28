#!/usr/bin/env python3
"""p2stats.py <dynamic.csv> [<p2 dynamic.csv>]: the numbers of HDLPA.tex
at p = 2 of the family dynamic, by the classes of dynamic/analyze.py,
from the first file, or with its rows of HD-LPA* (start fixed) at p = 2
replaced by those of the second (same reps, worlds and changes): the
measures (i) and (ii) of fig:ratios near and far (geometric mean over the
configurations, least and largest value, each the mean over the 5 runs),
the least (i) of the start fixed, the polls (waits) and the coalesced
messages per class."""
import csv, sys, math, collections, statistics as st
def gm(v): return math.exp(sum(map(math.log, v)) / len(v))
def load(p):
    R = list(csv.DictReader(open(p)))
    for r in R:
        for k in r:
            if k in ('world', 'protocol', 'changes', 'algo', 'run'):
                continue
            try: r[k] = float(r[k])
            except ValueError: pass
    return R
R = load(sys.argv[1])
if len(sys.argv) > 2:
    N = load(sys.argv[2])
    key = lambda r: (int(r['rep']), r['world'], r['protocol'], r['changes'],
                     r['algo'], int(r['threads']))
    new = {key(r): r for r in N if r['algo'] == 'hdlpa' and r['threads'] == 2}
    old = [r for r in R if r['algo'] == 'hdlpa' and r['threads'] == 2]
    assert len(new) == len(old) == 160, (len(new), len(old))
    R = [new[key(r)] if key(r) in new else r for r in R]
seq = {(r['world'], r['protocol'], r['changes'], r['algo']): r
       for r in R if r['threads'] == 1}
par = collections.defaultdict(dict)
for r in R:
    if r['threads'] > 1:
        par[int(r['rep'])][(r['world'], r['protocol'], r['changes'],
                            r['algo'], int(r['threads']))] = r
reps = sorted(par)
def classm(rep, cls, p, prot=None):
    V = collections.defaultdict(list); who = []
    for (w, pr, ch, a), s in seq.items():
        if w in ('fig8', 'fig9') or a != ('lpa' if pr == 'fixed' else 'dstarlite'):
            continue
        if cls not in ch or s['expanded'] < 5 or (prot and pr != prot):
            continue
        h = par[rep].get((w, pr, ch, 'hdlpa' if pr == 'fixed' else 'hddstarlite', p))
        if h is None:
            continue
        who.append((w, pr, ch))
        V['i'].append(h['expanded'] / s['expanded'])
        V['ii'].append(s['expanded'] / h['critical'])
        V['polls'].append(h['waits'] / h['expanded'])
        V['merged'].append(h['merged'] / h['sent'] if h['sent'] else 0)
    return who, V
def mr(v): return st.mean(v), min(v), max(v)
out = []
for cls in ('near', 'far'):
    for p in (2, 4):
        for k in ('i', 'ii'):
            # the geometric mean, the least and the largest value of each
            # run, then their means over the runs, as dynamic/analyze.py
            g, lo, hi, wl, wh = [], [], [], [], []
            for r in reps:
                who, V = classm(r, cls, p)
                g.append(gm(V[k])); lo.append(min(V[k])); hi.append(max(V[k]))
                wl.append(' '.join(who[V[k].index(lo[-1])]))
                wh.append(' '.join(who[V[k].index(hi[-1])]))
            out.append((cls, p, k, len(who), st.mean(g), st.mean(lo),
                        '/'.join(sorted(set(wl))), st.mean(hi),
                        '/'.join(sorted(set(wh)))))
        per = collections.defaultdict(list)
        for r in reps:
            who, V = classm(r, cls, p, 'fixed')
            for c, x in zip(who, V['i']):
                per[c].append(x)
        m = {c: st.mean(v) for c, v in per.items()}
        lo = min(m, key=m.get)
        out.append((cls, p, 'least (i), start fixed', len(m), '', m[lo],
                    ' '.join(lo), max(per[lo]), 'largest run of it'))
        for k in ('polls', 'merged'):
            g = [gm(classm(r, cls, p)[1][k]) for r in reps]
            per = collections.defaultdict(list)
            for r in reps:
                who, V = classm(r, cls, p)
                for c, x in zip(who, V[k]):
                    per[c].append(x)
            m = {c: st.mean(v) for c, v in per.items()}
            hi = max(m, key=m.get)
            out.append((cls, p, k, '', st.mean(g), '', '', m[hi],
                        ' '.join(hi) + ' (mean of the 5 runs)'))
w = csv.writer(sys.stdout)
w.writerow(['class', 'p', 'measure', 'configs', 'gm_mean5', 'least',
            'least_config', 'largest', 'largest_config'])
for o in out:
    w.writerow([('%.4g' % x) if isinstance(x, float) else x for x in o])
