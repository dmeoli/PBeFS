#!/usr/bin/env python3
"""analyze_ep.py <episode.csv> <cg-split.csv> <kolf.csv> <diff.csv>: appends
to diff.csv the numbers of fig:episode, of the gridworld rows of fig:ratios
and of the setting of KoLF04."""
import csv, sys, math, collections, statistics as st
epp, cgp, kop, dp = sys.argv[1:5]
def gm(v): return math.exp(sum(map(math.log, v)) / len(v))
E = list(csv.DictReader(open(epp)))
for r in E:
    for k in list(r):
        if k in ('run', 'mode', 'algo'): continue
        try: r[k] = float(r[k])
        except: pass
def runs(prefix):
    return sorted({r['run'] for r in E if r['run'].startswith(prefix)})
def per_world(run, key='expanded_per_ep'):
    return {int(r['world']): r[key] for r in E if r['run'] == run}
A = per_world('gw-astar'); L = per_world('gw-lpa')
H = {p: [per_world(n) for n in runs(f'gw-hdlpa{p}-r')] for p in (4, 16)}
C = {p: [per_world(n, 'critical_per_ep') for n in runs(f'gw-hdlpa{p}-r')] for p in (4, 16)}
Sn = {p: [per_world(n, 'sent_per_ep') for n in runs(f'gw-hdlpa{p}-r')] for p in (4, 16)}
rows = []
def add(where, row, col, old, new, cause=''):
    if isinstance(new, list):
        m, lo, hi = st.mean(new), min(new), max(new)
        txt = '%.4g' % m + ('' if lo == hi else ' [%.4g, %.4g]' % (lo, hi))
    else:
        m = new; txt = '%.6g' % m
    rel = (m - old) / old if old else float('nan')
    rows.append(dict(where=where, row=row, column=col, old=old, new=txt,
                     rel_change='%.4f' % rel if rel == rel else '',
                     over_1pct=int(abs(rel) > 0.01) if rel == rel else '', likely_cause=cause))
W = sorted(A)
mean10 = lambda d: sum(d[w] for w in W) / len(W)
add('fig:episode(a)', 'A* from scratch', 'expansions/ep', 259.9, mean10(A), 'deterministic')
add('fig:episode(a)', 'A* from scratch', 'least world', 18.7, min(A.values()))
add('fig:episode(a)', 'A* from scratch', 'largest world', 573.0, max(A.values()))
add('fig:episode(a)', 'LPA*', 'expansions/ep', 22.8, mean10(L), 'deterministic')
add('fig:episode(a)', 'LPA*', 'least world', 0.6, min(L.values()))
add('fig:episode(a)', 'LPA*', 'largest world', 55.6, max(L.values()))
TH = 'threads under load (interleaving); default ties of HDLPAStar changed in d0f0c34? see README'
for p, o, lo, hi in ((4, 25.1, 1.3, 59.8), (16, 24.4, 1.2, 57.7)):
    add('fig:episode(a)', f'HD-LPA* p={p}', 'expansions/ep (mean of reps; range over reps)', o, [mean10(h) for h in H[p]])
    wm = {w: st.mean(h[w] for h in H[p]) for w in W}
    add('fig:episode(a)', f'HD-LPA* p={p}', 'least world (mean of reps)', lo, min(wm.values()))
    add('fig:episode(a)', f'HD-LPA* p={p}', 'largest world (mean of reps)', hi, max(wm.values()))
    add('text sec:incpaths', f'HD-LPA* p={p}', 'sent per expansion', 3.0 if p == 4 else 3.8,
        [mean10(s) / mean10(h) for s, h in zip(Sn[p], H[p])])
    big = [w for w in W if L[w] >= 5]
    cm = {w: st.mean(c[w] for c in C[p]) for w in W}
    r1 = [wm[w] / L[w] for w in big]; r2 = [L[w] / cm[w] for w in big]
    OLD = {4: ((1.10587, 1.04677, 1.17241), (2.74785, 2.46705, 3.06643)),
           16: ((1.07835, 1.02676, 1.12142), (6.58675, 5.16791, 7.97277))}[p]
    add('fig:ratios', f'gridworld p={p} ({len(big)} worlds)', '(i) gm', OLD[0][0], gm(r1))
    add('fig:ratios', f'gridworld p={p}', '(i) min', OLD[0][1], min(r1))
    add('fig:ratios', f'gridworld p={p}', '(i) max', OLD[0][2], max(r1))
    add('fig:ratios', f'gridworld p={p}', '(ii) gm', OLD[1][0], gm(r2))
    add('fig:ratios', f'gridworld p={p}', '(ii) min', OLD[1][1], min(r2))
    add('fig:ratios', f'gridworld p={p}', '(ii) max', OLD[1][2], max(r2))
    add('text sec:incpaths', f'gridworld p={p}', '(i) gm per rep (1.11 / 1.08)', 1.11 if p == 4 else 1.08,
        [gm([h[w] / L[w] for w in big]) for h in H[p]])
    apart = {4: ((1.08484, 2.50900), (1.95514, 1.50563)), 16: ((1.09632, 5.10531), (1.88287, 3.16568))}[p]
    for j, w in enumerate(x for x in W if L[x] < 5):
        add('fig:ratios', f'gridworld p={p} hollow world {int(w)}', '(i)', apart[j][0], wm[w] / L[w])
        add('fig:ratios', f'gridworld p={p} hollow world {int(w)}', '(ii)', apart[j][1], L[w] / cm[w])
# callgrind
CG = {r['run']: {k: float(v) for k, v in r.items() if k != 'run'} for r in csv.DictReader(open(cgp))}
tot = {n: sum(r['total_expanded'] for r in E if r['run'] == n) for n in CG}
cgexp = {n: st.mean(r['expanded_per_ep'] for r in E if r['run'] == n) for n in CG}
add('text sec:incpaths', 'callgrind HD-LPA* p=4', 'expansions/ep', 98.7, cgexp['cg-hdlpa4'], 'schedule of callgrind (serialized threads)')
add('text sec:incpaths', 'callgrind HD-LPA* p=16', 'expansions/ep', 87.8, cgexp['cg-hdlpa16'], 'schedule of callgrind (serialized threads)')
ipe = {n: CG[n]['repair'] / tot[n] for n in CG}
nop = {n: (CG[n]['repair'] - CG[n]['polls']) / tot[n] for n in CG}
FL = 'flags: -O3 (now) against -O2 -march=x86-64-v3 -fno-omit-frame-pointer (d4a1c9f), and code changes d4a1c9f..5b25732'
for n, o, onp in (('cg-astar', 2193, 2193), ('cg-lpa', 3492, 3492), ('cg-hdlpa4', 5333, 4633), ('cg-hdlpa16', 11545, 7214)):
    add('fig:episode(b)', n, 'Ir per expansion of the repair', o, ipe[n], FL)
    if n.startswith('cg-hdlpa'):
        add('fig:episode(b)', n, 'Ir per expansion without polls', onp, nop[n], FL)
        add('text sec:incpaths', n, 'polls % of the repair', 13 if '4' == n[-1] else 38,
            100 * CG[n]['polls'] / CG[n]['repair'], FL + '; at -O3 ThreadPool::loop is inlined in _M_run, counted as poll')
mL = mean10(L)
for p, o, onp in ((4, 1.7, 1.5), (16, 3.5, 2.2)):
    n = f'cg-hdlpa{p}'; hm = st.mean(mean10(h) for h in H[p])
    add('text sec:incpaths', f'HD-LPA* p={p}', 'Ir per episode / LPA*', o, ipe[n] * hm / (ipe['cg-lpa'] * mL), FL)
    add('text sec:incpaths', f'HD-LPA* p={p}', 'Ir per episode / LPA* without polls', onp, nop[n] * hm / (ipe['cg-lpa'] * mL), FL)
add('text sec:incpaths', 'A* from scratch', 'Ir per episode / LPA*', 7.0,
    ipe['cg-astar'] * mean10(A) / (ipe['cg-lpa'] * mL), FL)
add('text sec:incpaths', 'A* from scratch',
    'Ir of all the repairs / LPA* (first searches included)', '',
    CG['cg-astar']['repair'] / CG['cg-lpa']['repair'], FL)
K = {r['run']: r for r in csv.DictReader(open(kop))}
a = float(K['kolf-fig8k-astaropenlowg']['expanded']); l = float(K['kolf-fig8k-lpa']['expanded'])
add('text sec:incpaths (KoLF04 setting)', 'A* ties to least g, 1000 worlds', 'expansions/ep', 321.20, a, 'deterministic')
add('text sec:incpaths (KoLF04 setting)', 'LPA*, 1000 worlds', 'expansions/ep', 26.08, l, 'deterministic')
add('text sec:incpaths (KoLF04 setting)', 'A* vs 307.93', 'percent more', 4.3, 100 * (a / 307.93 - 1))
add('text sec:incpaths (KoLF04 setting)', 'LPA* vs 23.71', 'percent more', 10, 100 * (l / 23.71 - 1))
add('text sec:incpaths (KoLF04 setting)', 'standard error', 'percent of the mean (A*, LPA*)', 3,
    [100 * float(K['kolf-fig8k-astaropenlowg']['se_over_worlds']) / a, 100 * float(K['kolf-fig8k-lpa']['se_over_worlds']) / l])
with open(dp, 'a') as f:
    w = csv.DictWriter(f, ['where', 'row', 'column', 'old', 'new', 'rel_change', 'over_1pct', 'likely_cause'])
    w.writerows(rows)
print(len(rows))
