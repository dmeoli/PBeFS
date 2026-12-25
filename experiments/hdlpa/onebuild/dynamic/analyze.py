#!/usr/bin/env python3
"""analyze.py <dynamic.csv> <episode.csv> <kolf.csv> <cg.csv> <diff out>:
every number of the family dynamic of HDLPA.tex, old against new."""
import csv, sys, math, collections, statistics as st
dynp, epp, kop, cgp, outp = sys.argv[1:6]
def gm(v): return math.exp(sum(map(math.log, v)) / len(v))
R = list(csv.DictReader(open(dynp)))
for r in R:
    for k in r:
        if k in ('world', 'protocol', 'changes', 'algo', 'run'): continue
        try: r[k] = float(r[k])
        except: pass
seq = {(r['world'], r['protocol'], r['changes'], r['algo']): r for r in R if r['threads'] == 1}
par = collections.defaultdict(dict)
for r in R:
    if r['threads'] > 1:
        par[int(r['rep'])][(r['world'], r['protocol'], r['changes'], r['algo'], int(r['threads']))] = r
reps = sorted(par)
def classm(rep, cls, p):
    V = collections.defaultdict(list); who = []
    for (w, pr, ch, a), s in seq.items():
        if w in ('fig8', 'fig9') or a != ('lpa' if pr == 'fixed' else 'dstarlite'):
            continue
        if cls not in ch or s['expanded'] < 5:
            continue
        h = par[rep].get((w, pr, ch, 'hdlpa' if pr == 'fixed' else 'hddstarlite', p))
        hd = par[rep].get((w, pr, ch, 'hda', p)); A = seq[(w, pr, ch, 'astar')]
        if h is None or hd is None:
            continue
        who.append((w, pr, ch))
        V['i'].append(h['expanded'] / s['expanded']); V['ii'].append(s['expanded'] / h['critical'])
        V['hda'].append(hd['critical'] / h['critical']); V['astar'].append(A['expanded'] / h['critical'])
        V['sent'].append(h['sent'] / h['expanded']); V['rst'].append(h['restarted_episodes'] / h['episodes'])
        V['mergedfrac'].append(h['merged'] / (h['merged'] + h['sent']) if h['sent'] else 0)
        V['ex_reexp'].append(h['reexpanded']); V['ex_abw'].append(h['aborted_work'])
        V['ex_beyond'].append(h['beyond']); V['ex_excess'].append(h['expanded'] - s['expanded'])
        V['ex_seqreexp'].append(s['reexpanded']); V['ex_aborts'].append(h['aborted'])
        V['ex_hexp'].append(h['expanded']); V['ex_under'].append(h['under']); V['ex_inlined'].append(h['inlined'])
    return who, V
def agg(cls, p, key, f):
    vals = []
    for rep in reps:
        who, V = classm(rep, cls, p)
        if V[key]:
            vals.append(f(V[key], who))
    return vals
def mr(vals):   # mean and range over the repetitions
    return (st.mean(vals), min(vals), max(vals)) if vals else (float('nan'),) * 3
rows = []
def add(where, row, col, old, vals, cause='', fmt='%.4g'):
    m, lo, hi = mr(vals) if isinstance(vals, list) else (vals, vals, vals)
    rel = (m - old) / old if old else float('nan')
    newtxt = fmt % m + ('' if lo == hi else ' [%s, %s]' % (fmt % lo, fmt % hi))
    rows.append(dict(where=where, row=row, column=col, old=old, new=newtxt,
                     rel_change='%.4f' % rel if rel == rel else '',
                     over_1pct=int(abs(rel) > 0.01) if rel == rel else '', likely_cause=cause))
gmf = lambda v, w: gm(v); mn = lambda v, w: min(v); mx = lambda v, w: max(v)
am = lambda v, w: sum(v) / len(v)
OLD = {('near', 4): ((1.93, 1.01, 7.79), (1.94, 0.51, 3.69), 50, 73, 2.98, 4.9),
       ('near', 16): ((1.97, 1.03, 7.78), (6.63, 1.99, 11.2), 71, 250, 3.87, 4.6),
       ('far', 4): ((1.18, 1.04, 1.42), (2.85, 2.32, 3.35), 556, 780, 2.93, 0),
       ('far', 16): ((1.18, 1.04, 1.45), (8.00, 4.00, 11.2), 688, 2190, 3.74, 0)}
for (cls, p), (i, ii, hda, ast, sent, rst) in OLD.items():
    nconf = [len(classm(r, cls, p)[0]) for r in reps]
    add('fig:ratios', f'{cls} p={p}', 'configurations', 29 if cls == 'near' else 17, [float(x) for x in nconf])
    for nm, o, k in (('(i) total work', i, 'i'), ('(ii) seq/load', ii, 'ii')):
        add('fig:ratios', f'{cls} p={p}', nm + ' gm', o[0], agg(cls, p, k, gmf))
        add('fig:ratios', f'{cls} p={p}', nm + ' min', o[1], agg(cls, p, k, mn))
        add('fig:ratios', f'{cls} p={p}', nm + ' max', o[2], agg(cls, p, k, mx))
    add('tab:ratios', f'{cls} p={p}', 'HDA* / load', hda, agg(cls, p, 'hda', gmf))
    add('tab:ratios', f'{cls} p={p}', 'A* / load', ast, agg(cls, p, 'astar', gmf))
    add('tab:ratios', f'{cls} p={p}', 'sent / exp.', sent, agg(cls, p, 'sent', gmf),
        'definition: the archived dyn.csv of 5a199dd gives %s with gm of sent/expanded per configuration' %
        {('near', 4): 3.12, ('near', 16): 3.89, ('far', 4): 2.88, ('far', 16): 3.59}[(cls, p)])
    add('tab:ratios', f'{cls} p={p}', 'restarts %', rst, [100 * x for x in agg(cls, p, 'rst', am)])
    add('text sec:incpaths', f'{cls} p={p}', 'coalescing merged/(merged+sent) %', 1 if p == 16 else 3,
        [100 * x for x in agg(cls, p, 'mergedfrac', gmf)], 'old text: "1 to 3 percent"; archived data give near 5.5/1.6, far 3.5/1.3 (p=4/16)')
    # where the extremes fall
    for k in ('i',):
        who, V = classm(reps[0], cls, p)
        j = max(range(len(V[k])), key=lambda j: V[k][j])
        rows.append(dict(where='text sec:incpaths', row=f'{cls} p={p}', column='argmax (i) rep1',
                         old='', new='%s %s %s' % who[j], rel_change='', over_1pct='', likely_cause=''))
    # item 4: the excess near the path
    if cls == 'near':
        for k, nm in (('ex_excess', 'excess = HD expanded - seq expanded (mean/ep, am over configs)'),
                      ('ex_hexp', 'HD expanded'), ('ex_reexp', 'HD reexpanded'), ('ex_seqreexp', 'seq reexpanded'),
                      ('ex_abw', 'HD aborted_work'), ('ex_aborts', 'HD aborts'), ('ex_beyond', 'HD beyond'),
                      ('ex_under', 'HD under'), ('ex_inlined', 'HD inlined')):
            add('TODO split (new)', f'{cls} p={p}', nm, 0, agg(cls, p, k, am))
# gridworld row of tab:ratios: fig8 and fig9 at p=16
def grid(rep, p):
    V = collections.defaultdict(list)
    for w in ('fig8', 'fig9'):
        ch = '0.006' if w == 'fig8' else '8'
        s = seq[(w, 'fixed', ch, 'lpa')]; A = seq[(w, 'fixed', ch, 'astar')]
        h = par[rep][(w, 'fixed', ch, 'hdlpa', p)]; hd = par[rep][(w, 'fixed', ch, 'hda', p)]
        V['hda'].append(hd['critical'] / h['critical']); V['astar'].append(A['expanded'] / h['critical'])
        V['sent'].append(h['sent'] / h['expanded']); V['rst'].append(h['restarted_episodes'] / h['episodes'])
    return V
for k, o, f in (('hda', 54, gm), ('astar', 38, gm), ('sent', 3.33, gm)):
    add('tab:ratios', 'gridworlds p=16', k, o, [f(grid(r, 16)[k]) for r in reps])
add('tab:ratios', 'gridworlds p=16', 'restarts %', 0.2, [100 * sum(grid(r, 16)['rst']) / 2 for r in reps])
# text numbers
add('text sec:incpaths', 'HDA*/load', 'least (50 to 688)', 50, agg('near', 4, 'hda', gmf))
add('text sec:incpaths', 'HDA*/load', 'largest (50 to 688)', 688, agg('far', 16, 'hda', gmf))
def cfg(rep, w, pr, ch, p, f):
    s = seq[(w, pr, ch, 'lpa' if pr == 'fixed' else 'dstarlite')]
    h = par[rep][(w, pr, ch, 'hdlpa' if pr == 'fixed' else 'hddstarlite', p)]
    return f(s, h)
add('text sec:incpaths', 'brc202d fixed 10:far p=16', '(i) 1.45', 1.45,
    [cfg(r, 'brc202d', 'fixed', '10:far:5', 16, lambda s, h: h['expanded'] / s['expanded']) for r in reps])
add('text sec:incpaths', 'Berlin fixed 1:near p=4', '(i) 7.79', 7.79,
    [cfg(r, 'Berlin_0_512', 'fixed', '1:near:5', 4, lambda s, h: h['expanded'] / s['expanded']) for r in reps])
# samples
S = [('gridworld fig8', 'fig8', 'fixed', '0.006', (199, 16.3, 20.0, 264, 23.5, 3.2)),
     ('Berlin_0_512', 'Berlin_0_512', 'fixed', '100:near:5', (62414, 18022, 6004, 16795, 37685, 2420)),
     ('brc202d', 'brc202d', 'fixed', '100:near:5', (37513, 3761, 3817, 6359, 7000, 467)),
     ('random digraph', 'rgraph:40000:3', 'fixed', '100:near:5', (16934, 4120, 4539, 5548, 6547, 448))]
for nm, w, pr, ch, o in S:
    add('tab:samples', nm, 'A*', o[0], seq[(w, pr, ch, 'astar')]['expanded'], 'deterministic', '%.6g')
    add('tab:samples', nm, 'LPA*', o[1], seq[(w, pr, ch, 'lpa')]['expanded'], 'deterministic', '%.6g')
    add('tab:samples', nm, 'D* Lite', o[2], seq[(w, pr, ch, 'dstarlite')]['expanded'], 'deterministic', '%.6g')
    add('tab:samples', nm, 'HDA* load', o[3], [par[r][(w, pr, ch, 'hda', 16)]['critical'] for r in reps], '', '%.6g')
    add('tab:samples', nm, 'HD-LPA* total', o[4], [par[r][(w, pr, ch, 'hdlpa', 16)]['expanded'] for r in reps], '', '%.6g')
    add('tab:samples', nm, 'HD-LPA* load', o[5], [par[r][(w, pr, ch, 'hdlpa', 16)]['critical'] for r in reps], '', '%.6g')
add('text sec:incpaths', 'Berlin 100 near fixed', 'D* Lite 6004', 6004, seq[('Berlin_0_512', 'fixed', '100:near:5', 'dstarlite')]['expanded'])
add('text sec:incpaths', 'Berlin 100 near fixed', 'LPA* 18022', 18022, seq[('Berlin_0_512', 'fixed', '100:near:5', 'lpa')]['expanded'])
for ch, o in (('10:far:5', 7.37), ('100:far:5', 7.05)):
    add('text sec:incpaths', f'brc202d fixed {ch}', 'LPA*/D* Lite ("6 to 7 times"; archived data %.2f)' % o, o,
        seq[('brc202d', 'fixed', ch, 'lpa')]['expanded'] / seq[('brc202d', 'fixed', ch, 'dstarlite')]['expanded'])
# episodes and costs
inc = ('lpa', 'dstarlite', 'hdlpa', 'hddstarlite')
for rep in reps:
    rr = [r for r in R if (r['threads'] == 1 or int(r['rep']) == rep)]
    ni = sum(r['episodes'] + r['n0'] for r in rr if r['algo'] in inc)
    na = sum(r['episodes'] + r['n0'] for r in rr)
    bad = sum(r['episodes'] - r['ok'] for r in rr)
    add('text sec:incpaths', f'rep {rep}', 'episodes of the incremental searches', 83925, float(ni))
    add('text sec:incpaths', f'rep {rep}', 'episodes with A* and HDA*', 159690, float(na))
    add('text sec:incpaths', f'rep {rep}', 'episodes whose cost differs from A*', 0, float(bad))
w = csv.DictWriter(open(outp, 'w'), ['where', 'row', 'column', 'old', 'new', 'rel_change', 'over_1pct', 'likely_cause'])
w.writeheader(); w.writerows(rows)
print(len(rows))
