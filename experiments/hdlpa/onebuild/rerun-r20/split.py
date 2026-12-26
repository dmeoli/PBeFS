#!/usr/bin/env python3
"""split.py <dynamic.csv> <episode.csv> <out summary> <out configs>: the
exact split of the expansions of HD-LPA* / HD-D* Lite per episode into
aborted_work, excess_beyond, excess_reexpanded, frozen, excess_lowered and
matched, on the configurations of fig:ratios (maps and digraph, sequential
search of the same direction >= 5 expansions per episode), arithmetic mean
over the configurations of the means per episode, then mean and range over
the 5 repetitions; and the gridworld of fig:episode (10 worlds)."""
import csv, sys, collections, statistics as st
dynp, epp, outs, outc = sys.argv[1:5]
R = list(csv.DictReader(open(dynp)))
K = ['expanded', 'aborted_work', 'excess_beyond', 'excess_reexpanded',
     'frozen', 'excess_lowered', 'matched']
seq = {(r['world'], r['protocol'], r['changes'], r['algo']): r for r in R if r['threads'] == '1'}
rows = []; conf = []
by = collections.defaultdict(lambda: collections.defaultdict(list))
for r in R:
    if r['threads'] == '1' or r['algo'] not in ('hdlpa', 'hddstarlite') or r['world'] in ('fig8', 'fig9'):
        continue
    s = seq[(r['world'], r['protocol'], r['changes'], 'lpa' if r['protocol'] == 'fixed' else 'dstarlite')]
    if float(s['expanded']) < 5:
        continue
    cls = 'near' if 'near' in r['changes'] else 'far'
    v = {k: float(r[k]) for k in K}
    v['seq_expanded'] = float(s['expanded'])
    v['excess'] = v['expanded'] - v['seq_expanded']
    v['residual'] = v['expanded'] - sum(v[k] for k in K[1:])
    v['matched_minus_seq'] = v['matched'] - v['seq_expanded']
    conf.append(dict(rep=r['rep'], cls=cls, threads=r['threads'], world=r['world'],
                     protocol=r['protocol'], changes=r['changes'],
                     **{k: '%.6g' % x for k, x in v.items()}))
    for k, x in v.items():
        by[(cls, int(r['threads']), int(r['rep']))][k].append(x)
M = ['seq_expanded', 'expanded', 'excess', 'matched', 'matched_minus_seq'] + K[1:6] + ['residual']
for cls in ('near', 'far'):
    for p in (2, 4, 8, 16):
        reps = sorted(rp for (c, q, rp) in by if c == cls and q == p)
        if not reps: continue
        n = {len(by[(cls, p, rp)]['expanded']) for rp in reps}
        for k in M:
            vals = [st.mean(by[(cls, p, rp)][k]) for rp in reps]
            rows.append(dict(set=cls, p=p, configurations='/'.join(map(str, sorted(n))), measure=k,
                             mean='%.6g' % st.mean(vals), lo='%.6g' % min(vals), hi='%.6g' % max(vals),
                             share_of_excess=('%.4f' % (st.mean(vals) / st.mean([st.mean(by[(cls, p, rp)]['excess']) for rp in reps]))
                                              if k in K[1:6] else '')))
E = list(csv.DictReader(open(epp)))
L = {r['world']: float(r['expanded_per_ep']) for r in E if r['run'] == 'gw-lpa'}
for p in (4, 16):
    runs = sorted({r['run'] for r in E if r['run'].startswith(f'gw-hdlpa{p}-r')})
    if not runs: continue
    acc = collections.defaultdict(list)
    for n in runs:
        W = [r for r in E if r['run'] == n]
        v = {k: st.mean(float(r[k + '_per_ep']) for r in W) for k in K}
        v['seq_expanded'] = st.mean(L[r['world']] for r in W)
        v['excess'] = v['expanded'] - v['seq_expanded']
        v['residual'] = v['expanded'] - sum(v[k] for k in K[1:])
        v['matched_minus_seq'] = v['matched'] - v['seq_expanded']
        for k, x in v.items(): acc[k].append(x)
    for k in M:
        vals = acc[k]
        rows.append(dict(set='gridworld fig:episode', p=p, configurations='10 worlds', measure=k,
                         mean='%.6g' % st.mean(vals), lo='%.6g' % min(vals), hi='%.6g' % max(vals),
                         share_of_excess=('%.4f' % (st.mean(vals) / st.mean(acc['excess'])) if k in K[1:6] else '')))
w = csv.DictWriter(open(outs, 'w'), ['set', 'p', 'configurations', 'measure', 'mean', 'lo', 'hi', 'share_of_excess'])
w.writeheader(); w.writerows(rows)
w = csv.DictWriter(open(outc, 'w'), list(conf[0].keys())); w.writeheader(); w.writerows(conf)
print(len(rows), len(conf))
