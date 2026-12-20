#!/usr/bin/env python3
# means over the instances of SO, CO, LB of the simulated HDA* and of the
# efficiency 1 / ((1 + CO)(1 + SO)), by p and distribution
#   summary.py <csv files...>
import csv, os, sys, collections
MINA = float(os.environ.get('MINA', '0'))   # least expansions of A*
rows = []
for f in sys.argv[1:]:
    with open(f) as fh:
        for r in csv.DictReader(fh):
            if r.get('dist') in (None, '', 'astar-limit') or r.get('SO') in (None, ''):
                continue
            if float(r['astar']) >= MINA:
                rows.append(r)
inst = collections.defaultdict(set)
for r in rows:
    inst[(r['p'])].add(r['instance'])
# keep the instances on which every distribution ran, for each p
by = collections.defaultdict(dict)
for r in rows:
    by[(r['p'], r['dist'])][r['instance']] = r
dists = []
for r in rows:
    if r['dist'] not in dists:
        dists.append(r['dist'])
for p in sorted({r['p'] for r in rows}, key=int):
    common = set.intersection(*[set(by[(p, d)]) for d in dists if (p, d) in by])
    print(f'p = {p}, {len(common)} instances')
    print(f'  {"dist":12s} {"SO":>7s} {"CO":>6s} {"LB":>6s} {"eff":>6s} {"estCO":>6s} {"estLB":>6s} {"rank":>5s}')
    for d in dists:
        if (p, d) not in by:
            continue
        rs = [by[(p, d)][i] for i in common]
        m = lambda k: sum(float(x[k]) for x in rs) / len(rs)
        eff = sum(1 / ((1 + float(x['CO'])) * (1 + float(x['SO']))) for x in rs) / len(rs)
        rk = [float(x['rank']) for x in rs if x.get('rank')]
        print(f'  {d:12s} {m("SO"):7.3f} {m("CO"):6.3f} {m("LB"):6.3f} {eff:6.3f} {m("estCO"):6.3f} {m("estLB"):6.3f} {sum(rk)/len(rk) if rk else float("nan"):5.0f}')
