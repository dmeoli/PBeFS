#!/usr/bin/env python3
# CZ:AZ against AZ and the other distributions on the sets of fig:gf2, from
# the outputs of gf2sim (runs/gf2 of the queue of jobs.txt): by set and p,
# the mean efficiency 1 / ((1 + CO)(1 + SO)) over the instances on which
# every distribution ran (a later file of the same instance wins, as in
# summary.py), its least and largest value, and the instances on which
# CZ:AZ is above, equal to (within 0.0005) and below AZ
#   compare.py <runs/gf2> > compare.txt
import csv, sys, glob, collections
R = sys.argv[1]
SETS = [('15-puzzle', ['sim15/tiles15-*.out'], 0),
        ('24-puzzle walks', ['out/tiles24-*.out', 'out2/tiles24-*.out'], 0),
        ('planning', ['out/planning-*.out'], 1000),
        ('grids', ['out2/grid4-*.out'], 0),
        ('alignments', ['out/msa-BB*.out', 'out/msa-dif3.tfa.out',
                        'out2/msa-*.out'], 0)]
for name, pats, mina in SETS:
    by = collections.defaultdict(dict)
    dists = []
    for pat in pats:
        for f in sorted(glob.glob(f'{R}/{pat}')):
            for r in csv.DictReader(open(f)):
                if r.get('dist') in (None, '', 'astar-limit') or \
                   r.get('SO') in (None, ''):
                    continue
                if float(r['astar']) < mina:
                    continue
                by[(r['p'], r['dist'])][r['instance']] = r
                if r['dist'] not in dists:
                    dists.append(r['dist'])
    for p in sorted({k[0] for k in by}, key=int):
        ds = [d for d in dists if (p, d) in by]
        common = set.intersection(*[set(by[(p, d)]) for d in ds])
        eff = {d: {i: 1 / ((1 + float(by[(p, d)][i]['CO'])) *
                           (1 + float(by[(p, d)][i]['SO'])))
                   for i in common} for d in ds}
        print(f'{name}, p = {p}, {len(common)} instances')
        for d in ds:
            v = list(eff[d].values())
            print(f'  {d:9s} {sum(v) / len(v):.3f}  [{min(v):.3f}, '
                  f'{max(v):.3f}]')
        if 'CZ:AZ' in eff and 'AZ' in eff:
            dif = [eff['CZ:AZ'][i] - eff['AZ'][i] for i in common]
            print(f'  CZ:AZ - AZ: above {sum(x > 5e-4 for x in dif)}, '
                  f'equal {sum(abs(x) <= 5e-4 for x in dif)}, '
                  f'below {sum(x < -5e-4 for x in dif)}')
