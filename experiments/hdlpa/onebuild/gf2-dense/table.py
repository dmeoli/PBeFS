#!/usr/bin/env python3
# the 5 grids of 2000 x 2000 with 35 percent of the cells blocked: checks
# that the rows of Z, AZ, CZ and CZ:GRAZS are equal on the two builds,
# writes gf2-dense.csv (every row, with the build) and prints, by p, the
# mean, least and largest efficiency 1 / ((1 + CO)(1 + SO)) of each
# distribution and the instances on which CZ:AZ is above, equal to (within
# 0.0005) and below AZ, as gf2/czaz/compare.py
#   table.py <runs> > table.txt   (<runs>/gf2dense, <runs>/gf2dense-czaz)
import csv, sys, glob, collections
R = sys.argv[1]
rows = {}
for b, d in (('5b25732', 'gf2dense'), ('26eca10', 'gf2dense-czaz')):
    for f in sorted(glob.glob(f'{R}/{d}/*.out')):
        for r in csv.DictReader(open(f)):
            if r.get('dist') in (None, '', 'astar-limit'):
                continue
            k = (r['instance'], r['dist'], r['p'])
            if k in rows:
                assert rows[k][1] == r, f'rows differ on {k}'
            else:
                rows[k] = (b, r)
cols = list(next(iter(rows.values()))[1].keys())
with open('gf2-dense.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['build'] + cols)
    for k in sorted(rows, key=lambda k: (int(k[0].split(':')[2]), int(k[2]))):
        b, r = rows[k]
        w.writerow([b] + [r[c] for c in cols])
dists = []
for (i, d, p) in rows:
    if d not in dists:
        dists.append(d)
for p in sorted({k[2] for k in rows}, key=int):
    inst = sorted({k[0] for k in rows if k[2] == p})
    eff = {d: {i: 1 / ((1 + float(rows[(i, d, p)][1]['CO'])) *
                       (1 + float(rows[(i, d, p)][1]['SO'])))
               for i in inst} for d in dists}
    print(f'grids 2000 x 2000, 0.35, p = {p}, {len(inst)} instances')
    for d in dists:
        v = list(eff[d].values())
        print(f'  {d:9s} {sum(v) / len(v):.3f}  [{min(v):.3f}, {max(v):.3f}]')
    dif = [eff['CZ:AZ'][i] - eff['AZ'][i] for i in inst]
    print(f'  CZ:AZ - AZ: above {sum(x > 5e-4 for x in dif)}, '
          f'equal {sum(abs(x) <= 5e-4 for x in dif)}, '
          f'below {sum(x < -5e-4 for x in dif)}')
