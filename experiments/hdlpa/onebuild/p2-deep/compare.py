#!/usr/bin/env python3
"""compare.py <out csv>: the numbers of p2stats.py at p = 2, with the ties
of LPA* (the runs of the paper) and with --ties deep (the reruns), on
05aad4f (rerun-r20/dynamic.csv, the build of fig:ratios and of section
incpaths) and on 5b25732 (dynamic/dynamic.csv, the single build), side by
side; the reruns are dynamic-05aad4f.csv and dynamic-5b25732.csv here."""
import csv, io, os, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__))
def run(*a):
    o = subprocess.run([sys.executable, os.path.join(H, 'p2stats.py'), *a],
                       capture_output=True, text=True, check=True).stdout
    return {(r['class'], r['p'], r['measure']): r
            for r in csv.DictReader(io.StringIO(o)) if r['p'] == '2'}
r20, b5 = (os.path.join(H, '..', 'rerun-r20', 'dynamic.csv'),
           os.path.join(H, '..', 'dynamic', 'dynamic.csv'))
cols = [('05aad4f lpa', run(r20)),
        ('05aad4f deep', run(r20, os.path.join(H, 'dynamic-05aad4f.csv'))),
        ('5b25732 lpa', run(b5)),
        ('5b25732 deep', run(b5, os.path.join(H, 'dynamic-5b25732.csv')))]
w = csv.writer(open(sys.argv[1], 'w', newline=''))
w.writerow(['class', 'p', 'measure', 'field'] + [c for c, _ in cols])
for k in cols[0][1]:
    for f in ('gm_mean5', 'least', 'least_config', 'largest',
              'largest_config'):
        v = [d[k][f] for _, d in cols]
        if any(v):
            w.writerow(list(k) + [f] + v)
