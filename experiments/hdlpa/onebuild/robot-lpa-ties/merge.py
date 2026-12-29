#!/usr/bin/env python3
"""merge.py <dynamic.csv> <replacement csv> ...: the rows of the first file
(as written by ../dynamic/collect.py) with those of the others put in place
of the rows of the same run (repetition, configuration, search, workers),
in order; every row of a replacement must replace one, and the columns are
those of the first file."""
import csv, sys
R = list(csv.DictReader(open(sys.argv[1])))
cols = list(R[0].keys())
for f in sys.argv[2:]:
    N = {r['run']: r for r in csv.DictReader(open(f))}
    n = sum(r['run'] in N for r in R)
    assert n == len(N), (f, n, len(N))
    R = [N.get(r['run'], r) for r in R]
w = csv.DictWriter(sys.stdout, cols, extrasaction='ignore')
w.writeheader(); w.writerows(R)
