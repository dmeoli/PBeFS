#!/usr/bin/env python3
"""splitx.py <configs csv of ../rerun-r20/split.py>: the share of the
shortfall of "as LPA*" (matched - sequential, per episode, arithmetic mean
over the configurations of a class) that falls on the configurations in
which some repair was stopped (aborted_work > 0), mean over the 5 runs,
per class and number of workers (section incpaths, after tab:split)."""
import csv, sys, collections, statistics as st
by = collections.defaultdict(list)
for r in csv.DictReader(open(sys.argv[1])):
    by[(r['cls'], int(r['threads']), r['rep'])].append(r)
w = csv.writer(sys.stdout)
w.writerow(['class', 'p', 'shortfall', 'of which stopped', 'configs stopped'])
for cls in ('near', 'far'):
    for p in (2, 4, 8, 16):
        a, b, n = [], [], []
        for (c, q, rep), rows in by.items():
            if (c, q) != (cls, p):
                continue
            m = [float(r['matched_minus_seq']) for r in rows]
            s = [float(r['matched_minus_seq']) for r in rows
                 if float(r['aborted_work']) > 0]
            a.append(-sum(m) / len(m)); b.append(-sum(s) / len(m))
            n.append(len(s))
        w.writerow([cls, p, '%.4g' % st.mean(a), '%.4g' % st.mean(b),
                    '%g' % st.mean(n)])
