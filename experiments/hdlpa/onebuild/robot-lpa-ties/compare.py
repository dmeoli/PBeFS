#!/usr/bin/env python3
"""compare.py <paper.csv> <new.csv>: the outputs of allstats.py on the
runs of the paper (HD-D* Lite with the deep ties from 4 workers) and on
those with the reruns of this folder (the ties of LPA*), side by side:
item, class, p, paper, new, new / paper, and where each extreme falls."""
import csv, sys
P = {(r['item'], r['class'], r['p']): r for r in csv.DictReader(open(sys.argv[1]))}
N = list(csv.DictReader(open(sys.argv[2])))
w = csv.writer(sys.stdout)
w.writerow(['item', 'class', 'p', 'paper', 'new', 'new_over_paper',
            'where_paper', 'where_new'])
for r in N:
    o = P[(r['item'], r['class'], r['p'])]
    a, b = float(o['value']), float(r['value'])
    w.writerow([r['item'], r['class'], r['p'], o['value'], r['value'],
                '%.4f' % (b / a) if a else '', o['where'], r['where']])
