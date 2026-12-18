#!/usr/bin/env python3
# the numbers of the matrix that come from the runs, printed as KEY = value
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse import parse
R = os.path.dirname(os.path.abspath(__file__)) + '/raw'
def load(q, code, n=100):
    out = {}
    for i in range(1, n + 1):
        p = '%s/%s/%s-%d.out' % (R, q, code, i)
        if os.path.exists(p):
            r = parse(p)
            if r.get('rc') == '0' and r.get('expanded'): out[i] = int(r['expanded'])
    return out
n97 = [i for i in range(1, 101) if i not in (60, 82, 88)]
pa, ph, sa, ha = load('e1', 'pb-astar'), load('e1', 'pb-heap'), load('e1', 'search-astar'), load('e1', 'hog2-astar')
def s(x, ids): return sum(x[i] for i in ids) if all(i in x for i in ids) else None
print('A* pbefs buckets 97:', s(pa, n97), 'search 97:', s(sa, n97), 'heap 97:', s(ph, n97))
print('A* pbefs 100:', s(pa, range(1, 101)), 'search 100:', s(sa, range(1, 101)), 'heap 100:', s(ph, range(1, 101)))
c = sorted(set(pa) & set(ha)); print('A* hog2 on', len(c), ':', sum(ha[i] for i in c), 'pbefs', sum(pa[i] for i in c), 'missing hog2', [i for i in range(1, 101) if i not in ha])
c = sorted(set(pa) & set(sa)); print('A* vs search on', len(c), 'equal', sum(pa[i] == sa[i] for i in c), 'max rel diff %.4f' % max(abs(pa[i] - sa[i]) / sa[i] for i in c))
