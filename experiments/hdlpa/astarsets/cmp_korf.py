#!/usr/bin/env python3
# per-instance comparison of A* (raw/e1) and IDA* (raw/e2) on Korf 100
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from parse import parse
D = os.path.dirname(os.path.abspath(__file__))
k85 = {}
for l in open(D + '/korf85_table1.txt'):
    if not l.startswith('#'):
        i, h, c, n = map(int, l.split()); k85[i] = (h, c, n)
def load(q, code):
    out = {}
    for i in range(1, 101):
        p = '%s/raw/%s/%s-%d.out' % (D, q, code, i)
        if os.path.exists(p):
            r = parse(p)
            if r.get('rc') == '0' and r.get('expanded'):
                out[i] = (float(r.get('cost') or 0), int(r['expanded']), int(r['generated']))
    return out
def summary(name, a, b, ids=None):
    ids = sorted(set(a) & set(b) if ids is None else ids)
    ex = sum(a[i][1] == b[i][1] for i in ids)
    sa = sum(a[i][1] for i in ids); sb = sum(b[i][1] for i in ids)
    cost = sum(a[i][0] != b[i][0] for i in ids)
    print('%-34s n=%3d exact_exp=%3d sumA=%d sumB=%d A/B=%.5f costdiff=%d' % (name, len(ids), ex, sa, sb, sa / sb if sb else 0, cost))
pa, ph, sa_, ha = load('e1', 'pb-astar'), load('e1', 'pb-heap'), load('e1', 'search-astar'), load('e1', 'hog2-astar')
pi, si, hi = load('e2', 'pb-ida'), load('e2', 'search-ida'), load('e2', 'hog2-ida')
print('== A*')
summary('pbefs-buckets vs search (Burns)', pa, sa_)
summary('pbefs-heap vs search', ph, sa_)
summary('pbefs-buckets vs hog2', pa, ha)
n97 = [i for i in range(1, 101) if i not in (60, 82, 88)]
for nm, x in (('pbefs-buckets', pa), ('pbefs-heap', ph), ('search', sa_), ('hog2', ha)):
    if all(i in x for i in n97):
        print('%s sum over the 97 (Burns: 922,124,752 nested, 922,237,451 heap): %d' % (nm, sum(x[i][1] for i in n97)))
    if len(x) == 100:
        print('%s mean over 100 (NBS/PEM-BiHS papers: 15,549,689): %.0f' % (nm, sum(v[1] for v in x.values()) / 100))
print('== IDA*')
summary('pbefs vs search', pi, si)
summary('pbefs vs hog2', pi, hi)
if pi:
    ids = sorted(pi)
    ex = sum(pi[i][2] + 1 == k85[i][2] for i in ids)
    lenok = sum(pi[i][0] == k85[i][1] for i in ids)
    print('pbefs generated+1 == Korf 1985: %d of %d; optimal lengths equal: %d' % (ex, len(ids), lenok))
    bad = [(i, pi[i][2] + 1, k85[i][2]) for i in ids if pi[i][2] + 1 != k85[i][2]]
    print('differ:', bad[:20])
    if len(pi) == 100:
        print('pbefs IDA* expanded total (Burns 18,433,671,328): %d; generated+100 total (Korf 35,991,891,875): %d' % (sum(v[1] for v in pi.values()), sum(v[2] for v in pi.values()) + 100))
