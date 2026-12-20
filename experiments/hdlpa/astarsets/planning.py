#!/usr/bin/env python3
# PBeFS A* (goal test at expansion) against Fast Downward A* on data/planning
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse import parse
D = os.path.dirname(os.path.abspath(__file__)) + '/raw/e10'
rows = {}
for f in os.listdir(D):
    if not f.endswith('.out'): continue
    who, rest = f[:-4].split('-', 1); task, h = rest.rsplit('-', 1)
    txt = open(os.path.join(D, f)).read()
    if who == 'fd':
        g = lambda k: (re.search(k, txt) or [None, None])[1]
        rows.setdefault((task, h), {})['fd'] = (g(r'Plan cost: (\d+)'), g(r'Expanded (\d+) state'), g(r'Expanded until last jump: (\d+)'), g(r'Initial heuristic value for \S+: (\d+)'))
    else:
        r = parse(os.path.join(D, f))
        rows.setdefault((task, h), {})['pb'] = (r.get('cost'), r.get('expanded'))
tot = {}
for (t, h), v in sorted(rows.items()):
    fd = v.get('fd'); pb = v.get('pb')
    if not fd or not pb or fd[0] is None or pb[1] in (None, ''): print(t, h, 'missing', fd, pb); continue
    c_ok = fd[0] == pb[0]; e = int(pb[1]); fe, fu = int(fd[1]), int(fd[2])
    s = tot.setdefault(h, [0, 0, 0, 0, 0, 0]); s[0] += 1; s[1] += c_ok; s[2] += e; s[3] += fe; s[4] += fu; s[5] += (fu <= e <= fe)
    print('%-16s %-6s cost %s/%s pbefs %8d  fd %8d (until last jump %8d) h0_fd %s' % (t, h, pb[0], fd[0], e, fe, fu, fd[3]))
for h, s in tot.items():
    print('%s: tasks %d, same cost %d, pbefs %d, fd %d, fd until last jump %d, pbefs within [last jump, fd] %d' % (h, *s))
