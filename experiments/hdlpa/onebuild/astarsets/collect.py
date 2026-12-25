#!/usr/bin/env python3
# collect.py <runs dir> <old raw dir> <outdir>: astarsets.csv (one row per
# run, counts and the load of run1.sh), the sums of the paper and the
# comparisons with the old outputs (<old raw dir>: ../../astarsets/raw/*.tar.xz
# unpacked); prints the numbers of the paper
import csv, os, re, sys
A = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..',
                 'astarsets')
sys.path.insert(0, A)
from parse import parse

R, OLD, OUT = sys.argv[1:4]
log = {}
for l in open(os.path.join(R, 'runs.log')):
    f = l.strip().split(',')
    if len(f) == 8:
        log[f[0]] = f          # the last run of a name wins

def exp_of(name):
    for p, e in (('pb-astar-', 'korf100-astar'), ('pb-ida-', 'korf100-ida'),
                 ('kf24n-', '24puzzle-ida'), ('kf24iter-', '24puzzle-iter'),
                 ('ma-pb-', 'grid'), ('pl-', 'planning')):
        if name.startswith(p):
            return e
    return None

rows = {}
for name, f in sorted(log.items()):
    e = exp_of(name)
    if e is None:
        continue
    r = parse(os.path.join(R, name + '.out'))
    r['rc'] = f[1]
    rows[name] = r
    rows[name]['_log'] = f
with open(os.path.join(OUT, 'astarsets.csv'), 'w', newline='') as fo:
    w = csv.writer(fo)
    w.writerow(['experiment', 'name', 'rc', 'status', 'cost', 'expanded',
                'generated', 'start_utc', 'end_utc', 'load1_before',
                'idle1_before', 'load1_after', 'idle1_after'])
    for name, r in rows.items():
        f = r['_log']
        w.writerow([exp_of(name), name, r['rc'], r.get('status', ''),
                    r.get('cost', ''), r.get('expanded', ''),
                    r.get('generated', '')] + f[2:])

def ok(r):
    return r.get('rc') == '0' and r.get('expanded') not in (None, '')

def old(q, name):
    p = os.path.join(OLD, q, name + '.out')
    return parse(p) if os.path.exists(p) else {}

out = []
# 15-puzzle IDA*
ida = {i: rows.get('pb-ida-%d' % i) for i in range(1, 101)}
if all(r and ok(r) for r in ida.values()):
    gen = sum(int(r['generated']) for r in ida.values()) + 100
    exp = sum(int(r['expanded']) for r in ida.values())
    out.append(('ida_generated_plus_root_100', gen))
    out.append(('ida_expanded_100', exp))
    k85 = {}
    for l in open(os.path.join(A, 'korf85_table1.txt')):
        if not l.startswith('#'):
            i, h, c, n = map(int, l.split()); k85[i] = (h, c, n)
    eq = [i for i in ida if int(ida[i]['generated']) + 1 == k85[i][2]]
    out.append(('korf85_equal', len(eq)))
    for i in ida:
        if i not in eq:
            a = int(ida[i]['generated']) + 1
            out.append(('korf85_diff_%d' % i, '%d vs %d (%+d, %.2f%%)' % (
                a, k85[i][2], a - k85[i][2], 100 * (a - k85[i][2]) / k85[i][2])))
    same = sum(int(ida[i]['generated']) == int(old('e2', 'pb-ida-%d' % i)
               .get('generated', -1)) and int(ida[i]['expanded']) ==
               int(old('e2', 'pb-ida-%d' % i).get('expanded', -1))
               for i in ida)
    out.append(('ida_equal_to_old_per_instance', same))
# 15-puzzle A*
ast = {i: rows.get('pb-astar-%d' % i) for i in range(1, 101)}
if all(ast.values()):
    solved = [i for i, r in ast.items() if ok(r) and r.get('status') == 'solved']
    out.append(('astar_solved_14GB_50min', len(solved)))
    out.append(('astar_unsolved', ' '.join('%d(rc %s)' % (i, ast[i]['rc'])
                                           for i in ast if i not in solved)))
    n97 = [i for i in range(1, 101) if i not in (60, 82, 88)]
    if all(i in solved for i in n97):
        out.append(('astar_expanded_97', sum(int(ast[i]['expanded']) for i in n97)))
    same = sum(i in solved and int(ast[i]['expanded']) ==
               int(old('e1', 'pb-astar-%d' % i).get('expanded', -1))
               for i in ast)
    out.append(('astar_equal_to_old_per_instance', same))
# 24-puzzle
k = {i: rows.get('kf24n-%d' % i) for i in (7, 11, 10, 9)}
if all(r and ok(r) for r in k.values()):
    out.append(('24_generated_sum', sum(int(r['generated']) for r in k.values())))
    for i, r in k.items():
        o = old('e3b', 'kf24n-%d' % i)
        out.append(('24_%d_generated' % i, '%s (old %s)' % (r['generated'], o.get('generated'))))
# grid
opt = {}
for l in open(os.path.join(A, 'lists', 'e13.opt')):
    m, j, c = l.split(); opt[(m, int(j))] = float(c)
g = {n: r for n, r in rows.items() if n.startswith('ma-pb-')}
if len(g) == 500 and all(ok(r) for r in g.values()):
    eqc = 0; per = {}; perh = {}
    for n, r in g.items():
        m, j = n[6:].rsplit('-', 1)
        eqc += abs(float(r['cost']) - opt[(m, int(j))]) < 1e-6
        per[m] = per.get(m, 0) + int(r['expanded'])
        h = old('e13', 'ma-h2-%s-%s' % (m, j))
        perh[m] = perh.get(m, 0) + int(h['expanded'])
    out.append(('grid_costs_equal', eqc))
    out.append(('grid_expanded_sum', sum(per.values())))
    out.append(('grid_hog2_sum', sum(perh.values())))
    out.append(('grid_vs_hog2_pct', '%.2f' % (100 * (sum(per.values()) / sum(perh.values()) - 1))))
    for m in sorted(per):
        out.append(('grid_vs_hog2_pct_' + m, '%.2f' % (100 * (per[m] / perh[m] - 1))))
# planning, LM-cut
p = {n: r for n, r in rows.items() if n.startswith('pl-') and n.endswith('-lmcut')}
if len(p) == 28 and all(ok(r) for r in p.values()):
    s = sum(int(r['expanded']) for r in p.values())
    fd = 0; samecost = 0
    for n, r in p.items():
        txt = open(os.path.join(OLD, 'e10', 'fd-' + n[3:] + '.out')).read()
        fd += int(re.search(r'Expanded (\d+) state', txt).group(1))
        samecost += re.search(r'Plan cost: (\d+)', txt).group(1) == r['cost']
    out.append(('planning_lmcut_expanded', s))
    out.append(('planning_fd_expanded', fd))
    out.append(('planning_same_cost', samecost))
    out.append(('planning_vs_fd_pct', '%.2f' % (100 * (s / fd - 1))))
for kk, v in out:
    print('%s = %s' % (kk, v))
