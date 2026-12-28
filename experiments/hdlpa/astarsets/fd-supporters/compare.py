#!/usr/bin/env python3
# compare.py <out dir> [results.csv]: per task the costs and the A*
# expansions and evaluations of Fast Downward and of PBeFS, with h^max,
# with LM-cut (supporters sorted and fd), and the LM-cut values of PBeFS
# on the states evaluated by Fast Downward (hcheck); prints the sums
import csv, os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from parse import parse
D = sys.argv[1]
def fd(name):
    t = open(os.path.join(D, name + '.out')).read()
    g = lambda k: int(re.search(k, t).group(1))
    return {'cost': g(r'Plan cost: (\d+)'), 'expanded': g(r'Expanded (\d+) state'),
            'evaluated': g(r'Evaluated (\d+) state'),
            'last_jump': g(r'Expanded until last jump: (\d+)'),
            'h0': g(r'Initial heuristic value for \S+: (\d+)')}
def pb(name):
    r = parse(os.path.join(D, name + '.out'))
    return {'cost': int(r['cost']), 'expanded': int(r['expanded']),
            'evaluated': int(r['evaluated']) + 1}      # with the initial one
def hc(name):
    t = open(os.path.join(D, name + '.out')).read()
    return dict((k, int(v)) for k, v in re.findall(r'^(\w+),(\d+)$', t, re.M))
tasks = sorted({f[3:-10] for f in os.listdir(D) if f.startswith('fd-') and f.endswith('-lmcut.out')})
rows = []
for t in tasks:
    r = {'task': t}
    for h in ('hmax', 'lmcut'):
        a, b = fd('fd-%s-%s' % (t, h)), pb('pb-%s-%s' % (t, h))
        for k, v in a.items(): r['fd_%s_%s' % (h, k)] = v
        for k, v in b.items(): r['pb_%s_%s' % (h, k)] = v
    for k, v in pb('pbfd-%s-lmcut' % t).items(): r['pbfd_lmcut_%s' % k] = v
    for k, v in hc('hc-' + t).items(): r['hc_' + k] = v
    rows.append(r)
out = sys.argv[2] if len(sys.argv) > 2 else None
if out:
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
def summary(label, fdk, pbk):
    d = [r[pbk] - r[fdk] for r in rows]
    print('%-28s fd %8d  pbefs %8d  (%+.2f%%)  differ on %2d of %d, max |diff| %d'
          % (label, sum(r[fdk] for r in rows), sum(r[pbk] for r in rows),
             100 * (sum(r[pbk] for r in rows) / sum(r[fdk] for r in rows) - 1),
             sum(x != 0 for x in d), len(d), max(abs(x) for x in d)))
for t in rows:
    print('%-14s hmax %6d/%6d  lmcut fd %6d sorted %6d (%+4d) fd-rule %6d (%+4d)  h equal %d/%d sorted, %d/%d fd-rule'
          % (t['task'], t['fd_hmax_expanded'], t['pb_hmax_expanded'], t['fd_lmcut_expanded'],
             t['pb_lmcut_expanded'], t['pb_lmcut_expanded'] - t['fd_lmcut_expanded'],
             t['pbfd_lmcut_expanded'], t['pbfd_lmcut_expanded'] - t['fd_lmcut_expanded'],
             t['hc_equal_sorted'], t['hc_states'], t['hc_equal_fd'], t['hc_states']))
print('costs equal:', all(r['fd_lmcut_cost'] == r['pb_lmcut_cost'] == r['pbfd_lmcut_cost'] == r['fd_hmax_cost'] == r['pb_hmax_cost'] for r in rows))
summary('hmax expanded', 'fd_hmax_expanded', 'pb_hmax_expanded')
summary('hmax evaluated', 'fd_hmax_evaluated', 'pb_hmax_evaluated')
summary('lmcut sorted expanded', 'fd_lmcut_expanded', 'pb_lmcut_expanded')
summary('lmcut sorted evaluated', 'fd_lmcut_evaluated', 'pb_lmcut_evaluated')
summary('lmcut fd-rule expanded', 'fd_lmcut_expanded', 'pbfd_lmcut_expanded')
summary('lmcut fd-rule evaluated', 'fd_lmcut_evaluated', 'pbfd_lmcut_evaluated')
n = sum(r['hc_states'] for r in rows)
print('LM-cut on the %d states evaluated by Fast Downward: equal %d sorted (%d tasks all equal, max diff %d), %d fd-rule (%d tasks all equal, max diff %d)'
      % (n, sum(r['hc_equal_sorted'] for r in rows), sum(r['hc_equal_sorted'] == r['hc_states'] for r in rows),
         max(r['hc_maxdiff_sorted'] for r in rows), sum(r['hc_equal_fd'] for r in rows),
         sum(r['hc_equal_fd'] == r['hc_states'] for r in rows), max(r['hc_maxdiff_fd'] for r in rows)))
