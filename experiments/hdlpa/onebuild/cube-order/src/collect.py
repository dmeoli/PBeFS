#!/usr/bin/env python3
# collect.py <copy of runs/cube-order>: order.csv (one line per iteration
# of the runs i8-order-*), summary.csv (one line per instance: the
# iterations before the last, the last one in the order of generation and
# by f, the totals) and the checks against ../rubik/rubik.csv and
# ../rubik/cpdb.csv, printed on stdout
import csv
import glob
import os
import sys

runs = sys.argv[1]
here = os.path.dirname(os.path.abspath(__file__))
rubik = os.path.join(here, '..', '..', 'rubik')
out = os.path.join(here, '..')


def rows(path):
    with open(path) as f:
        return [r for r in csv.DictReader(f)]


old_total = {int(r['instance']): int(r['generated'])
             for r in rows(os.path.join(rubik, 'rubik.csv'))}
old_iter = {}
for r in rows(os.path.join(rubik, 'cpdb.csv')):
    if r['run'] == 'i8-mod3-b16':
        old_iter[(int(r['instance']), int(r['bound']))] = int(r['generated'])

it = []
for p in sorted(glob.glob(os.path.join(runs, 'i8-order-*.out'))):
    for r in rows(p):
        r['run'] = os.path.basename(p)[:-4]
        it.append(r)
cols = ['run', 'instance', 'h0', 'bound', 'status', 'cost', 'expanded',
        'generated']
with open(os.path.join(out, 'order.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(cols)
    for r in sorted(it, key=lambda r: (int(r['instance']), int(r['bound']))):
        w.writerow([r[c] for c in cols])

bad = 0
summ = []
for i in sorted({int(r['instance']) for r in it}):
    ri = sorted((r for r in it if int(r['instance']) == i),
                key=lambda r: int(r['bound']))
    last = ri[-1]
    if last['status'] != 'solved':
        print(f'instance {i}: not solved ({last["status"]})')
        continue
    L = int(last['bound'])
    before = sum(int(r['generated']) for r in ri[:-1])
    for r in ri[:-1]:
        k = (i, int(r['bound']))
        if k in old_iter and old_iter[k] != int(r['generated']):
            bad += 1
            print(f'instance {i}, iteration {k[1]}: {r["generated"]} '
                  f'against {old_iter[k]}')
    plain = old_total[i] - before
    ordered = int(last['generated'])
    summ.append([i, L, before, plain, ordered, old_total[i],
                 before + ordered, f'{ordered / plain:.3f}'])
with open(os.path.join(out, 'summary.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['instance', 'length', 'before_last', 'last_generation',
                'last_by_f', 'total_generation', 'total_by_f',
                'last_ratio'])
    w.writerows(summ)
print(f'{bad} iterations before the last differ from cpdb.csv')
if summ:
    n = len(summ)
    a = sum(s[5] for s in summ) / n
    b = sum(s[6] for s in summ) / n
    print(f'{n} instances: mean total {a:.4g} in the order of generation, '
          f'{b:.4g} by f; BrKo10 26.37e9: {a / 26.37e9 - 1:+.1%} and '
          f'{b / 26.37e9 - 1:+.1%}')
    lp = sum(s[3] for s in summ)
    lo = sum(s[4] for s in summ)
    print(f'last iterations: {lp} in the order of generation, {lo} by f '
          f'({lo / lp:.3f}); share of the last in the totals '
          f'{lp / sum(s[5] for s in summ):.3f} and '
          f'{lo / sum(s[6] for s in summ):.3f}')
