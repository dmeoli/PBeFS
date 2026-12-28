#!/usr/bin/env python3
"""incumbents.py <dir>...: from the .out of queue.sh, per run and repair
(leaf, batch, root) the nodes evaluated in batches 1-8 summed over the 5
instances, the restarts, and, over the 40 batches, the mean relative gap
to the optimum of the incumbent at the start of the search (none counted
apart) and of the first incumbent it finds, and the batches in which the
start of the leaf repair is below the first incumbent of the root."""
import csv, glob, os, sys
from collections import defaultdict

def load(f):
    rows = [r for r in csv.DictReader(open(f)) if r['batch'] != '0']
    return rows

def gap(x, z):
    return (z - float(x)) / z if x not in ('', None) else None

for d in sys.argv[1:]:
    print(d)
    print('run   repair  evaluated restarts  start:none mean-gap  '
          'first:mean-gap  leaf-start<root-first')
    for f in sorted(glob.glob(os.path.join(d, '*.out'))):
        rows = load(f)
        by = defaultdict(list)
        for r in rows:
            by[r['repair']].append(r)
        rootfirst = {(r['instance'], r['batch']): float(r['first'])
                     for r in by['root']}
        for rep in ('leaf', 'batch', 'root'):
            rs = by[rep]
            ev = sum(int(r['evaluated']) for r in rs)
            rst = sum(int(r['restart'] or 0) for r in rs)
            g0 = [gap(r['start'], float(r['cost'])) for r in rs]
            none = sum(1 for g in g0 if g is None)
            g0 = [g for g in g0 if g is not None]
            g1 = [gap(r['first'], float(r['cost'])) for r in rs
                  if r['first']]
            worse = sum(1 for r in rs if rep == 'leaf' and
                        (r['start'] == '' or float(r['start']) <
                         rootfirst[(r['instance'], r['batch'])]))
            m0 = 100 * sum(g0) / len(g0) if g0 else float('nan')
            m1 = 100 * sum(g1) / len(g1) if g1 else float('nan')
            print(f"{os.path.basename(f)[:-4]:6s}{rep:6s}{ev:11d}{rst:8d}"
                  f"{none:9d}{m0:10.3f}%{m1:13.3f}%"
                  f"{worse if rep == 'leaf' else '':>14}")

# the leaf repair split by restart, where the columns corrected and lost
# are there (--details 1): batches, nodes evaluated by it and by the root,
# leaves, seeds, closed, bounds corrected and made unknown
for d in sys.argv[1:]:
    f = os.path.join(d, 'seq.out')
    if not os.path.exists(f):
        continue
    rows = load(f)
    if 'lost' not in rows[0]:
        continue
    root = {(r['instance'], r['batch']): int(r['evaluated'])
            for r in rows if r['repair'] == 'root'}
    for rst, name in (('0', 'no restart'), ('1', 'restart')):
        rs = [r for r in rows if r['repair'] == 'leaf' and r['restart'] == rst]
        s = lambda c: sum(int(r[c]) for r in rs)
        print(f"{d} seq, {name}: {len(rs)} batches, evaluated {s('evaluated')}"
              f" (root {sum(root[(r['instance'], r['batch'])] for r in rs)}),"
              f" leaves {s('leaves')}, seeds {s('seeds')}, closed"
              f" {s('closed')}, corrected {s('corrected')}, lost {s('lost')}")
