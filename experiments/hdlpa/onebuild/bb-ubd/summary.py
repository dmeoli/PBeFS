#!/usr/bin/env python3
"""summary.py <run folder>...: per folder and run (seq, st16-r1, ...), the
nodes evaluated over the batches 1 to 8 of the 5 instances by the kept tree
(leaf), the rule on the whole tree (batch) and the root, kept/root, the
restarts of the kept tree, and, over its batches without a restart, the
leaves, the seeds and the bounds made unknown (lost) and corrected by the
repair; the st16 runs are then averaged, their ratios as in tab:incbb."""
import csv, sys, os, glob

def one(path):
    ev = {'leaf': 0, 'batch': 0, 'root': 0}
    rs = lost = leaves = seeds = corr = 0
    for r in csv.DictReader(open(path)):
        if r['domain'] == 'domain' or int(r['batch']) == 0:
            continue
        ev[r['repair']] += int(r['evaluated'])
        if r['repair'] == 'leaf':
            if r['restart'] == '1':
                rs += 1
            else:
                leaves += int(r['leaves']); seeds += int(r['seeds'])
                lost += int(r['lost'] or 0); corr += int(r['corrected'] or 0)
    return ev, rs, leaves, seeds, lost, corr

print('folder,run,kept,whole,root,kept/root,whole/root,restarts,'
      'leaves_norestart,seeds_norestart,lost_norestart,corrected_norestart')
for d in sys.argv[1:]:
    st = []
    for f in sorted(glob.glob(os.path.join(d, '*.out'))):
        n = os.path.basename(f)[:-4]
        ev, rs, lv, sd, lo, co = one(f)
        k, w, r = ev['leaf'], ev['batch'], ev['root']
        print(f'{os.path.basename(d)},{n},{k},{w},{r},{k/r:.3f},{w/r:.3f},'
              f'{rs},{lv},{sd},{lo},{co}')
        if n.startswith('st16'):
            st.append((k, w, r, k / r, w / r, rs))
    if st:
        m = [sum(x[i] for x in st) / len(st) for i in range(6)]
        print(f'{os.path.basename(d)},st16-mean,{m[0]:.0f},{m[1]:.0f},'
              f'{m[2]:.0f},{m[3]:.3f},{m[4]:.3f},{m[5]:.1f},,,,'
              f' kept/root range {min(x[3] for x in st):.3f}-'
              f'{max(x[3] for x in st):.3f}')
