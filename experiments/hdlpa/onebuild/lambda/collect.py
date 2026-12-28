#!/usr/bin/env python3
"""collect.py <runs dir> <header file> <out dir>: lambda.csv, one row per
run (the means per episode over the episodes after the first, as in
onebuild/dynamic/collect.py, with the load of run1.sh), and summary.csv,
per protocol, variant and number of workers, the ratio of the expansions
to those of the default variant (lambda 2, gamma infinite) of the same
repetition, and to those of LPA* (fixed start) or D* Lite (robot), with
the A/A rows (the default of a repetition over that of the next), and
per-config.csv, per configuration the ratio to the default over the
workers and the repetitions."""
import csv, sys, os, math, collections
D, H, O = sys.argv[1:4]
hdr = open(H).read().strip().split(',')
log = {}
for l in open(os.path.join(D, 'runs.log')):
    f = l.strip().split(',')
    log[f[0]] = dict(rc=f[1], start_utc=f[2], end_utc=f[3], load1_before=f[4],
                     idle1_before=f[5], load1_after=f[6], idle1_after=f[7])
NUM = ['expanded', 'reexpanded', 'under', 'generated', 'restarts',
       'aborted', 'aborted_work', 'critical']
VAR = ['b2-ginf', 'b1-ginf', 'b2-g1-uni', 'b1-g1-uni', 'b2-g1-bkt',
       'b1-g1-bkt']
def summ(p):
    s = collections.defaultdict(float); n = ok = rst = 0
    for l in open(p):
        f = l.rstrip('\n').split(',')
        if l.startswith('domain') or len(f) != len(hdr):
            continue
        r = dict(zip(hdr, f))
        if r['episode'] == '0':
            continue
        n += 1; ok += r['ok'] == '1'; rst += float(r['restarts']) > 0
        for c in NUM:
            s[c] += float(r[c])
    d = {c: s[c] / n for c in NUM} if n else {}
    d.update(episodes=n, ok=ok, restarted_episodes=rst)
    return d
rows = []
for n in sorted(log):
    p = os.path.join(D, n + '.out')
    if not os.path.exists(p):
        continue
    f = n.split('-')
    if f[0] == 'seq':
        rep, var = 0, 'seq'; algo, t = f[-2], int(f[-1]); cfg = '-'.join(f[1:-2])
    else:
        rep = int(f[1][1:]); var = '-'.join(f[-2:]) if f[-2] in ('b2', 'b1') \
            else '-'.join(f[-3:])
        k = len(var.split('-')); algo, t = f[-k - 2], int(f[-k - 1])
        cfg = '-'.join(f[2:-k - 2])
    prot = 'robot' if '-robot-' in cfg else 'fixed'
    d = dict(run=n, rep=rep, config=cfg, protocol=prot, algo=algo, threads=t,
             variant=var)
    d.update(summ(p)); d.update(log[n]); rows.append(d)
cols = ['run', 'rep', 'config', 'protocol', 'algo', 'threads', 'variant',
        'episodes', 'ok', 'restarted_episodes'] + NUM + list(log[rows[0]['run']])
os.makedirs(O, exist_ok=True)
with open(os.path.join(O, 'lambda.csv'), 'w', newline='') as fo:
    w = csv.DictWriter(fo, cols); w.writeheader(); w.writerows(rows)
seq = {r['config']: r['expanded'] for r in rows if r['variant'] == 'seq'}
by = {(r['config'], r['threads'], r['rep'], r['variant']): r
      for r in rows if r['variant'] != 'seq'}
gm = lambda v: math.exp(sum(map(math.log, v)) / len(v))
out = []
for prot in ('fixed', 'robot'):
    for grp in ('grid', 'near100'):
        cfgs = sorted({c for c in seq if (('-robot-' in c) == (prot == 'robot'))
                       and (c.startswith('fig') == (grp == 'grid'))})
        if not cfgs:
            continue
        for t in ('all', 2, 4, 8, 16):
            T = (2, 4, 8, 16) if t == 'all' else (t,)
            for v in VAR:
                rd, rs = [], collections.defaultdict(list)
                for c in cfgs:
                    for p in T:
                        for rep in range(1, 6):
                            a = by.get((c, p, rep, v)); b = by.get((c, p, rep, 'b2-ginf'))
                            if a is None or b is None:
                                continue
                            rd.append(a['expanded'] / b['expanded'])
                            rs[rep].append(a['expanded'] / seq[c])
                if not rd:
                    continue
                g = [gm(x) for x in rs.values()]
                out.append(dict(protocol=prot, instances=grp, threads=t,
                    variant=v, points=len(rd),
                    over_default_gm='%.3f' % gm(rd),
                    over_default_min='%.3f' % min(rd),
                    over_default_max='%.3f' % max(rd),
                    below_default=sum(x < 1 for x in rd),
                    above_default=sum(x > 1 for x in rd),
                    over_seq_gm_min='%.3f' % min(g), over_seq_gm_max='%.3f' % max(g)))
# the noise of the counts: the default variant of a repetition over that of
# the next one (A/A), on the same points
for prot in ('fixed', 'robot'):
    aa = [by[(c, p, r, 'b2-ginf')]['expanded'] / by[(c, p, r + 1, 'b2-ginf')]['expanded']
          for (c, p, r, v) in by if v == 'b2-ginf' and r < 5
          and (c, p, r + 1, 'b2-ginf') in by and (('-robot-' in c) == (prot == 'robot'))]
    if aa:
        out.append(dict(protocol=prot, instances='all', threads='all',
            variant='A/A b2-ginf', points=len(aa), over_default_gm='%.3f' % gm(aa),
            over_default_min='%.3f' % min(aa), over_default_max='%.3f' % max(aa),
            below_default=sum(x < 1 for x in aa), above_default=sum(x > 1 for x in aa),
            over_seq_gm_min='', over_seq_gm_max=''))
# per configuration, over the workers and the repetitions
pc = []
for c in sorted(seq):
    for v in VAR[1:]:
        x = [by[(c, p, r, v)]['expanded'] / by[(c, p, r, 'b2-ginf')]['expanded']
             for p in (2, 4, 8, 16) for r in range(1, 6)
             if (c, p, r, v) in by and (c, p, r, 'b2-ginf') in by]
        if x:
            pc.append(dict(config=c, variant=v, points=len(x), gm='%.3f' % gm(x),
                           min='%.3f' % min(x), max='%.3f' % max(x)))
with open(os.path.join(O, 'per-config.csv'), 'w', newline='') as fo:
    w = csv.DictWriter(fo, list(pc[0])); w.writeheader(); w.writerows(pc)
with open(os.path.join(O, 'summary.csv'), 'w', newline='') as fo:
    w = csv.DictWriter(fo, list(out[0])); w.writeheader(); w.writerows(out)
