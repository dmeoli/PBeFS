#!/usr/bin/env python3
"""collect.py <runs dir> <header file> <out dir>: ties-p2.csv, one row per
run (the means per episode over the episodes after the first, as in
onebuild/dynamic/collect.py, with the load of run1.sh); per-config.csv, per
configuration and number of workers the ratio of the expansions with the
deep ties to those with the ties of LPA* of the same repetition (geometric
mean and range over the 5 repetitions), the A/A of each variant (a
repetition over the next one) and the verdict: win or loss beyond the
noise when all the 5 ratios lie on the same side of 1 and the geometric
mean lies farther from 1 than every A/A ratio of the configuration (either
variant), level otherwise; summary.csv the same per protocol, group of
configurations and number of workers, with the counts of the verdicts (all5 the configurations in which the
ties of LPA* expand at least 5 states per episode)."""
import csv, sys, os, math, collections
D, H, O = sys.argv[1:4]
hdr = open(H).read().strip().split(',')
log = {}
for l in open(os.path.join(D, 'runs.log')):
    f = l.strip().split(',')
    log[f[0]] = dict(rc=f[1], start_utc=f[2], end_utc=f[3], load1_before=f[4],
                     idle1_before=f[5], load1_after=f[6], idle1_after=f[7])
NUM = ['expanded', 'reexpanded', 'under', 'generated', 'restarts']
def summ(p):
    s = collections.defaultdict(float); n = ok = 0
    for l in open(p):
        f = l.rstrip('\n').split(',')
        if l.startswith('domain') or len(f) != len(hdr):
            continue
        r = dict(zip(hdr, f))
        if r['episode'] == '0':
            continue
        n += 1; ok += r['ok'] == '1'
        for c in NUM:
            s[c] += float(r[c])
    d = {c: s[c] / n for c in NUM} if n else {}
    d.update(episodes=n, ok=ok)
    return d
rows = []
for n in sorted(log):
    p = os.path.join(D, n + '.out')
    if not os.path.exists(p):
        continue
    f = n.split('-')
    if f[0] == 'seq':
        rep, var, algo, t, cfg = 0, 'seq', f[-2], int(f[-1]), '-'.join(f[1:-2])
    else:
        rep, var, algo, t = int(f[1][1:]), f[-1], f[-3], int(f[-2])
        cfg = '-'.join(f[2:-3])
    d = dict(run=n, rep=rep, config=cfg,
             protocol='robot' if '-robot-' in cfg else 'fixed', algo=algo,
             threads=t, variant=var)
    d.update(summ(p)); d.update(log[n]); rows.append(d)
cols = ['run', 'rep', 'config', 'protocol', 'algo', 'threads', 'variant',
        'episodes', 'ok'] + NUM + list(log[rows[0]['run']])
os.makedirs(O, exist_ok=True)
with open(os.path.join(O, 'ties-p2.csv'), 'w', newline='') as fo:
    w = csv.DictWriter(fo, cols); w.writeheader(); w.writerows(rows)
bad = [r['run'] for r in rows if r['rc'] != '0' or r['ok'] != r['episodes']]
print('runs', len(rows), 'not ok', bad)
seq = {r['config']: r['expanded'] for r in rows if r['variant'] == 'seq'}
by = {(r['config'], r['threads'], r['rep'], r['variant']): r['expanded']
      for r in rows if r['variant'] != 'seq'}
gm = lambda v: math.exp(sum(map(math.log, v)) / len(v))
def group(c):
    if c.startswith('fig'):
        return 'grid'
    f = c.split('-')
    return f[-1].split('_')[0] + '-' + f[-1].split('_')[1]   # e.g. 100-near
pc = []
for c in sorted(seq):
    for t in (2, 4):
        x = [by[(c, t, r, 'deep')] / by[(c, t, r, 'lpa')] for r in range(1, 6)
             if (c, t, r, 'deep') in by and (c, t, r, 'lpa') in by]
        if len(x) < 5:   # not all the repetitions yet
            continue
        aa = {v: [by[(c, t, r, v)] / by[(c, t, r + 1, v)] for r in range(1, 5)
                  if (c, t, r, v) in by and (c, t, r + 1, v) in by]
              for v in ('lpa', 'deep')}
        g = gm(x); noise = max(abs(math.log(a)) for a in aa['lpa'] + aa['deep'])
        side = all(y < 1 for y in x) or all(y > 1 for y in x)
        verdict = ('win' if g < 1 else 'loss') if side and abs(math.log(g)) > noise \
            else 'level'
        pc.append(dict(config=c, protocol='robot' if '-robot-' in c else 'fixed',
            group=group(c), threads=t, seq_expanded='%.2f' % seq[c],
            lpa_expanded='%.2f' % gm([by[(c, t, r, 'lpa')] for r in range(1, 6)]),
            runs=len(x), deep_over_lpa_gm='%.3f' % g, min='%.3f' % min(x),
            max='%.3f' % max(x),
            aa_lpa_min='%.3f' % min(aa['lpa']), aa_lpa_max='%.3f' % max(aa['lpa']),
            aa_deep_min='%.3f' % min(aa['deep']), aa_deep_max='%.3f' % max(aa['deep']),
            noise='%.3f' % math.exp(noise), verdict=verdict))
with open(os.path.join(O, 'per-config.csv'), 'w', newline='') as fo:
    w = csv.DictWriter(fo, list(pc[0])); w.writeheader(); w.writerows(pc)
out = []
G = ['grid'] + ['%s-%s' % (k, wh) for k in (1, 10, 100) for wh in ('near', 'far')]
for t in (2, 4):
    for prot in ('fixed', 'robot'):
        for grp in G + ['all', 'all5']:
            # all5: the configurations in which the ties of LPA* expand at
            # least 5 states per episode, as the least ratio of section incpaths
            s = [p for p in pc if p['threads'] == t and p['protocol'] == prot
                 and (grp in ('all', 'all5') or p['group'] == grp)
                 and (grp != 'all5' or float(p['lpa_expanded']) >= 5)]
            if not s:
                continue
            x = [by[(p['config'], t, r, 'deep')] / by[(p['config'], t, r, 'lpa')]
                 for p in s for r in range(1, 6)]
            dflt = 'lpa' if t < 4 else 'deep'
            aa = [by[(p['config'], t, r, dflt)] / by[(p['config'], t, r + 1, dflt)]
                  for p in s for r in range(1, 5)]
            cg = [float(p['deep_over_lpa_gm']) for p in s]
            out.append(dict(threads=t, protocol=prot, group=grp, configs=len(s),
                deep_over_lpa_gm='%.3f' % gm(x),
                config_gm_min='%.3f' % min(cg), config_gm_max='%.3f' % max(cg),
                run_min='%.3f' % min(x), run_max='%.3f' % max(x),
                aa_default_gm='%.3f' % gm(aa), aa_default_min='%.3f' % min(aa),
                aa_default_max='%.3f' % max(aa),
                wins=sum(p['verdict'] == 'win' for p in s),
                losses=sum(p['verdict'] == 'loss' for p in s),
                level=sum(p['verdict'] == 'level' for p in s)))
with open(os.path.join(O, 'summary.csv'), 'w', newline='') as fo:
    w = csv.DictWriter(fo, list(out[0])); w.writeheader(); w.writerows(out)
