#!/usr/bin/env python3
"""collect.py <runs dir> <header file> <outdir>: dynamic.csv, episode.csv,
kolf.csv, one row per run (per run and world for episode.csv), means per
episode over the episodes after the first, with the load of run1.sh. The
header may be that of 5b25732 (header.txt): the lines with the five more
columns that AStarBench prints since 5a7e3d7 (EXTRA) are then read with
them, and the columns of EXTRA are empty for the runs that lack them."""
import csv, sys, os, collections
D, H, O = sys.argv[1:4]
hdr = open(H).read().strip().split(',')
log = {}
for l in open(os.path.join(D, 'runs.log')):
    f = l.strip().split(',')
    log[f[0]] = dict(rc=f[1], start_utc=f[2], end_utc=f[3], load1_before=f[4],
                     idle1_before=f[5], load1_after=f[6], idle1_after=f[7])
def configs():
    yield 'fig8', 'fixed', '0.006'
    yield 'fig9', 'fixed', '8'
    for k in (1, 10, 100):
        for wh in ('near:5', 'far:5'):
            for p in ('fixed', 'robot'):
                yield 'rgraph:40000:3', p, f'{k}:{wh}'
    for m in ('Berlin_0_512', 'brc202d', 'den520d', 'ost003d'):
        for k in (1, 10, 100):
            for wh in ('near:5', 'far:5'):
                for p in ('fixed', 'robot'):
                    yield m, p, f'{k}:{wh}'
NUM = ['expanded', 'reexpanded', 'under', 'generated', 'sent', 'messages',
       'relaxes', 'invalidates', 'wakes', 'rescans', 'remote_reads', 'phases',
       'restarts', 'delta', 'stored', 'waits', 'merged', 'critical', 'aborted',
       'aborted_work', 'beyond', 'heads', 'head_place', 'inlined']
EXTRA = ['frozen', 'matched', 'excess_beyond', 'excess_reexpanded',
         'excess_lowered']
hdrx = hdr + [c for c in EXTRA if c not in hdr]
def read(name):
    p = os.path.join(D, name + '.out')
    if not os.path.exists(p):
        return None
    rows = []
    for l in open(p):
        f = l.rstrip('\n').split(',')
        if l.startswith('domain'):
            continue
        if len(f) == len(hdr):
            rows.append(dict(zip(hdr, f)))
        elif len(f) == len(hdrx):
            rows.append(dict(zip(hdrx, f)))
    return rows
def summ(rows):
    s = collections.defaultdict(float); n = ok = rst = 0
    for r in rows:
        if r['episode'] == '0':
            continue
        n += 1; ok += r['ok'] == '1'; rst += float(r['restarts']) > 0
        for c in NUM + EXTRA:
            if c in r:
                s[c] += float(r[c])
    has = all(all(c in r for c in EXTRA) for r in rows) and len(rows) > 0
    d = {c: (s[c] / n if n else '') for c in NUM}
    d.update({c: (s[c] / n if n and has else '') for c in EXTRA})
    d.update(episodes=n, ok=ok, restarted_episodes=rst, n0=sum(r['episode'] == '0' for r in rows),
             ep0_expanded=sum(float(r['expanded']) for r in rows if r['episode'] == '0'),
             total_expanded=sum(float(r['expanded']) for r in rows))
    return d
LOGC = ['rc', 'load1_before', 'idle1_before', 'load1_after', 'idle1_after', 'start_utc', 'end_utc']
# dynamic
out = []
for rep in range(1, 6):
    for w, p, c in configs():
        algos = ([('astar', 1), ('lpa', 1), ('dstarlite', 1)] if p == 'fixed' else [('astar', 1), ('dstarlite', 1)])
        algos = algos if rep == 1 else []
        par = 'hdlpa' if p == 'fixed' else 'hddstarlite'
        algos += [(a, t) for t in (2, 4, 8, 16) for a in ('hda', par)]
        for a, t in algos:
            n = 'dyn-r%d-%s-%s-%d' % (rep, f'{w}-{p}-{c}'.replace(':', '_').replace('.', '_'), a, t)
            rows = read(n)
            if rows is None:
                continue
            d = dict(rep=rep, world=w, protocol=p, changes=c, algo=a, threads=t, run=n)
            d.update(summ(rows)); d.update(log.get(n, {}))
            out.append(d)
cols = ['run', 'rep', 'world', 'protocol', 'changes', 'algo', 'threads', 'episodes', 'ok',
        'restarted_episodes', 'n0'] + NUM + EXTRA + ['ep0_expanded'] + LOGC
with open(os.path.join(O, 'dynamic.csv'), 'w') as f:
    wr = csv.DictWriter(f, cols, extrasaction='ignore'); wr.writeheader(); wr.writerows(out)
# episode: per run and world
eo = []
for n in sorted(log):
    if not (n.startswith('gw-') or n.startswith('cg-')):
        continue
    rows = read(n) or []
    byw = collections.defaultdict(list)
    for r in rows:
        byw[r['instance']].append(r)
    for wname, rr in sorted(byw.items(), key=lambda x: int(x[0].split('/')[-1])):
        d = dict(run=n, mode='callgrind' if n.startswith('cg-') else 'threads',
                 algo=rr[0]['algo'], p=rr[0]['threads'], world=wname.split('/')[-1])
        s = summ(rr)
        d.update({k + '_per_ep': s[k] for k in ('expanded', 'messages', 'sent', 'critical', 'phases', 'reexpanded', 'aborted_work', 'beyond')})
        d.update({k + '_per_ep': s[k] for k in EXTRA})
        d.update(episodes=s['episodes'], ok=s['ok'], ep0_expanded=s['ep0_expanded'],
                 total_expanded=s['total_expanded'])
        d.update(log.get(n, {}))
        eo.append(d)
cols = ['run', 'mode', 'algo', 'p', 'world', 'episodes', 'ok', 'expanded_per_ep', 'messages_per_ep',
        'sent_per_ep', 'critical_per_ep', 'phases_per_ep', 'reexpanded_per_ep', 'aborted_work_per_ep',
        'beyond_per_ep'] + [k + '_per_ep' for k in EXTRA] + ['ep0_expanded', 'total_expanded'] + LOGC
with open(os.path.join(O, 'episode.csv'), 'w') as f:
    wr = csv.DictWriter(f, cols, extrasaction='ignore'); wr.writeheader(); wr.writerows(eo)
ko = []
for n in sorted(log):
    if n.startswith('kolf-'):
        rows = read(n) or []
        d = dict(run=n, worlds=len({r['instance'] for r in rows}))
        s = summ(rows); d.update(s); d.update(log[n])
        # standard error over the worlds of the mean per episode
        byw = collections.defaultdict(list)
        for r in rows:
            if r['episode'] != '0':
                byw[r['instance']].append(float(r['expanded']))
        m = [sum(v) / len(v) for v in byw.values()]
        if len(m) > 1:
            mu = sum(m) / len(m); sd = (sum((x - mu) ** 2 for x in m) / (len(m) - 1)) ** .5
            d['se_over_worlds'] = sd / len(m) ** .5
        ko.append(d)
cols = ['run', 'worlds', 'episodes', 'ok', 'expanded', 'se_over_worlds', 'reexpanded', 'under', 'generated'] + LOGC
with open(os.path.join(O, 'kolf.csv'), 'w') as f:
    wr = csv.DictWriter(f, cols, extrasaction='ignore'); wr.writeheader(); wr.writerows(ko)
print(len(out), len(eo), len(ko))
