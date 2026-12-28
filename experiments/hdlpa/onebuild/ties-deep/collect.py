#!/usr/bin/env python3
"""collect.py <runs dir> <rerun-r20 dir> <outdir> (the header of the
outputs is header.txt of rerun-r20 with the five columns since 5a7e3d7): ties-deep.csv (one row
per configuration and variant: expansions per episode after the first,
over LPA* and HD-LPA* of rerun-r20) and ties-deep-gw.csv (gridworlds of
Figure 15, per world and their mean)."""
import csv, sys, os, collections, statistics as st
D, R, O = sys.argv[1:4]
HDR = open(os.path.join(R, 'header.txt')).read().strip().split(',')
HDR += [c for c in ('frozen', 'matched', 'excess_beyond', 'excess_reexpanded',
                    'excess_lowered') if c not in HDR]
def read(name):
    rows, hdr = [], HDR
    for l in open(os.path.join(D, name + '.out')):
        f = l.rstrip('\n').split(',')
        if l.startswith('domain'):
            hdr = f; continue
        if hdr and len(f) == len(hdr):
            rows.append(dict(zip(hdr, f)))
    return rows
def summ(rows):
    e = [r for r in rows if r['episode'] != '0']
    return dict(episodes=len(e), ok=sum(r['ok'] == '1' for r in e),
                restarted=sum(float(r['restarts']) > 0 for r in e),
                expanded=sum(float(r['expanded']) for r in e) / len(e),
                reexpanded=sum(float(r['reexpanded']) for r in e) / len(e))
ref = collections.defaultdict(list)
for r in csv.DictReader(open(os.path.join(R, 'dynamic.csv'))):
    if r['protocol'] == 'fixed' and r['algo'] in ('lpa', 'hdlpa'):
        ref[(r['world'], r['changes'], r['algo'], r['threads'])].append(
            float(r['expanded']))
out = []
for w in ('Berlin_0_512', 'den520d'):
    for k in (1, 10, 100):
        for wh in ('near', 'far'):
            c = f'{k}:{wh}:5'; lpa = ref[(w, c, 'lpa', '1')][0]
            for v in ('lpa', 'repair', 'adaptive'):
                n = f'td-{w}-{k}-{wh}-{v}'
                d = dict(world=w, changes=c, variant=v, run=n)
                d.update(summ(read(n)))
                d['lpa_r20'] = lpa
                d['over_lpa'] = d['expanded'] / lpa if lpa else ''
                for t in ('2', '4', '16'):
                    h = ref[(w, c, 'hdlpa', t)]
                    d[f'hdlpa{t}_over_lpa'] = st.mean(h) / lpa if lpa else ''
                    d[f'hdlpa{t}_over_this'] = st.mean(h) / d['expanded'] if d['expanded'] else ''
                d['lpa_ge_5'] = int(lpa >= 5)
                out.append(d)
with open(os.path.join(O, 'ties-deep.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
gw = []
for v in ('lpa', 'lpasame-deep-repair', 'lpasame-deep-adaptive'):
    rows = read('gw-' + v); per = collections.defaultdict(list)
    for r in rows:
        per[r['instance']].append(r)
    for i, rr in per.items():
        gw.append(dict(variant=v, world=i, **summ(rr)))
    m = [g['expanded'] for g in gw if g['variant'] == v]
    gw.append(dict(variant=v, world='mean', episodes='', ok='', restarted='',
                   expanded=st.mean(m), reexpanded=''))
with open(os.path.join(O, 'ties-deep-gw.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(gw[0])); w.writeheader(); w.writerows(gw)
# HD-LPA* with the ties swapped (run-hd.sh): per configuration the mean over
# the 5 runs over LPA*, and the least ratio over the configurations in which
# LPA* expands at least 5 states per episode (near, far), as in the text
hd, least = [], collections.defaultdict(list)
for rep in range(1, 6):
    per = collections.defaultdict(dict)
    for w in ('Berlin_0_512', 'den520d'):
        for k in (1, 10, 100):
            for wh in ('near', 'far'):
                c = f'{k}:{wh}:5'; lpa = ref[(w, c, 'lpa', '1')][0]
                for p, t in (('4', 'lpa'), ('2', 'deep')):
                    n = f'hd-r{rep}-{w}-{k}-{wh}-p{p}-{t}'
                    if not os.path.exists(os.path.join(D, n + '.out')):
                        continue
                    s = summ(read(n))
                    hd.append(dict(rep=rep, world=w, changes=c, threads=p,
                                   ties=t, run=n, **s, lpa_r20=lpa,
                                   over_lpa=s['expanded'] / lpa if lpa else ''))
                    if lpa >= 5:
                        per[(wh, p, t)][(w, c)] = s['expanded'] / lpa
                # the runs of rerun-r20 (automatic ties) of the same rep
                for p in ('2', '4'):
                    h = ref[(w, c, 'hdlpa', p)]
                    if lpa >= 5 and len(h) >= rep:
                        per[(wh, p, 'auto')][(w, c)] = h[rep - 1] / lpa
    for key, v in per.items():
        least[key].append(min(v.values()))
if hd:
    with open(os.path.join(O, 'ties-deep-hd.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(hd[0])); w.writeheader(); w.writerows(hd)
    with open(os.path.join(O, 'ties-deep-least.csv'), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['set', 'threads', 'ties', 'runs', 'least_mean', 'least_lo', 'least_hi'])
        for (wh, p, t), v in sorted(least.items()):
            w.writerow([wh, p, t, len(v), round(st.mean(v), 3), round(min(v), 3), round(max(v), 3)])
