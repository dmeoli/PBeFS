#!/usr/bin/env python3
# the numbers of fig:gf2 and of its paragraph from a gf2 result tree
#   nums.py <dir with sim15.csv, out/, out2/> [msa-dir...]
import csv, os, sys, glob, collections, json
def load(files, mina=0):
    rows = []
    for f in files:
        with open(f) as fh:
            for r in csv.DictReader(fh):
                if r.get('dist') in (None, '', 'astar-limit') or r.get('SO') in (None, ''):
                    continue
                try: float(r['astar'])
                except: continue
                if float(r['astar']) >= mina: rows.append(r)
    return rows
def table(rows):
    # summary.py: per p, common instances, means and per-instance eff
    by = collections.defaultdict(dict); dists = []
    for r in rows:
        by[(r['p'], r['dist'])][r['instance']] = r
        if r['dist'] not in dists: dists.append(r['dist'])
    out = {}
    for p in sorted({r['p'] for r in rows}, key=int):
        common = set.intersection(*[set(by[(p, d)]) for d in dists if (p, d) in by])
        for d in dists:
            if (p, d) not in by: continue
            rs = [by[(p, d)][i] for i in common]
            e = [1 / ((1 + float(x['CO'])) * (1 + float(x['SO']))) for x in rs]
            m = lambda k: sum(float(x[k]) for x in rs) / len(rs)
            out[(int(p), d)] = dict(n=len(rs), eff=sum(e)/len(e), lo=min(e), hi=max(e),
                                   SO=m('SO'), CO=m('CO'), LB=m('LB'),
                                   inst=sorted(common))
    return out
def dedup(files):
    # summary.py keys by instance: a later file of the same instance wins
    return files
D = sys.argv[1]
res = {}
s15 = load([f'{D}/sim15.csv'])
res['15'] = table(s15)
res['24'] = table(load(sorted(glob.glob(f'{D}/out/tiles24-*.csv')) + sorted(glob.glob(f'{D}/out2/tiles24-*.csv'))))
res['pl'] = table(load(sorted(glob.glob(f'{D}/out/planning-*.csv')), 1000))
res['gr'] = table(load(sorted(glob.glob(f'{D}/out2/grid4-*.csv'))))
res['gr2000'] = table(load(sorted(glob.glob(f'{D}/out/grid4-2000*.csv'))))
msa = sys.argv[2:] or sorted(glob.glob(f'{D}/out2/msa-*.csv'))
res['msa'] = table(load(msa))
# context numbers
a15 = {r['instance']: int(r['astar']) for r in s15}
w24 = {r['instance']: (int(float(r['cost'])), int(r['astar'])) for r in load(sorted(glob.glob(f'{D}/out*/tiles24-*.csv')))}
res['ctx'] = dict(n15=len(a15), a15min=min(a15.values()), a15max=max(a15.values()),
                  n24=len(w24), c24min=min(c for c, _ in w24.values()), c24max=max(c for c, _ in w24.values()),
                  pl=sorted({r['instance'] for r in load(sorted(glob.glob(f'{D}/out/planning-*.csv')), 1000)}))
def ser(o):
    return {k if isinstance(k, str) else f'{k[0]}|{k[1]}': (ser(v) if isinstance(v, dict) else v) for k, v in o.items()}
json.dump(ser(res), sys.stdout, indent=0)
