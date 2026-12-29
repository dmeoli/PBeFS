#!/usr/bin/env python3
"""allstats.py <dynamic.csv>: the numbers of HDLPA.tex of the family
dynamic that pool HD-LPA* and HD-D* Lite (fig:ratios, tab:ratios, section
incpaths, the paragraph on the key window and the introduction), by the
classes of ../dynamic/analyze.py (merge.py gives the file); one row per
number: item, class, p, value, and where the value falls (configuration,
and the runs of the least mean) when it is an extreme."""
import csv, sys, math, collections, statistics as st
def gm(v): return math.exp(sum(map(math.log, v)) / len(v))
def load(p):
    R = list(csv.DictReader(open(p)))
    for r in R:
        for k in r:
            if k in ('world', 'protocol', 'changes', 'algo', 'run'):
                continue
            try: r[k] = float(r[k])
            except ValueError: pass
    return R
R = load(sys.argv[1])
seq = {(r['world'], r['protocol'], r['changes'], r['algo']): r
       for r in R if r['threads'] == 1}
par = collections.defaultdict(dict)
for r in R:
    if r['threads'] > 1:
        par[int(r['rep'])][(r['world'], r['protocol'], r['changes'],
                            r['algo'], int(r['threads']))] = r
reps = sorted(par)
def classm(rep, cls, p):
    V = collections.defaultdict(list); who = []
    for (w, pr, ch, a), s in seq.items():
        if w in ('fig8', 'fig9') or a != ('lpa' if pr == 'fixed' else 'dstarlite'):
            continue
        if cls not in ch or s['expanded'] < 5:
            continue
        h = par[rep][(w, pr, ch, 'hdlpa' if pr == 'fixed' else 'hddstarlite', p)]
        hd = par[rep][(w, pr, ch, 'hda', p)]
        A = seq[(w, pr, ch, 'astar')]
        who.append((w, pr, ch))
        V['i'].append(h['expanded'] / s['expanded'])
        V['ii'].append(s['expanded'] / h['critical'])
        V['hda'].append(hd['critical'] / h['critical'])
        V['astar'].append(A['expanded'] / h['critical'])
        V['sent'].append(h['sent'] / h['expanded'])
        V['rst'].append(h['restarted_episodes'] / h['episodes'])
        V['polls'].append(h['waits'] / h['expanded'])
        V['merged'].append(h['merged'] / h['sent'] if h['sent'] else 0)
        V['excess'].append(h['expanded'] - s['expanded'])
        V['abw'].append(h['aborted_work'])
        V['ep'].append(h['episodes']); V['rep_ep'].append(h['restarted_episodes'])
    return who, V
out = []
def put(item, cls, p, v, where=''):
    out.append((item, cls, p, v, where))
def cname(c): return ' '.join(c)
for cls in ('near', 'far'):
    for p in (2, 4, 8, 16):
        for k in ('i', 'ii'):
            g, lo, hi, wl, wh = [], [], [], set(), set()
            for r in reps:
                who, V = classm(r, cls, p)
                g.append(gm(V[k])); lo.append(min(V[k])); hi.append(max(V[k]))
                wl.add(cname(who[V[k].index(lo[-1])]))
                wh.add(cname(who[V[k].index(hi[-1])]))
            put(f'fig:ratios ({k}) gm', cls, p, st.mean(g), f'{len(who)} configurations')
            put(f'fig:ratios ({k}) least', cls, p, st.mean(lo), ' / '.join(sorted(wl)))
            put(f'fig:ratios ({k}) largest', cls, p, st.mean(hi), ' / '.join(sorted(wh)))
        for k, nm in (('hda', 'HDA* load / load'), ('astar', 'A* / load'),
                      ('sent', 'sent / exp.'), ('polls', 'polls / exp.'),
                      ('merged', 'merged / sent')):
            put(f'tab:ratios {nm}' if k in ('hda', 'astar', 'sent') else nm,
                cls, p, st.mean(gm(classm(r, cls, p)[1][k]) if k != 'merged'
                                else gm([x for x in classm(r, cls, p)[1][k]])
                                for r in reps))
        put('tab:ratios restarts %', cls, p,
            st.mean(100 * st.mean(classm(r, cls, p)[1]['rst']) for r in reps))
        put('restarted / all episodes %', cls, p,
            st.mean(100 * sum(classm(r, cls, p)[1]['rep_ep']) /
                    sum(classm(r, cls, p)[1]['ep']) for r in reps))
        put('excess over the sequential search (am)', cls, p,
            st.mean(st.mean(classm(r, cls, p)[1]['excess']) for r in reps))
        put('stopped repairs (aborted_work am)', cls, p,
            st.mean(st.mean(classm(r, cls, p)[1]['abw']) for r in reps))
        # the least, over the configurations, of the mean of (i) over the
        # runs, both protocols and the start fixed only
        per = collections.defaultdict(list)
        for r in reps:
            who, V = classm(r, cls, p)
            for c, x in zip(who, V['i']):
                per[c].append(x)
        m = {c: st.mean(v) for c, v in per.items()}
        lo = min(m, key=m.get)
        put('least mean (i) all', cls, p, m[lo], cname(lo) + ' runs ' +
            ' '.join('%.4g' % x for x in per[lo]))
        mf = {c: v for c, v in m.items() if c[1] == 'fixed'}
        lof = min(mf, key=mf.get)
        put('least mean (i) start fixed', cls, p, mf[lof], cname(lof))
        mr = {c: v for c, v in m.items() if c[1] == 'robot'}
        lor = min(mr, key=mr.get)
        put('least mean (i) robot', cls, p, mr[lor], cname(lor) + ' runs ' +
            ' '.join('%.4g' % x for x in per[lor]))
w = csv.writer(sys.stdout)
w.writerow(['item', 'class', 'p', 'value', 'where'])
for o in out:
    w.writerow([o[0], o[1], o[2], '%.4g' % o[3], o[4]])
