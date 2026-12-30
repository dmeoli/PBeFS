#!/usr/bin/env python3
"""collect.py <TROOT> <out>: the times of the campaign of HDLPA (see
PLAN.md) and the cells of the TODOs of the paper. It reads the runs of
<TROOT>/runs/<block>/ (runs.log of run.sh and the .out, .err, .time of each
run), takes the time that each code measures around its search (the parsers
of tools/bench/sota/campaign.py for the reference codes, the clock from the
close of the batch for the episodes, the wall time less that of reading the
tables for IDA* on the cube, which PDBBench does not time), and writes
<out>/timings.csv (one row per run), <out>/cells.csv (one row per cell of
the paper: line of HDLPA.tex, table, row, column, value, how) and prints the
cells. A run that ends with an exit code other than 0, or that a code
reports as not solved, is kept in timings.csv and left out of the cells,
which say over how many instances they are taken."""

import collections
import csv
import glob
import os
import re
import statistics as st
import sys

TROOT, OUT = sys.argv[1], sys.argv[2]
sys.path.insert(0, os.path.join(TROOT, 'src-5b', 'tools', 'bench', 'sota'))
import campaign as C          # noqa: E402  the parsers of the reference codes

LOG = ('name,rc,start,end,wall,user,sys,maxrss_kB,foreign,load1_before,'
       'busy_before,load1_after').split(',')
BNX = re.compile(r'^\s*BranchAndXSolver\s*=\s*(\[[^\]]*\]|\S+)\s*(\(stop\))?'
                 r'\s+([0-9.]+) s', re.M)


def text(blk, name, ext):
    p = os.path.join(TROOT, 'runs', blk, name + '.' + ext)
    return open(p, errors='replace').read() if os.path.exists(p) else ''


def lpaworld(t):
    """the seconds and the phases per episode, over the episodes after the
    first of every world (the clock of AStarBench at 05aad4f runs from the
    close of the batch of the changes to the end of the solve)"""
    rows = [r for r in csv.DictReader(l for l in t.splitlines()
                                      if l.startswith('lpaworld,') or
                                      l.startswith('domain,'))
            if r.get('episode', '0') != '0']
    if not rows or any(r['ok'] != '1' for r in rows):
        return None
    return {'status': 'solved',
            'seconds': st.fmean(float(r['seconds']) for r in rows),
            'phases': st.fmean(float(r['phases']) for r in rows),
            'episodes': len(rows)}


def bnx(t):
    """the line of the tester of the relaxation-based B&B: the value or the
    interval, (stop) at the time limit, and the seconds of the solve"""
    m = list(BNX.finditer(t))
    if not m:
        return None
    m = m[-1]
    n = re.findall(r'nodes_evaluated=(\d+)', t) or \
        re.findall(r'stats (?:serial|workers=\d+) .*?nodes=(\d+)', t)
    return {'status': 'stop' if m.group(2) else 'solved',
            'seconds': float(m.group(3)), 'value': m.group(1),
            'nodes': int(n[-1]) if n else None}


def pbb(t, wall):
    """pbb of Gmys et al.: its own time if it prints one, else the wall
    time of the process (to be checked on the dry run, see PLAN.md)"""
    m = re.findall(r'(?i)(?:elapsed|walltime|total time)\D{0,20}([0-9.]+)', t)
    n = re.findall(r'TOT-BRANCHED\s+(\d+)', t)
    return {'status': 'solved', 'seconds': float(m[-1]) if m else wall,
            'clock': 'code' if m else 'process',
            'nodes': int(n[-1]) if n else None}


def parse(name, out, err, wall):
    """(set, code, instance, cores, rep) of a run and its parsed result"""
    rep = int(name.rsplit('-r', 1)[1])
    base = name.rsplit('-r', 1)[0]
    if base.startswith(('t20-', 'bar-')):
        f = base.split('-')
        return ('t20' if f[0] == 't20' else 'barrier', f[-2],
                '-'.join(f[1:-2]), int(f[-1]), rep), lpaworld(out)
    if base.startswith('aa-'):                 # aa-<block>-<start|end>-<i>
        f = base.split('-')
        return ('canary', f[1] + '-' + f[2], f[3], 1, rep), \
            C.p_astarbench(out)
    if base.startswith(('k-', 'g-')):
        inst, v = base[2:].rsplit('-', 1)
        return ('knap' if base[0] == 'k' else 'gap', v, inst,
                16 if '16' in v else 1, rep), bnx(out)
    if base.startswith('rk-load-'):
        return ('rubik-tables', 'rk-load', base[8:], 1, rep), \
            {'status': 'solved', 'seconds': wall}
    if base.startswith('rk-tables'):
        return ('rubik-tables', 'rk-tables16', '1', 16, rep), \
            {'status': 'solved', 'seconds': wall}
    inst, code = base.rsplit('-', 1)
    p = 16 if code.endswith('16') else 1
    if base.startswith('rk-'):
        return ('rubik', code, inst[3:], p, rep), \
            ({'status': 'solved', 'seconds': wall} if 'solved' in out
             else None)
    if base.startswith('k24-'):
        return ('tiles24', code, inst[4:], p, rep), C.p_pdbbench(out)
    if base.startswith('ta'):
        if code.startswith('pbb'):
            return ('flowshop', code, inst, p, rep), pbb(out + err, wall)
        return ('flowshop', code, inst, p, rep), C.p_bbbench(out)
    if base.startswith('dm-'):
        return ('dimacs', code, inst[3:], p, rep), C.p_bbbench(out)
    s = ('korf100' if base.startswith('k15-') else
         'planning' if base.startswith('pl-') else
         'msa' if base.startswith('msa-') else 'grid')
    i = inst.split('-', 1)[1] if s != 'grid' else inst
    parser = {'search': C.p_search, 'pbnf16': C.p_pbnf, 'hdajf16': C.p_sota,
              'hdajf1': C.p_sota, 'hog2': C.p_sota, 'fd': C.p_fd}
    r = parser.get(code, C.p_astarbench)(out + ('\n' + err if code == 'fd'
                                                else ''))
    return (s, code, i, p, rep), r


def main():
    os.makedirs(OUT, exist_ok=True)
    runs = []
    for log in sorted(glob.glob(os.path.join(TROOT, 'runs', '*', 'runs.log'))):
        blk = os.path.basename(os.path.dirname(log))
        for row in csv.reader(open(log)):
            d = dict(zip(LOG, row))
            if blk == 'prep':
                continue
            key, r = parse(d['name'], text(blk, d['name'], 'out'),
                           text(blk, d['name'], 'err'), float(d['wall']))
            ok = d['rc'] == '0' and r is not None and \
                r.get('status') in ('solved', 'stop')
            runs.append(dict(block=blk, name=d['name'], set=key[0],
                             code=key[1], inst=key[2], cores=key[3],
                             rep=key[4], rc=d['rc'], ok=int(ok),
                             status=(r or {}).get('status', ''),
                             seconds=(r or {}).get('seconds', ''),
                             nodes=(r or {}).get('nodes',
                                                 (r or {}).get('expanded',
                                                               '')),
                             phases=(r or {}).get('phases', ''),
                             wall=d['wall'], foreign=d['foreign'],
                             load1_before=d['load1_before'],
                             busy_before=d['busy_before']))
    if not runs:
        sys.exit('no runs in ' + TROOT)
    with open(os.path.join(OUT, 'timings.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(runs[0]))
        w.writeheader()
        w.writerows(runs)
    cells(runs)


def by(runs, **k):
    return [r for r in runs if r['ok'] and
            all(r[a] == b for a, b in k.items())]


def aa_gap(ts):
    """the A/A gap of two repetitions, relative to their mean"""
    return abs(ts[0] - ts[1]) / ((ts[0] + ts[1]) / 2) if len(ts) >= 2 \
        and ts[0] + ts[1] > 0 else None


def cells(runs):
    T = collections.defaultdict(dict)        # (set, code) -> inst -> [t]
    for r in runs:
        if r['ok'] and r['seconds'] != '':
            T[(r['set'], r['code'])].setdefault(r['inst'], []).append(
                float(r['seconds']))
    load = st.median(t for v in T[('rubik-tables', 'rk-load')].values()
                     for t in v) if T[('rubik-tables', 'rk-load')] else 0.0
    for k in [k for k in T if k[0] == 'rubik']:   # IDA* less the tables
        T[k] = {i: [t - load for t in v] for i, v in T[k].items()}
    out = []

    def cell(line, table, row, col, val, how):
        out.append(dict(line=line, table=table, row=row, column=col,
                        value=val, how=how))

    # tab:timings2: seconds per instance over the instances solved by every
    # code of the row; the A/A is the median gap of the two passes
    rows = (('15-puzzle, 100', 'korf100', 'astar', ('search', 'pbnf16', 'hdajf16'), 'hda16'),
            ('24-puzzle, 4', 'tiles24', 'ida', (), 'pida16'),
            ('grid maps', 'grid', 'astar', ('hog2',), 'hda16'),
            ('planning tasks', 'planning', 'astar', ('fd',), 'hda16'),
            ('alignment', 'msa', 'astar', ('hdajf16',), 'hda16'),
            ("Rubik's cube, 10", 'rubik', 'ida', (), 'pida16'),
            ('flowshop ta001--ta010', 'flowshop', 'seq', ('pbb1', 'pbb16'), 'st16'),
            ('DIMACS cliques', 'dimacs', 'seq', (), 'st16'),
            ('knapsack and GAP', None, None, None, None))
    for line, (row, s, seq, refs, par) in zip(range(4334, 4343), rows):
        if s is None:                            # from the runs of tab:milp
            A = {**T[('knap', 'stealing1')], **{'d10100': T[('gap', 'st1')].get('d10100', [])}}
            R = {**T[('knap', 'serial')], **{'d10100': T[('gap', 'r60')].get('d10100', [])}}
            P = {**T[('knap', 'stealing16')], **{'d10100': T[('gap', 'st16')].get('d10100', [])}}
            codes = {'seq': A, 'native': R, 'p16': P}
        else:
            codes = {c: T[(s, c)] for c in (seq, par) + tuple(refs)}
        common = set.intersection(*(set(i for i, v in d.items() if v)
                                    for d in codes.values() if d)) \
            if any(codes.values()) else set()
        mean = {c: st.fmean(st.fmean(d[i]) for i in common)
                for c, d in codes.items() if d and common}
        gaps = [g for d in codes.values() for i in common
                if (g := aa_gap(d.get(i, []))) is not None]
        n = '%d instances' % len(common)
        if s is None:
            cell(line, 'tab:timings2', row, 'sequential', mean.get('seq'), n)
            cell(line, 'tab:timings2', row, 'codes of the authors',
                 mean.get('native'), 'native search, ' + n)
            cell(line, 'tab:timings2', row, 'ours, p = 16', mean.get('p16'), n)
        else:
            cell(line, 'tab:timings2', row, 'sequential', mean.get(seq), n)
            best = min(((mean[c], c) for c in refs if c in mean),
                       default=(None, '--'))
            cell(line, 'tab:timings2', row, 'codes of the authors', best[0],
                 '%s, %s' % (best[1], n))
            cell(line, 'tab:timings2', row, 'ours, p = 16', mean.get(par), n)
        cell(line, 'tab:timings2', row, 'A/A noise',
             st.median(gaps) if gaps else None,
             'median relative gap of the 2 passes, %d pairs' % len(gaps))

    # tab:timings: seconds per episode, mean over the repetitions
    cols = (('A*', 'astar', 1), ('LPA*', 'lpa', 1), ('D* Lite', 'dstarlite', 1),
            ('HDA*, 16', 'hda', 16), ('p = 2', 'hdlpa', 2), ('4', 'hdlpa', 4),
            ('8', 'hdlpa', 8), ('16', 'hdlpa', 16))
    for line, w in zip(range(4359, 4363),
                       ('fig8', 'Berlin_0_512', 'brc202d', 'rgraph')):
        gaps = []
        for name, a, p in cols:
            ts = [float(r['seconds']) for r in sorted(by(runs, set='t20', code=a, inst=w, cores=p), key=lambda r: r['rep'])]
            cell(line, 'tab:timings', w, name, st.fmean(ts) if ts else None,
                 'seconds per episode, mean of %d runs' % len(ts))
            if (g := aa_gap(ts)) is not None:
                gaps.append(g)
        cell(line, 'tab:timings', w, 'A/A', st.median(gaps) if gaps else None,
             'median gap of runs 1 and 2 over the 8 columns')

    # tab:milp and tab:knapgap: nodes with 16 workers, mean and range of 5
    def nodes(code, inst=None, s='gap'):
        rr = by(runs, set=s, code=code)
        if inst:
            rr = [r for r in rr if r['inst'] == inst]
        per = collections.defaultdict(int)
        for r in rr:
            per[r['rep']] += int(r['nodes'] or 0)
        v = list(per.values())
        return (st.fmean(v), min(v), max(v), len(v)) if v else None
    for col, v in (('shared, 16', 'sh16'), ('stealing, 16', 'st16'), ('affinity, 16', 'af16')):
        cell(3702, 'tab:milp', 'GAP d10100', col, nodes(v, 'd10100'), 'mean, min, max, runs')
    for col, v in (('shared, 16', 'shared16'), ('stealing, 16', 'stealing16'), ('affinity, 16', 'affinity16')):
        cell(3703, 'tab:milp', 'knapsack, 12', col, nodes(v, s='knap'), 'sum of the 12 per run; mean, min, max, runs')
    for line, e in zip(range(3818, 3824), ('e05100', 'e05200', 'e10100', 'e10200', 'e20100', 'e20200')):
        cell(line, 'tab:knapgap', e, 'p = 16 (mean), range', nodes('st16', e), 'mean, min, max, runs')
    # the TODOs of the text
    for line, what, s, code, inst in (
            (3665, 'counts at rest, native and p = 1', 'gap', None, None),
            (3679, 'd20200 within 1800 s', 'gap', None, 'd20200'),
            (3717, 'e10400 within 1800 s', 'gap', None, 'e10400')):
        rr = [r for r in runs if r['set'] == s and (inst is None or r['inst'] == inst)
              and (inst or r['code'] in ('r60', 'st1'))]
        cell(line, 'text', what, '', '; '.join(
            '%s %s r%d: %s %s nodes %s s' % (r['inst'], r['code'], r['rep'], r['status'], r['nodes'], r['seconds'])
            for r in rr), 'every run')
    tb = T[('rubik-tables', 'rk-tables16')]
    cell(3504, 'text', 'tables of the cube', 'built on 16 cores / read',
         ('%.1f' % st.fmean(t for v in tb.values() for t in v) if tb else None,
          '%.1f' % load), 'wall of the run in an empty cache; median wall of the load runs')
    for p in (2, 4, 8, 16):
        rr = by(runs, set='barrier', code='hdlpa', cores=p)
        if rr:
            s_ = st.fmean(float(r['seconds']) for r in rr)
            ph = st.fmean(float(r['phases']) for r in rr)
            cell(4168, 'text', 'barrier', 'p = %d' % p,
                 (s_, ph, s_ / ph if ph else None),
                 'seconds and phases per episode with no change, seconds per phase')
    with open(os.path.join(OUT, 'cells.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    for c in out:
        print('%5s  %-13s %-24s %-22s %s  [%s]' % (c['line'], c['table'], c['row'], c['column'], c['value'], c['how']))
    canary = collections.defaultdict(list)
    for r in by(runs, set='canary'):
        canary[r['code']].append(float(r['seconds']))
    for b, v in sorted(canary.items()):
        print('canary %s: %.3f s in all over %d runs' % (b, sum(v), len(v)))


if __name__ == '__main__':
    main()
