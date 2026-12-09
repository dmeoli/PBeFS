#!/usr/bin/env python3
###############################################################################
#                                                                             #
#   tables.py: the Markdown tables of the README from the CSV of campaign.sh  #
#                                                                             #
#   Usage:  tables.py <out of campaign.sh>                                    #
#                                                                             #
#   For each table it sums, over the instances, the median of the             #
#   repetitions of a run, and prints the time of every search on every        #
#   number of cores, the speedup over sequential A* and the A/A noise, i.e.,  #
#   the median and the largest relative gap between two repetitions of the    #
#   same run, each in a process of its own. A cell is empty when a search     #
#   did not solve all the instances. Table F gives, for each problem, the     #
#   median over its instances of the speedup of each search over the          #
#   sequential one on 1 core, with the range over the instances; a cell is    #
#   marked ! when a run found a cost other than the sequential one. With the  #
#   sota.csv of tools/bench/sota/campaign.py in <out>, it gives the tables    #
#   of the campaign against the state of the art [see sota()].                #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

import collections
import csv
import os
import statistics
import sys


def load(path):
    """the rows of a CSV, or [] if it is not there"""
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return list(csv.DictReader(f))


# the selections of BranchAndBoundBench, in its column dist
SELECTIONS = ('best_first', 'depth_first', 'breadth_first', 'best_estimate',
              'plunging')


def name(r):
    """the name of a search in the tables"""
    a = r['algo']
    if r['dist'] in SELECTIONS:
        if a == 'sequential':
            return 'B&B sequential'
        if a == 'farm':
            return 'B&B farm (FastFlow)'
        if a == 'mpi':
            return 'B&B MPI'
        return 'B&B %s %s' % (a, r['runtime'])
    if a == 'hda':
        return 'HDA*[%s] %s' % (r['dist'], r['runtime'])
    if a in ('spa', 'mqa', 'pbnf', 'pase') and r['runtime'] != 'thread':
        return {'spa': 'SPA*', 'mqa': 'MQA*', 'pbnf': 'Safe PBNF',
                'pase': 'PA*SE'}[a] + ' ' + r['runtime']
    return {'astar': 'A* ' + r['open'], 'spa': 'SPA*', 'mqa': 'MQA*',
            'pbnf': 'Safe PBNF', 'farm': 'farm (FastFlow)', 'pase': 'PA*SE',
            'burns': 'A* of Burns et al.'}.get(a, a)


def summarize(rows):
    """{ ( search , cores ) : ( total seconds , instances ) } and the gaps"""
    runs = collections.defaultdict(list)
    for r in rows:
        if r['status'] != 'solved':
            continue
        runs[(name(r), int(r['cores']), r['instance'])].append(
            float(r['seconds']))
    tot = collections.defaultdict(float)
    cnt = collections.Counter()
    gaps = []
    for (s, c, i), v in runs.items():
        tot[(s, c)] += statistics.median(v)
        cnt[(s, c)] += 1
        if len(v) >= 2 and max(v) > 0:
            gaps.append((max(v) - min(v)) / max(v))
    return tot, cnt, gaps


def scaling(title, rows, seq):
    """the table of the times of the searches on every number of cores"""
    tot, cnt, gaps = summarize(rows)
    inst = max(cnt.values()) if cnt else 0
    cores = sorted({c for (_, c) in tot})
    searches = sorted({s for (s, _) in tot}, key=lambda s: (s != seq, s))
    base = tot.get((seq, 1))
    print('**%s** (%d instances; seconds, and speedup over %s on 1 core)\n'
          % (title, inst, seq))
    print('| search | ' + ' | '.join(str(c) for c in cores) + ' |')
    print('|---|' + '---|' * len(cores))
    for s in searches:
        cells = []
        for c in cores:
            if cnt.get((s, c)) != inst:
                cells.append('')
            elif base:
                cells.append('%.2f (%.1fx)' % (tot[(s, c)],
                                               base / tot[(s, c)]))
            else:
                cells.append('%.2f' % tot[(s, c)])
        print('| %s | %s |' % (s, ' | '.join(cells)))
    if gaps:
        print('\nA/A noise: median %.1f%%, largest %.1f%% over %d pairs.\n'
              % (100 * statistics.median(gaps), 100 * max(gaps), len(gaps)))


def table_a(rows):
    """sequential A* on the 100 instances of Korf, the median of the runs
    of each instance (A* with buckets runs twice, the A/A of the table)"""
    by = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rows:
        if r['status'] == 'solved':
            by[name(r)][r['instance']].append(r)
    print('| search | solved | seconds | expanded | expansions/s |')
    print('|---|---|---|---|---|')
    gaps = []
    for s, inst in sorted(by.items()):
        sec = sum(statistics.median(float(r['seconds']) for r in v)
                  for v in inst.values())
        exp = sum(int(v[0]['expanded']) for v in inst.values())
        for v in inst.values():
            t = [float(r['seconds']) for r in v]
            if len(t) >= 2 and max(t) > 0:
                gaps.append((max(t) - min(t)) / max(t))
        print('| %s | %d | %.1f | %.3g | %.2f M |'
              % (s, len(inst), sec, exp, exp / sec / 1e6 if sec else 0))
    if gaps:
        print('\nA/A noise: median %.1f%%, largest %.1f%% over %d pairs.'
              % (100 * statistics.median(gaps), 100 * max(gaps), len(gaps)))
    print()


def table_e(rows):
    """the examples, the median of their runs"""
    by = collections.defaultdict(list)
    order = []
    for r in rows:
        k = (r['example'], r['arguments'])
        if k not in by:
            order.append(k)
        by[k].append(r)
    print('| example | arguments | cost | expanded | milliseconds |')
    print('|---|---|---|---|---|')
    for k in order:
        v = [r for r in by[k] if r['seconds']]
        if not v:
            continue
        ms = statistics.median(float(r['seconds']) for r in v) * 1000
        print('| %s | %s | %s | %s | %s |' % (k[0], k[1] or '-',
              v[0]['cost'] or '-', v[0]['expanded'],
              '%.0f' % ms if ms >= 100 else '%.3g' % ms))
    print()


def table_f(rows):
    """every search on each problem: the median over the instances of the
    speedup over the sequential search on 1 core, the median of the
    repetitions of each run taken first, and its range over the instances;
    a cell is empty if a run of the search did not solve its instance, and
    marked ! if a run found a cost other than the sequential one"""
    order = []
    for r in rows:
        if r['problem'] not in order:
            order.append(r['problem'])
    for p in order:
        rs = [r for r in rows if r['problem'] == p]
        seq = 'B&B sequential' if any(r['dist'] in SELECTIONS for r in rs) \
            else 'A* buckets'
        ref = {}                      # instance -> ( cost , [ seconds ] )
        for r in rs:
            if name(r) == seq and r['status'] == 'solved':
                c, t = ref.get(r['instance'], (float(r['cost']), []))
                ref[r['instance']] = (c, t + [float(r['seconds'])])
        runs = collections.defaultdict(list)
        bad = set()
        failed = set()
        for r in rs:
            k = (name(r), int(r['cores']))
            if r['status'] != 'solved' or r['instance'] not in ref:
                failed.add(k)
                continue
            c = ref[r['instance']][0]
            if abs(float(r['cost']) - c) > 1e-8 * (1 + abs(c)):
                bad.add(k)
            runs[k + (r['instance'],)].append(float(r['seconds']))
        cores = sorted({c for (_, c, _) in runs})
        searches = sorted({s for (s, _, _) in runs},
                          key=lambda s: (s != seq, s))
        base = {i: statistics.median(t) for i, (_, t) in ref.items()}
        gaps = []
        for v in runs.values():
            if len(v) >= 2 and max(v) > 0:
                gaps.append((max(v) - min(v)) / max(v))
        work = {r['slow'] for r in rs} - {'0'}
        times = ' to '.join('%.3g' % x for x in sorted(
            {min(base.values()), max(base.values())})) if base else '-'
        print('**%s** (%d instance%s%s; median speedup over %s on 1 core, '
              'which takes %s s, and its range over the instances)\n'
              % (p, len(base), '' if len(base) == 1 else 's',
                 ', work %s per expansion' % work.pop()
                 if len(work) == 1 else '', seq, times))
        print('| search | ' + ' | '.join(str(c) for c in cores) + ' |')
        print('|---|' + '---|' * len(cores))
        for s in searches:
            cells = []
            for c in cores:
                sp = [base[i] / statistics.median(runs[(s, c, i)])
                      for i in base if runs.get((s, c, i))]
                if (s, c) in failed or len(sp) < len(base) or \
                        min(statistics.median(runs[(s, c, i)])
                            for i in base) <= 0:
                    cells.append('!' if (s, c) in bad else '')
                    continue
                cell = '%.2g' % statistics.median(sp)
                if len(sp) > 1:
                    cell += ' (%.2g-%.2g)' % (min(sp), max(sp))
                cells.append(cell + (' !' if (s, c) in bad else ''))
            print('| %s | %s |' % (s, ' | '.join(cells)))
        if gaps:
            print('\nA/A noise: median %.1f%%, largest %.1f%% over %d pairs.'
                  '\n' % (100 * statistics.median(gaps), 100 * max(gaps),
                           len(gaps)))
        else:
            print()


# the campaign of tools/bench/sota: the sequential reference of PBeFS of
# each benchmark (the variant against which every other one is compared at
# the same number of cores), and the sequential search of each code against
# which its parallel searches give their speedup
SOTA_SEQ = {'korf100': 'astar-buckets', 'tiles24': 'astar',
            'grid-burns-unit': 'astar', 'grid-burns-life': 'astar',
            'grid-jinnai': 'astar', 'msa': 'astar', 'movingai': 'astar',
            'rubik': 'ida'}
SOTA_IDA = ('ida', 'idastar', 'pida')
# the benchmarks that maximize (the size of a clique, the profit of a
# knapsack): their cost of reference is the largest of the sequential runs
SOTA_MAX = ('clique', 'bnb-knapsack', 'bnb-knapsack-slow')


def sota_maximize(bench):
    return bench in SOTA_MAX


def quantiles(v):
    """the median and the quartiles of v"""
    v = sorted(v)
    if len(v) == 1:
        return v[0], v[0], v[0]
    q = statistics.quantiles(v, n=4, method='inclusive')
    return q[1], q[0], q[2]


def sota_cell(v):
    """a median with its interquartile interval, or '' if there is none"""
    if not v:
        return ''
    m, a, b = quantiles(v)
    return '%.3g [%.3g, %.3g]' % (m, a, b) if len(v) > 1 else '%.3g' % m


def sota_seq_of(bench, variant):
    if bench == 'korf100' and any(variant.startswith(x)
                                  for x in SOTA_IDA):
        return 'ida'
    if bench.startswith('bnb-'):
        return 'sequential'
    if bench == 'clique':
        return 'coloring'
    return SOTA_SEQ.get(bench, 'astar')


def sota_layout(timed):
    """the bytes per node of the two layouts of A* and HDA* (compact, the
    default, and wide), and the peak resident memory, medians over the
    instances solved by both"""
    pairs = (('astar-buckets', 'astar-wide'), ('astar', 'astar-wide'),
             ('hda-Z', 'hda-Z-wide'))
    by = collections.defaultdict(list)
    for r in timed:
        if (r['code'] == 'pbefs' and r['status'] == 'solved' and
                any(r['variant'] in p for p in pairs)):
            # PDBBench gives no bytes of the search: the memory only
            bpn = (int(r['bytes']) / int(r['stored'])
                   if r['bytes'] and r['stored'] and int(r['stored']) > 0
                   else None)
            by[(r['bench'], r['variant'], r['cores'], r['inst'])].append(
                (bpn, int(r['maxrss_kb'] or 0) / 1048576))
    if not by:
        return
    print('### The layout of the nodes\n')
    print('Medians over the instances solved in both layouts of the bytes '
          'per stored node (the counter bytes of the search over its stored '
          'nodes) and of the peak resident memory in GB, and of the ratio '
          'of the wide layout over the compact one.\n')
    print('| benchmark | search | cores | instances | bytes per node, '
          'compact | wide | wide over compact | GB, compact | GB, wide |')
    print('|---|---|---|---|---|---|---|---|---|')
    keys = sorted({(k[0], k[2]) for k in by})
    for bench, cores in keys:
        for comp, wide in pairs:
            insts = [k[3] for k in by if k[:3] == (bench, comp, cores) and
                     (bench, wide, cores, k[3]) in by]
            if not insts:
                continue
            def bpn(var, i):
                v = [x[0] for x in by[(bench, var, cores, i)]
                     if x[0] is not None]
                return statistics.median(v) if v else None
            bc = [bpn(comp, i) for i in insts]
            bw = [bpn(wide, i) for i in insts]
            gc = [statistics.median(x[1] for x in by[(bench, comp, cores,
                                                      i)]) for i in insts]
            gw = [statistics.median(x[1] for x in by[(bench, wide, cores,
                                                      i)]) for i in insts]
            have = [(c, w) for c, w in zip(bc, bw)
                    if c is not None and w is not None]
            print('| %s | %s | %s | %d | %s | %s | %s | %.2f | %.2f |'
                  % (bench, comp, cores, len(insts),
                     '%.1f' % statistics.median(c for c, _ in have)
                     if have else '',
                     '%.1f' % statistics.median(w for _, w in have)
                     if have else '',
                     sota_cell([w / c for c, w in have if c > 0]),
                     statistics.median(gc), statistics.median(gw)))
    print()


def sota_replanning(timed):
    """the incremental searches against A* (and HDA*) from scratch on the
    worlds of Koenig et al.: per world, the median over the instances of
    the seconds and of the expansions of the replanning (the episodes after
    the first) of the search from scratch over those of each incremental
    search, at the same cores"""
    lpa = [r for r in timed if r['bench'].startswith('lpa-') and
           r['code'] == 'pbefs' and r['status'] == 'solved']
    if not lpa:
        return
    med = collections.defaultdict(list)
    for r in lpa:
        med[(r['bench'], r['variant'], r['cores'], r['inst'])].append(
            (float(r['seconds']), int(r['expanded'] or 0)))
    print('### Replanning against the search from scratch\n')
    print('For each world of Koenig, Likhachev and Furcy (AIJ 2004), the '
          'median over the instances of the seconds and of the expansions '
          'of the replanning (all the episodes after the first) of A* from '
          'scratch, on 1 core, or of HDA* from scratch, on more, over those '
          'of each incremental search (above 1, the incremental search is '
          'faster).\n')
    print('| world | search | cores | instances | seconds | time of the '
          'search from scratch over it | expansions from scratch over it |')
    print('|---|---|---|---|---|---|---|')
    keys = sorted({k[:3] for k in med if k[1] not in ('astar', 'hda')},
                  key=lambda k: (k[0], int(k[2]), k[1]))
    for bench, var, cores in keys:
        base = 'astar' if cores == '1' else 'hda'
        insts = [k[3] for k in med if k[:3] == (bench, var, cores) and
                 (bench, base, cores, k[3]) in med]
        if not insts:
            continue
        sec, tr, er = [], [], []
        for i in insts:
            s0 = statistics.median(x[0] for x in med[(bench, var, cores, i)])
            e0 = statistics.median(x[1] for x in med[(bench, var, cores, i)])
            sb = statistics.median(x[0] for x in med[(bench, base, cores,
                                                      i)])
            eb = statistics.median(x[1] for x in med[(bench, base, cores,
                                                      i)])
            sec.append(s0)
            if s0 > 0:
                tr.append(sb / s0)
            if e0 > 0:
                er.append(eb / e0)
        print('| %s | %s | %s | %d | %s | %s | %s |'
              % (bench, var, cores, len(insts), sota_cell(sec),
                 sota_cell(tr), sota_cell(er)))
    print()


def sota_incremental_bnb(rows):
    """the incremental B&B against the search from the root of each changed
    instance (counts): the median over the instances of the evaluations of
    the repairs over those of the searches from the root"""
    inc = [r for r in rows if r['bench'].startswith('bnb-inc-') and
           r['expanded'] and r['evaluated']]
    if not inc:
        return
    print('### The incremental B&B\n')
    print('For each problem, the median over the instances of the '
          'evaluations of the repairs of IncrementalBranchAndBound after '
          'the batches of changes over those of the searches from the root '
          'of the changed instances (below 1, the repair evaluates fewer '
          'nodes), and the restarts the repair chose; "wrong" counts the '
          'runs whose repair found another value than the root.\n')
    print('| problem | scheme | cores | instances | repair over root | '
          'restarts | wrong |')
    print('|---|---|---|---|---|---|---|')
    grp = collections.defaultdict(list)
    for r in inc:
        grp[(r['bench'], r['variant'], r['cores'])].append(r)
    for k in sorted(grp):
        v = grp[k]
        ok = [r for r in v if r['status'] == 'solved' and
              int(r['evaluated']) > 0]
        print('| %s | %s | %s | %d | %s | %s | %s |'
              % (k + (len(v), sota_cell([int(r['expanded']) /
                                         int(r['evaluated']) for r in ok]),
                      sum(int(r['iterations'] or 0) for r in v),
                      len(v) - len(ok) or '')))
    print()


def sota(out):
    """the tables of the campaign against the state of the art: for each
    benchmark, each code and variant, and each number of cores, the
    instances solved, the median over the instances (and the interquartile
    interval) of the seconds, of the time of the code over the time of
    PBeFS at the same cores, and of the speedup over the sequential search
    of the same code; then the A/A noise, the counters of perf stat per
    expansion, and, for the cube, the complete iterations of IDA* apart
    from the last one"""
    rows = load(os.path.join(out, 'sota.csv'))
    if not rows:
        return
    timed = [r for r in rows if r['kind'] == 'time']
    # the cost of each instance, the least of its sequential runs (all the
    # benchmarks minimize, and a reference code may stop above the optimum);
    # a run that finds another one is counted apart and left out of the
    # medians
    best = {}
    for r in timed:
        if r['status'] == 'solved' and r['cores'] == '1':
            k = (r['bench'], r['inst'])
            c = float(r['cost'])
            if sota_maximize(r['bench']):
                best[k] = max(best.get(k, -float('inf')), c)
            else:
                best[k] = min(best.get(k, float('inf')), c)
    by = collections.defaultdict(list)       # run -> [ seconds ]
    wrong = collections.Counter()
    for r in timed:
        if r['status'] == 'solved' and r['seconds']:
            c = best.get((r['bench'], r['inst']))
            k = (r['bench'], r['code'], r['variant'], r['cores'])
            if c is not None and abs(float(r['cost']) - c) > \
                    1e-6 * (1 + abs(c)):
                wrong[k] += 1
                continue
            by[k + (r['inst'],)].append(float(r['seconds']))
    med = {k: statistics.median(v) for k, v in by.items()}
    for bench in sorted({r['bench'] for r in timed}):
        insts = {r['inst'] for r in timed if r['bench'] == bench}
        keys = sorted({(r['code'], r['variant']) for r in timed
                       if r['bench'] == bench},
                      key=lambda x: (x[0] != 'pbefs', x))
        cores = sorted({int(r['cores']) for r in timed
                        if r['bench'] == bench})
        print('### %s (%d instances)\n' % (bench, len(insts)))
        print('Each row: the instances solved with the optimal cost, and '
              'the runs that found another one (left out of the rest); '
              'median seconds; median of the '
              'time over the time of PBeFS (%s, or its parallel variant of '
              'the same family, at the same cores); median speedup over the '
              'sequential search of the same code; for a search of PBeFS, '
              'the median of the time of the fastest reference code at the '
              'same cores over its time (above 1, PBeFS is faster), where '
              'the benchmark has reference codes; the brackets give the '
              'interquartile interval over the instances.\n'
              % sota_seq_of(bench, ''))
        print('| code | variant | cores | solved | wrong | seconds | '
              'over PBeFS | speedup | best reference over it |')
        print('|---|---|---|---|---|---|---|---|---|')
        for code, var in keys:
            for c in cores:
                ks = [i for i in insts
                      if (bench, code, var, str(c), i) in med]
                if not ks:
                    # every run found another cost: a reference code
                    # misconfigured, or a search of PBeFS wrong, shown
                    if wrong[(bench, code, var, str(c))]:
                        print('| %s | %s | %d | 0 | %d | | | | |'
                              % (code, var, c,
                                 wrong[(bench, code, var, str(c))]))
                    continue
                secs = [med[(bench, code, var, str(c), i)] for i in ks]
                # PBeFS: its sequential search on 1 core, else the fastest
                # of its variants of the same family on the instance
                ratio = []
                for i in ks:
                    if c == 1:
                        ref = med.get((bench, 'pbefs',
                                       sota_seq_of(bench, var), '1', i))
                    else:
                        fam = sota_seq_of(bench, var)
                        cand = [med[k] for k in med
                                if k[0] == bench and k[1] == 'pbefs' and
                                k[3] == str(c) and k[4] == i and
                                sota_seq_of(bench, k[2]) == fam]
                        ref = min(cand) if cand else None
                    if ref and ref > 0:
                        ratio.append(med[(bench, code, var, str(c), i)] /
                                     ref)
                sp = []
                if c > 1:
                    for i in ks:
                        s1 = [med[k] for k in med
                              if k[:2] == (bench, code) and k[3] == '1' and
                              k[4] == i and sota_seq_of(bench, k[2]) ==
                              sota_seq_of(bench, var)]
                        if s1 and med[(bench, code, var, str(c), i)] > 0:
                            sp.append(min(s1) /
                                      med[(bench, code, var, str(c), i)])
                gain = []
                if code == 'pbefs':
                    for i in ks:
                        refs = [med[k] for k in med
                                if k[0] == bench and k[1] != 'pbefs' and
                                k[3] == str(c) and k[4] == i]
                        mine = med[(bench, code, var, str(c), i)]
                        if refs and mine > 0:
                            gain.append(min(refs) / mine)
                print('| %s | %s | %d | %d | %s | %s | %s | %s | %s |'
                      % (code, var, c, len(ks),
                         wrong[(bench, code, var, str(c))] or '',
                         sota_cell(secs), sota_cell(ratio), sota_cell(sp),
                         sota_cell(gain)))
        gaps = [(max(v) - min(v)) / max(v)
                for k, v in by.items() if k[0] == bench and len(v) > 1 and
                max(v) > 0]
        if gaps:
            g = sorted(gaps)
            print('\nA/A noise: median %.1f%%, 90th percentile %.1f%%, '
                  'largest %.1f%% over %d runs repeated.\n'
                  % (100 * statistics.median(g),
                     100 * g[int(0.9 * (len(g) - 1))], 100 * g[-1],
                     len(g)))
        else:
            print()
    sota_layout(timed)
    sota_replanning(timed)
    sota_incremental_bnb(rows)
    perf = [r for r in rows if r['kind'] == 'perf' and
            r['status'] == 'solved' and r['expanded'] and
            int(r['expanded']) > 0]
    if perf:
        print('### Counters per expansion (perf stat)\n')
        print('Medians over the instances of each counter divided by the '
              'expansions; IPC is instructions over cycles.\n')
        cols = ('cycles', 'instructions', 'llc_misses', 'dtlb_misses',
                'stalled_backend', 'stalled_frontend')
        print('| benchmark | code | variant | cores | ' +
              ' | '.join(cols) + ' | IPC |')
        print('|---|---|---|---|' + '---|' * (len(cols) + 1))
        grp = collections.defaultdict(list)
        for r in perf:
            grp[(r['bench'], r['code'], r['variant'], int(r['cores']))]\
                .append(r)
        for k in sorted(grp, key=lambda x: (x[0], x[1] != 'pbefs', x)):
            cells = []
            for c in cols:
                v = [int(r[c]) / int(r['expanded']) for r in grp[k]
                     if r[c]]
                cells.append('%.4g' % statistics.median(v) if v else '')
            ipc = [int(r['instructions']) / int(r['cycles'])
                   for r in grp[k] if r['instructions'] and r['cycles']]
            print('| %s | %s | %s | %d | %s | %s |'
                  % (k + (' | '.join(cells),
                          '%.2f' % statistics.median(ipc) if ipc else '')))
        print()
    cube = [r for r in rows if r['bench'] == 'rubik']
    if cube:
        print('### The cube: the complete iterations and the last one\n')
        print('"complete" sums the expansions of the iterations of bound '
              'd - 1 and d - 2 (the earlier ones are below 1% of them), '
              'which every run of IDA* and PIDA* makes in full; "last" is '
              'the rest, the part of the iteration of bound d searched '
              'before the first solution, which depends on the order of the '
              'search and makes speedups superlinear.\n')
        bounds = {}                     # ( instance , bound ) -> expanded
        for r in cube:
            if r['kind'] == 'count' and r['variant'].startswith('dfs-') \
                    and r['expanded']:
                bounds[(r['inst'], r['variant'])] = int(r['expanded'])
        comp = collections.defaultdict(int)
        for (i, _), e in bounds.items():
            comp[i] += e
        print('| instance | search | cores | rep | length | expanded | '
              'complete | last | seconds |')
        print('|---|---|---|---|---|---|---|---|---|')
        for r in sorted((r for r in cube if r['kind'] == 'time'),
                        key=lambda r: (r['inst'], r['variant'],
                                       int(r['cores']), r['rep'])):
            e = int(r['expanded']) if r['expanded'] else 0
            c = comp.get(r['inst'])
            print('| %s | %s | %s | %s | %s | %s | %s | %s | %s |'
                  % (r['inst'], r['variant'], r['cores'], r['rep'],
                     r['cost'] if r['status'] == 'solved' else r['status'],
                     e, c if c else '', e - c if c else '', r['seconds']))
        print()


def main(out):
    sota(out)
    a = load(os.path.join(out, 'A.csv'))
    if a:
        print('### Sequential A* on the 100 instances of Korf\n')
        table_a(a)
    b = load(os.path.join(out, 'B.csv'))
    if b:
        print('### Parallel searches on the 15-puzzle\n')
        scaling('15-puzzle', b, 'A* buckets')
    c = load(os.path.join(out, 'C.csv'))
    if c:
        print('### Parallel searches on grids\n')
        for d in ('grid4', 'grid8'):
            scaling(d, [r for r in c if r['domain'] == d], 'A* buckets')
    d = load(os.path.join(out, 'D.csv'))
    if d:
        print('### Slow expansions\n')
        for w in sorted({r['slow'] for r in d}, key=int):
            scaling('work %s per expansion' % w,
                    [r for r in d if r['slow'] == w], 'A* buckets')
    e = load(os.path.join(out, 'E.csv'))
    if e:
        print('### The examples\n')
        table_e(e)
    f = load(os.path.join(out, 'F.csv'))
    if f:
        print('### Scaling on the problems of the examples\n')
        table_f(f)


if __name__ == '__main__':
    main(sys.argv[1])

###############################################################################
############################## End of tables.py ###############################
###############################################################################
