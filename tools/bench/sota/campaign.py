#!/usr/bin/env python3
###############################################################################
#                                                                             #
#   campaign.py: PBeFS against the codes of the state of the art              #
#                                                                             #
#   Usage:  campaign.py plan | run | counts | smoke | check | estimate ...    #
#                                                                             #
#   The runs of the campaign, each a process of its own on one instance: plan #
#   prints them, estimate gives their number and a rough duration by          #
#   benchmark, run makes them under the protocol of README.md, counts makes   #
#   only the runs whose counts do not depend on the machine (kind count, the  #
#   complete iterations of IDA* on the cube), without the protocol and on any #
#   machine, smoke makes the small set of the CI (--small) without the        #
#   protocol and checks it as check does (the costs). The options (see        #
#   --help) name the work directory of fetch.sh and instances.py (--work),    #
#   the build of PBeFS (--pbefs), the directory of the results (--out), and   #
#   the machine: the NUMA node of the runs on one node (--node), the nodes of #
#   the runs on two (--nodes), the numbers of cores on one node (--threads)   #
#   and on two (--threads2), the repetitions (--reps), the cap on memory      #
#   (--mem-gb) and the scale of the timeouts; --blocks selects the blocks of  #
#   runs added to those of before (see BLOCKS and README.md).                 #
#                                                                             #
#   Every result is a line of <out>/sota.csv: the run (id, benchmark, code,   #
#   variant, instance, cores, placement, repetition, kind), its process (exit #
#   code, wall, user and system seconds, peak memory, and the CPU seconds of  #
#   the other processes of the machine while it ran, per second), then the    #
#   columns of the line of AStarBench (the counts of the search and the       #
#   seconds the code itself measures, without the reading of the instance and #
#   of the tables), then the counters of perf stat (kind perf). A run already #
#   in sota.csv is not made again, so that run resumes after an interruption; #
#   the output of each run is kept in <out>/raw.                              #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

import argparse
import atexit
import collections
import csv
import datetime
import glob
import hashlib
import os
import re
import resource
import shlex
import signal
import socket
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.realpath(os.path.join(HERE, '..', '..', '..'))
MARKER = os.path.expanduser('~/TIMED-RUN-IN-PROGRESS')

ASB_COLUMNS = ('domain,instance,algo,runtime,dist,threads,batch,flush,open,'
               'status,cost,expanded,reexpanded,generated,duplicates,sent,'
               'messages,stored,LB,CO,seconds,weight,bound,paths,evaluated,'
               'iterations,LBstored,SO,estCO,estLB,sparsity,effesti,'
               'chosen,layout,bytes,sent_bytes,bytes_nodes,bytes_closed,'
               'bytes_open').split(',')
PDB_COLUMNS = ('instance,heur,enc,compress,blank,reflect,algo,threads,status,'
               'cost,expanded,reexpanded,generated,seconds,dist,layout,sent,'
               'LB,CO').split(',')
PREFIX = ('id,bench,code,variant,inst,cores,place,rep,kind,host,exit,wall,'
          'user,sys,maxrss_kb,foreign').split(',')
PERF_EVENTS = (('cycles', 'cycles'), ('instructions', 'instructions'),
               ('llc_misses', 'LLC-load-misses'),
               ('dtlb_misses', 'dTLB-load-misses'),
               ('stalled_backend', 'stalled-cycles-backend'),
               ('stalled_frontend', 'stalled-cycles-frontend'))
PERF = [p for p, _ in PERF_EVENTS]
HEADER = PREFIX + ASB_COLUMNS + PERF

# the optimal lengths of the ten cubes of Korf (AAAI 1997, Table 2), which
# the complete iterations of IDA* are counted below
RUBIK_LENGTHS = {1: 16, 2: 17, 3: 17, 4: 17, 5: 18, 6: 18, 7: 18, 8: 18,
                 9: 18, 10: 18}

# rough seconds of a sequential run on one instance on a core of 2023, from
# the expansions of the instances and the expansion rates of the papers
# (see README.md): only for estimate, never a measure
ESTIMATE = {
    ('korf100', 'pbefs'): 1.6, ('korf100', 'pbnf'): 16.0,
    ('korf100', 'pbnf-jinnai'): 16.0, ('korf100', 'search'): 2.1,
    ('korf100', 'hog2'): 16.0, ('korf100', 'hda'): 3.1,
    ('korf100', 'hda-mpi'): 3.1,
    ('korf100-ida', 'pbefs'): 3.7, ('korf100-ida', 'search'): 2.5,
    ('korf100-ida', 'hog2'): 18.0,
    ('tiles24', 'pbefs'): 150.0, ('tiles24', 'hda'): 150.0,
    ('grid', 'pbefs'): 1.0, ('grid', 'pbnf'): 8.0,
    ('grid', 'pbnf-jinnai'): 8.0,
    ('msa', 'pbefs'): 60.0, ('msa', 'hda'): 120.0,
    ('movingai', 'pbefs'): 0.05, ('movingai', 'hog2'): 0.05,
    ('rubik', 'pbefs'): 2037.0,
    ('korf100-ddd', 'pbefs'): 6.0, ('lpaworld', 'pbefs'): 2.0,
    ('lpaworld', 'path-planning'): 4.0,
    ('clique', 'pbefs'): 120.0, ('clique', 'clisat'): 60.0,
    ('bnb', 'pbefs'): 30.0, ('bnb-inc', 'pbefs'): 60.0,
}


# the DIMACS graphs of the maximum clique, as in the tables of CliSAT (San
# Segundo et al., EJOR 2023) and of the papers it compares with, with the
# timeout of a run in seconds (the hard ones get more)
CLIQUES = {
    'brock200_1': 600, 'brock200_2': 600, 'brock200_3': 600,
    'brock200_4': 600, 'brock400_1': 7200, 'brock400_2': 7200,
    'brock400_3': 7200, 'brock400_4': 7200, 'C125.9': 600,
    'gen200_p0.9_44': 3600, 'gen200_p0.9_55': 3600, 'hamming8-4': 600,
    'hamming10-2': 600, 'johnson16-2-4': 600, 'keller4': 600,
    'keller5': 7200, 'MANN_a27': 600, 'MANN_a45': 7200,
    'p_hat300-3': 3600, 'p_hat500-2': 3600, 'p_hat500-3': 7200,
    'p_hat700-2': 3600, 'sanr200_0.7': 600, 'sanr200_0.9': 3600,
    'sanr400_0.5': 3600,
}


# the blocks of runs added to the campaign of before, each selected by
# --blocks (all of them by default, none with --small unless named), with
# what each one measures (see README.md); estimate gives the hours of each
BLOCKS = collections.OrderedDict((
    ('nblocks', 'Safe PBNF of PBeFS with the nblocks of pbnf on the grids'),
    ('single', 'Safe PBNF (both codes) and the B&B stealing on 1 core'),
    ('hard', 'strong scaling on instances of 30 s or more sequentially'),
    ('algos', 'the parallel searches never timed before, the runtimes, '
     'the batches of HDA*'),
    ('pida', 'the parallel IDA* on 1 to 32 cores on the cube, A*+IDA*'),
    ('rubik8', 'IDA* on the cube with the 8-edge tables stored mod 3'),
    ('lmcut', 'A* with LM-cut against Fast Downward on small tasks'),
    ('placement', 'the same runs on other placements, perf at the most '
     'cores'),
    ('rss', 'the peak memory of A* against search, kind rss'),
))

# the placements of a run other than the default one: split, the cores
# taken in equal parts from the nodes of --nodes; interleave, the memory
# interleaved on them instead of bound (first touch); nopin, no PBEFS_PIN;
# smt, every logical CPU of --node, the siblings of its cores included
LAYOUTS = ('split', 'interleave', 'nopin', 'smt')

# the instances of Korf whose A* by PBeFS expands from 71 to 273 million
# nodes (about 22 to 85 s on a core of dantzig), with their optimal lengths
# (the bound of PSDD): those of the strong scaling of the 15-puzzle
KORF_HARD = {17: 66, 49: 59, 60: 66, 66: 61, 82: 62, 88: 65}

# the flowshops of Taillard of the strong scaling of the B&B (block hard),
# on which the best-first search with the bound LB2 and the forward
# branching evaluates 13940191, 10230255 and 4870388 nodes (the 20 x 10
# ta020 about 6 times slower per node), with the seconds of a sequential
# run for estimate
HARD_FLOWSHOP = {8: 78.0, 10: 57.0, 20: 170.0}


def bnb_problems(small):
    """the problems of the B&B schemes: (benchmark, busy work per
    evaluation, options of BranchAndBoundBench, instance)"""
    if small:
        return [('bnb-knapsack', '0', ['--domain', 'knapsack', '--size',
                                       '2:30:1000', '--ids', '1'],
                 '2:30:1000/1')]
    out = []
    for k in (3, 8, 13):
        out.append(('bnb-knapsack', '0', ['--domain', 'knapsack', '--size',
                                          '2:90:1000', '--ids', str(k)],
                    '2:90:1000/%d' % k))
    for k in (2, 3, 4):
        out.append(('bnb-tsp', '0', ['--domain', 'tsp', '--size', '24',
                                     '--ids', str(k)], '24/%d' % k))
    for k in (1, 2, 3):
        out.append(('bnb-flowshop', '0', ['--domain', 'flowshop', '--bound',
                                          '2', '--ids', str(k)],
                    'ta%03d' % k))
    for k in (1, 2, 3):
        out.append(('bnb-knapsack-slow', '10000',
                    ['--domain', 'knapsack', '--size', '2:50:1000',
                     '--ids', str(k)], '2:50:1000/%d' % k))
    return out


def bnb_changes(small):
    """the problems of the incremental B&B: (benchmark, options of
    BranchAndBoundBench with --changes, instance)"""
    if small:
        return [('bnb-inc-knapsack', ['--domain', 'knapsack', '--size',
                                      '2:30:1000', '--ids', '1',
                                      '--changes', '3:2'], '2:30:1000/1')]
    out = []
    for k in range(1, 11):
        out.append(('bnb-inc-knapsack', ['--domain', 'knapsack', '--size',
                                         '2:90:1000', '--ids', str(k),
                                         '--changes', '20:5'],
                    '2:90:1000/%d' % k))
        out.append(('bnb-inc-clique', ['--domain', 'clique', '--size',
                                       '150:50', '--ids', str(k),
                                       '--changes', '20:5'],
                    '150:50/%d' % k))
        out.append(('bnb-inc-flowshop', ['--domain', 'flowshop', '--size',
                                         '12:5', '--ids', str(k),
                                         '--changes', '20:5'],
                    '12:5/%d' % k))
    return out


class Run:
    """one run: the benchmark, the code and its variant, the instance, the
    cores, the command (argv, its standard input, MPI or not), the parser of
    its output, the timeout, the kind (time, perf or count)"""

    def __init__(self, bench, code, variant, inst, cores, argv, parser,
                 timeout, stdin=None, mpi=False, kind='time', rep=1,
                 env=None, family=None, layout=None, est=None):
        self.bench, self.code, self.variant = bench, code, variant
        self.inst, self.cores, self.argv = str(inst), cores, argv
        self.parser, self.timeout, self.stdin = parser, timeout, stdin
        self.mpi, self.kind, self.rep = mpi, kind, rep
        self.env = env or {}
        self.family = family or bench
        self.place = ''
        # the placement, if not the default one (see LAYOUTS), the block of
        # --blocks that adds the run (None for the runs of before), and the
        # seconds of its sequential run for estimate, if not in ESTIMATE
        self.layout, self.block, self.est = layout, None, est

    def id(self):
        return '|'.join((self.bench, self.code, self.variant, self.inst,
                         str(self.cores), self.place, str(self.rep),
                         self.kind))


# -------------------------------------------------------------------------
# the machine: the physical cores of each NUMA node

def node_cpus(node):
    """all the logical CPUs of a NUMA node"""
    cpus = []
    with open('/sys/devices/system/node/node%d/cpulist' % node) as f:
        for part in f.read().strip().split(','):
            a, _, b = part.partition('-')
            cpus += range(int(a), int(b or a) + 1)
    return cpus


def node_cores(node):
    """the first logical CPU of each physical core of a NUMA node"""
    out = []
    for c in node_cpus(node):
        sib = '/sys/devices/system/cpu/cpu%d/topology/thread_siblings_list' % c
        try:
            with open(sib) as f:
                first = int(re.split('[,-]', f.read().strip())[0])
        except OSError:
            first = c
        if first == c:
            out.append(c)
    return out


def node_mem_kb(node):
    with open('/sys/devices/system/node/node%d/meminfo' % node) as f:
        for line in f:
            if 'MemTotal' in line:
                return int(line.split()[3])
    return 0


def placement(args, cores, layout=None):
    """the CPUs and the memory nodes of a run on cores cores: those of
    --node while they are enough, else the cores of --nodes in order; a
    layout of LAYOUTS changes them, and its name ends the placement"""
    if layout == 'split':
        k = len(args.nodes)
        if cores % k:
            raise SystemExit('campaign: %d cores not split on %d nodes'
                             % (cores, k))
        cpus = []
        for n in args.nodes:
            c = node_cores(n)[args.core_offset if n == args.node else 0:]
            if len(c) < cores // k:
                raise SystemExit('campaign: %d cores asked on the node %d'
                                 % (cores // k, n))
            cpus += c[:cores // k]
        return (cpus, ','.join(str(n) for n in args.nodes),
                'n' + '+'.join(str(n) for n in args.nodes) + '-split')
    if layout == 'smt':
        c = node_cpus(args.node)
        if cores > len(c):
            raise SystemExit('campaign: %d CPUs asked, %d on the node %d'
                             % (cores, len(c), args.node))
        return c[:cores], str(args.node), 'n%d-smt' % args.node
    cpus, mem, place = placement_default(args, cores)
    return cpus, mem, place + ('-' + layout if layout else '')


def placement_default(args, cores):
    """the default placement of placement()"""
    one = node_cores(args.node)[args.core_offset:]
    if cores <= len(one):
        return one[:cores], str(args.node), 'n%d' % args.node
    cpus = []
    for n in args.nodes:
        cpus += node_cores(n)[args.core_offset if n == args.node else 0:]
    if cores > len(cpus):
        raise SystemExit('campaign: %d cores asked, %d on the nodes %s'
                         % (cores, len(cpus), args.nodes))
    return (cpus[:cores], ','.join(str(n) for n in args.nodes),
            'n' + '+'.join(str(n) for n in args.nodes))


def cpulist(cpus):
    return ','.join(str(c) for c in cpus)


# -------------------------------------------------------------------------
# the load of the machine

def cpu_jiffies():
    """the busy and the total jiffies of all the CPUs"""
    with open('/proc/stat') as f:
        v = [int(x) for x in f.readline().split()[1:]]
    idle = v[3] + (v[4] if len(v) > 4 else 0)
    return sum(v) - idle, sum(v)


HZ = os.sysconf('SC_CLK_TCK')


def busy_cores(seconds=2.0):
    """the cores kept busy by the whole machine over a few seconds"""
    b0, _ = cpu_jiffies()
    time.sleep(seconds)
    b1, _ = cpu_jiffies()
    return (b1 - b0) / HZ / seconds


def load1():
    with open('/proc/loadavg') as f:
        return float(f.read().split()[0])


# -------------------------------------------------------------------------
# the parsers of the outputs, into the columns of AStarBench

def last_csv(text, columns):
    """the last line of text with as many fields as columns"""
    for line in reversed(text.splitlines()):
        f = next(csv.reader([line]), [])
        if len(f) == len(columns):
            return dict(zip(columns, f))
    return None


def p_astarbench(text):
    """the last row of AStarBench by the header it prints, so that a column
    it adds does not lose the row; the columns it does not print stay
    empty, and those not in ASB_COLUMNS are left out"""
    head = next((line for line in reversed(text.splitlines())
                 if line.startswith('domain,instance,')), None)
    r = last_csv(text, head.split(',') if head else ASB_COLUMNS)
    return r and {k: v for k, v in r.items() if k in ASB_COLUMNS}


def p_pdbbench(text):
    """the line of the mode search of PDBBench, with the distribution, the
    layout, the nodes sent, LB and CO of HDA*, or without them (the lines
    of before, as reparse finds them)"""
    r = last_csv(text, PDB_COLUMNS) or last_csv(text, PDB_COLUMNS[:14])
    if r is None:
        return None
    out = {'algo': r['algo'], 'threads': r['threads'],
           'status': r['status'], 'cost': r['cost'],
           'expanded': r['expanded'], 'reexpanded': r['reexpanded'],
           'generated': r['generated'], 'seconds': r['seconds']}
    for k in ('dist', 'layout', 'sent', 'LB', 'CO'):
        if k in r:
            out[k] = r[k]
    return out


def keyvals(text, sep=':'):
    d = {}
    for line in text.splitlines():
        k, s, v = line.partition(sep)
        if s:
            d.setdefault(k.strip(), []).append(v.strip())
    return d


def p_sota(text):
    """the lines sota-*: of the drivers hda and hog2"""
    d = keyvals(text)
    if 'sota-status' not in d:
        return None
    r = {'status': d['sota-status'][-1],
         'expanded': d.get('sota-expanded', [''])[-1],
         'generated': d.get('sota-generated', [''])[-1],
         'seconds': d.get('sota-seconds', [''])[-1]}
    if 'sota-cost' in d:
        r['cost'] = d['sota-cost'][-1]
    return r


def p_pbnf(text):
    """tiles_search and grid_search of PBNF and of its fork"""
    d = keyvals(text)
    if 'wall_time' not in d:
        return None
    r = {'expanded': d.get('expanded', [''])[-1],
         'generated': d.get('generated', [''])[-1],
         'seconds': d['wall_time'][-1]}
    if '# No Solution' in text:
        r['status'] = 'unsolvable'
    else:
        r['status'] = 'solved'
        r['cost'] = d['cost'][-1]
    return r


def p_search(text):
    """the solver of Burns et al. (SoCS 2012): lines #pair "key" "value" """
    d = {}
    for m in re.finditer(r'#pair\s+"([^"]*)"\s+"([^"]*)"', text):
        d[m.group(1)] = m.group(2)
    if 'total wall time' not in d:
        return None
    r = {'expanded': d.get('total nodes expanded', ''),
         'generated': d.get('total nodes generated', ''),
         'seconds': d['total wall time']}
    c = float(d.get('final sol cost', '-1'))
    if d.get('out of memory') == 'true':
        r['status'] = 'memory'
    elif c < 0:
        r['status'] = 'unsolvable'
    else:
        r['status'] = 'solved'
        r['cost'] = '%g' % c
    return r


def p_hda_mpi(text):
    """the processes of HDAstarCombMPI: the least cost found, the sums of the
    expansions and of the generations, the largest seconds"""
    costs = [int(x) for x in re.findall(r'^cost = (\d+)', text, re.M)]
    e = [int(x) for x in re.findall(r'^expd: (-?\d+)', text, re.M)]
    g = [int(x) for x in re.findall(r'^gend: (-?\d+)', text, re.M)]
    s = [float(x) for x in re.findall(r'^sota-rank-seconds: (\S+)', text,
                                      re.M)]
    if not s:
        return None
    r = {'expanded': str(sum(e)), 'generated': str(sum(g)),
         'seconds': '%.6f' % max(s)}
    if costs:
        r['status'], r['cost'] = 'solved', str(min(costs))
    else:
        r['status'] = 'unsolvable'
    return r


LPA_COLUMNS = ('domain,instance,algo,runtime,dist,threads,batch,flush,'
               'policy,freeze,episode,status,cost,expanded,reexpanded,under,'
               'generated,sent,messages,relaxes,invalidates,wakes,rescans,'
               'remote_reads,phases,restarts,delta,stored,waits,seconds,'
               'merged,critical,astar_cost,ok,aborted').split(',')


def p_lpaworld(text):
    """the episodes of --domain lpaworld of AStarBench, one line each: the
    sums over the episodes after the first (the replanning) of the
    expansions, generations, messages and seconds, the first episode (the
    search from scratch of every code) apart in evaluated; the cost is the
    sum of the costs of all the episodes, which every code must find the
    same, and the status solved only if every episode is solved and, where
    the run checks them, agrees with A* from scratch (an episode whose goal
    the changes cut off is unsolvable, its cost left out of the sum)"""
    eps = []
    for line in text.splitlines():
        f = next(csv.reader([line]), [])
        if len(f) == len(LPA_COLUMNS) and f[0] == 'lpaworld':
            eps.append(dict(zip(LPA_COLUMNS, f)))
    if not eps:
        return None

    def tot(k, rows):
        return sum(float(r[k] or 0) for r in rows)

    later = [r for r in eps if r['episode'] != '0']
    ok = all(r['status'] in ('solved', 'unsolvable') and r['ok'] != '0'
             for r in eps)
    first = eps[0]
    solved = [r for r in eps if r['status'] == 'solved']
    return {'domain': 'lpaworld', 'instance': first['instance'],
            'algo': first['algo'], 'runtime': first['runtime'],
            'dist': first['dist'], 'threads': first['threads'],
            'status': 'solved' if ok else 'wrong',
            'cost': '%d' % tot('cost', solved),
            'expanded': '%d' % tot('expanded', later),
            'reexpanded': '%d' % tot('reexpanded', later),
            'generated': '%d' % tot('generated', later),
            'sent': '%d' % tot('sent', later),
            'messages': '%d' % tot('messages', later),
            'evaluated': first['expanded'],
            'iterations': str(len(later)),
            'seconds': '%.6f' % tot('seconds', later)}


BBC_COLUMNS = ('domain,instance,algo,runtime,dist,threads,batch,repair,cost,'
               'evaluated,branched,generated,seeds,closed,leaves,'
               'restart').split(',')


def p_bbchanges(text):
    """the batches of --changes of BranchAndBoundBench, three lines each
    (repair leaf, repair batch, root): the evaluations of the incremental
    repair (leaf, by the rule of each event) summed over the batches after
    the first search in expanded, those of the searches from the root of
    the changed instances in evaluated, the restarts in iterations; the
    cost is the sum of the optimal values of the batches, and the status
    solved only if the repair finds the value of the root at every batch"""
    rows = []
    for line in text.splitlines():
        f = next(csv.reader([line]), [])
        if len(f) == len(BBC_COLUMNS) and f[7] in ('leaf', 'batch',
                                                    'root'):
            rows.append(dict(zip(BBC_COLUMNS, f)))
    if not rows:
        return None
    by = collections.defaultdict(dict)
    for r in rows:
        by[int(r['batch'])][r['repair']] = r
    later = [b for b in sorted(by) if b > 0]

    def same(b):
        if 'leaf' not in by[b] or 'root' not in by[b]:
            return False
        x, y = float(by[b]['leaf']['cost']), float(by[b]['root']['cost'])
        return abs(x - y) <= 1e-6 * (1 + abs(y))

    first = rows[0]
    return {'domain': first['domain'], 'instance': first['instance'],
            'algo': first['algo'], 'runtime': first['runtime'],
            'dist': first['dist'], 'threads': first['threads'],
            'status': ('solved' if later and all(same(b) for b in later)
                       else 'wrong'),
            'cost': '%g' % sum(float(by[b]['root']['cost']) for b in later
                               if 'root' in by[b]),
            'expanded': '%d' % sum(int(by[b]['leaf']['evaluated'])
                                   for b in later if 'leaf' in by[b]),
            'evaluated': '%d' % sum(int(by[b]['root']['evaluated'])
                                    for b in later if 'root' in by[b]),
            'iterations': '%d' % sum(int(by[b]['leaf']['restart'] or 0)
                                     for b in later if 'leaf' in by[b])}


BBB_COLUMNS = ('domain,instance,algo,runtime,dist,threads,batch,flush,open,'
               'status,cost,expanded,reexpanded,generated,duplicates,sent,'
               'messages,stored,LB,CO,seconds,recomputed').split(',')


def p_bbbench(text):
    """the line of BranchAndBoundBench, whose columns are the first ones of
    AStarBench (expanded the nodes evaluated, reexpanded those branched)
    and the evaluations recomputed"""
    r = last_csv(text, BBB_COLUMNS)
    if r is None:
        return None
    r['evaluated'] = r.pop('recomputed')
    return r


def p_clisat(text):
    """the line omega: ts(s): tp(s): tr(s): steps: of CliSAT (San Segundo
    et al., EJOR 2023): the clique number, the seconds of the search and of
    the preprocessing (its ordering and its initial heuristic, which the
    seconds of BranchAndBoundBench include as well) and its recursive
    calls, as the nodes"""
    m = re.search(r'omega:\s*(\d+)\s+ts\(s\):\s*(\S+)\s+tp\(s\):\s*(\S+)'
                  r'.*?steps:\s*(\d+)', text)
    if not m:
        return None
    lim = re.search(r'TIME_LIMIT:\s*(\S+)', text)
    ts, tp = float(m.group(2)), float(m.group(3))
    out = lim is not None and ts >= 0.999 * float(lim.group(1))
    return {'status': 'timeout' if out else 'solved', 'cost': m.group(1),
            'expanded': m.group(4), 'seconds': '%.6f' % (ts + tp)}


RUBIK_COLUMNS = ('instance,edges,enc,compress,twin,bytes,h0,bound,status,'
                 'cost,expanded,generated').split(',')


def p_pdbrubik(text):
    """the line of IDA* on the cube of PDBBench, which gives no time (the
    tables tell it by the wall time of the run less that of the run that
    only reads them, variant load)"""
    r = last_csv(text, RUBIK_COLUMNS)
    if r is None or r['bound'] != '-1':
        return None
    out = {'algo': 'ida', 'threads': '1', 'status': r['status'],
           'expanded': r['expanded'], 'generated': r['generated'],
           'bytes': r['bytes']}
    if r['status'] == 'solved':
        out['cost'] = r['cost']
    return out


def p_pdbload(text):
    """a run of PDBBench that only reads the tables of the cube: solved if
    it printed no error (an exit code other than 0 makes it an error)"""
    return None if 'PDBBench:' in text else {'status': 'solved'}


def p_fd(text):
    """the planner Fast Downward, run as a binary: the cost of the plan, the
    states expanded (the last count it prints) and the seconds of the
    search"""
    if 'Search time:' not in text:
        return None
    e = re.findall(r'Expanded (\d+) state\(s\)', text)
    t = re.findall(r'Search time: ([0-9.]+)s', text)
    c = re.findall(r'Plan cost: (\d+)', text)
    r = {'expanded': e[-1] if e else '', 'seconds': t[-1]}
    if 'Solution found' in text and c:
        r['status'], r['cost'] = 'solved', c[-1]
    else:
        r['status'] = 'unsolvable'
    return r


PARSERS = {'astarbench': p_astarbench, 'pdbbench': p_pdbbench,
           'sota': p_sota, 'pbnf': p_pbnf, 'search': p_search,
           'hda-mpi': p_hda_mpi, 'lpaworld': p_lpaworld,
           'bbbench': p_bbbench, 'bbchanges': p_bbchanges,
           'clisat': p_clisat, 'pdbrubik': p_pdbrubik,
           'pdbload': p_pdbload, 'fd': p_fd}


def parse_perf(path):
    """the counters of perf stat -x, of the file, by our names"""
    names = {e: p for p, e in PERF_EVENTS}
    out = {}
    try:
        with open(path) as f:
            for line in f:
                v = line.split(',')
                if len(v) > 2:
                    ev = v[2].split(':')[0]
                    if ev in names and v[0].strip().isdigit():
                        out[names[ev]] = v[0].strip()
    except OSError:
        pass
    return out


# -------------------------------------------------------------------------
# the plan

def ids(spec):
    """the integers of "a-b,c,..." """
    out = []
    for part in spec.split(','):
        if part:
            a, _, b = part.partition('-')
            out += range(int(a), int(b or a) + 1)
    return out


def plan(args):
    """the runs of the campaign (or of the smoke set), in order"""
    W, B = args.work, args.pbefs
    bins = os.path.join(W, 'bin')
    inst = os.path.join(W, 'inst')
    asb = os.path.join(B, 'tools', 'AStarBench')
    asbm = os.path.join(B, 'tools', 'AStarBenchMPI')
    pdbb = os.path.join(B, 'tools', 'PDBBench')
    small = args.small
    T1 = [t for t in args.threads if t > 1]
    T2 = args.threads2
    TALL = T1 + T2
    TKEY = [t for t in TALL if t in args.key_threads]
    reps = range(1, args.reps + 1)
    ts = args.timeout_scale
    S = {k: set(v.split(',')) for k, v in
         (x.split('=') for x in args.only)} if args.only else None
    sel = args.ids
    runs = []

    def want(bench, code):
        return S is None or (bench in S.get('bench', {bench}) and
                             code in S.get('code', {code}))

    def add(r):
        if want(r.bench, r.code):
            runs.append(r)

    def instances(bench, default):
        return ids(sel[bench]) if bench in sel else default

    def big(t):
        """the cores at which a variant that is not in the main
        comparison runs: a few points of the scaling"""
        return [x for x in TALL if x in (args.key_threads or TALL)]

    # --- the 15-puzzle, the 100 instances of Korf (Manhattan distance) ---
    korf = os.path.join(inst, 'tiles15', 'korf100.txt')
    kb = os.path.join(inst, 'tiles15', 'burns')
    K = instances('korf100', [12, 42, 79] if small
                  else list(range(1, 101)))
    closed15 = 1000003 if small else 512927357
    ddd = os.path.join(W, 'ddd-files')
    to = 3600 * ts
    for i in K:
        burns = os.path.join(kb, str(i))
        a = [asb, '--domain', 'tiles15', '--file', korf, '--ids', str(i)]
        seq = [
            ('pbefs', 'astar-buckets', a + ['--algo', 'astar'], 'astarbench',
             None),
            ('pbefs', 'astar-heap', a + ['--algo', 'astar', '--open',
                                         'heap'], 'astarbench', None),
            ('pbnf', 'astar', [bins + '/pbnf-tiles_search', 'astar'], 'pbnf',
             burns),
            ('pbnf-jinnai', 'astar', [bins + '/pbnf-jinnai-tiles_search',
                                      'astar'], 'pbnf', burns),
            ('search', 'astar', [bins + '/search-15md', 'astar'], 'search',
             burns),
            ('hog2', 'astar', [bins + '/hog2', 'tiles', korf, str(i),
                               'astar'], 'sota', None),
            ('hda', 'astar', [bins + '/hda', 'tiles', korf, str(i), 'astar',
                              '1', '0', str(closed15)], 'sota', None),
        ]
        # the layout of the nodes and of CLOSED: compact (the default) and
        # wide, the nodes with the pointer to the parent and CLOSED in
        # places of 16 bytes (the column bytes, and maxrss_kb)
        seq.append(('pbefs', 'astar-wide', a + ['--algo', 'astar',
                    '--layout', 'wide'], 'astarbench', None))
        # A* with delayed duplicate detection: DDD-A* (External A* with the
        # detection by hashing, the files on disk) and the sorted DDD-A*,
        # in memory, taking first the bucket of largest g or of least g
        ext = [
            ('pbefs', 'ddd', a + ['--algo', 'ddd', '--dir', ddd],
             'astarbench', None),
            ('pbefs', 'sddd', a + ['--algo', 'sddd', '--dive', '1'],
             'astarbench', None),
            ('pbefs', 'sddd-least', a + ['--algo', 'sddd', '--dive', '0'],
             'astarbench', None),
        ]
        ida = [
            ('pbefs', 'ida', a + ['--algo', 'ida'], 'astarbench', None),
            ('search', 'idastar', [bins + '/search-15md', 'idastar'],
             'search', burns),
            ('hog2', 'ida', [bins + '/hog2', 'tiles', korf, str(i), 'ida'],
             'sota', None),
        ]
        for rep in reps:
            for code, var, argv, p, sin in seq:
                add(Run('korf100', code, var, i, 1, argv, p, to, sin,
                        rep=rep))
            for code, var, argv, p, sin in ida:
                add(Run('korf100', code, var, i, 1, argv, p, to, sin,
                        rep=rep, family='korf100-ida'))
            for code, var, argv, p, sin in ext:
                add(Run('korf100', code, var, i, 1, argv, p, to, sin,
                        rep=rep, family='korf100-ddd'))

        def par(t):
            c = str(closed15 // t)
            p = [
                ('pbefs', 'hda-Z', a + ['--algo', 'hda', '--dist', 'Z',
                                        '--threads', str(t)], 'astarbench',
                 None, False),
                ('pbefs', 'hda-AZ', a + ['--algo', 'hda', '--dist', 'AZ',
                                         '--threads', str(t)], 'astarbench',
                 None, False),
                # the code of GF(2) on a sample of the instance (CZHDA*),
                # which trades the messages (CO) for the balance (LB)
                ('pbefs', 'hda-CZ', a + ['--algo', 'hda', '--dist', 'CZ',
                                         '--threads', str(t)], 'astarbench',
                 None, False),
                ('pbefs', 'safepbnf', a + ['--algo', 'pbnf', '--threads',
                                           str(t)], 'astarbench', None,
                 False),
                ('pbnf', 'safepbnf-3360',
                 [bins + '/pbnf-tiles_search', 'safepbnf-1-16-%d-3360' % t],
                 'pbnf', burns, False),
                ('pbnf', 'ahdastar-123',
                 [bins + '/pbnf-tiles_search', 'ahdastar-32-%d-123' % t],
                 'pbnf', burns, False),
                ('pbnf-jinnai', 'hdastar-Z',
                 [bins + '/pbnf-jinnai-tiles_search', 'hdastar-32-%d-0' % t],
                 'pbnf', burns, False),
                ('pbnf-jinnai', 'hdastar-AZ',
                 [bins + '/pbnf-jinnai-tiles_search', 'hdastar-32-%d-1' % t],
                 'pbnf', burns, False),
                ('hda', 'hdastar-Z', [bins + '/hda', 'tiles', korf, str(i),
                                      'hdastar', str(t), '0', c], 'sota',
                 None, False),
                ('hda', 'hdastar-AZ', [bins + '/hda', 'tiles', korf, str(i),
                                       'hdastar', str(t), '4', c], 'sota',
                 None, False),
            ]
            if t in big(t):
                p += [
                    ('pbefs', 'hda-P', a + ['--algo', 'hda', '--dist', 'P',
                                            '--threads', str(t)],
                     'astarbench', None, False),
                    ('pbefs', 'hda-A', a + ['--algo', 'hda', '--dist', 'A',
                                            '--threads', str(t)],
                     'astarbench', None, False),
                    ('pbefs', 'mpi-Z', [asbm] + a[1:] + ['--dist', 'Z'],
                     'astarbench', None, True),
                    ('pbefs', 'pida', a + ['--algo', 'pida', '--threads',
                                           str(t)], 'astarbench', None,
                     False),
                    ('pbefs', 'hda-Z-wide', a + ['--algo', 'hda', '--dist',
                                                 'Z', '--layout', 'wide',
                                                 '--threads', str(t)],
                     'astarbench', None, False),
                    ('pbefs', 'pema', a + ['--algo', 'pema', '--dir', ddd,
                                           '--threads', str(t)],
                     'astarbench', None, False),
                    ('pbefs', 'sddd', a + ['--algo', 'sddd', '--threads',
                                           str(t)], 'astarbench', None,
                     False),
                    ('pbnf', 'hdastar-P',
                     [bins + '/pbnf-tiles_search', 'hdastar-32-%d' % t],
                     'pbnf', burns, False),
                ]
                # the ring of tokens that ends HDAstarCombMPI does not
                # always close (never with 2 processes, and on easy
                # instances with 3), so that its runs are made only on
                # request
                if args.hda_mpi and t >= 3:
                    p.append(('hda-mpi', 'Z', [bins + '/hda-mpi', korf,
                                              str(i), '0', c], 'hda-mpi',
                              None, True))
                p += [
                    ('hog2', 'pida', [bins + '/hog2', 'tiles', korf, str(i),
                                      'pida', str(t)], 'sota', None, False),
                ]
            return p

        for t in TALL:
            for rep in reps:
                for code, var, argv, p, sin, mpi in par(t):
                    fam = ('korf100-ida' if 'pida' in var else
                           'korf100-ddd' if var in ('pema', 'sddd') else
                           'korf100')
                    add(Run('korf100', code, var, i, t, argv, p, to, sin,
                            mpi=mpi, rep=rep, family=fam))

    # --- the 24-puzzle of Jinnai and Fukunaga, tables of Korf and Felner ---
    f24 = os.path.join(inst, 'tiles24', 'small.txt' if small
                       else 'jinnai100.txt')
    pdb24 = os.path.join(W, 'pdb', 'korf24')
    cache = os.path.join(W, 'pdb', 'pbefs')
    I24 = instances('tiles24', [1, 2] if small else list(range(1, 21)))
    closed24 = 1000003 if small else 512927357
    to = 7200 * ts
    for i in I24:
        p = [pdbb, '--puzzle', '24', '--file', f24, '--ids', str(i),
             '--heur', '6666', '--enc', 'nibble', '--blank', 'minimized',
             '--reflect', '1', '--cache', cache]
        # the same tables with the blank ignored, the heuristic of hda,
        # whose A* needs consistent tables
        pi = [x if x != 'minimized' else 'ignored' for x in p]
        for rep in reps:
            add(Run('tiles24', 'pbefs', 'astar', i, 1, p + ['--algo',
                    'astar'], 'pdbbench', to, rep=rep))
            add(Run('tiles24', 'pbefs', 'astar-ignored', i, 1,
                    pi + ['--algo', 'astar'], 'pdbbench', to, rep=rep))
            # the wide layout, the nodes with the pointer to the parent and
            # CLOSED in places of 16 bytes
            add(Run('tiles24', 'pbefs', 'astar-wide', i, 1,
                    p + ['--algo', 'astar', '--layout', 'wide'], 'pdbbench',
                    to, rep=rep))
            add(Run('tiles24', 'hda', 'astar', i, 1,
                    [bins + '/hda', 'tiles24', f24, str(i), 'astar', '1',
                     '0', str(closed24), pdb24], 'sota', to, rep=rep))
            for t in TKEY:
                c = str(closed24 // t)
                add(Run('tiles24', 'pbefs', 'hda-Z', i, t, p + [
                    '--algo', 'hda', '--threads', str(t)], 'pdbbench', to,
                    rep=rep))
                # the code of GF(2) built on a sample of the instance, and
                # Z in the wide layout
                add(Run('tiles24', 'pbefs', 'hda-CZ', i, t, p + [
                    '--algo', 'hda', '--dist', 'CZ', '--threads', str(t)],
                    'pdbbench', to, rep=rep))
                add(Run('tiles24', 'pbefs', 'hda-Z-wide', i, t, p + [
                    '--algo', 'hda', '--layout', 'wide', '--threads',
                    str(t)], 'pdbbench', to, rep=rep))
                for var, d in (('hdastar-Z', '0'), ('hdastar-AZ', '4024'),
                               ('hdastar-A12345', '12345')):
                    if var != 'hdastar-A12345' or t == max(TKEY):
                        add(Run('tiles24', 'hda', var, i, t,
                                [bins + '/hda', 'tiles24', f24, str(i),
                                 'hdastar', str(t), d, c, pdb24], 'sota',
                                to, rep=rep))

    # --- the grids in the format of Burns et al. ---
    # the nblocks of PBNF: a square number whose root divides the side of
    # the grid, since its coarse projection is wrong otherwise
    gsets = (('burns-unit', 10000), ('burns-life', 10000), ('jinnai', 2500))
    to = 1800 * ts
    for gs, nb in gsets:
        G = instances('grid-' + gs, [1, 2] if small else
                      list(range(1, 61 if gs == 'jinnai' else 21)))
        for i in G:
            g = os.path.join(inst, 'grid', gs, str(i))
            a = [asb, '--domain', 'board', '--file', g, '--origin',
                 'bottom']
            b = 'grid-' + gs
            for rep in reps:
                add(Run(b, 'pbefs', 'astar', i, 1, a + ['--algo', 'astar'],
                        'astarbench', to, rep=rep, family='grid'))
                add(Run(b, 'pbnf', 'astar', i, 1,
                        [bins + '/pbnf-grid_search', 'astar'], 'pbnf', to,
                        g, rep=rep, family='grid'))
                add(Run(b, 'pbnf-jinnai', 'astar', i, 1,
                        [bins + '/pbnf-jinnai-grid_search', 'astar'], 'pbnf',
                        to, g, rep=rep, family='grid'))
                for t in TALL:
                    rs = [
                        ('pbefs', 'hda-Z', a + ['--algo', 'hda', '--dist',
                                                'Z', '--threads', str(t)],
                         'astarbench', None),
                        ('pbefs', 'hda-AZ', a + ['--algo', 'hda', '--dist',
                                                 'AZ', '--threads', str(t)],
                         'astarbench', None),
                        ('pbefs', 'hda-CZ', a + ['--algo', 'hda', '--dist',
                                                 'CZ', '--threads', str(t)],
                         'astarbench', None),
                        ('pbefs', 'safepbnf', a + ['--algo', 'pbnf',
                                                   '--threads', str(t)],
                         'astarbench', None),
                        ('pbnf', 'safepbnf-%d' % nb,
                         [bins + '/pbnf-grid_search',
                          'safepbnf-1-32-%d-%d' % (t, nb)], 'pbnf', g),
                        ('pbnf', 'ahdastar-%d' % nb,
                         [bins + '/pbnf-grid_search',
                          'ahdastar-64-%d-%d' % (t, nb)], 'pbnf', g),
                        ('pbnf-jinnai', 'hdastar-Z',
                         [bins + '/pbnf-jinnai-grid_search',
                          'hdastar-64-%d-0' % t], 'pbnf', g),
                    ]
                    if t in big(t):
                        rs.append(('pbnf', 'hdastar-P',
                                   [bins + '/pbnf-grid_search',
                                    'hdastar-64-%d' % t], 'pbnf', g))
                    for code, var, argv, p, sin in rs:
                        add(Run(b, code, var, i, t, argv, p, to, sin,
                                rep=rep, family='grid'))

    # --- multiple sequence alignment, the 60 instances of JAIR 2017 ---
    md = os.path.join(inst, 'msa', 'jinnai')
    pam = os.path.join(inst, 'msa', 'PAM250')
    names = sorted(os.path.basename(x)[:-4]
                   for x in glob.glob(os.path.join(md, '*.tfa')))
    if not names and args.what in ('plan', 'estimate'):
        # another machine: the 60 instances by number
        names = ['msa%02d' % k for k in range(1, 61)]
    if small:
        names = ['random1', 'random2']
    if 'msa' in sel:
        names = [n for k, n in enumerate(names, 1) if k in ids(sel['msa'])]
    to = 3600 * ts
    for n in names:
        f = os.path.join(md, n + '.tfa')
        a = [asb, '--domain', 'msa', '--file', f]
        for rep in reps:
            add(Run('msa', 'pbefs', 'astar', n, 1, a + ['--algo', 'astar',
                    '--open', 'heap'], 'astarbench', to, rep=rep))
            add(Run('msa', 'hda', 'astar', n, 1,
                    [bins + '/hda', 'msa', f, '1', 'astar', '1', '1',
                     '10000019', pam], 'sota', to, rep=rep))
            for t in TKEY:
                for var, d in (('hda-Z', 'Z'), ('hda-AZ', 'AZ'),
                               ('hda-HWD', 'HWD')):
                    if var != 'hda-HWD' or t == max(TKEY):
                        add(Run('msa', 'pbefs', var, n, t, a + [
                            '--algo', 'hda', '--dist', d, '--open', 'heap',
                            '--threads', str(t)], 'astarbench', to,
                            rep=rep))
                for var, d in (('hdastar-Z', '1'), ('hdastar-AZ', '5')):
                    add(Run('msa', 'hda', var, n, t,
                            [bins + '/hda', 'msa', f, '1', 'hdastar', str(t),
                             d, str(10000019 // t + 1), pam], 'sota', to,
                            rep=rep))

    # --- Moving AI, Dragon Age: Origins, 8 moves, the hardest buckets ---
    to = 300 * ts
    scens = sorted(glob.glob(os.path.join(inst, 'movingai', '*.map.scen')))
    if not scens and args.what in ('plan', 'estimate') and not small:
        # another machine: the problems of the 10 hardest buckets (10 each)
        # of the five maps of instances.py
        for m in ('den520d', 'brc203d', 'hrt201n', 'lak503d', 'ost003d'):
            for k in range(100):
                name = '%s:%d' % (m, k)
                for rep in reps:
                    for var in ('astar', 'astar-exact', 'astar-gengoal'):
                        add(Run('movingai', 'pbefs', var, name, 1, [asb],
                                'astarbench', to, rep=rep))
                    add(Run('movingai', 'hog2', 'astar', name, 1,
                            [bins + '/hog2'], 'sota', to, rep=rep))
    for scen in scens:
        m = scen[:-5]
        rows = []
        with open(scen) as f:
            for line in f:
                v = line.split('\t')
                if len(v) >= 9:
                    rows.append(v)
        top = max(int(v[0]) for v in rows)
        pick = [v for v in rows if (int(v[0]) <= 1 if small
                                    else int(v[0]) > top - 10)]
        if small:
            pick = pick[:3]
        for k, v in enumerate(pick):
            sx, sy, gx, gy = v[4], v[5], v[6], v[7]
            name = '%s:%d' % (os.path.basename(m)[:-4], k)
            ma = [asb, '--domain', 'grid8', '--file', m, '--points',
                  ','.join((sx, sy, gx, gy)), '--algo', 'astar']
            for rep in reps:
                add(Run('movingai', 'pbefs', 'astar', name, 1, ma,
                        'astarbench', to, rep=rep))
                add(Run('movingai', 'hog2', 'astar', name, 1,
                        [bins + '/hog2', 'map', m, sx, sy, gx, gy,
                         'astar'], 'sota', to, rep=rep))
                # the keys of f compared as they are (the default before
                # the rounded keys of astar), and the goal test at the
                # generation
                add(Run('movingai', 'pbefs', 'astar-exact', name, 1,
                        ma + ['--open', 'heap'], 'astarbench', to, rep=rep))
                add(Run('movingai', 'pbefs', 'astar-gengoal', name, 1,
                        ma + ['--gengoal', '1'], 'astarbench', to,
                        rep=rep))

    # --- the Rubik's cube of Korf (AAAI 1997), reduced protocol ---
    rk = os.path.join(SRC, 'data', 'rubik', 'korf10.txt')
    rc = os.path.join(W, 'pdb', 'rubik')
    rb = [asb, '--domain', 'rubik', '--pdb', 'korf', '--cache', rc]
    to = args.rubik_cap * 3600 * ts
    if small:
        for rep in reps:
            for k in (1, 2):
                r = rb + ['--size', '7', '--ids', str(k)]
                add(Run('rubik', 'pbefs', 'ida', 'walk7-%d' % k, 1,
                        r + ['--algo', 'ida'], 'astarbench', to, rep=rep))
                add(Run('rubik', 'pbefs', 'pida', 'walk7-%d' % k, 2,
                        r + ['--algo', 'pida', '--threads', '2'],
                        'astarbench', to, rep=rep))
                add(Run('rubik', 'pbefs', 'dfs-below', 'walk7-%d' % k, 1,
                        r + ['--algo', 'dfs', '--bound', '6'], 'astarbench',
                        to, rep=rep, kind='count'))
    else:
        seq_ids = ids(args.rubik_seq)
        par_ids = ids(args.rubik_par)
        all_ids = ids(args.rubik_all)
        for k in sorted(set(seq_ids) | set(par_ids) | set(all_ids)):
            r = rb + ['--file', rk, '--ids', str(k)]
            # the complete iterations below the optimal length, once: the
            # iteration of bound d - 1 and the one before (the earlier ones
            # are less than 1% of them, the branching being 13.35)
            d = RUBIK_LENGTHS[k]
            for b in (d - 1, d - 2):
                add(Run('rubik', 'pbefs', 'dfs-%d' % b, k, 1,
                        r + ['--algo', 'dfs', '--bound', str(b)],
                        'astarbench', to, kind='count'))
            if k in seq_ids:
                for rep in ((1, 2) if k == seq_ids[0] else (1,)):
                    add(Run('rubik', 'pbefs', 'ida', k, 1,
                            r + ['--algo', 'ida'], 'astarbench', to,
                            rep=rep))
            pts = (args.rubik_threads if k in par_ids else
                   [max(TALL)] if k in all_ids else [])
            for t in pts:
                for rep in ((1, 2) if (k == par_ids[0] and t == pts[-1])
                            else (1,)):
                    add(Run('rubik', 'pbefs', 'pida', k, t,
                            r + ['--algo', 'pida', '--threads', str(t)],
                            'astarbench', to, rep=rep))

    # --- the incremental searches, the gridworlds of Koenig et al. ---
    # the worlds of figures 8 and 9 of Koenig, Likhachev and Furcy (AIJ
    # 2004): 51 x 51 cells, 0.6 percent of the arcs redrawn per episode
    # (lpa-fig8), or 8 cells blocked and 8 freed per episode in a world of
    # 20 percent of them blocked (lpa-fig9), the start fixed (the protocol
    # of LPA*); and the world of figure 9 with the robot that walks one step
    # per episode (lpa-robot, the protocol of D* Lite); each run is one
    # world and all its episodes, against A* from scratch at each episode;
    # every run checks each episode against A* from scratch (--check 1),
    # whose path the robot follows, so that every code sees the same
    # episodes, and the first run of A* writes them (--dump) for the LPA*
    # and the D* Lite of vss2sn/path_planning (drivers/pathplanning.cpp),
    # which replay the worlds of blocked cells (not those of figure 8,
    # whose arcs change their costs, which that library cannot represent)
    side = 21 if small else 51
    eps = 10 if small else 100
    W8 = instances('lpaworld', [1, 2] if small else list(range(1, 101)))
    to = 1800 * ts
    worlds = (('lpa-fig8', ['--size', '%d:0' % side, '--change', '0.006'],
               False),
              ('lpa-fig9', ['--size', '%d:0.2' % side, '--flips', '8'],
               False),
              ('lpa-robot', ['--size', '%d:0.2' % side, '--flips', '8',
                             '--robot', '1'], True))
    for b, wo, robot in worlds:
        seqs = ('astar', 'dstarlite') if robot else ('astar', 'lpa',
                                                     'dstarlite')
        pars = ('hda', 'hddstarlite') if robot else ('hda', 'hdlpa')
        for i in W8:
            a = [asb, '--domain', 'lpaworld', '--ids', str(i),
                 '--episodes', str(eps), '--check', '1'] + wo
            dump = os.path.join(W, 'dumps', '%s-%s.txt' % (b, i))
            for rep in reps:
                for v in seqs:
                    # the world is written only where path_planning reads
                    # it: not in lpa-fig8, whose arcs change cost
                    x = (['--dump', dump] if (v, rep) == ('astar', 1)
                         and b != 'lpa-fig8' else [])
                    add(Run(b, 'pbefs', v, i, 1, a + ['--algo', v] + x,
                            'lpaworld', to, rep=rep, family='lpaworld'))
                if b != 'lpa-fig8':
                    for v in (('dstarlite',) if robot else
                              ('lpa', 'dstarlite')):
                        add(Run(b, 'path-planning', v, i, 1,
                                [bins + '/pathplanning', v, dump], 'sota',
                                to, rep=rep, family='lpaworld'))
                for t in TKEY:
                    for v in pars:
                        add(Run(b, 'pbefs', v, i, t, a + [
                            '--algo', v, '--threads', str(t)], 'lpaworld',
                            to, rep=rep, family='lpaworld'))

    # --- the maximum clique, the DIMACS graphs of the papers ---
    # the bounds of MaxClique (the greedy coloring, the infra-chromatic one
    # of BBMCX, the maximum satisfiability of IncMaxCLQ and MoMC, the
    # filtering of CliSAT), each without and with the initial clique, in
    # the depth-first search with prune_level that the papers make, and
    # against CliSAT (its release, with its two orderings and its initial
    # heuristic, only with --clisat: a binary, see README.md)
    bbb = os.path.join(B, 'tools', 'BranchAndBoundBench')
    cq = os.path.join(inst, 'dimacs-clique')
    clisat = os.path.join(bins, 'CliSAT')
    names = (['brock200_1'] if small else list(CLIQUES))
    if 'clique' in sel:
        names = [n for k, n in enumerate(names, 1)
                 if k in ids(sel['clique'])]
    for n in names:
        f = (os.path.join(SRC, 'data', 'dimacs', n + '.clq') if small
             else os.path.join(cq, n + '.clq'))
        to = (300 if small else CLIQUES.get(n, 3600)) * ts
        a = [bbb, '--domain', 'clique', '--file', f, '--algo',
             'sequential', '--select', 'depth_first', '--prune', '1']
        for rep in reps:
            for bound in ('coloring', 'infra', 'maxsat', 'clisat'):
                for start in ('0', '1'):
                    v = bound + ('-start' if start == '1' else '')
                    add(Run('clique', 'pbefs', v, n, 1, a + [
                        '--clique-bound', bound, '--clique-start', start],
                        'bbbench', to, rep=rep, family='clique'))
            if args.clisat:
                for order, v in (('1', 'deg-sort'), ('2', 'color-sort')):
                    add(Run('clique', 'clisat', v, n, 1,
                            [clisat, f, str(int(to)), order, '1'], 'clisat',
                            to, rep=rep, family='clique'))
            for t in TKEY:
                add(Run('clique', 'pbefs', 'maxsat-start', n, t,
                        [bbb, '--domain', 'clique', '--file', f, '--algo',
                         'stealing', '--select', 'depth_first',
                         '--clique-bound', 'maxsat', '--clique-start', '1',
                         '--threads', str(t)], 'bbbench', to, rep=rep,
                        family='clique'))

    # --- the B&B schemes on the problems of BranchAndBoundBench ---
    # the sequential search and the schemes shared, stealing and affinity,
    # and the selection by locality (window of the least bound, -local, and
    # of 25 percent of the gap, -local25), on the instances of the reduced
    # campaign; the slow knapsack makes each evaluation expensive, as a
    # bound by a relaxation would
    to = 600 * ts
    for b, slow, o, n in bnb_problems(small):
        a = [bbb] + o + ['--slow', slow]
        for rep in reps:
            add(Run(b, 'pbefs', 'sequential', n, 1, a + [
                '--algo', 'sequential'], 'bbbench', to, rep=rep,
                family='bnb'))
            for t in TALL:
                for v, x in (('shared', []), ('stealing', []),
                             ('affinity', [])):
                    add(Run(b, 'pbefs', v, n, t, a + [
                        '--algo', v, '--threads', str(t)] + x,
                        'bbbench', to, rep=rep, family='bnb'))
                if t in big(t):
                    for v, x in (('shared-local',
                                  ['--locality-select', '1']),
                                 ('affinity-local',
                                  ['--locality-select', '1']),
                                 ('affinity-local25',
                                  ['--locality-select', '1',
                                   '--locality-gap', '0.25'])):
                        add(Run(b, 'pbefs', v, n, t, a + [
                            '--algo', v.split('-')[0], '--threads',
                            str(t)] + x, 'bbbench', to, rep=rep,
                            family='bnb'))

    # --- the incremental B&B: batches of random changes ---
    # each run changes the instance by --changes b:k and repairs the search
    # after each batch (IncrementalBranchAndBound), against the search from
    # the root of each changed instance, which BranchAndBoundBench makes in
    # the same process: the evaluations of both (counts, no time)
    for b, o, n in bnb_changes(small):
        for rep in (1,):
            for v, t in (('sequential', 1), ('stealing', 2 if small else
                                             max(TKEY))):
                add(Run(b, 'pbefs', v, n, t, [bbb] + o + [
                    '--algo', v, '--threads', str(t)], 'bbchanges',
                    600 * ts, rep=rep, family='bnb-inc', kind='count'))

    # --- the blocks of --blocks ---
    BL = args.blocks
    rto = args.rubik_cap * 3600 * ts

    def addb(block, r):
        if block in BL:
            r.block = block
            add(r)

    def korf_args(i):
        return [asb, '--domain', 'tiles15', '--file', korf, '--ids', str(i)]

    KH = instances('korf100-hard', [12] if small else sorted(KORF_HARD))
    cost15 = dict(KORF_HARD)
    cost15[12] = 45
    # the runs on the hard instances of Korf stop at 15 minutes: an A* of
    # PBeFS takes at most 85 s on one core
    to15 = 900 * ts
    est15 = {'pbefs': 45.0, 'pbnf': 450.0, 'hda': 90.0, 'search': 60.0}

    # nblocks: Safe PBNF of PBeFS with the nblocks of pbnf, 50 x 50 cells
    # (10000 nblocks) on the grids of Burns et al. and 100 x 100 (2500) on
    # those of Jinnai and Fukunaga, besides its default of 20 x 20 cells
    # (62500); on 1 core too, as the runs of single
    for gs, nb in gsets:
        G = instances('grid-' + gs, [1] if small else
                      list(range(1, 61 if gs == 'jinnai' else 21)))
        side = '50' if nb == 10000 else '100'
        for i in G:
            g = os.path.join(inst, 'grid', gs, str(i))
            a = [asb, '--domain', 'board', '--file', g, '--origin',
                 'bottom', '--algo', 'pbnf', '--nblock', side]
            for rep in reps:
                for t in [1] + TALL:
                    addb('nblocks', Run('grid-' + gs, 'pbefs',
                                        'safepbnf-nb%d' % nb, i, t,
                                        a + ['--threads', str(t)],
                                        'astarbench', 1800 * ts, rep=rep,
                                        family='grid'))

    # single: Safe PBNF of both codes on 1 core, so that its speedups are
    # also given over itself, and the work stealing of the B&B on 1 core
    for i in K:
        burns = os.path.join(kb, str(i))
        for rep in reps:
            addb('single', Run('korf100', 'pbefs', 'safepbnf', i, 1,
                               korf_args(i) + ['--algo', 'pbnf',
                                               '--threads', '1'],
                               'astarbench', 3600 * ts, rep=rep))
            addb('single', Run('korf100', 'pbnf', 'safepbnf-3360', i, 1,
                               [bins + '/pbnf-tiles_search',
                                'safepbnf-1-16-1-3360'], 'pbnf', 3600 * ts,
                               burns, rep=rep))
    for gs, nb in gsets:
        G = instances('grid-' + gs, [1] if small else
                      list(range(1, 61 if gs == 'jinnai' else 21)))
        for i in G:
            g = os.path.join(inst, 'grid', gs, str(i))
            a = [asb, '--domain', 'board', '--file', g, '--origin',
                 'bottom']
            for rep in reps:
                addb('single', Run('grid-' + gs, 'pbefs', 'safepbnf', i, 1,
                                   a + ['--algo', 'pbnf', '--threads', '1'],
                                   'astarbench', 1800 * ts, rep=rep,
                                   family='grid'))
                addb('single', Run('grid-' + gs, 'pbnf', 'safepbnf-%d' % nb,
                                   i, 1, [bins + '/pbnf-grid_search',
                                          'safepbnf-1-32-1-%d' % nb], 'pbnf',
                                   1800 * ts, g, rep=rep, family='grid'))
    for b, slow, o, n in bnb_problems(small):
        for rep in reps:
            addb('single', Run(b, 'pbefs', 'stealing', n, 1, [bbb] + o + [
                '--slow', slow, '--algo', 'stealing', '--threads', '1'],
                'bbbench', 600 * ts, rep=rep, family='bnb'))

    # hard: the strong scaling on instances that take 30 s or more on one
    # core (those of 1 to 4 s last less than 20 ms on 192 cores): the B&B
    # on knapsacks of 11 to 19 million evaluations, each slowed by about 3
    # microseconds, and on the flowshops of Taillard of HARD_FLOWSHOP, with
    # all the schemes on all the cores; the 24-puzzle of --hard-tiles24 by
    # HDA* (both codes) at the cores that the main runs leave out; the
    # 15-puzzle needs no runs, the instances of KORF_HARD being among the
    # main ones at all the cores
    # (the knapsacks: 14.4, 11.4 and 19.4 million evaluations, 5.1, 3.9
    # and 7.1 s on a core of dantzig, plus 3 microseconds each)
    hard = [('bnb-knapsack-slow90', '1000',
             ['--domain', 'knapsack', '--size', '2:90:1000', '--ids',
              str(k)], '2:90:1000/%d' % k, e)
            for k, e in (((1, 1.0),) if small else
                         ((3, 48.0), (8, 38.0), (13, 65.0)))]
    hard += [('bnb-flowshop-hard', '0', ['--domain', 'flowshop', '--bound',
                                         '2', '--ids', str(k)],
              'ta%03d' % k, e)
             for k, e in (((2, 1.0),) if small else
                          sorted(HARD_FLOWSHOP.items()))]
    for b, slow, o, n, e1 in hard:
        a = [bbb] + o + ['--slow', slow]
        for rep in reps:
            addb('hard', Run(b, 'pbefs', 'sequential', n, 1, a + [
                '--algo', 'sequential'], 'bbbench', 1800 * ts, rep=rep,
                family='bnb', est=e1))
            for t in [1] + TALL:
                for v in ('shared', 'stealing', 'affinity', 'multiqueue'):
                    if t == 1 and v in ('shared', 'affinity'):
                        continue
                    # the shared queue and the affinity take a lock per
                    # node: no faster than a quarter of one core
                    e = e1 if v in ('stealing', 'multiqueue') else \
                        e1 * 0.6 * t / 4
                    addb('hard', Run(b, 'pbefs', v, n, t, a + [
                        '--algo', v, '--threads', str(t)], 'bbbench',
                        1800 * ts, rep=rep, family='bnb', est=e))
    for i in ([] if small else ids(args.hard_tiles24)):
        p24 = [pdbb, '--puzzle', '24', '--file', f24, '--ids', str(i),
               '--heur', '6666', '--enc', 'nibble', '--blank', 'minimized',
               '--reflect', '1', '--cache', cache]
        for rep in reps:
            for t in TALL:
                if t in TKEY:
                    continue
                addb('hard', Run('tiles24', 'pbefs', 'hda-Z', i, t, p24 + [
                    '--algo', 'hda', '--threads', str(t)], 'pdbbench',
                    7200 * ts, rep=rep, est=80.0))
                addb('hard', Run('tiles24', 'hda', 'hdastar-Z', i, t,
                                 [bins + '/hda', 'tiles24', f24, str(i),
                                  'hdastar', str(t), '0',
                                  str(closed24 // t), pdb24], 'sota',
                                 7200 * ts, rep=rep, est=80.0))

    # algos: the parallel searches of PBeFS never timed before, on the hard
    # instances of Korf at the cores of --key-threads: SPA* (8 and 32
    # cores only), MQA* (stickiness 1, the only one it has), PSDD with the
    # optimal length as its bound, the farm (a master and t - 1 workers on
    # t cores), HDA*[Z] and the farm on
    # FastFlow, HDA*[Z] and Safe PBNF on OpenMP, HDA*[Z] with batches of 16
    # and 256 nodes (64 being that of hda-Z); PA*SE, HDA*[Z] and SPA* on an
    # easy instance of Korf with expansions slowed by 10^3, 10^4 and 10^5
    # iterations (about 3, 30 and 300 microseconds), and PA*SE, ePA*SE and
    # GePA*SE on the robot of nav2d; the MultiQueue B&B on the problems of
    # the B&B schemes
    for i in KH:
        a = korf_args(i)
        for rep in reps:
            for t in ([2] if small else TKEY):
                c = str(t)
                rs = [('mqa', ['--algo', 'mqa']),
                      ('psdd', ['--algo', 'psdd', '--bound',
                                str(cost15[i])]),
                      ('farm', ['--algo', 'farm']),
                      ('farm-fastflow', ['--algo', 'farm', '--runtime',
                                         'fastflow']),
                      ('hda-Z-fastflow', ['--algo', 'hda', '--dist', 'Z',
                                          '--runtime', 'fastflow']),
                      ('hda-Z-openmp', ['--algo', 'hda', '--dist', 'Z',
                                        '--runtime', 'openmp']),
                      ('safepbnf-openmp', ['--algo', 'pbnf', '--runtime',
                                           'openmp']),
                      ('hda-Z-b16', ['--algo', 'hda', '--dist', 'Z',
                                     '--batch', '16']),
                      ('hda-Z-b256', ['--algo', 'hda', '--dist', 'Z',
                                      '--batch', '256'])]
                if t in (2, 8, 32):
                    rs.append(('spa', ['--algo', 'spa']))
                for v, x in rs:
                    # the farm has a master besides its workers
                    w = str(max(1, t - 1)) if v.startswith('farm') else c
                    addb('algos', Run('korf100', 'pbefs', v, i, t,
                                      a + x + ['--threads', w],
                                      'astarbench', to15, rep=rep,
                                      est=est15['pbefs']))
    for slow in (('10',) if small else ('1000', '10000', '100000')):
        a = korf_args(79) + ['--slow', slow]
        e = 68628 * 3e-9 * int(slow)        # expansions of A*, 3 ns each
        b = 'korf100-slow' + slow
        for rep in reps:
            addb('algos', Run(b, 'pbefs', 'astar', 79, 1, a + [
                '--algo', 'astar'], 'astarbench', 3600 * ts, rep=rep,
                family='korf100', est=e))
            for t in ([2] if small else [8, 32, 96]):
                for v, x in (('pase', ['--algo', 'pase']),
                             ('hda-Z', ['--algo', 'hda', '--dist', 'Z']),
                             ('spa', ['--algo', 'spa'])):
                    addb('algos', Run(b, 'pbefs', v, 79, t, a + x + [
                        '--threads', str(t)], 'astarbench', 3600 * ts,
                        rep=rep, family='korf100', est=e))
    nav = os.path.join(SRC, 'data', 'robot-nav-2d')
    for m in (('brc203d',) if small else ('brc203d', 'den520d')):
        for k in ((1,) if small else range(1, 6)):
            a = [asb, '--domain', 'nav2d', '--file',
                 os.path.join(nav, m, m + '.map'), '--ids', str(k)]
            n = '%s:%d' % (m, k)
            for rep in reps:
                addb('algos', Run('nav2d', 'pbefs', 'astar', n, 1, a + [
                    '--algo', 'astar'], 'astarbench', 1800 * ts, rep=rep,
                    est=5.0))
                for t in ([2] if small else [8, 32]):
                    for v, x in (('pase', ['--algo', 'pase']),
                                 ('epase', ['--algo', 'epase']),
                                 ('gepase', ['--algo', 'epase', '--gen',
                                             '1'])):
                        addb('algos', Run('nav2d', 'pbefs', v, n, t, a + x +
                                          ['--threads', str(t)],
                                          'astarbench', 1800 * ts, rep=rep,
                                          est=5.0))
    for b, slow, o, n in bnb_problems(small):
        for rep in reps:
            for t in [1] + TALL:
                addb('algos', Run(b, 'pbefs', 'multiqueue', n, t, [bbb] + o +
                                  ['--slow', slow, '--algo', 'multiqueue',
                                   '--threads', str(t)], 'bbbench',
                                  600 * ts, rep=rep, family='bnb'))

    # pida: the parallel IDA* on the cube of --rubik-pida (tables of Korf,
    # 6 edges) on 1 to 32 cores with an A/A, and the A*+IDA* of Bu and
    # Korf (IJCAI 2019), i.e., ParallelIDAStar on one worker with the
    # frontier of A* of 4 million nodes looked up 4 levels below each unit,
    # on the cube and on the hard instances of Korf; the complete
    # iterations are those of the runs dfs-<d-1> and dfs-<d-2> (counts)
    for k in ([] if small else ids(args.rubik_pida)):
        r = rb + ['--file', rk, '--ids', str(k)]
        e = ESTIMATE[('rubik', 'pbefs')] * 13.35 ** (RUBIK_LENGTHS[k] - 16)
        for t in (1, 2, 4, 8, 16, 32):
            for rep in (1, 2):
                addb('pida', Run('rubik', 'pbefs', 'pida', k, t,
                                 r + ['--algo', 'pida', '--threads',
                                      str(t)], 'astarbench', rto,
                                 rep=rep, est=e))
        for rep in (1, 2):
            addb('pida', Run('rubik', 'pbefs', 'astar-ida', k, 1,
                             r + ['--algo', 'pida', '--threads', '1',
                                  '--rule', 'astar', '--frontier',
                                  '4000000', '--table', '4'],
                             'astarbench', rto, rep=rep, est=e / 5))
    for i in KH:
        for rep in reps:
            addb('pida', Run('korf100', 'pbefs', 'astar-ida', i, 1,
                             korf_args(i) + ['--algo', 'pida', '--threads',
                                             '1', '--rule', 'astar',
                                             '--frontier', '4000000',
                                             '--table', '4'],
                             'astarbench', to15, rep=rep,
                             family='korf100-ida', est=60.0))

    # rubik8: IDA* on the cubes 1 and 2 of Korf with the corners and two
    # tables of 8 edges stored mod 3 (PDBBench), whose speed per core is
    # that of Breyer and Korf (AAAI 2010); the tables are built once, on
    # all the cores of --node, by a run of kind count, the variant load
    # reads them and stops (its wall time is subtracted from that of IDA*,
    # since PDBBench gives no time of the search on the cube)
    r8 = [pdbb, '--puzzle', 'rubik', '--file', rk, '--edges', '8', '--enc',
          'mod3', '--cache', os.path.join(W, 'pdb', 'rubik8')]
    if not small:
        addb('rubik8', Run('rubik8', 'pbefs', 'tables', 1,
                           args.cores_per_node, r8 + [
                               '--mode', 'table', '--ids', '1',
                               '--samples', '1', '--build', '0'],
                           'pdbload', 4 * 3600 * ts, kind='count',
                           est=1800.0 * 14 * 0.6 * args.cores_per_node))
        for rep in reps:
            addb('rubik8', Run('rubik8', 'pbefs', 'load', 1, 1, r8 + [
                '--mode', 'iter', '--ids', '1', '--bound', '0'],
                'pdbload', 3600 * ts, rep=rep, est=60.0))
        for k, e in ((1, 150.0), (2, 2000.0)):
            for rep in ((1, 2) if k == 1 else (1,)):
                addb('rubik8', Run('rubik8', 'pbefs', 'ida', k, 1, r8 + [
                    '--mode', 'search', '--ids', str(k)], 'pdbrubik',
                    args.rubik_cap * 3600 * ts, rep=rep, est=e))

    # lmcut: A* with LM-cut of PBeFS against that of Fast Downward (an
    # external binary, never read: see README.md) on the tasks of
    # data/planning, the time per expansion; Fast Downward only if fetch.sh
    # built it (fetch.sh <work> fast-downward) or with --fd
    fd = os.path.join(W, 'src', 'fast-downward', 'fast-downward.py')
    pdir = os.path.join(SRC, 'data', 'planning')
    tasks = sorted(os.path.basename(x)
                   for x in glob.glob(os.path.join(pdir, '*.sas')))
    if small:
        tasks = tasks[:2]
    for task in tasks:
        f = os.path.join(pdir, task)
        for rep in reps:
            addb('lmcut', Run('planning', 'pbefs', 'astar-lmcut', task, 1,
                              [asb, '--domain', 'planning', '--file', f,
                               '--heur', 'lmcut', '--algo', 'astar'],
                              'astarbench', 1800 * ts, rep=rep, est=2.0))
            if args.fd or os.path.exists(fd):
                addb('lmcut', Run('planning', 'fd', 'astar-lmcut', task, 1,
                                  ['python3', fd, f, '--search',
                                   'astar(lmcut())'], 'fd', 1800 * ts,
                                  rep=rep, est=2.0))

    # placement: the same runs at fixed cores on other placements (see
    # LAYOUTS): 96 cores split 48 + 48 on two nodes against 96 on one,
    # 192 with the memory interleaved against bound, the threads not pinned
    # on 8, 96 and 192 cores, 192 logical CPUs of one node against 192
    # cores of two; on the hard instances of Korf (HDA*[Z] and [AZ], Safe
    # PBNF and the parallel IDA* of PBeFS, the HDA*[Z] of hda and the Safe
    # PBNF of pbnf), the 24-puzzle of --hard-tiles24 and the slowed
    # knapsacks of hard (work stealing); and the A/A at 96 cores of the
    # parallel IDA* on the cube 1 (that of 192 is in the main runs)
    big1 = max(args.threads)
    pts = ([(2, 'split'), (2, 'nopin')] if small else
           [(big1, 'split'), (max(TALL), 'interleave'), (8, 'nopin'),
            (big1, 'nopin'), (max(TALL), 'nopin'), (max(TALL), 'smt')])
    for i in KH:
        burns = os.path.join(kb, str(i))
        a = korf_args(i)
        for t, lay in pts:
            c = str(t)
            rs = [('pbefs', 'hda-Z', a + ['--algo', 'hda', '--dist', 'Z',
                                         '--threads', c], 'astarbench',
                   None),
                  ('pbefs', 'hda-AZ', a + ['--algo', 'hda', '--dist', 'AZ',
                                          '--threads', c], 'astarbench',
                   None),
                  ('pbefs', 'safepbnf', a + ['--algo', 'pbnf', '--threads',
                                             c], 'astarbench', None),
                  ('pbefs', 'pida', a + ['--algo', 'pida', '--threads', c],
                   'astarbench', None),
                  ('hda', 'hdastar-Z', [bins + '/hda', 'tiles', korf, str(i),
                                        'hdastar', c, '0',
                                        str(closed15 // t)], 'sota', None),
                  ('pbnf', 'safepbnf-3360', [bins + '/pbnf-tiles_search',
                                             'safepbnf-1-16-%d-3360' % t],
                   'pbnf', burns)]
            for code, v, argv, prs, sin in rs:
                for rep in reps:
                    addb('placement', Run('korf100', code, v + '@' + lay, i,
                                          t, argv, prs, to15, sin, rep=rep,
                                          layout=lay, est=est15[code]))
    for i in ([] if small else ids(args.hard_tiles24)):
        p24 = [pdbb, '--puzzle', '24', '--file', f24, '--ids', str(i),
               '--heur', '6666', '--enc', 'nibble', '--blank', 'minimized',
               '--reflect', '1', '--cache', cache]
        for t, lay in pts:
            for rep in reps:
                addb('placement', Run('tiles24', 'pbefs', 'hda-Z@' + lay, i,
                                      t, p24 + ['--algo', 'hda', '--threads',
                                                str(t)], 'pdbbench',
                                      7200 * ts, rep=rep, layout=lay,
                                      est=80.0))
    for b, slow, o, n, e1 in hard:
        if b != 'bnb-knapsack-slow90':
            continue
        for t, lay in pts:
            for rep in reps:
                addb('placement', Run(b, 'pbefs', 'stealing@' + lay, n, t,
                                      [bbb] + o + ['--slow', slow, '--algo',
                                                   'stealing', '--threads',
                                                   str(t)], 'bbbench',
                                      1800 * ts, rep=rep, layout=lay,
                                      family='bnb', est=e1))
    if not small:
        k = par_ids[0] if par_ids else 1
        addb('placement', Run('rubik', 'pbefs', 'pida', k, big1,
                              rb + ['--file', rk, '--ids', str(k), '--algo',
                                    'pida', '--threads', str(big1)],
                              'astarbench', rto, rep=2))

    # rss: the peak resident memory of A* (compact and wide layouts) against
    # the A* of search on the 100 instances of Korf, once each and an A/A on
    # the first 5, of kind rss: a count, which the load does not change
    for k, i in enumerate(K):
        burns = os.path.join(kb, str(i))
        for rep in ((1, 2) if k < 5 else (1,)):
            for code, v, argv, prs, sin in (
                    ('pbefs', 'astar-buckets', korf_args(i) + [
                        '--algo', 'astar'], 'astarbench', None),
                    ('pbefs', 'astar-wide', korf_args(i) + [
                        '--algo', 'astar', '--layout', 'wide'],
                     'astarbench', None),
                    ('search', 'astar', [bins + '/search-15md', 'astar'],
                     'search', burns)):
                addb('rss', Run('korf100', code, v, i, 1, argv, prs,
                                3600 * ts, sin, kind='rss', rep=rep))

    # the same run named twice (a block that repeats one of the runs of
    # before) is made once
    seen_ids = set()
    uniq = []
    for r in runs:
        if r.id() not in seen_ids:
            seen_ids.add(r.id())
            uniq.append(r)
    runs[:] = uniq

    # the placement of each run, and the extra repetition with perf stat at
    # the cores of --perf-threads
    for r in runs:
        try:
            cpus, mem, place = placement(args, r.cores, r.layout)
        except (SystemExit, OSError):
            if args.what not in ('plan', 'estimate', 'counts'):
                raise
            # another machine: the placement of the one of the campaign
            one = (r.cores <= args.cores_per_node and r.layout != 'split'
                   or r.layout == 'smt')
            cpus, mem = list(range(r.cores)), str(args.node) if one else \
                ','.join(str(n) for n in args.nodes)
            place = 'n%d' % args.node if one else \
                'n' + '+'.join(str(n) for n in args.nodes)
            if r.layout:
                place += '-' + r.layout
        r.place = place
        r.cpus, r.mem = cpus, mem
    perf_threads = args.perf_threads
    if perf_threads is not None and 'placement' in BL and TALL:
        # the cycles at the most cores, where the boost of one core is lost
        perf_threads = sorted(set(perf_threads) | {max(TALL)})
    if perf_threads is not None:
        extra = []
        seen = set()
        first = collections.defaultdict(list)    # the instances of perf
        for r in runs:
            f = first[r.bench]
            if r.inst not in f and len(f) < args.perf_instances:
                f.append(r.inst)
        for r in runs:
            if (r.kind == 'time' and r.rep == 1 and
                    r.cores in perf_threads and not r.mpi and
                    r.layout is None and
                    r.inst in first[r.bench] and r.timeout <= 7200 * ts):
                key = (r.bench, r.code, r.variant, r.inst, r.cores)
                if key not in seen:
                    seen.add(key)
                    p = Run(r.bench, r.code, r.variant, r.inst, r.cores,
                            r.argv, r.parser, r.timeout, r.stdin, r.mpi,
                            'perf', 1, r.env, r.family, r.layout, r.est)
                    p.place, p.cpus, p.mem = r.place, r.cpus, r.mem
                    p.block = r.block
                    extra.append(p)
        runs += extra
    return runs


# -------------------------------------------------------------------------
# a run

def command(args, r, perf_file=None):
    env = {'OPENBLAS_NUM_THREADS': '1', 'PBEFS_PIN': '1'}
    env.update(r.env)
    if r.layout == 'nopin':
        env['PBEFS_PIN'] = None                # removed from the environment
    bind = ('--interleave=' if r.layout == 'interleave' else
            '--membind=') + r.mem
    if r.mpi:
        # each rank binds itself to the CPU of its rank by numactl, as the
        # runs on threads do: --cpu-set is read differently by the versions
        # of Open MPI, and with one thread per core (CPUs 0,2) Open MPI 4.1
        # exits at once
        inner = ['mpirun', '-np', str(r.cores), '--bind-to', 'none']
        for k in env:
            if env[k] is not None:
                inner += ['-x', k]
        inner += ['bash', '-c',
                  'c=(%s); exec numactl --physcpubind=${c[${OMPI_COMM_WORLD_'
                  'RANK:-${PMI_RANK:-0}}]} %s "$@"'
                  % (' '.join(str(c) for c in r.cpus), bind),
                  'rank'] + r.argv
    elif r.cpus is None:
        # no CPUs named: the node of r.mem, by numactl, or no placement at
        # all if r.mem is empty (the runs of tools/bench/counts.py)
        inner = (['numactl', '-N', r.mem, '-m', r.mem] if r.mem else
                 []) + r.argv
    else:
        inner = ['numactl', '--physcpubind=' + cpulist(r.cpus),
                 bind] + r.argv
    if perf_file:
        events = ','.join(e for _, e in PERF_EVENTS if e in args.perf_ok)
        inner = ['perf', 'stat', '-x,', '-o', perf_file, '-e', events,
                 '--'] + inner
    mem = args.mem_kb * (len(r.mem.split(',')))
    if r.mpi:
        mem = max(mem // r.cores, 4000000)
    shell = ('ulimit -v %d; exec timeout --kill-after=60 %d "$@"'
             % (mem, int(r.timeout)))
    return ['bash', '-c', shell, 'run'] + inner, env


# the run being made: timeout puts it in a process group of its own, which
# a stop of the campaign must stop too
RUNNING = []


def stop(*_):
    for pid in RUNNING:
        try:
            os.killpg(pid, signal.SIGTERM)
        except OSError:
            pass
    sys.exit(130)


def execute(args, r, raw_dir, check_load):
    """makes the run, returns its row (None if it was disturbed)"""
    os.makedirs(raw_dir, exist_ok=True)
    tag = hashlib.sha1(r.id().encode()).hexdigest()[:16]
    raw = os.path.join(raw_dir, tag + '.log')
    pf = os.path.join(raw_dir, tag + '.perf') if r.kind == 'perf' else None
    argv, env = command(args, r, pf)
    full_env = dict(os.environ)
    for k, v in env.items():
        if v is None:
            full_env.pop(k, None)
        else:
            full_env[k] = v
    stdin = open(r.stdin) if r.stdin else subprocess.DEVNULL
    b0, _ = cpu_jiffies()
    t0 = time.time()
    with open(raw, 'w') as out:
        out.write('# %s\n# %s\n' % (r.id(), shlex.join(argv)))
        out.flush()
        p = subprocess.Popen(argv, stdin=stdin, stdout=out,
                             stderr=subprocess.STDOUT, env=full_env,
                             cwd=args.work)
        RUNNING.append(p.pid)
        _, status, ru = os.wait4(p.pid, 0)
        RUNNING.remove(p.pid)
    wall = time.time() - t0
    b1, _ = cpu_jiffies()
    if r.stdin:
        stdin.close()
    code = os.waitstatus_to_exitcode(status)
    ours = ru.ru_utime + ru.ru_stime
    foreign = max(0.0, ((b1 - b0) / HZ - ours) / max(wall, 1e-3))
    with open(raw, errors='replace') as f:
        text = f.read()
    if len(text) > 1 << 20:              # keep the head and the tail
        with open(raw, 'w') as f:
            f.write(text[:1 << 19] + '\n# ... cut ...\n' + text[-(1 << 19):])
    row = dict.fromkeys(HEADER, '')
    row.update({'id': r.id(), 'bench': r.bench, 'code': r.code,
                'variant': r.variant, 'inst': r.inst, 'cores': r.cores,
                'place': r.place, 'rep': r.rep, 'kind': r.kind,
                'host': socket.gethostname(), 'exit': code,
                'wall': '%.3f' % wall, 'user': '%.3f' % ru.ru_utime,
                'sys': '%.3f' % ru.ru_stime, 'maxrss_kb': ru.ru_maxrss,
                'foreign': '%.2f' % foreign})
    res = PARSERS[r.parser](text)
    if res:
        row.update(res)
    if code == 124 or code == 137:
        row['status'] = 'timeout'
    elif not res or not row.get('status'):
        row['status'] = 'memory' if re.search(
            r'bad_alloc|out of memory|Cannot allocate', text) else 'error'
    if code != 0 and r.parser == 'pdbload' and row['status'] == 'solved':
        row['status'] = 'error'
    row['threads'] = row['threads'] or r.cores
    row['algo'] = row['algo'] or r.variant
    row['runtime'] = row['runtime'] or r.code
    if pf:
        row.update(parse_perf(pf))
    if check_load and foreign > args.busy_max:
        return row, False
    return row, True


# -------------------------------------------------------------------------
# the protocol of run

def wait_idle(args, why):
    """waits until the machine is at rest (the other processes keep fewer
    than --busy-max cores busy and the load average is below --load-max);
    False if it does not happen within --wait-max seconds"""
    t0 = time.time()
    while True:
        b = busy_cores(5.0)
        if b <= args.busy_max and (why != 'start' or
                                   load1() <= args.load_max):
            return True
        if time.time() - t0 > args.wait_max:
            log(args, 'the machine is busy (%.1f cores, load %.1f) since '
                '%d s: stopping' % (b, load1(), args.wait_max))
            return False
        log(args, 'busy (%.1f cores, load %.1f), waiting' % (b, load1()))
        time.sleep(max(1.0, min(60.0, args.wait_max - (time.time() - t0))))


def log(args, msg):
    line = '[%s] %s' % (datetime.datetime.now().isoformat(
        timespec='seconds'), msg)
    print(line, file=sys.stderr, flush=True)
    with open(os.path.join(args.out, 'campaign.log'), 'a') as f:
        f.write(line + '\n')


def take_marker(args):
    """the marker of a timed run: waits while another one holds it, then
    writes ours; False if it is not free within --wait-max seconds"""
    t0 = time.time()
    me = 'sota-campaign %s pid %d on %s since %s\n' % (
        args.out, os.getpid(), socket.gethostname(),
        datetime.datetime.now().isoformat(timespec='seconds'))
    while os.path.exists(MARKER):
        with open(MARKER) as f:
            other = f.read()
        m = re.match(r'sota-campaign (\S+) pid (\d+)', other)
        if m and m.group(1) == args.out and not os.path.exists(
                '/proc/' + m.group(2)):
            break                          # ours, left by a dead campaign
        if time.time() - t0 > args.wait_max:
            log(args, 'the marker is held: ' + other.strip())
            return False
        log(args, 'waiting for the marker: ' + other.strip())
        time.sleep(max(1.0, min(300.0, args.wait_max - (time.time() - t0))))
    with open(MARKER, 'w') as f:
        f.write(me)

    def drop(*_):
        try:
            with open(MARKER) as f:
                if f.read() == me:
                    os.remove(MARKER)
        except OSError:
            pass
    atexit.register(drop)
    return True


def perf_events(args):
    """the events of PERF_EVENTS that perf stat counts on this machine"""
    ok = []
    for _, e in PERF_EVENTS:
        try:
            p = subprocess.run(['perf', 'stat', '-x,', '-e', e, '--', 'true'],
                               capture_output=True, text=True, timeout=30)
            if p.returncode == 0 and '<not supported>' not in p.stderr and \
                    '<not counted>' not in p.stderr:
                ok.append(e)
        except (OSError, subprocess.TimeoutExpired):
            break
    return ok


def drop_stale(args, path):
    """moves to stale.csv the runs of sota.csv made with tables built again
    since: those of hda on the 24-puzzle whose output is older than the
    tables with the blank ignored that fetch.sh writes (the tables of
    before had the blank minimized, and its A* does not reopen), so that
    they are made again"""
    mark = os.path.join(args.work, 'pdb', 'korf24', 'blank-ignored')
    if not os.path.exists(path) or not os.path.exists(mark):
        return
    t = os.path.getmtime(mark)
    with open(path) as f:
        rows = list(csv.DictReader(f))
    keep, old = [], []
    for row in rows:
        raw = os.path.join(args.out, 'raw', hashlib.sha1(
            row['id'].encode()).hexdigest()[:16] + '.log')
        if (row['bench'] == 'tiles24' and row['code'] == 'hda' and
                (not os.path.exists(raw) or os.path.getmtime(raw) < t)):
            old.append(row)
        else:
            keep.append(row)
    if not old:
        return
    st = os.path.join(args.out, 'stale.csv')
    new = not os.path.exists(st)
    with open(st, 'a', newline='') as f:
        w = csv.DictWriter(f, fieldnames=HEADER, extrasaction='ignore')
        if new:
            w.writeheader()
        w.writerows(old)
    with open(path + '.tmp', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=HEADER, extrasaction='ignore')
        w.writeheader()
        w.writerows(keep)
    os.replace(path + '.tmp', path)
    log(args, '%d runs of hda on the 24-puzzle older than its tables: '
        'moved to stale.csv, made again' % len(old))


def done_ids(path):
    if not os.path.exists(path):
        return set()
    with open(path) as f:
        return {r['id'] for r in csv.DictReader(f)}


def append(path, row):
    new = not os.path.exists(path)
    with open(path, 'a', newline='') as f:
        w = csv.DictWriter(f, fieldnames=HEADER)
        if new:
            w.writeheader()
        w.writerow(row)


def cmd_run(args, smoke=False, counts=False):
    for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        signal.signal(sig, stop)
    os.makedirs(args.out, exist_ok=True)
    # the files of the buckets of DDD-A* and PEM-A*
    os.makedirs(os.path.join(args.work, 'ddd-files'), exist_ok=True)
    # the episodes of the worlds of lpaworld, for path_planning
    os.makedirs(os.path.join(args.work, 'dumps'), exist_ok=True)
    runs = plan(args)
    if counts:
        runs = [r for r in runs if r.kind in ('count', 'rss')]
        smoke = True
    elif args.skip_counts:
        runs = [r for r in runs if r.kind not in ('count', 'rss')]
    csvp = os.path.join(args.out, 'sota.csv')
    drop_stale(args, csvp)
    done = done_ids(csvp)
    todo = [r for r in runs if r.id() not in done]
    log(args, '%d runs, %d done, %d to do' % (len(runs), len(runs) -
                                              len(todo), len(todo)))
    if not smoke:
        if not take_marker(args) or not wait_idle(args, 'start'):
            return 3
        args.perf_ok = perf_events(args)
        log(args, 'perf events: %s' % (args.perf_ok or 'none'))
        info = os.path.join(args.out, 'machine.txt')
        with open(info, 'a') as f:
            f.write('# %s\n' % datetime.datetime.now().isoformat())
            for c in (['uname', '-a'], ['lscpu'], ['numactl', '-H'],
                      ['cat', os.path.join(args.work, 'bin', 'VERSIONS')],
                      ['git', '-C', SRC, 'log', '-1', '--format=%H %s']):
                f.write(subprocess.run(c, capture_output=True,
                                       text=True).stdout)
    else:
        args.perf_ok = []
    tainted = 0
    for k, r in enumerate(todo, 1):
        if r.kind == 'perf' and not args.perf_ok:
            continue
        if not smoke:
            if os.path.exists(os.path.join(args.out, 'STOP')):
                log(args, 'STOP found: stopping')
                return 3
            if not wait_idle(args, 'run'):
                return 3
        row, clean = execute(args, r, os.path.join(args.out, 'raw'),
                             not smoke and r.kind not in ('count', 'rss'))
        if clean:
            append(csvp, row)
            tainted = 0
        else:
            append(os.path.join(args.out, 'disturbed.csv'), row)
            tainted += 1
            log(args, 'disturbed (%s cores of others): %s' % (row['foreign'],
                                                              r.id()))
            if tainted >= 3:
                log(args, '3 runs disturbed in a row: stopping')
                return 3
        if k % 50 == 0 or r.cores > 1 or float(row['wall']) > 60:
            log(args, '%d/%d %s %s %s s' % (k, len(todo), r.id(),
                                            row['status'], row['wall']))
    log(args, 'done')
    return 0


# -------------------------------------------------------------------------
# the checks of smoke: every solved run of an instance finds the same cost,
# the output of every run that ends normally is parsed, every variant of
# every code solves some instance, and the repetitions of a sequential run
# expand the same nodes; a parallel run that does not end (a timeout, the
# memory) is reported but is not an error, since the parallel searches of
# the reference codes, as those of PBeFS, can run away on an instance that
# A* solves at once when one worker gets ahead of the others, and so is a
# parallel run of a reference code that ends with another cost or crashes

def cmd_check(args):
    path = os.path.join(args.out, 'sota.csv')
    with open(path) as f:
        rows = list(csv.DictReader(f))
    bad = 0
    cost = collections.defaultdict(set)
    ref = collections.defaultdict(set)
    par = collections.defaultdict(list)
    exp = collections.defaultdict(set)
    solved = collections.Counter()
    for r in rows:
        key = (r['bench'], r['inst'])
        variant = (r['bench'], r['code'], r['variant'])
        solved[variant] += 0
        if r['kind'] == 'count':
            # the incremental B&B: the repair finds the value of the root
            if r['bench'].startswith('bnb-inc') and r['status'] != 'solved':
                print('WRONG %s: %s (exit %s)' % (r['id'], r['status'],
                                                  r['exit']))
                bad += 1
            continue
        if r['status'] != 'solved':
            hard = r['cores'] == '1' or (r['code'] == 'pbefs' and
                                         r['status'] == 'error')
            tag = 'UNSOLVED' if hard else 'UNSOLVED-PARALLEL'
            print('%s %s: %s (exit %s)' % (tag, r['id'], r['status'],
                                          r['exit']))
            bad += hard
            continue
        solved[variant] += 1
        if not r['cost']:                   # a run that only reads tables
            continue
        c = round(float(r['cost']), 4 if r['bench'] == 'movingai' else 6)
        cost[key].add(c)
        if r['cores'] == '1' and r['kind'] == 'time':
            ref[key].add(c)
        else:
            par[key].append((c, r))
        if r['cores'] == '1' and r['kind'] == 'time':
            exp[(r['bench'], r['code'], r['variant'], r['inst'])].add(
                r['expanded'])
    # the sequential runs agree, and a parallel run that finds another cost
    # is an error of PBeFS, and a warning for the reference codes, whose
    # parallel searches may stop before the optimum
    for k, v in sorted(ref.items()):
        if len(v) != 1:
            print('COST %s %s: %s' % (k[0], k[1], sorted(v)))
            bad += 1
    for k, v in sorted(par.items()):
        for c, r in v:
            if ref.get(k) and c not in ref[k]:
                hard = r['code'] == 'pbefs'
                print('%s %s: cost %s, sequential %s' % (
                    'WRONG' if hard else 'SUBOPTIMAL', r['id'], c,
                    sorted(ref[k])))
                bad += hard
    for k, v in sorted(exp.items()):
        if len(v) != 1:
            print('NONDETERMINISTIC %s: %s' % ('|'.join(k), sorted(v)))
            bad += 1
    for k, v in sorted(solved.items()):
        if v == 0 and k[0] != 'rubik' and not k[0].startswith('bnb-inc'):
            print('NEVER SOLVED %s' % '|'.join(k))
            bad += 1
    # the expansions of the sequential codes side by side
    table = collections.defaultdict(dict)
    for r in rows:
        if r['cores'] == '1' and r['rep'] == '1' and r['status'] == 'solved':
            table[(r['bench'], r['inst'])][r['code'] + '/' + r['variant']] = \
                r['expanded']
    for k in sorted(table):
        print('%s %s cost %s: %s' % (k[0], k[1], sorted(cost[k]), ' '.join(
            '%s=%s' % x for x in sorted(table[k].items()))))
    print('%d runs, %d problems' % (len(rows), bad))
    return 1 if bad else 0


def cmd_reparse(args):
    """reads again the raw outputs of the runs of PBeFS of --out with the
    parsers of today, and writes sota.csv again with the columns of today:
    a parser fixed after a campaign loses none of its runs; the runs of the
    reference codes, and those whose output is not that of AStarBench or of
    PDBBench, are kept as they are"""
    path = os.path.join(args.out, 'sota.csv')
    with open(path) as f:
        rows = list(csv.DictReader(f))
    fixed = 0
    for row in rows:
        if row['code'] != 'pbefs' or row['status'] == 'timeout':
            continue
        tag = hashlib.sha1(row['id'].encode()).hexdigest()[:16]
        raw = os.path.join(args.out, 'raw', tag + '.log')
        if not os.path.exists(raw):
            continue
        with open(raw, errors='replace') as f:
            text = f.read()
        res = p_astarbench(text) or p_pdbbench(text)
        if res and res.get('status'):
            fixed += row['status'] != res['status']
            row.update(res)
    os.replace(path, path + '.before-reparse')
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=HEADER, extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    print('reparse: %d runs, %d with another status' % (len(rows), fixed))
    return 0


def cmd_estimate(args):
    runs = plan(args)
    tot = collections.Counter()
    n = collections.Counter()
    btot = collections.Counter()
    bn = collections.Counter()
    for r in runs:
        if r.est is not None:
            s = r.est
        else:
            s = ESTIMATE.get((r.family, r.code), 60.0)
            if r.bench == 'rubik' and r.inst.isdigit():
                s *= 13.35 ** (RUBIK_LENGTHS[int(r.inst)] - 16)
        if r.kind == 'count':
            s /= 14
        if r.cores > 1:
            s = s / (0.6 * r.cores) + 0.3
        b = r.bench + (' (counts)' if r.kind == 'count' else '')
        s = min(s + 0.5, r.timeout)
        tot[b] += s
        n[b] += 1
        k = r.block or 'before'
        btot[k] += s
        bn[k] += 1
    for b in sorted(tot):
        print('%-20s %7d runs %8.1f h' % (b, n[b], tot[b] / 3600))
    print('%-20s %7d runs %8.1f h' % ('total', sum(n.values()),
                                      sum(tot.values()) / 3600))
    print('by block of --blocks (before: the runs of before them):')
    for k in ['before'] + list(BLOCKS):
        if bn[k]:
            print('  %-18s %7d runs %8.1f h' % (k, bn[k], btot[k] / 3600))


def main():
    a = argparse.ArgumentParser(description='PBeFS against the state of the '
                                'art: see README.md')
    a.add_argument('what', choices=('plan', 'run', 'smoke', 'check',
                                    'estimate', 'counts', 'reparse'))
    a.add_argument('--work', required=True, help='directory of fetch.sh')
    a.add_argument('--pbefs', default='', help='build directory of PBeFS')
    a.add_argument('--out', default='', help='directory of the results')
    a.add_argument('--node', type=int, default=0)
    a.add_argument('--core-offset', type=int, default=0,
                   help='cores of --node left out, from its first one')
    a.add_argument('--nodes', default='0,1')
    a.add_argument('--threads', default='1,2,4,8,16,32,48,64,96')
    a.add_argument('--threads2', default='128,192')
    a.add_argument('--cores-per-node', type=int, default=96,
                   help='for plan and estimate on another machine')
    a.add_argument('--key-threads', default='8,32,96,192',
                   help='cores of the variants outside the main comparison, '
                   'and of the scaling of tiles24 and msa')
    a.add_argument('--perf-threads', default='1,96',
                   help='cores of the repetition under perf stat ("" none)')
    a.add_argument('--perf-instances', type=int, default=10,
                   help='the first instances of each benchmark under perf')
    a.add_argument('--reps', type=int, default=3)
    a.add_argument('--mem-gb', type=float, default=0,
                   help='virtual memory of a run on one node (0: 3/4 of it)')
    a.add_argument('--timeout-scale', type=float, default=1.0)
    a.add_argument('--busy-max', type=float, default=2.0,
                   help='cores the other processes may keep busy')
    a.add_argument('--load-max', type=float, default=2.0)
    a.add_argument('--wait-max', type=float, default=3600.0)
    a.add_argument('--only', action='append', default=[],
                   help='bench=a,b or code=a,b')
    a.add_argument('--ids', action='append', default=[],
                   help='<bench>=<ids>, e.g. korf100=1-50')
    a.add_argument('--rubik-seq', default='1-2')
    a.add_argument('--rubik-par', default='1-4')
    a.add_argument('--rubik-all', default='5-10')
    a.add_argument('--rubik-threads', default='16,96,192')
    a.add_argument('--rubik-cap', type=float, default=8.0,
                   help='hours of a run of the cube')
    a.add_argument('--blocks', default=None,
                   help='the blocks of runs added to those of before, '
                   'all (the default, none with --small), none, or some of '
                   + ','.join(BLOCKS))
    a.add_argument('--hard-tiles24', default='3',
                   help='instances of the 24-puzzle of the blocks hard and '
                   'placement')
    a.add_argument('--rubik-pida', default='1',
                   help='cubes of the parallel IDA* on 1 to 32 cores '
                   '(block pida)')
    a.add_argument('--skip-counts', action='store_true',
                   help='run leaves the runs of counts and of resident memory '
                   'to campaign.py counts, on another machine')
    a.add_argument('--fd', action='store_true',
                   help='Fast Downward in the block lmcut even if fetch.sh '
                   'did not build it')
    a.add_argument('--hda-mpi', action='store_true',
                   help='also the HDA* over MPI of Jinnai and Fukunaga')
    a.add_argument('--clisat', action='store_true',
                   help='also CliSAT, whose release is a binary (see '
                   'README.md)')
    a.add_argument('--small', action='store_true')
    args = a.parse_args()
    args.work = os.path.realpath(args.work)
    args.pbefs = os.path.realpath(args.pbefs or os.path.join(args.work,
                                                              'pbefs'))
    args.out = os.path.realpath(args.out or os.path.join(args.work, 'out'))
    args.nodes = [int(x) for x in args.nodes.split(',')]
    args.threads = [int(x) for x in args.threads.split(',')]
    args.threads2 = [int(x) for x in args.threads2.split(',') if x]
    args.key_threads = [int(x) for x in args.key_threads.split(',') if x]
    args.perf_threads = ([int(x) for x in args.perf_threads.split(',')]
                         if args.perf_threads else None)
    args.rubik_threads = [int(x) for x in args.rubik_threads.split(',')]
    args.ids = dict(x.split('=', 1) for x in args.ids)
    if args.blocks is None:
        args.blocks = 'none' if args.small or args.what == 'smoke' else 'all'
    args.blocks = (set(BLOCKS) if args.blocks == 'all' else set() if
                   args.blocks == 'none' else set(args.blocks.split(',')))
    if args.blocks - set(BLOCKS):
        a.error('unknown blocks: %s' % ','.join(sorted(args.blocks -
                                                       set(BLOCKS))))
    if args.mem_gb:
        args.mem_kb = int(args.mem_gb * 1048576)
    else:
        args.mem_kb = node_mem_kb(args.node) * 3 // 4
    if args.what == 'smoke':
        args.small = True
        args.perf_threads = None
    if args.what == 'plan':
        for r in plan(args):
            print('%s\t%s%s' % (r.id(), shlex.join(r.argv),
                                ' < ' + r.stdin if r.stdin else ''))
        return 0
    if args.what == 'estimate':
        return cmd_estimate(args)
    if args.what == 'check':
        return cmd_check(args)
    if args.what == 'reparse':
        return cmd_reparse(args)
    rc = cmd_run(args, smoke=args.what == 'smoke',
                 counts=args.what == 'counts')
    if args.what == 'smoke' and rc == 0:
        rc = cmd_check(args)
    return rc


if __name__ == '__main__':
    sys.exit(main())

###############################################################################
############################ End of campaign.py ###############################
###############################################################################
