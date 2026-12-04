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
#   (--mem-gb) and the scale of the timeouts.                                 #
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
               'chosen,layout,bytes,sent_bytes').split(',')
PDB_COLUMNS = ('instance,heur,enc,compress,blank,reflect,algo,threads,status,'
               'cost,expanded,reexpanded,generated,seconds').split(',')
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
}


class Run:
    """one run: the benchmark, the code and its variant, the instance, the
    cores, the command (argv, its standard input, MPI or not), the parser of
    its output, the timeout, the kind (time, perf or count)"""

    def __init__(self, bench, code, variant, inst, cores, argv, parser,
                 timeout, stdin=None, mpi=False, kind='time', rep=1,
                 env=None, family=None):
        self.bench, self.code, self.variant = bench, code, variant
        self.inst, self.cores, self.argv = str(inst), cores, argv
        self.parser, self.timeout, self.stdin = parser, timeout, stdin
        self.mpi, self.kind, self.rep = mpi, kind, rep
        self.env = env or {}
        self.family = family or bench
        self.place = ''

    def id(self):
        return '|'.join((self.bench, self.code, self.variant, self.inst,
                         str(self.cores), self.place, str(self.rep),
                         self.kind))


# -------------------------------------------------------------------------
# the machine: the physical cores of each NUMA node

def node_cores(node):
    """the first logical CPU of each physical core of a NUMA node"""
    path = '/sys/devices/system/node/node%d/cpulist' % node
    cpus = []
    with open(path) as f:
        for part in f.read().strip().split(','):
            a, _, b = part.partition('-')
            cpus += range(int(a), int(b or a) + 1)
    out = []
    for c in cpus:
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


def placement(args, cores):
    """the CPUs and the memory nodes of a run on cores cores: those of
    --node while they are enough, else the cores of --nodes in order"""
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
    r = last_csv(text, PDB_COLUMNS)
    if r is None:
        return None
    return {'algo': r['algo'], 'threads': r['threads'],
            'status': r['status'], 'cost': r['cost'],
            'expanded': r['expanded'], 'reexpanded': r['reexpanded'],
            'generated': r['generated'], 'seconds': r['seconds']}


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


PARSERS = {'astarbench': p_astarbench, 'pdbbench': p_pdbbench,
           'sota': p_sota, 'pbnf': p_pbnf, 'search': p_search,
           'hda-mpi': p_hda_mpi}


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

        def par(t):
            c = str(closed15 // t)
            p = [
                ('pbefs', 'hda-Z', a + ['--algo', 'hda', '--dist', 'Z',
                                        '--threads', str(t)], 'astarbench',
                 None, False),
                ('pbefs', 'hda-AZ', a + ['--algo', 'hda', '--dist', 'AZ',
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
                    fam = 'korf100-ida' if 'pida' in var else 'korf100'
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
            add(Run('tiles24', 'hda', 'astar', i, 1,
                    [bins + '/hda', 'tiles24', f24, str(i), 'astar', '1',
                     '0', str(closed24), pdb24], 'sota', to, rep=rep))
            for t in TKEY:
                c = str(closed24 // t)
                add(Run('tiles24', 'pbefs', 'hda-Z', i, t, p + [
                    '--algo', 'hda', '--threads', str(t)], 'pdbbench', to,
                    rep=rep))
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
    for scen in sorted(glob.glob(os.path.join(inst, 'movingai',
                                              '*.map.scen'))):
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
            for rep in reps:
                add(Run('movingai', 'pbefs', 'astar', name, 1,
                        [asb, '--domain', 'grid8', '--file', m, '--points',
                         ','.join((sx, sy, gx, gy)), '--algo', 'astar'],
                        'astarbench', to, rep=rep))
                add(Run('movingai', 'hog2', 'astar', name, 1,
                        [bins + '/hog2', 'map', m, sx, sy, gx, gy,
                         'astar'], 'sota', to, rep=rep))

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

    # the placement of each run, and the extra repetition with perf stat at
    # the cores of --perf-threads
    for r in runs:
        try:
            cpus, mem, place = placement(args, r.cores)
        except (SystemExit, OSError):
            if args.what not in ('plan', 'estimate', 'counts'):
                raise
            # another machine: the placement of the one of the campaign
            one = r.cores <= args.cores_per_node
            cpus, mem = list(range(r.cores)), str(args.node) if one else \
                ','.join(str(n) for n in args.nodes)
            place = 'n%d' % args.node if one else \
                'n' + '+'.join(str(n) for n in args.nodes)
        r.place = place
        r.cpus, r.mem = cpus, mem
    if args.perf_threads is not None:
        extra = []
        seen = set()
        first = collections.defaultdict(list)    # the instances of perf
        for r in runs:
            f = first[r.bench]
            if r.inst not in f and len(f) < args.perf_instances:
                f.append(r.inst)
        for r in runs:
            if (r.kind == 'time' and r.rep == 1 and
                    r.cores in args.perf_threads and not r.mpi and
                    r.inst in first[r.bench] and r.timeout <= 7200 * ts):
                key = (r.bench, r.code, r.variant, r.inst, r.cores)
                if key not in seen:
                    seen.add(key)
                    p = Run(r.bench, r.code, r.variant, r.inst, r.cores,
                            r.argv, r.parser, r.timeout, r.stdin, r.mpi,
                            'perf', 1, r.env, r.family)
                    p.place, p.cpus, p.mem = r.place, r.cpus, r.mem
                    extra.append(p)
        runs += extra
    return runs


# -------------------------------------------------------------------------
# a run

def command(args, r, perf_file=None):
    env = {'OPENBLAS_NUM_THREADS': '1', 'PBEFS_PIN': '1'}
    env.update(r.env)
    if r.mpi:
        # each rank binds itself to the CPU of its rank by numactl, as the
        # runs on threads do: --cpu-set is read differently by the versions
        # of Open MPI, and with one thread per core (CPUs 0,2) Open MPI 4.1
        # exits at once
        inner = ['mpirun', '-np', str(r.cores), '--bind-to', 'none']
        for k in env:
            inner += ['-x', k]
        inner += ['bash', '-c',
                  'c=(%s); exec numactl --physcpubind=${c[${OMPI_COMM_WORLD_'
                  'RANK:-${PMI_RANK:-0}}]} --membind=%s "$@"'
                  % (' '.join(str(c) for c in r.cpus), r.mem),
                  'rank'] + r.argv
    else:
        inner = ['numactl', '--physcpubind=' + cpulist(r.cpus),
                 '--membind=' + r.mem] + r.argv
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
    full_env.update(env)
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
    runs = plan(args)
    if counts:
        runs = [r for r in runs if r.kind == 'count']
        smoke = True
    csvp = os.path.join(args.out, 'sota.csv')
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
                             not smoke and r.kind != 'count')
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
        if v == 0 and k[0] != 'rubik':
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
    for r in runs:
        s = ESTIMATE.get((r.family, r.code), 60.0)
        if r.bench == 'rubik' and r.inst.isdigit():
            s *= 13.35 ** (RUBIK_LENGTHS[int(r.inst)] - 16)
        if r.kind == 'count':
            s /= 14
        if r.cores > 1:
            s = s / (0.6 * r.cores) + 0.3
        b = r.bench + (' (counts)' if r.kind == 'count' else '')
        tot[b] += min(s + 0.5, r.timeout)
        n[b] += 1
    for b in sorted(tot):
        print('%-16s %7d runs %8.1f h' % (b, n[b], tot[b] / 3600))
    print('%-16s %7d runs %8.1f h' % ('total', sum(n.values()),
                                      sum(tot.values()) / 3600))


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
    a.add_argument('--hda-mpi', action='store_true',
                   help='also the HDA* over MPI of Jinnai and Fukunaga')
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
