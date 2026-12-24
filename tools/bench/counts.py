#!/usr/bin/env python3
###############################################################################
#                                                                             #
#   counts.py: the counts of the searches of PBeFS, before and after a change #
#                                                                             #
#   Usage:  counts.py run <battery>... --build <dir> --out <dir> [options]    #
#           counts.py report <out>                                            #
#                                                                             #
#   A battery is a file that names a tool of <build>/tools, one instance,     #
#   given by the options of the tool, and the n searches to run on it, each   #
#   with the options of the tool (and, through --params, a file of the        #
#   parameters of Params.h), and the searches to run once more, in a process  #
#   of their own, as their A/A rows (the format is that of Battery below).    #
#   run makes each search in each mode of --modes: plain, the process alone,  #
#   whose peak resident set is read by getrusage (what /usr/bin/time -v       #
#   prints), and callgrind or cachegrind, under valgrind with the simulation  #
#   of the caches and of the branches, all with the addresses fixed (setarch  #
#   -R), on which the simulation depends; under callgrind the instructions    #
#   are counted in the region of the search alone [see tools/BenchMeasure.h]  #
#   when the search has one worker, and in the whole process otherwise, which #
#   the column region says. Every run is one row of <out>/counts.csv: the     #
#   run, the build (its directory and type, the commits of PBeFS and of ADS,  #
#   the compiler and its flags, whether the tool was compiled with Highway),  #
#   the machine (the mode of the transparent huge pages, GLIBC_TUNABLES,      #
#   whether the prefetch was issued), the process, the events of valgrind     #
#   and the counters of the library summed over the lines of the tool (the    #
#   episodes of lpaworld, the batches of --changes); a row already in         #
#   counts.csv is not made again. Before every run the marker                 #
#   ~/TIMED-RUN-IN-PROGRESS is looked for, and run stops if it is there. The  #
#   report names the batteries of a build without Highway.                    #
#                                                                             #
#   report prints, for every A/A row and every repetition after the first,    #
#   the counts that differ from those of the run it repeats: none may differ  #
#   for a search of one worker but the times, the peak resident set and the   #
#   simulated misses (see MISSES), and run and report exit with 1 if some     #
#   does.                                                                     #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

import argparse
import collections
import csv
import datetime
import glob
import hashlib
import importlib.util
import os
import re
import shlex
import socket
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# campaign.py of sota/, loaded by its path, wherever counts.py is run from
_spec = importlib.util.spec_from_file_location(
    'campaign', os.path.join(HERE, 'sota', 'campaign.py'))
campaign = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(campaign)

SRC = campaign.SRC

META = ('id,battery,inst,search,aa_of,mode,region,rep,host,date,build,'
        'build_type,'
        'commit,ads_commit,compiler,flags,thp,thp_defrag,glibc_tunables,'
        'highway,prefetch,valgrind,threads,argv').split(',')
PROC = 'exit,status,cost,wall,user,sys,maxrss_kb'.split(',')
EVENTS = 'Ir,Dr,Dw,I1mr,D1mr,D1mw,ILmr,DLmr,DLmw,Bc,Bcm,Bi,Bim'.split(',')
COUNTERS = ('lines,expanded,reexpanded,under,generated,duplicates,sent,'
            'messages,merged,stored,evaluated,iterations,relaxes,invalidates,'
            'wakes,rescans,remote_reads,phases,restarts,delta,waits,aborted,'
            'critical,bytes,bytes_nodes,bytes_closed,bytes_open,sent_bytes,'
            'branched,seeds,closed,leaves,restart,recomputed,above_optimum,'
            'at_optimum,seconds').split(',')
HEADER = META + PROC + EVENTS + ['functions'] + COUNTERS

# the columns that may differ between a run and its repetition: the times,
# the peak resident set, and those of the run and of the machine
NOISY = set(META) | {'wall', 'user', 'sys', 'maxrss_kb', 'seconds'}

# the simulated misses of the caches and of the branch predictors: they
# depend on the state of the simulation when the region is entered, which
# the code outside it changes (e.g., the printing of the times of the
# episodes of lpaworld), so that they are reported with their A/A spread
MISSES = {'I1mr', 'D1mr', 'D1mw', 'ILmr', 'DLmr', 'DLmw', 'Bcm', 'Bim'}

# the parsers of campaign.py, by tool, for the status and the cost
PARSER = {'AStarBench': 'astarbench', 'BranchAndBoundBench': 'bbbench'}

TOGGLE = '*bench::measured*'


# -------------------------------------------------------------------------
# the batteries

class Search:
    def __init__(self, name, args, region=None, aa_of=''):
        self.name, self.args, self.region = name, args, region
        self.aa_of = aa_of


class Battery:
    """a battery file: a line per key, the text after a # a comment, and
    {src}, {data} and {work} replaced by the source tree, its data/ and
    --work-dir. The keys are tool (a program of <build>/tools), parser
    (that of campaign.py for the status and the cost: astarbench,
    lpaworld, bbbench, bbchanges; by the tool if not given), instance
    (the options of the tool that give the instance, on one or more
    lines), ids (the ids of --ids) or files (the files of --file, a list
    of glob patterns), each run in a process of its own as an instance of
    its own, region (measured, the default, or all: what
    callgrind counts), rows (column=value ...: the lines of the tool
    whose counters are summed, e.g. repair=leaf), functions (the names
    whose inclusive instructions callgrind_annotate reports), timeout
    (the seconds of a plain run), search <name> [region=...] <options>,
    and aa <name>, the search <name> run once more as <name>~aa"""

    def __init__(self, path, subst):
        self.path = path
        self.name = os.path.splitext(os.path.basename(path))[0]
        self.tool, self.parser, self.instance = '', '', []
        self.region, self.rows, self.functions = 'measured', {}, []
        # the instances: their names and the options that pick them
        self.timeout, self.searches, self.ids = 3600.0, [], [('', [])]
        with open(path) as f:
            for n, line in enumerate(f, 1):
                line = line.split('#', 1)[0].strip()
                if not line:
                    continue
                for k, v in subst.items():
                    line = line.replace('{%s}' % k, v)
                key, _, rest = line.partition(' ')
                words = shlex.split(rest)
                self.line(key, words, '%s:%d' % (path, n))
        if not self.tool or not self.searches:
            raise SystemExit('counts: %s names no tool or no search' % path)
        self.parser = self.parser or PARSER.get(self.tool, 'astarbench')

    def line(self, key, w, where):
        if key == 'tool':
            self.tool = w[0]
        elif key == 'parser':
            self.parser = w[0]
        elif key == 'instance':
            self.instance += w
        elif key == 'region':
            self.region = w[0]
        elif key == 'rows':
            self.rows.update(x.split('=', 1) for x in w)
        elif key == 'functions':
            self.functions += w
        elif key == 'ids':
            self.ids = [(str(k), ['--ids', str(k)])
                        for k in campaign.ids(w[0])]
        elif key == 'files':
            fs = sorted(f for p in w for f in glob.glob(p))
            if not fs:
                raise SystemExit('counts: %s: no file of %s' % (where, w))
            if self.ids == [('', [])]:
                self.ids = []
            self.ids += [(os.path.basename(f), ['--file', f]) for f in fs]
        elif key == 'timeout':
            self.timeout = float(w[0])
        elif key == 'search':
            region = None
            if len(w) > 1 and w[1].startswith('region='):
                region = w.pop(1).split('=', 1)[1]
            self.searches.append(Search(w[0], w[1:], region))
        elif key == 'aa':
            base = next((s for s in self.searches if s.name == w[0]), None)
            if base is None:
                raise SystemExit('counts: %s: no search %s before' %
                                 (where, w[0]))
            self.searches.append(Search(w[0] + '~aa', base.args,
                                        base.region, w[0]))
        else:
            raise SystemExit('counts: %s: unknown key %s' % (where, key))


# -------------------------------------------------------------------------
# the build and the machine

def out_of(argv, cwd=None):
    try:
        return subprocess.run(argv, capture_output=True, text=True,
                              cwd=cwd).stdout.strip()
    except OSError:
        return ''


def git_commit(path):
    c = out_of(['git', '-C', path, 'rev-parse', 'HEAD'])
    if c and out_of(['git', '-C', path, 'status', '--porcelain', '-uno']):
        c += '-dirty'
    return c


def cmake_cache(build):
    d = {}
    try:
        with open(os.path.join(build, 'CMakeCache.txt')) as f:
            for line in f:
                m = re.match(r'([A-Za-z_0-9]+):[A-Z]+=(.*)$', line.strip())
                if m:
                    d[m.group(1)] = m.group(2)
    except OSError:
        pass
    return d


def bracketed(path):
    try:
        with open(path) as f:
            m = re.search(r'\[(\w+)\]', f.read())
            return m.group(1) if m else ''
    except OSError:
        return ''


def highway_of(build, tool):
    """1 if the tool of the build was compiled with ADS_WITH_HIGHWAY (the
    flags of its target in CMake), 0 if without it, empty if the build is
    not one of CMake"""
    path = os.path.join(build, 'tools', 'CMakeFiles', tool + '.dir',
                        'flags.make')
    try:
        with open(path) as f:
            return '1' if '-DADS_WITH_HIGHWAY' in f.read() else '0'
    except OSError:
        return ''


def build_meta(args):
    """the columns of the build and of the machine shared by every run"""
    c = cmake_cache(args.build)
    typ = c.get('CMAKE_BUILD_TYPE', '')
    cxx = args.compiler or c.get('CMAKE_CXX_COMPILER', '')
    flags = args.flags or ' '.join(x for x in (
        c.get('CMAKE_CXX_FLAGS', ''),
        c.get('CMAKE_CXX_FLAGS_' + typ.upper(), '')) if x)
    ads = ''
    if args.ads:
        ads = git_commit(args.ads)
    elif os.path.isdir(os.path.join(args.build, '_deps', 'ads-src')):
        ads = git_commit(os.path.join(args.build, '_deps', 'ads-src'))
    else:
        ads = c.get('PBEFS_ADS_COMMIT', '')
    version = out_of([cxx, '--version']).splitlines() if cxx else []
    return {'host': socket.gethostname(),
            'build': os.path.realpath(args.build), 'build_type': typ,
            'commit': git_commit(SRC), 'ads_commit': ads,
            'compiler': cxx + (' (%s)' % version[0] if version else ''),
            'flags': flags,
            'thp': bracketed('/sys/kernel/mm/transparent_hugepage/enabled'),
            'thp_defrag':
                bracketed('/sys/kernel/mm/transparent_hugepage/defrag'),
            'valgrind': out_of(['valgrind', '--version'])}


# -------------------------------------------------------------------------
# the outputs

def tool_rows(text, rows):
    """the lines of the tool after the header it prints, those whose
    columns hold the values of rows"""
    header, out = None, []
    for line in text.splitlines():
        if line.startswith('domain,instance,'):
            header = line.split(',')
            continue
        if header:
            f = next(csv.reader([line]), [])
            if len(f) == len(header):
                d = dict(zip(header, f))
                if all(d.get(k) == v for k, v in rows.items()):
                    out.append(d)
    return out


def number(x):
    try:
        return float(x)
    except ValueError:
        return None


def fmt(v):
    return '%d' % v if v == int(v) else '%.9g' % v


def sum_counters(lines, text):
    """the counters of COUNTERS summed over the lines, and those that the
    tools print on stderr (above_optimum and at_optimum); the counters of
    BranchAndBoundBench in its columns of AStarBench are left as they are,
    i.e., expanded holds the nodes evaluated"""
    out: dict[str, object] = {'lines': str(len(lines))}
    for c in COUNTERS[1:]:
        raw = [r[c] for r in lines if r.get(c, '') != '']
        vs = [v for v in (number(x) for x in raw) if v is not None]
        # a column is summed only if every line holds a number in it
        if vs and len(vs) == len(raw):
            out[c] = fmt(sum(vs))
    a = b = 0
    seen = False
    for m in re.finditer(r'^optimum,[^,\n]*,(\d+),(\d+)$', text, re.M):
        a, b, seen = a + int(m.group(1)), b + int(m.group(2)), True
    if seen:
        out['above_optimum'], out['at_optimum'] = str(a), str(b)
    return out


def prefetch_of(text):
    m = re.findall(r'^prefetch,[^\n]*,([01])$', text, re.M)
    return m[-1] if m else ''


def vg_events(path):
    """the events of a file of callgrind or of cachegrind, by name"""
    names, tot = [], None
    try:
        with open(path) as f:
            for line in f:
                if line.startswith('events:'):
                    names = line.split()[1:]
                elif line.startswith(('totals:', 'summary:')):
                    v = [int(x) for x in line.split()[1:]]
                    if tot is None or line.startswith('totals:'):
                        tot = v
    except OSError:
        return {}
    return dict(zip(names, (str(x) for x in tot))) if tot else {}


def inclusive(path, patterns):
    """the inclusive instructions of the functions whose names hold each
    of the patterns, the largest of them, as name=Ir;..."""
    if not patterns:
        return ''
    text = out_of(['callgrind_annotate', '--inclusive=yes', '--show=Ir',
                   '--threshold=100', path])
    best = collections.OrderedDict((p, 0) for p in patterns)
    for line in text.splitlines():
        m = re.match(r'\s*([\d,]+)\s+\(\s*[\d.]+%\)\s+(.*)$', line)
        if not m:
            continue
        ir = int(m.group(1).replace(',', ''))
        for p in patterns:
            if p in m.group(2) and ir > best[p]:
                best[p] = ir
    return ';'.join('%s=%d' % kv for kv in best.items())


# -------------------------------------------------------------------------
# the runs

def log(args, msg):
    line = '%s %s' % (datetime.datetime.now().strftime('%H:%M:%S'), msg)
    print(line, flush=True)
    with open(os.path.join(args.out, 'counts.log'), 'a') as f:
        f.write(line + '\n')


def threads_of(argv):
    for i, a in enumerate(argv[:-1]):
        if a == '--threads':
            return int(argv[i + 1])
    return 1


def make(args, meta, b, k, s, mode, rep, done):
    """makes the search s of b on its instance of id k (none if empty) in
    mode, its rep-th time, and returns its row, or None if it is already
    in done"""
    binary = os.path.join(args.build, 'tools', b.tool)
    k, pick = k
    argv = [binary, '--header'] + b.instance + pick + s.args
    if b.tool == 'AStarBench':
        argv += ['--prefetchstats', '1']
    p = threads_of(argv)
    region = s.region or b.region
    env = {}
    tun = os.environ.get('GLIBC_TUNABLES', '')
    if args.hugetlb:
        tun = ':'.join(x for x in (tun, 'glibc.malloc.hugetlb=1') if x)
    if tun:
        env['GLIBC_TUNABLES'] = tun
    vg_dir = os.path.join(args.out, 'valgrind')
    r = campaign.Run(b.name, mode, s.name, k or '-', p, None, b.parser,
                     b.timeout, kind=mode, rep=rep, env=env)
    if r.id() in done:
        return None
    out = os.path.join(vg_dir, hashlib.sha1(r.id().encode()).hexdigest()[:16]
                       + '.' + mode)
    if mode == 'plain':
        region = ''
        r.argv = argv
    else:
        os.makedirs(vg_dir, exist_ok=True)
        vg = ['valgrind', '-q', '--tool=' + mode,
              '--%s-out-file=%s' % (mode, out), '--cache-sim=yes',
              '--branch-sim=yes']
        if mode == 'callgrind' and region == 'measured' and p == 1:
            vg += ['--collect-atstart=no', '--toggle-collect=' + TOGGLE]
        else:
            region = 'all'
        r.argv = vg + argv
        r.timeout = b.timeout * args.valgrind_factor
    if not args.aslr:
        # the same addresses in every run, on which the simulated caches
        # and branch predictors depend
        r.argv = ['setarch', '-R'] + r.argv
    r.cpus, r.mem = None, '' if args.node < 0 else str(args.node)
    row, _ = campaign.execute(args, r, os.path.join(args.out, 'raw'), False)
    raw = os.path.join(args.out, 'raw', hashlib.sha1(
        r.id().encode()).hexdigest()[:16] + '.log')
    with open(raw, errors='replace') as f:
        text = f.read()
    res: dict[str, object] = dict.fromkeys(HEADER, '')
    res.update(meta)
    res.update({'id': r.id(), 'battery': b.name, 'inst': k or '-',
                'search': s.name,
                'aa_of': s.aa_of, 'mode': mode, 'region': region,
                'rep': rep,
                'date': datetime.datetime.now().isoformat(timespec='seconds'),
                'glibc_tunables': tun, 'prefetch': prefetch_of(text),
                'highway': highway_of(args.build, b.tool),
                'threads': p, 'argv': shlex.join(r.argv)})
    for k in PROC:
        res[k] = row.get(k, '')
    res.update(sum_counters(tool_rows(text, b.rows), text))
    if mode != 'plain':
        res.update(vg_events(out))
        if mode == 'callgrind':
            res['functions'] = inclusive(out, b.functions)
    return res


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


def cmd_run(args):
    os.makedirs(args.out, exist_ok=True)
    args.work = args.out
    args.mem_kb = int(args.mem_gb * 1048576)
    subst = {'src': SRC, 'data': os.path.join(SRC, 'data'),
             'work': os.path.realpath(args.work_dir or args.out)}
    batteries = [Battery(p, subst) for p in args.batteries]
    meta = build_meta(args)
    csvp = os.path.join(args.out, 'counts.csv')
    done = done_ids(csvp)
    modes = args.modes.split(',')
    runs = [(b, k, s, mode, rep) for b in batteries for k in b.ids
            for s in b.searches for mode in modes
            for rep in range(1, args.reps + 1)]
    for b, k, s, mode, rep in runs:
        if os.path.exists(campaign.MARKER) and not args.no_marker:
            log(args, 'marker %s found: stopping' % campaign.MARKER)
            return 3
        row = make(args, meta, b, k, s, mode, rep, done)
        if row is None:
            continue
        append(csvp, row)
        log(args, '%s %s %s %s %d: %s, Ir %s, expanded %s' % (
            b.name, k[0] or '-', s.name, mode, rep, row['status'],
            row['Ir'] or '-', row['expanded'] or '-'))
    return report(csvp)


# -------------------------------------------------------------------------
# the report of the A/A rows

def report(path):
    """prints the counts of every A/A row and repetition that differ from
    those of the run they repeat; returns 1 if one of a search of one
    worker does, or if a run did not end solved"""
    with open(path) as f:
        rows = list(csv.DictReader(f))
    by = {(r['battery'], r['inst'], r['search'], r['mode'], r['rep']): r
          for r in rows}
    bad, pairs, spread = 0, 0, []
    for r in rows:
        if r['status'] not in ('solved', 'unsolvable'):
            print('%s/%s %s %s %s: status %s' % (
                r['battery'], r['inst'], r['search'], r['mode'], r['rep'],
                r['status']))
            bad += 1
        if r['aa_of']:
            base = by.get((r['battery'], r['inst'], r['aa_of'], r['mode'],
                           r['rep']))
        elif r['rep'] != '1':
            base = by.get((r['battery'], r['inst'], r['search'], r['mode'],
                           '1'))
        else:
            continue
        if base is None:
            continue
        pairs += 1
        diff = [c for c in HEADER if c not in NOISY and r[c] != base[c]]
        exact = [c for c in diff if c not in MISSES]
        if r['maxrss_kb'] and base['maxrss_kb']:
            spread.append(abs(int(r['maxrss_kb']) - int(base['maxrss_kb'])) /
                          max(1, int(base['maxrss_kb'])))
        what = '%s/%s %s against %s, %s, rep %s' % (
            r['battery'], r['inst'], r['search'], base['search'], r['mode'],
            r['rep'])
        if not diff:
            print('A/A %s: 0 differences' % what)
            continue
        one = r['threads'] == '1'
        print('A/A %s: %d differ%s' % (
            what, len(diff), ' (parallel)' if not one else
            '' if exact else ' (simulated misses only)'))
        for c in diff:
            print('    %-14s %s -> %s' % (c, base[c], r[c]))
        if one and exact:
            bad += 1
    for h, what in (('0', 'WITHOUT Highway: its prefetches do nothing'),
                    ('', 'of unknown Highway (not a build of CMake)')):
        tools = sorted({r['battery'] for r in rows if r['highway'] == h})
        if tools:
            print('build %s, in %s' % (what, ', '.join(tools)))
    for r in rows:
        if r['prefetch'] and r['highway'] and r['prefetch'] != r['highway']:
            print('%s/%s %s: prefetch %s but highway %s' % (
                r['battery'], r['inst'], r['search'], r['prefetch'],
                r['highway']))
            bad += 1
    print('A/A: %d pairs, %d of one worker with differences or runs not '
          'solved%s' % (pairs, bad, '' if not spread else
                        '; peak RSS spread up to %.1f%%' %
                        (100 * max(spread))))
    for r in rows:
        if r['functions']:
            print('inclusive Ir %s/%s %s: Ir %s in %s; %s' % (
                r['battery'], r['inst'], r['search'], r['Ir'], r['region'],
                r['functions']))
    return 1 if bad else 0


def main():
    a = argparse.ArgumentParser(description='the counts of PBeFS: see the '
                                'head of the file')
    sub = a.add_subparsers(dest='what', required=True)
    r = sub.add_parser('run')
    r.add_argument('batteries', nargs='+')
    r.add_argument('--build', required=True, help='build directory')
    r.add_argument('--out', required=True, help='directory of the results')
    r.add_argument('--work-dir', default='',
                   help='the {work} of the batteries (the fetched data)')
    r.add_argument('--modes', default='plain,callgrind')
    r.add_argument('--reps', type=int, default=1)
    r.add_argument('--node', type=int, default=-1,
                   help='NUMA node of the runs (numactl -N -m), -1 none')
    r.add_argument('--mem-gb', type=float, default=60.0,
                   help='ulimit -v of a run')
    r.add_argument('--valgrind-factor', type=float, default=200.0,
                   help='the timeout under valgrind over that of the battery')
    r.add_argument('--aslr', action='store_true',
                   help='keep the randomization of the addresses, which '
                   'setarch -R otherwise turns off')
    r.add_argument('--hugetlb', action='store_true',
                   help='GLIBC_TUNABLES=glibc.malloc.hugetlb=1')
    r.add_argument('--ads', default='', help='ADS checkout of the build')
    r.add_argument('--compiler', default='', help='if not in CMakeCache')
    r.add_argument('--flags', default='', help='if not in CMakeCache')
    r.add_argument('--no-marker', action='store_true',
                   help='do not stop on ~/TIMED-RUN-IN-PROGRESS')
    p = sub.add_parser('report')
    p.add_argument('out')
    args = a.parse_args()
    if args.what == 'run':
        args.build = os.path.realpath(args.build)
        args.out = os.path.realpath(args.out)
        args.batteries = [os.path.realpath(b) for b in args.batteries]
        return cmd_run(args)
    return report(os.path.join(args.out, 'counts.csv'))


if __name__ == '__main__':
    sys.exit(main())
