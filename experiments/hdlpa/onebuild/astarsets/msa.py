#!/usr/bin/env python3
# msa.py <runs dir> <outdir>: alignment.csv, one row per run of HDA* p = 8
# on the alignments of JiFu17 (interleaved driver and real threads), and the
# summary per instance
import csv, os, sys
R, OUT = sys.argv[1:3]
log = {}
for l in open(os.path.join(R, 'runs.log')):
    f = l.strip().split(',')
    if len(f) == 8 and f[0].startswith('msa-'):
        log[f[0]] = f
JF = ['BB12021', 'BB12022', 'BB12036', 'BBS11010', 'BBS11026', 'BBS11035',
      'BBS11037', 'BBS12016', 'BBS12023', 'BBS12032']
rows = []
for name, f in sorted(log.items()):
    kind, inst = name.split('-')[1].replace('int44', 'int'), name.split('-')[2]
    rep = name.split('-')[3] if kind == 'thr' else ''
    lines = [l for l in open(os.path.join(R, name + '.out')).read().splitlines()
             if l and not l.startswith(('file,', 'domain,'))]
    d = {'status': 'rc %s' % f[1]}
    if f[1] == '0' and lines:
        c = lines[-1].split(',')
        if kind == 'int':
            d = dict(status='solved' if c[5] == '1' else 'unsolved', cost=c[6],
                     expanded=c[7], reexpanded=c[8], generated=c[9],
                     sent=c[11], messages=c[12], stored=c[13],
                     expanded_by=c[14])
        else:
            d = dict(status=c[9], cost=c[10], expanded=c[11],
                     reexpanded=c[12], generated=c[13], sent=c[15],
                     messages=c[16], stored=c[17], expanded_by='')
    err = open(os.path.join(R, name + '.err')).read().strip().splitlines()
    rows.append([kind, inst, rep, d.get('status'), d.get('cost', ''),
                 d.get('expanded', ''), d.get('reexpanded', ''),
                 d.get('generated', ''), d.get('sent', ''),
                 d.get('messages', ''), d.get('stored', ''),
                 d.get('expanded_by', ''), err[-1] if err else ''] + f[1:])
with open(os.path.join(OUT, 'alignment.csv'), 'w', newline='') as fo:
    w = csv.writer(fo)
    w.writerow(['schedule', 'instance', 'repeat', 'status', 'cost',
                'expanded', 'reexpanded', 'generated', 'sent', 'messages',
                'stored', 'expanded_by_worker', 'stderr_last', 'rc',
                'start_utc', 'end_utc', 'load1_before', 'idle1_before',
                'load1_after', 'idle1_after'])
    w.writerows(rows)
tot_i = 0; tot_t = []; solved = []
for i in JF:
    ri = sorted([r for r in rows if r[0] == 'int' and r[1] == i], key=lambda r: r[3] != 'solved')
    rt = [r for r in rows if r[0] == 'thr' and r[1] == i and r[3] == 'solved']
    if ri and ri[0][3] == 'solved':
        e = [int(r[5]) for r in rt]
        print('%-9s cost %s interleaved %s; threads n=%d mean %.0f range %s-%s (%.1f%%..%+.1f%%)' % (
            i, ri[0][4], ri[0][5], len(e), sum(e) / len(e) if e else 0,
            min(e) if e else '', max(e) if e else '',
            100 * (min(e) / int(ri[0][5]) - 1) if e else 0,
            100 * (max(e) / int(ri[0][5]) - 1) if e else 0))
        solved.append(i); tot_i += int(ri[0][5])
    else:
        print('%-9s %s' % (i, ri[0][3] + ' ' + ri[0][12] if ri else 'not run'))
print('solved interleaved:', len(solved), 'sum of the expansions', tot_i)
