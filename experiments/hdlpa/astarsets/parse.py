#!/usr/bin/env python3
# parse the .out files of a queue directory: one line per run
# name, status/cost, expanded, generated (AStarBench/PDBBench CSV, search rdb, hog2/hda sota- lines)
import sys, os, re, csv, io
def parse(path):
    txt = open(path, errors='replace').read()
    rc = re.findall(r'^rc=(\d+)', txt, re.M)
    rc = rc[-1] if rc else '?'
    r = {'rc': rc}
    lines = [l for l in txt.splitlines() if l and not l.startswith('#') and not l.startswith('rc=')]
    hdr = None
    for l in lines:
        if l.startswith('domain,') or l.startswith('instance,') or l.startswith('heur,'):
            hdr = l.split(',')
    m = re.search(r'"total nodes expanded"\s+"(\d+)"', txt)
    if m:
        r['expanded'] = int(m.group(1))
        r['generated'] = int(re.search(r'"total nodes generated"\s+"(\d+)"', txt).group(1))
        c = re.search(r'"final sol cost"\s+"([\d.]+)"', txt)
        r['cost'] = c.group(1) if c else ''
        return r
    if re.search(r'^sota-', txt, re.M):
        for k in ('expanded', 'generated', 'cost', 'status'):
            m = re.search(r'sota-%s: (\S+)' % k, txt)
            if m: r[k] = m.group(1)
        return r
    data = [l for l in lines if ',' in l and not l.startswith(('domain,', 'instance,', 'heur,'))]
    if data:
        row = next(csv.reader([data[-1]]))
        if hdr is None:
            hdr = 'domain,instance,algo,runtime,dist,threads,batch,flush,open,status,cost,expanded,reexpanded,generated,duplicates,sent,messages,stored,LB,CO'.split(',')
        r.update({k: v for k, v in zip(hdr, row)})
        r['nrows'] = len(data)
    return r
if __name__ == '__main__':
    d = sys.argv[1]
    for f in sorted(os.listdir(d)):
        if f.endswith('.out'):
            r = parse(os.path.join(d, f))
            print(f[:-4], r.get('rc'), r.get('status', ''), r.get('cost', ''), r.get('expanded', ''), r.get('generated', ''))
