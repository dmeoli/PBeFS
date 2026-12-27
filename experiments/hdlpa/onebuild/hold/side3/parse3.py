#!/usr/bin/env python3
"""side3.csv from the runs/ of $HOLD (campaign side3: the three
builds interleaved on each point), in the columns of hold.csv:
parse3.py <runs dir> <out csv>"""
import csv, os, re, sys
R, out = sys.argv[1], sys.argv[2]
cols = ["campaign", "version", "build", "instance", "workers", "cores", "rep",
        "rc", "status", "cost", "expanded", "stored", "maxrss_kb", "cap",
        "load1_before", "idle1_before", "load1_after", "idle1_after"]
build = {"nohold": "ab343b6", "yields": "5b25732+hold-off.patch",
         "hold": "5b25732"}
rows = []
for l in open(os.path.join(R, "runs.log")):
    p = l.strip().split(",")
    m = re.match(r"t-(nohold|yields|hold)-(k42|k79|w24)-p(\d)-c(\d)-r(\d)$",
                 p[0])
    a = re.match(r"astar-(nohold|yields)-(k42|k79|w24)$", p[0])
    if not (m or a):
        continue
    name = p[0]
    o = [x for x in open(os.path.join(R, name + ".out")).read().splitlines()
         if re.match(r"^(tiles15|\d+),", x)]
    err = open(os.path.join(R, name + ".err"), errors="replace").read()
    rss = ""
    try:
        for x in open(os.path.join(R, name + ".rss")):
            if x.startswith("MAXRSS"):
                rss = x.split()[1]
    except FileNotFoundError:
        pass
    st = cost = ex = sto = ""
    if o:
        f = o[-1].split(",")
        if f[0] == "tiles15":
            st, cost, ex, sto = f[9], f[10], f[11], f[17]
        else:
            st, cost, ex = f[8], f[9], f[10]
    rc = p[1]
    cap = ""
    if "bad_alloc" in err:
        cap = "memory"
    elif not o and rc in ("124", "137"):
        cap = "time"
    elif st == "node_limit":
        cap = "nodes"
    elif not o:
        cap = "crash"
    if m:
        v, inst, w, c, r = m.groups()
        ver = v
    else:
        v, inst = a.groups()
        ver, w, c, r = "astar", "1", "-", "1"
    rows.append(dict(campaign="side3", version=ver, build=build[v],
                     instance=inst, workers=w, cores=c, rep=r, rc=rc,
                     status=st or "none", cost=cost, expanded=ex,
                     stored=sto, maxrss_kb=rss, cap=cap,
                     load1_before=p[4], idle1_before=p[5], load1_after=p[6],
                     idle1_after=p[7]))
rows.sort(key=lambda d: (d["instance"], d["version"], d["build"],
                         int(d["workers"]), d["cores"], int(d["rep"])))
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    w.writerows(rows)
print(len(rows))
