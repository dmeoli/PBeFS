#!/usr/bin/env python3
"""side4.csv from the runs/ of ~/pbefs-side4 (campaign side4: the four
builds interleaved on each point), in the columns of hold.csv, plus ratio_astar (expanded / A*; a lower
bound where status is node_limit) and seconds (as printed):
parse4.py <runs dir> <out csv>"""
import csv, os, re, sys
R, out = sys.argv[1], sys.argv[2]
cols = ["campaign", "version", "build", "instance", "workers", "cores", "rep",
        "rc", "status", "cost", "expanded", "ratio_astar", "stored", "seconds",
        "maxrss_kb", "cap",
        "load1_before", "idle1_before", "load1_after", "idle1_after"]
build = {"nohold": "ab343b6", "yields": "5b25732+hold-off.patch",
         "hold": "5b25732", "noyields": "5b25732+yields-off.patch"}
rows = []
for l in open(os.path.join(R, "runs.log")):
    p = l.strip().split(",")
    m = re.match(r"t-(nohold|yields|hold|noyields)-(k42|k79|w24)"
                 r"-p(\d)-c(\d)-r(\d)$", p[0])
    a = re.match(r"astar-(nohold|yields|noyields)-(k42|k79|w24)$", p[0])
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
    st = cost = ex = sto = sec = ""
    if o:
        f = o[-1].split(",")
        if f[0] == "tiles15":
            st, cost, ex, sto, sec = f[9], f[10], f[11], f[17], f[20]
        else:
            st, cost, ex, sec = f[8], f[9], f[10], f[13]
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
    rows.append(dict(campaign="side4", version=ver, build=build[v],
                     instance=inst, workers=w, cores=c, rep=r, rc=rc,
                     status=st or "none", cost=cost, expanded=ex,
                     stored=sto, seconds=sec, maxrss_kb=rss, cap=cap,
                     load1_before=p[4], idle1_before=p[5], load1_after=p[6],
                     idle1_after=p[7]))
# ratio of the expansions to those of A*, from the raw counts; the A* of
# the three builds that ran it must agree (that of the fourth, 5b25732,
# is in hold.csv and expands the same states)
A = {}
for d in rows:
    if d["version"] == "astar":
        assert A.setdefault(d["instance"], int(d["expanded"])) == \
            int(d["expanded"]), d
for d in rows:
    if d["expanded"] and d["version"] != "astar":
        d["ratio_astar"] = repr(int(d["expanded"]) / A[d["instance"]])
rows.sort(key=lambda d: (d["instance"], d["version"], d["build"],
                         int(d["workers"]), d["cores"], int(d["rep"])))
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    w.writerows(rows)
print(len(rows))
