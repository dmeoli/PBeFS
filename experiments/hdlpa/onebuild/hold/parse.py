#!/usr/bin/env python3
"""hold.csv from $HOLD/runs plus the rows of
the memory family (old hold.csv), with one column format."""
import csv, os, re, sys
R = sys.argv[1]; old = sys.argv[2]; out = sys.argv[3]
cols = ["campaign", "version", "build", "instance", "workers", "cores", "rep",
        "rc", "status", "cost", "expanded", "stored", "maxrss_kb", "cap",
        "load1_before", "idle1_before", "load1_after", "idle1_after"]
rows = []
with open(old) as f:
    for d in csv.DictReader(f):
        v = d["version"]
        rows.append(dict(campaign="memory", version="astar" if v == "astar"
                         else "hold", build="5b25732",
                         instance=d["instance"], workers=d["workers"],
                         cores=d["cores"], rep=d["rep"], rc=d["rc"],
                         status=d["status"], cost=d["cost"],
                         expanded=d["expanded"], stored="",
                         maxrss_kb=d["maxrss_kb"], cap="",
                         load1_before=d["load1_before"],
                         idle1_before=d["idle1_before"],
                         load1_after=d["load1_after"],
                         idle1_after=d["idle1_after"]))
log = {}
for l in open(os.path.join(R, "runs.log")):
    p = l.strip().split(",")
    log[p[0]] = p
for name, p in log.items():
    m = re.match(r"(hold|nohold)-(k42|k79|w24)-p(\d)-c(\d)-r(\d)$", name)
    a = re.match(r"astar-nohold-(k42|k79|w24)$", name)
    if not (m or a):
        continue
    o = open(os.path.join(R, name + ".out")).read().splitlines()
    o = [x for x in o if re.match(r"^(tiles15|\d+),", x)]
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
    else:
        v, inst, w, c, r = "astar", a.group(1), "1", "-", "1"
    rows.append(dict(campaign="hold", version=v if v != "astar" else "astar",
                     build="5b25732" if v == "hold" else "ab343b6",
                     instance=inst, workers=w, cores=c, rep=r, rc=rc,
                     status=st or "none", cost=cost, expanded=ex, stored=sto,
                     maxrss_kb=rss, cap=cap, load1_before=p[4],
                     idle1_before=p[5], load1_after=p[6], idle1_after=p[7]))
key = lambda d: (d["campaign"] != "memory", d["instance"], d["version"],
                 int(d["workers"]), d["cores"], int(d["rep"]))
rows.sort(key=key)
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    w.writerows(rows)
print(len(rows))
