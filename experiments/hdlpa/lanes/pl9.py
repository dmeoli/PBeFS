#!/usr/bin/env python3
# the Pisinger knapsacks of runs/pl9-*: one line per instance and algorithm
import glob, os, re, collections
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs"))
C = ("domain,instance,algo,runtime,dist,threads,batch,flush,open,status,cost,"
     "expanded,reexpanded,generated,duplicates,sent,messages,stored,LB,CO,"
     "seconds,recomputed").split(",")
res = {}
for f in sorted(glob.glob("pi*-*.csv") + glob.glob("pl9-*.csv")):
    if f == "pl9-all.csv" or f == "pisinger-all.csv":
        continue
    m = re.match(r"(?:pl9|pi10|pi)-(\d)-(\d+)-(\d+)-(seq|st16)(?:-i(\d+))?\.csv", f)
    cls, n, r, a, single = m.groups()
    ids = []
    for line in open(f):
        x = dict(zip(C, line.strip().split(",")))
        if x.get("domain") != "knapsack":
            continue
        k = int(x["instance"].rsplit("/", 1)[1])
        ids.append(k)
        res[(cls, n, r, a, k)] = (x["status"], x["cost"], x["expanded"],
                                   x["seconds"])
    if not single and "bad_alloc" in open(f[:-4] + ".err").read():
        k = max(ids, default=0) + 1            # the instance it died on
        res[(cls, n, r, a, k)] = ("memory", "", "", "")
    if single:
        k = int(single)
        if (cls, n, r, a, k) not in res:
            err = open(f[:-4] + ".err").read()
            res[(cls, n, r, a, k)] = ("memory" if "bad_alloc" in err
                                      else "error", "", "", "")
with open("pisinger-all.csv", "w") as o:
    o.write("class,n,R,algo,id,status,cost,expanded,seconds\n")
    for key in sorted(res, key=lambda k: (k[0], int(k[1]), int(k[2]), k[3], k[4])):
        o.write(",".join(map(str, key + res[key])) + "\n")
agg = collections.Counter((k[0], k[1], k[2], k[3], v[0]) for k, v in res.items())
groups = sorted({k[:4] for k in res}, key=lambda g: (g[0], int(g[1]), int(g[2]), g[3]))
for g in groups:
    print(*g, {s: agg[g + (s,)] for s in ("solved", "node_limit", "memory", "error") if agg[g + (s,)]},
          )
