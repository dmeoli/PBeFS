#!/usr/bin/env python3
# the values of the TODOs of HDLPA filled by these runs: the column
# "iteration 16" of tab:cpdb (nodes generated in the iteration of bound 16,
# summed over the instances 2 to 10), the rows 7 and 8 of tab:rubik and the
# row ta005 of tab:taillard
import csv, glob, os
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs"))
for n in ("min2", "min4", "min8", "twin8"):
    f = "i6-%s-b16.csv" % n
    rows = [r for r in csv.DictReader(open(f))] if os.path.exists(f) else []
    it = {b: sum(int(r["generated"]) for r in rows if r["bound"] == str(b)
                 and (b != 16 or r["instance"] != "1")) for b in (14, 15, 16)}
    inst = sorted({r["instance"] for r in rows if r["bound"] == "16"}, key=int)
    print(n, "iter14", it[14], "iter15", it[15], "iter16(2-10)", it[16],
          "instances at 16:", ",".join(inst), "done" if os.path.exists(f[:-4] + ".done") else "running")
for r in csv.DictReader(open("s8-mod3-78.csv")):
    print("rubik", r["instance"], r["status"], r["cost"], r["generated"])
for f in ("ta5-lb2f-dfs.csv",):
    print(f, open(f).read().strip())
