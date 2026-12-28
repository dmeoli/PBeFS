#!/usr/bin/env python3
"""collect.py <runs> <milp-inc.csv> <out.csv>

Writes the rows of the runs inc1-*.out (one per tree per step, the columns
of milp-inc.csv plus the load average before the run, from runs.log), checks
that the two runs give the same counts for the kept tree on 1 worker (tree
8) and that the serial trees 4 and 5 equal those of milp-inc.csv, then
prints per class the ratios of the paper: nodes of the re-solves (steps 1-2)
summed over the 100 instances, kept tree over search from the root (for the
trees of milp-inc.csv, the mean of the ratios of its 5 runs), the restarts,
and the ratio of tree 8 on the re-solves with and without a restart."""
import csv, glob, os, re, sys
from collections import defaultdict
runs, old, out = sys.argv[1:4]
row = re.compile(r"\s*tree #(\d+) (kept|scratch) (scheme|own): nodes (\d+)"
                 r" leaves (\d+) seeds (\d+) excluded (\d+)( restarted)?")
step = re.compile(r"^step (\d+):(?: (\S+))?")
load = {l.split(",")[0]: l.split(",")[4].strip()
        for l in open(os.path.join(runs, "runs.log")) if l.count(",") == 4}
rows = []
for f in sorted(glob.glob(os.path.join(runs, "inc1-*.out"))):
    name = os.path.basename(f)[:-4]
    m = re.match(r"inc1-(.+)-r(\d+)$", name)
    cls, rep = m.group(1), int(m.group(2))
    inst = s = None
    for line in open(f, errors="replace"):
        g = step.match(line)
        if g:
            s = int(g.group(1))
            inst = g.group(2) if s == 0 else inst
            continue
        g = row.match(line)
        if g:
            t, mode, eng, nodes, lv, sd, ex, rs = g.groups()
            rows.append(dict(cls=cls, rep=rep, instance=inst, step=s,
                             tree=int(t), mode=mode, engine=eng,
                             nodes=int(nodes), leaves=int(lv), seeds=int(sd),
                             excluded=int(ex), restarted="y" if rs else "n",
                             load1_before=load[name]))
with open(out, "w", newline="") as fo:
    w = csv.DictWriter(fo, list(rows[0])); w.writeheader(); w.writerows(rows)

key = lambda r: (r["cls"], r["instance"], int(r["step"]), int(r["tree"]))
new = defaultdict(dict)
for r in rows:
    new[r["rep"]][key(r)] = (r["nodes"], r["restarted"])
OLD = list(csv.DictReader(open(old)))
oldv = defaultdict(set)
for r in OLD:
    oldv[key(r)].add(int(r["nodes"]))
a, b = new[1], new[2]
print("tree 8, runs 1 and 2 equal:",
      sum(a[k] == b[k] for k in a if k[3] == 8), "of",
      sum(1 for k in a if k[3] == 8))
for t in (4, 5):
    ks = [k for k in a if k[3] == t]
    print(f"tree {t}, equal to milp-inc.csv:",
          sum(oldv[k] == {a[k][0]} for k in ks), "of", len(ks))

def sums(src, rep):
    S = defaultdict(lambda: defaultdict(int))
    for r in src:
        if int(r["rep"]) == rep and int(r["step"]) > 0:
            S[r["cls"]][int(r["tree"])] += int(r["nodes"])
    return S
print("class,8/5,8/7,4/5,6/7,restarts 8,restarts 6,"
      "8/5 restarted,8/5 not restarted")
for c in ["knapPI_1_50_1000", "knapPI_1_100_1000", "knapPI_1_200_1000",
          "knapPI_1_500_1000", "knapPI_6_100_1000"]:
    o = [sums(OLD, rp)[c] for rp in range(1, 6)]
    n = sums(rows, 1)[c]
    m7 = sum(x[7] for x in o) / 5
    r45 = sum(x[4] / x[5] for x in o) / 5
    r67 = sum(x[6] / x[7] for x in o) / 5
    rs8 = sum(1 for k, v in a.items() if k[0] == c and k[3] == 8
              and k[2] > 0 and v[1] == "y")
    rs6 = sum(1 for r in OLD if r["cls"] == c and r["tree"] == "6"
              and int(r["step"]) > 0 and r["restarted"] == "y")
    sp = defaultdict(lambda: [0, 0])
    for k, v in a.items():
        if k[0] == c and k[3] == 8 and k[2] > 0:
            sp[v[1]][0] += v[0]; sp[v[1]][1] += a[k[:3] + (5,)][0]
    print(f"{c},{n[8] / n[5]:.2f},{n[8] / m7:.2f},{r45:.2f},{r67:.2f},"
          f"{rs8}/200,{rs6}/1000,{sp['y'][0]}/{sp['y'][1]},"
          f"{sp['n'][0]}/{sp['n'][1]}")
