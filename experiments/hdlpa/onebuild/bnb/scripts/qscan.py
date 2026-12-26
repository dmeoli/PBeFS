#!/usr/bin/env python3
# qscan.py <runs dir>: one row per callgrind run of the scan under the lock
# (qs-*): total Ir, evaluations and scanned from the CSV of the tool, and the
# inclusive Ir / calls of pop_near(), pop() and Spun::Worker::evaluate(),
# plus the Ir / calls of pop_near() into the move costs and into the heap
# (cgfn.py and cgedge.py of this folder)
import csv, glob, os, re, subprocess, sys
D = sys.argv[1]
H = os.path.dirname(os.path.abspath(__file__))
def run(*a):
    return subprocess.run(["python3", *a], capture_output=True, text=True).stdout.split("\n")
rows = []
for f in sorted(glob.glob(f"{D}/cg/qs-*.out")):
    n = os.path.basename(f)[:-4]
    tot = ""
    for line in open(f):
        if line.startswith("totals:") or line.startswith("summary:"):
            tot = line.split()[1]
    r = dict(run=n, total_Ir=tot)
    out = f"{D}/{n}.out"
    t = [x for x in csv.DictReader(open(out))] if os.path.exists(out) else []
    t = [x for x in t if x.get("variant") == "lazy-local"]
    r["evals"] = t[0]["evaluations"] if t else ""
    r["scanned"] = t[0]["scanned"] if t else ""
    fn = run(f"{H}/cgfn.py", f, r"BBQueue<.*>::pop_near<", r"BBQueue<.*>::pop\(", r"Spun<.*>::Worker::evaluate\(")
    for key, line in zip(("pop_near", "pop", "evaluate"), fn):
        p = line.split()
        r[f"{key}_Ir"], r[f"{key}_calls"] = (p[1], p[2]) if len(p) >= 3 else ("", "")
    for key, pat in (("to_move", r"bb_distance|bb_meet"), ("to_heap", r"IndexedHeapPair|IndexedDaryHeap")):
        p = run(f"{H}/cgedge.py", f, "pop_near<", pat)[0].split()
        r[f"{key}_Ir"], r[f"{key}_calls"] = (p[0], p[1]) if len(p) == 2 else ("", "")
    rows.append(r)
with open(f"{D}/qscan-derived.csv", "w") as o:
    w = csv.DictWriter(o, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(len(rows), "callgrind runs")
