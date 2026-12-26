#!/usr/bin/env python3
# collect.py <runs/rubik>: cpdb.csv, cpdb-tables.csv, rubik.csv and
# diff-rubik.csv of the family rubik, in the folder above this script
import csv, glob, os, sys
R = sys.argv[1]
O = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
log = {}
for l in open(os.path.join(R, "runs.log")):
    p = l.strip().split(",")
    log[p[0]] = p
def lo(n): p = log.get(n, [""] * 8); return [p[1], p[4], p[5], p[6], p[7]]
LH = ["rc", "load1_before", "idle1_before", "load1_after", "idle1_after"]

# the tables
tab = {}
with open(os.path.join(O, "cpdb-tables.csv"), "w") as f:
    w = csv.writer(f)
    w.writerow(["run", "table", "group", "objects", "entries", "bytes",
                "mean", "max", "bytes_all", "h0_sum"] + LH)
    for fn in sorted(glob.glob(os.path.join(R, "t-*.out"))):
        n = os.path.basename(fn)[:-4]
        rows, b, s, h0 = [], 0, 0, {}
        for l in open(fn):
            p = l.strip().split(",")
            if p[0] == "table": rows.append(p[1:])
            elif p[0] == "bytes": b = int(p[1])
            elif p[0] == "h0_sum": s = int(p[1])
            elif p[0] == "h0": h0[int(p[1])] = int(p[2])
        for r in rows: w.writerow([n] + r + [b, s] + lo(n))
        tab[n] = dict(C=float(rows[0][5]), E=float(rows[-1][5]), bytes=b,
                      h0=s, h0i=h0, Es=[float(r[5]) for r in rows[1:]])

# the iterations
it = {}
with open(os.path.join(O, "cpdb.csv"), "w") as f:
    w = csv.writer(f); hd = None
    for fn in sorted(glob.glob(os.path.join(R, "i*-b16*.out"))):
        n = os.path.basename(fn)[:-4]
        enc = n.rsplit("-b16", 1)[0]
        for r in csv.DictReader(open(fn)):
            if hd is None:
                hd = ["run"] + list(r.keys()) + LH; w.writerow(hd)
            w.writerow([n] + list(r.values()) + lo(n))
            it.setdefault(enc, {})[(int(r["instance"]), int(r["bound"]))] = \
                (int(r["generated"]), r["status"], int(r["bytes"]))

# the searches
se = {}
with open(os.path.join(O, "rubik.csv"), "w") as f:
    w = csv.writer(f); hd = None
    for fn in sorted(glob.glob(os.path.join(R, "s8-*.out"))):
        n = os.path.basename(fn)[:-4]
        for r in csv.DictReader(open(fn)):
            if hd is None:
                hd = ["run"] + list(r.keys()) + LH; w.writerow(hd)
            w.writerow([n] + list(r.values()) + lo(n))
            se[int(r["instance"])] = r

def s_it(enc, b, ids=range(1, 11)):
    d = it.get(enc, {})
    v = [d.get((i, b)) for i in ids]
    return None if None in v else sum(x[0] for x in v)

D = []
def add(where, row, col, old, new, cause="", prec=None):
    # prec: the digits after the point of the printed value (the change is
    # that of the new value rounded as the paper rounds it)
    if new is None: D.append([where, row, col, old, "", "", "", "not rerun"]); return
    o = float(str(old).replace(",", ""))
    n = float(new) if prec is None else round(float(new), prec)
    rc = (n - o) / o if o else (0.0 if n == 0 else 1.0)
    D.append([where, row, col, old, new, "%.4g" % rc,
              int(abs(rc) > 0.01), cause])

enc = [("6 edges, 4 bits", "t-nibble6", "i6-nibble", 8.764, 7.668, 85, 507193257, 6707595999, 65378880, 79496623620),
       ("6 edges, mod 3", "t-mod36", "i6-mod3", 8.764, 7.668, 85, 507193257, 6707595999, 26151552, 79496623620),
       ("6 edges, by 2", "t-min2", "i6-min2", 8.320, 7.367, 82, 1225140321, 16160526273, 43333920, 190431352242),
       ("6 edges, by 4", "t-min4", "i6-min4", 7.881, 7.049, 80, 3178043874, 42211792545, 21666960, 496587235521),
       ("6 edges, by 8", "t-min8", "i6-min8", 7.443, 6.729, 77, 8418030144, 111711840156, 10833480, 1307126108583),
       ("6 edges, two by 8", "t-twin8", "i6-twin8", 7.443, 6.746, 77, 3760816170, 49837280235, 21666960, 585564526953),
       ("7 edges, mod 3", "t-mod37", "i7-mod3", 8.764, 8.508, 88, 149240010, 1979140998, 119822976, 23399978529),
       ("8 edges, mod 3", "t-mod38", "i8-mod3", 8.764, 9.301, 95, 39026895, 516524208, 1039506048, 6090853785)]
new16 = {}
for name, t, i, mc, me, h, i14, i15, by, i16 in enc:
    T = tab.get(t)
    add("tab:cpdb", name, "mean C", mc, None if not T else round(T["C"], 3))
    add("tab:cpdb", name, "mean E", me, None if not T else round(T["E"], 3))
    add("tab:cpdb", name, "sum h0", h, None if not T else T["h0"])
    add("tab:cpdb", name, "iteration 14", i14, s_it(i, 14))
    add("tab:cpdb", name, "iteration 15", i15, s_it(i, 15))
    add("fig:rubik", name, "bytes", by, None if not T else T["bytes"])
    new16[i] = s_it(i, 16, range(2, 11))
    add("fig:rubik", name, "iteration 16, instances 2-10", i16, new16[i])

def r(a, b): return None if a is None or b is None else a / b
nb = "i6-nibble"
tot = None
if all((k, b) in it.get(nb, {}) for k in range(2, 11) for b in (16,)):
    tot = sum(g for (k, b), (g, s, _) in it[nb].items() if k >= 2 and b <= 16)
add("text sec:fromscratch + tab:sota", "Korf tables, instances 2-10", "complete searches to 16, mean", "9.55e9", None if tot is None else "%.4g" % (tot / 9), prec=-7)
add("text sec:fromscratch", "Korf tables, instances 2-10", "iteration 16 alone, mean", "8.83e9", None if new16[nb] is None else "%.4g" % (new16[nb] / 9), prec=-7)
add("text cpdb", "8 edges mod 3", "iteration 16", 6090853785, new16["i8-mod3"])
add("text cpdb", "Korf tables", "iteration 16", 79496623620, new16[nb])
add("text cpdb", "Korf / 8 edges", "times fewer nodes", 13, None if None in (new16[nb], new16["i8-mod3"]) else "%.3g" % (new16[nb] / new16["i8-mod3"]), prec=0)
if "t-mod36" in tab and "t-nibble6" in tab:
    add("text cpdb", "residues / Korf", "percent of memory", 40, "%.3g" % (100 * tab["t-mod36"]["bytes"] / tab["t-nibble6"]["bytes"]), prec=0)
if "t-mod38" in tab:
    add("text cpdb", "8 edges mod 3", "GB", 1.04, "%.3g" % (tab["t-mod38"]["bytes"] / 1e9), prec=2)
rat = []
for e in ("i6-min2", "i6-min4"):
    for b in (15, 16):
        x = s_it(e, b) if b == 15 else new16[e]
        y = s_it(nb, b) if b == 15 else new16[nb]
        if x and y: rat.append(x / y)
add("text cpdb", "by 2 to by 4 over distances, it. 15-16", "least ratio", 2.4, "%.3g" % min(rat) if len(rat) == 4 else None, prec=1)
add("text cpdb", "by 2 to by 4 over distances, it. 15-16", "largest ratio", 6.3, "%.3g" % max(rat) if len(rat) == 4 else None, prec=1)
if "t-nibble6" in tab:
    gap = max(abs(tab["t-nibble6"]["C"] - 8.764), max(abs(x - 7.668) for x in tab["t-nibble6"]["Es"]))
    D.append(["text cpdb", "means against Korf (8.764, 7.668)", "within", "5e-4", "%.2g" % gap, "", int(gap > 5e-4), ""])

korf = {1: 16, 2: 17, 3: 17, 4: 17, 5: 18, 6: 18, 7: 18, 8: 18, 9: 18, 10: 18}
old = {1: (8, 9, 566471344), 2: (8, 9, 1122426186), 3: (8, 10, 8341432480), 4: (8, 10, 8890428136),
       5: (9, 9, 18284068581), 6: (9, 9, 25697625123), 7: (9, 10, 76498573048), 8: (9, 9, 97526514886),
       9: (9, 10, 33002965696), 10: (8, 10, 37061388352)}
shares, gs = {}, []
for k in range(1, 11):
    s = se.get(k)
    add("tab:rubik", str(k), "length (ours)", korf[k], None if not s else int(s["cost"]))
    add("tab:rubik", str(k), "h0, 6 edges", old[k][0], tab.get("t-nibble6", {}).get("h0i", {}).get(k))
    add("tab:rubik", str(k), "h0, 8 edges", old[k][1], tab.get("t-mod38", {}).get("h0i", {}).get(k))
    add("tab:rubik", str(k), "generated", old[k][2], None if not s else int(s["generated"]))
    if s and s["status"] == "solved": gs.append(int(s["generated"]))
    d = it.get("i8-mod3", {})
    if s:
        L = int(s["cost"]); g = int(s["generated"])
        below = [d.get((k, b)) for b in range(old[k][1], L)]
        if None in below[:-1] or not below:
            continue
        if below[-1] is not None:
            shares[k] = (g - sum(x[0] for x in below)) / g
        elif L - 1 == 17 and (k, 16) in d and (k, 15) in d:  # extrapolated
            g16, g15 = d[(k, 16)][0], d[(k, 15)][0]
            e17 = g16 * g16 / g15
            shares[k] = (g - sum(x[0] for x in below[:-1]) - e17) / g
if len(gs) == 10:
    m = sum(gs) / 10
    add("text cpdb", "tab:rubik", "mean generated, billions", 30.7, "%.3g" % (m / 1e9), prec=1)
    add("text cpdb", "tab:rubik", "percent over 26.37 billion (BrKo10)", 16, "%.3g" % (100 * (m / 26.37e9 - 1)), prec=0)
    add("text cpdb", "tab:rubik", "solved (8 under 12 h, 7 and 8 no limit)", 10, len(gs))
s14 = [shares[k] for k in range(1, 5) if k in shares]
if len(s14) == 4:
    add("text cpdb", "last iteration, instances 1-4", "least percent", 47, "%.3g" % (100 * min(s14)), "not a change of the counts (all identical): instance 2 gives (1122426186 - 780389295) / 1122426186 = 30.5 percent; 47.9 is that of instance 5, so the old range was likely taken over other instances", prec=0)
    add("text cpdb", "last iteration, instances 1-4", "largest percent", 92, "%.3g" % (100 * max(s14)), prec=0)
if len(shares) == 10:
    tg = sum(int(se[k]["generated"]) for k in shares)
    add("text cpdb", "last iteration, 10 instances (5-10 extrapolated)", "share of all the nodes, percent (about)", 80, "%.3g" % (100 * sum(shares[k] * int(se[k]["generated"]) for k in shares) / tg), prec=-1)
with open(os.path.join(O, "diff-rubik.csv"), "w") as f:
    w = csv.writer(f)
    w.writerow(["where", "row", "column", "old", "new", "rel_change", "over_1pct", "likely_cause"])
    w.writerows(D)
print({k: round(100 * v, 1) for k, v in shares.items()})
