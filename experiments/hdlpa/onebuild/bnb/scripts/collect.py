#!/usr/bin/env python3
# collect.py <runs dir> <out dir>: the CSVs of the family bnb (bbseq,
# taillard, dimacs, pisinger, qscan) from the outputs of sched.py, and
# diff-bnb.csv against the numbers printed in HDLPA.tex
import csv, glob, os, re, statistics as st, sys
D, O = sys.argv[1], sys.argv[2]
log = {}
for line in open(f"{D}/runs.log"):
    f = line.strip().split(",")
    log[f[0]] = dict(rc=f[1], start=f[2], end=f[3], load1=f[4], idle1=f[5],
                     load1_after=f[6], idle1_after=f[7])
def rss(n):
    try:
        m = re.findall(r"maxrss_kB (\d+)", open(f"{D}/{n}.err").read())
        return m[-1] if m else ""
    except FileNotFoundError:
        return ""
BBH = ("domain,instance,algo,runtime,dist,threads,batch,flush,open,status,cost,"
       "expanded,reexpanded,generated,duplicates,sent,messages,stored,LB,CO,"
       "seconds,recomputed").split(",")
def bbrows(n):
    out = []
    p = f"{D}/{n}.out"
    if not os.path.exists(p):
        return out
    for line in open(p):
        x = dict(zip(BBH, line.strip().split(",")))
        if x.get("domain") in ("knapsack", "clique", "flowshop") and "status" in x:
            out.append(x)
    return out
def meta(n):
    l = log.get(n, {})
    return [l.get("rc", ""), l.get("load1", ""), l.get("idle1", ""),
            l.get("load1_after", ""), l.get("idle1_after", ""), rss(n)]
MH = ["rc", "load1", "idle1", "load1_after", "idle1_after", "maxrss_kB"]
diff = []
def d(where, row, col, old, new, cause=""):
    try:
        o = float(str(old).replace("M", "e6").replace(" ", ""))
        nn = float(new)
        rel = (nn - o) / o if o else (0.0 if nn == 0 else float("inf"))
        over = "yes" if abs(rel) > 0.01 else "no"
        rel = f"{rel:+.4f}"
    except (ValueError, TypeError):
        rel, over = "", ("no" if str(old) == str(new) else "yes")
    diff.append([where, row, col, old, new, rel, over, cause if over == "yes" else ""])
def ms(v):
    return (st.mean(v), min(v), max(v)) if v else (None, None, None)
def fmt(t, k=0):
    m, a, b = t
    if m is None:
        return "missing"
    return f"{m:.{k}f} [{a}-{b}]" if a != b else f"{a}"

# ---- bbseq
B = []
if os.path.exists(f"{D}/bbseq.out"):
    B = list(csv.DictReader(open(f"{D}/bbseq.out")))
with open(f"{O}/bbseq.csv", "w") as o:
    w = csv.writer(o)
    w.writerow(list(B[0].keys()) + MH if B else ["empty"])
    for r in B:
        w.writerow(list(r.values()) + meta("bbseq"))
COL = {"textbook": ("textbook-lazy-lifo", "textbook-eager-lifo"),
       "pushes": ("lazy-lifo", "eager-old-lifo"), "ours": ("lazy", "eager"),
       "w=0": ("lazy-local", "eager-local"),
       "omega_r=0.25": ("lazy-local25", "eager-local25")}
OLD = {("knapsack", "lazy"): "2509 / 16723 | 2509 / 15761 | 2509 / 16723 | 2509 / 14079 | 2509 / 11255",
       ("knapsack", "eager"): "2509 / 13964 | 2509 / 12680 | 2509 / 13964 | 2509 / 11322 | 2509 / 8364",
       ("clique", "lazy"): "651 / 1877 | 668 / 1863 | 651 / 1877 | 643 / 1745 | 678 / 1767",
       ("clique", "eager"): "5087 / 458 | 5411 / 465 | 5087 / 458 | 5491 / 462 | 6322 / 560",
       ("flowshop", "lazy"): "80072 / 210545 | 80072 / 196265 | 80072 / 210545 | 80072 / 206899 | 80072 / 206743",
       ("flowshop", "eager"): "551253 / 210545 | 551253 / 196265 | 551253 / 210545 | 551253 / 206899 | 551253 / 206743",
       ("tree", "lazy"): "222 / 369 | 222 / 369 | 222 / 369 | 222 / 366 | 242 / 406",
       ("tree", "eager"): "331 / 256 | 349 / 276 | 331 / 256 | 331 / 256 | 353 / 280"}
NB = {}
for (dom, ev), s in OLD.items():
    for k, (col, cell) in enumerate(zip(COL, s.split(" | "))):
        var = COL[col][0 if ev == "lazy" else 1]
        rr = [r for r in B if r["domain"] == dom and r["variant"] == var
              and r["scheme"] == "sequential" and r["p"] == "1"]
        e = sum(int(r["evaluations"]) for r in rr)
        m = sum(int(r["moved"]) for r in rr)
        NB[(dom, ev, col)] = (e, m)
        oe, om = cell.split(" / ")
        d("tab:bbseq", f"{dom} {ev}", f"{col} evaluations", oe, e, "CAUSE_BBSEQ")
        d("tab:bbseq", f"{dom} {ev}", f"{col} moves", om, m, "CAUSE_BBSEQ")
if B:
    pct = lambda a, b: 100 * (a / b - 1)
    T = lambda dom, ev, col, i: NB[(dom, ev, col)][i]
    d("text bbseq", "pushes vs textbook, clique eager", "percent more evaluations", 6,
      round(pct(T("clique", "eager", "pushes", 0), T("clique", "eager", "textbook", 0)), 1), "CAUSE_BBSEQ")
    for ev in ("lazy", "eager"):
        d("text bbseq", f"w=0 knapsack {ev}", "percent of moves removed (10 to 20)", "10-20",
          round(-pct(T("knapsack", ev, "w=0", 1), T("knapsack", ev, "ours", 1)), 1), "range")
        d("text bbseq", f"omega_r=0.25 knapsack {ev}", "percent of moves removed (33 to 40)",
          {"lazy": 33, "eager": 40}[ev],
          round(-pct(T("knapsack", ev, "omega_r=0.25", 1), T("knapsack", ev, "ours", 1)), 1), "CAUSE_BBSEQ")
        d("text bbseq", f"omega_r=0.25 clique {ev}", "percent more evaluations (4 to 24)",
          {"lazy": 4, "eager": 24}[ev],
          round(pct(T("clique", ev, "omega_r=0.25", 0), T("clique", ev, "ours", 0)), 1), "CAUSE_BBSEQ")
    d("text bbseq", "w=0 clique eager", "percent more evaluations", 8,
      round(pct(T("clique", "eager", "w=0", 0), T("clique", "eager", "ours", 0)), 1), "CAUSE_BBSEQ")

# ---- generic B&B bench rows
def dump(name, names):
    with open(f"{O}/{name}.csv", "w") as o:
        w = csv.writer(o)
        w.writerow(["run"] + BBH + MH)
        for n in names:
            rows = bbrows(n)
            if not rows:
                w.writerow([n] + [""] * len(BBH) + meta(n))
            for x in rows:
                w.writerow([n] + [x.get(h, "") for h in BBH] + meta(n))
def reps(base):
    return [f"{base}-r{k}" for k in range(1, 6)]

# ---- taillard
TN = ["ta-lb2f-seq", "ta5-lb2f-dfs"] + reps("ta-lb2f-st16") + reps("ta5-lb2f-st16dfs")
dump("taillard", TN)
OLDTA = {1: (1278, 0, 0), 2: (1359, 8, 8), 3: (1081, 80063, 80063), 4: (1293, 33284, 33284),
         5: (1235, 11786035069, 11786035069), 6: (1195, 116837139, 116837139), 7: (1234, 1, 1),
         8: (1206, 13940190, 13940190), 9: (1230, 58784, 58784), 10: (1108, 8122580, 8122580)}
GM = {3: 80107, 4: 33358, 8: 13.9e6, 9: 58873, 10: 8.1e6}
def tarow(n, i):
    for x in bbrows(n):
        if x["instance"] == f"ta{i:03d}":
            return x
newseq = {}
for i, (opt, oseq, op) in OLDTA.items():
    xs = tarow("ta5-lb2f-dfs" if i == 5 else "ta-lb2f-seq", i)
    pr = [tarow(n, i) for n in reps("ta5-lb2f-st16dfs" if i == 5 else "ta-lb2f-st16")]
    pr = [x for x in pr if x and x["status"] == "solved"]
    if xs:
        d("tab:taillard", f"ta{i:03d}", "optimum", opt, xs["cost"], "")
        d("tab:taillard", f"ta{i:03d}", "nodes ours", oseq, xs["reexpanded"], "CAUSE_TA")
        newseq[i] = int(xs["reexpanded"])
    else:
        d("tab:taillard", f"ta{i:03d}", "nodes ours", oseq, "missing", "not run to the end")
    v = [int(x["reexpanded"]) for x in pr]
    if v:
        m, a, b = ms(v)
        d("tab:taillard", f"ta{i:03d}", f"ours p=16 (mean of {len(v)}, range {a}-{b})", op, m, "CAUSE_TA")
    else:
        d("tab:taillard", f"ta{i:03d}", "ours p=16", op, "missing", "not run to the end")
full = [i for i in GM if GM[i] >= 1e4 and GM[i] not in (13.9e6, 8.1e6)]
if all(i in newseq for i in GM):
    d("text taillard", "GMMT20 table 4 (all digits: ta003, ta004, ta009)", "max percent difference", 0.3,
      round(max(abs(newseq[i] / GM[i] - 1) * 100 for i in full), 2), "")
    d("text taillard", "GMMT20 table 4 (with 13.9 M and 8.1 M)", "max percent difference", 0.3,
      round(max(abs(newseq[i] / GM[i] - 1) * 100 for i in GM), 2), "")

# ---- dimacs
G = "brock200_1 brock200_2 brock200_3 brock200_4 hamming8-4 keller4 p_hat300-1 p_hat300-2 p_hat300-3 MANN_a27".split()
OLDDM = {"brock200_1": (21, 391545, 499150), "brock200_2": (12, 2593, 3723), "brock200_3": (15, 14846, 24694),
         "brock200_4": (17, 42195, 53541), "hamming8-4": (16, 37028, 38813), "keller4": (11, 13703, 13907),
         "p_hat300-1": (8, 1294, 1380), "p_hat300-2": (25, 2847, 3913), "p_hat300-3": (36, 246765, 300217),
         "MANN_a27": (126, 37901, 40047)}
dump("dimacs", [f"dm-{g}-seq" for g in G] + sum((reps(f"dm-{g}-st16") for g in G), []))
for g in G:
    om, os_, op = OLDDM[g]
    xs = bbrows(f"dm-{g}-seq")
    if xs:
        d("tab:dimacs", g, "omega", om, xs[0]["cost"], "")
        d("tab:dimacs", g, "nodes ours", os_, xs[0]["expanded"], "CAUSE_DM")
    v = [int(x["expanded"]) for n in reps(f"dm-{g}-st16") for x in bbrows(n) if x["status"] == "solved"]
    c = sorted({x["cost"] for n in reps(f"dm-{g}-st16") for x in bbrows(n)})
    if v:
        m, a, b = ms(v)
        d("tab:dimacs", g, f"ours p=16 (mean of {len(v)}, range {a}-{b}; omega {'/'.join(c)})", op, round(m), "CAUSE_DMP")

# ---- pisinger
F = [(c, n, R) for c in (1, 2, 3, 4, 5) for n in (50, 100, 200, 500, 1000) for R in (1000, 10000)]
P = {}   # (c, n, R, id, alg, rep) -> (status, cost, expanded)
names = []
for rep in range(1, 6):
    for alg in (("seq", "st16") if rep == 1 else ("st16",)):
        sfx = "" if alg == "seq" else f"-r{rep}"
        for c, n, R in F:
            if c <= 2:
                nm = f"pi-{c}-{n}-{R}-{alg}{sfx}"; names.append(nm)
                for x in bbrows(nm):
                    k = int(x["instance"].rsplit("/", 1)[1])
                    P[(c, n, R, k, alg, rep)] = (x["status"], x["cost"], x["expanded"])
            else:
                for k in range(1, 11):
                    nm = f"pi-{c}-{n}-{R}-{alg}-i{k}{sfx}"; names.append(nm)
                    if nm not in log:
                        continue
                    xs = bbrows(nm)
                    if xs:
                        x = xs[0]; P[(c, n, R, k, alg, rep)] = (x["status"], x["cost"], x["expanded"])
                    else:
                        err = open(f"{D}/{nm}.err").read() if os.path.exists(f"{D}/{nm}.err") else ""
                        rc = log[nm]["rc"]
                        P[(c, n, R, k, alg, rep)] = ("memory" if ("bad_alloc" in err or rc in ("134", "137", "139"))
                                                     else f"error-rc{rc}", "", "")
dump("pisinger", names)
OLDPI = {1: (1000, "1000 / 1000", "0 / 0", "0 / 0", 1016883, 1375385),
         2: (1000, "1000 / 1000", "0 / 0", "0 / 0", 2312657, 3521551),
         3: (100, "78 / 78", "16 / 21", "6 / 1", 4620933722, 4620968351),
         4: (100, "66 / 66", "19 / 22", "15 / 12", 1896719768, 1896719892),
         5: (100, "80 / 80", "13 / 16", "7 / 4", 1576475190, 1654913467)}
def inst(c):
    return [(n, R, k) for (cc, n, R) in F if cc == c for k in (range(1, 101) if c <= 2 else range(1, 11))]
summ = {}
for c in range(1, 6):
    I = inst(c)
    seq = {i: P.get((c,) + i + ("seq", 1)) for i in I}
    cnt = lambda dd, s: sum(1 for v in dd.values() if v and v[0] == s)
    st16 = [{i: P.get((c,) + i + ("st16", r)) for i in I} for r in range(1, 6)]
    st16 = [x for x in st16 if all(v is not None for v in x.values())]
    ninst, osol, onl, omem, onod, opn = OLDPI[c]
    ok = all(v is not None for v in seq.values())
    so = [cnt(x, "solved") for x in st16]; nl = [cnt(x, "node_limit") for x in st16]; me = [cnt(x, "memory") for x in st16]
    if ok:
        d("tab:pisinger", f"class {c}", "solved seq", osol.split(" / ")[0], cnt(seq, "solved"), "CAUSE_PI")
        d("tab:pisinger", f"class {c}", "node limit seq", onl.split(" / ")[0], cnt(seq, "node_limit"), "CAUSE_PI")
        d("tab:pisinger", f"class {c}", "memory seq", omem.split(" / ")[0], cnt(seq, "memory"), "CAUSE_PI")
    if st16:
        for lab, v, o in (("solved", so, osol), ("node limit", nl, onl), ("memory", me, omem)):
            m, a, b = ms(v)
            d("tab:pisinger", f"class {c}", f"{lab} p=16 (mean of {len(v)} reps, range {a}-{b})", o.split(" / ")[1], m, "CAUSE_PIP")
    if ok and st16:
        both = [i for i in I if seq[i][0] == "solved" and all(x[i][0] == "solved" for x in st16)]
        es = sum(int(seq[i][2]) for i in both)
        ep = [sum(int(x[i][2]) for i in both) for x in st16]
        bad = [i for i in both for x in st16 if x[i][1] != seq[i][1]]
        d("tab:pisinger", f"class {c}", f"nodes ours (on the {len(both)} solved by seq and all p=16 reps)", onod, es, "CAUSE_PI")
        m, a, b = ms(ep)
        d("tab:pisinger", f"class {c}", f"nodes p=16 (mean of {len(ep)}, range {a}-{b})", opn, round(m), "CAUSE_PIP")
        summ[c] = dict(es=es, ep=m, epr=(a, b), both=len(both), bad=len(bad), seq=seq, n=len(I))
        if bad:
            d("tab:pisinger", f"class {c}", "optima disagreeing seq vs p=16", 0, len(bad), "")
for c, (o, oo) in ((1, (1017, 35)), (2, (2313, 52))):
    if c in summ:
        s = summ[c]
        d("text pisinger", f"class {c}", "nodes per instance seq", o, round(s["es"] / s["n"]), "CAUSE_PI")
        d("text pisinger", f"class {c}", "percent more nodes p=16 (mean of reps)", oo, round(100 * (s["ep"] / s["es"] - 1), 1), "CAUSE_PIP")
for c, o in ((3, 22), (4, 31), (5, 20)):
    if c in summ:
        sq = summ[c]["seq"]
        v = sum(1 for (n, R, k), x in sq.items() if n >= 500 and x[0] != "solved")
        d("text pisinger", f"class {c}", "seq instances n=500,1000 at a limit (of 40)", o, v, "CAUSE_PI")
if 4 in summ:
    v = sum(1 for (n, R, k), x in summ[4]["seq"].items() if n == 200 and x[0] != "solved")
    d("text pisinger", "class 4", "seq instances n=200 at a limit", 3, v, "CAUSE_PI")
for c in (3, 4):
    if c in summ:
        s = summ[c]
        d("text pisinger", f"class {c}", "relative difference p=16 vs seq nodes (within 1e-5)", "1e-5",
          f"{abs(s['ep'] / s['es'] - 1):.2e}", "")
if 5 in summ:
    s = summ[5]
    d("text pisinger", "class 5", "percent more nodes p=16", 5, round(100 * (s["ep"] / s["es"] - 1), 1), "CAUSE_PIP")

# ---- qscan
Q = []
qf = f"{D}/qscan-derived.csv"
if os.path.exists(qf):
    Q = list(csv.DictReader(open(qf)))
    with open(f"{O}/qscan.csv", "w") as o:
        w = csv.writer(o); w.writerow(list(Q[0].keys()) + MH)
        for r in Q:
            w.writerow(list(r.values()) + meta(r["run"]))

if Q:
    q = {r["run"]: r for r in Q}
    f = lambda x: float(x) if x not in ("", None) else None
    def pernode(v, s, pre=""):
        a, b = q.get(f"qs-{pre}{v}-s{s}-1"), q.get(f"qs-{v}-s{s}-base")
        return (f(a["total_Ir"]) - f(b["total_Ir"])) / f(a["evals"]) if a and b else None
    def added(v, s, pre=""):
        a, b = q.get(f"qs-{pre}{v}-s{s}-16"), q.get(f"qs-{pre}{v}-s{s}-1")
        if not (a and b): return None
        return f(a["pop_near_Ir"]) / f(a["pop_near_calls"]) - f(b["pop_Ir"]) / f(b["pop_calls"])
    PRE = ("", "aa-", "aa2-", "aa3-", "aa4-", "aa5-")
    v3 = [x for x in (pernode(v, 3, pr) for v in ("jump", "walk") for pr in PRE) if x]
    d("text sec:locality", "s=3", f"Ir per evaluated node (range {min(v3):.0f}-{max(v3):.0f})", 6100, round(sum(v3) / len(v3)), "CAUSE_QS")
    for v, o in (("jump", 11400), ("walk", 24200)):
        x = [y for y in (added(v, 3, pr) for pr in PRE) if y]
        d("text sec:locality", "s=3", f"Ir added per extraction, {v} (range {min(x):.0f}-{max(x):.0f})", o, round(sum(x) / len(x)), "CAUSE_QS")
    v12 = [pernode(v, s) for v in ("jump", "walk") for s in (1, 2)]
    d("text sec:locality", "s=1,2", "Ir per node, low", 9800, round(min(v12)), "CAUSE_QS")
    d("text sec:locality", "s=1,2", "Ir per node, high", 14400, round(max(v12)), "CAUSE_QS")
    a12 = [added(v, s) for v in ("jump", "walk") for s in (1, 2)]
    d("text sec:locality", "s=1,2", "Ir added per extraction, low", 6800, round(min(a12)), "CAUSE_QS")
    d("text sec:locality", "s=1,2", "Ir added per extraction, high", 8000, round(max(a12)), "CAUSE_QS")
    sh = [f(q[n]["to_move_Ir"]) / f(q[n]["pop_near_Ir"]) for n in (f"qs-{pr}walk-s3-16" for pr in PRE) if n in q]
    d("text sec:locality", "s=3 walk", "share of the scan in the move costs (two thirds)", 0.667, round(sum(sh) / len(sh), 3), "CAUSE_QS")
    sj = [f(q[n]["to_move_Ir"]) / f(q[n]["pop_near_Ir"]) for n in (f"qs-{pr}jump-s3-16" for pr in PRE) if n in q]
    d("text sec:locality", "s=3 jump", "share of the scan in the move costs (most to the heap: below 0.5)", "below 0.5", round(sum(sj) / len(sj), 3), "")
CAUSES = {}
if os.path.exists(f"{O}/causes.txt"):
    for line in open(f"{O}/causes.txt"):
        if "=" in line:
            k, v = line.rstrip("\n").split("=", 1); CAUSES[k] = v
with open(f"{O}/diff-bnb.csv", "w") as o:
    w = csv.writer(o)
    w.writerow("where,row,column,old,new,rel_change,over_1pct,likely_cause".split(","))
    for r in diff:
        # bounds and ranges printed in the text: within them is no change
        try:
            nv = float(r[4]); ok = None
            if r[3] == "10-20": ok = 10 <= nv <= 20
            elif r[3] == "below 0.5": ok = nv < 0.5
            elif r[3] == "1e-5": ok = nv <= 1e-5
            elif "max percent difference" in r[2]: ok = nv <= 0.3
            if ok is not None:
                r[6] = "no" if ok else "yes"
                r[7] = "within the bound printed" if ok else "outside the bound printed"
        except ValueError:
            pass
        r[7] = CAUSES.get(r[7], r[7])
        w.writerow(r)
print(len(diff), "numbers;", sum(1 for r in diff if r[6] == "yes"), "over 1 percent")
