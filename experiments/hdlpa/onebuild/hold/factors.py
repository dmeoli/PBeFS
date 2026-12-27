#!/usr/bin/env python3
"""largest ratio of expanded states to A* per regime (fewer cores than
workers, at least as many) and instance, and the factors between
(a) no hold and no yields [hold.csv, campaign hold, ab343b6],
(b) the yields without the hold [hold-only.csv, 5b25732 + hold-off.patch],
(c) the hold and the yields [hold.csv, campaign hold, 5b25732];
pass 1 = (b) of campaign holdonly against (a) and (c) of hold.csv,
pass 2 = (b) and (c) of campaign side, run side by side;
pass 3 = (a), (b) and (c) of campaign side3, the three builds interleaved on
each point under the same load, 5 runs;
pass 4 = (a), (b), (c) and (d) of campaign side4, with
(d) the yields off as well [5b25732 + yields-off.patch], the four builds
interleaved on each point, 5 runs: a/d = the other changes since ab343b6,
d/b = the two yields, b/c = the hold:
the yields-off.patch also removes the check of the hold, so (d) has
neither, and its version label in side4.csv is "noyields";
factors.py <hold.csv> <hold-only.csv> [<side3.csv> [<side4.csv>]]"""
import csv, statistics as st, sys
A, old = {}, []
for d in csv.DictReader(open(sys.argv[1])):
    if d["campaign"] != "hold":
        continue
    if d["version"] == "astar":
        A[d["instance"]] = int(d["expanded"])
    else:
        old.append(d)
new = list(csv.DictReader(open(sys.argv[2])))
for d in new:
    if d["version"] == "astar":
        print(f"A* of the build without the hold, {d['instance']}: "
              f"{d['expanded']} (hold.csv: {A[d['instance']]})")
new = [d for d in new if d["version"] != "astar"]
lab = {"nohold": "a", "yields": "b", "hold": "c", "noyields": "d"}
if len(sys.argv) > 3:
    three = list(csv.DictReader(open(sys.argv[3])))
    for d in three:
        if d["version"] == "astar":
            print(f"A* of {d['build']}, {d['instance']}: "
                  f"{d['expanded']} (hold.csv: {A[d['instance']]})")
    three = [d for d in three if d["version"] != "astar"]
else:
    three = []
four = []
if len(sys.argv) > 4:
    four = list(csv.DictReader(open(sys.argv[4])))
    for d in four:
        if d["version"] == "astar":
            print(f"A* of {d['build']}, {d['instance']}: "
                  f"{d['expanded']} (hold.csv: {A[d['instance']]})")
    four = [d for d in four if d["version"] != "astar"]

def reg(d):
    return "fewer" if int(d["cores"]) < int(d["workers"]) else "atleast"

def report(title, rows, vs):
    print(f"\n== {title}")
    for d in rows:
        if d["status"] != "solved":
            print("NOT SOLVED", d["version"], d["instance"], d["workers"],
                  d["cores"], d["rep"], d["status"], d["cap"])
    S = {}
    for d in rows:
        if d["status"] != "solved":
            continue
        dom = "w24" if d["instance"] == "w24" else "15p"
        x = int(d["expanded"]) / A[d["instance"]]
        for key in ((reg(d), d["instance"]), (reg(d), dom)):
            S.setdefault(key + (lab[d["version"]],), []).append(
                (x, int(d["expanded"]), d["workers"], d["cores"],
                 d["instance"]))
    pairs = [(u, v) for i, u in enumerate(vs) for v in vs[i + 1:]]
    print("regime   inst  | " + " | ".join(f"{v}: min-max" for v in vs) +
          " | " + "  ".join(f"max {u}/{v}" for u, v in pairs))
    for r in ("fewer", "atleast"):
        for i in ("k42", "k79", "15p", "w24"):
            m = {v: S.get((r, i, v), []) for v in vs}
            lo = {v: min(m[v])[0] for v in vs}
            hi = {v: max(m[v]) for v in vs}
            print(f"{r:8} {i:5} | " + " | ".join(
                f"{lo[v]:.4g}-{hi[v][0]:.4g}" for v in vs) + " | " +
                "  ".join(f"{hi[u][0] / hi[v][0]:.4g}" for u, v in pairs))
            for v in vs:
                x, e, w, c, ins = hi[v]
                print(f"    max {v}: {e}/{A[ins]} = {x:.6g} "
                      f"({ins}, {w} on {c})")
    print("per point, median over the 3 runs of expanded / A*:")
    for ins, w, c in sorted({(d["instance"], int(d["workers"]),
                              int(d["cores"])) for d in rows}):
        med = {}
        for v in vs:
            xs = [int(d["expanded"]) / A[ins] for d in rows
                  if lab[d["version"]] == v and d["instance"] == ins and
                  int(d["workers"]) == w and int(d["cores"]) == c and
                  d["status"] == "solved"]
            med[v] = st.median(xs) if xs else float("nan")
        print(f"  {ins} {w} on {c}: " +
              "  ".join(f"{v} {med[v]:.4g}" for v in vs))
    for v in vs:
        ld = [(float(d[f"load1_{t}"]), float(d[f"idle1_{t}"]))
              for d in rows if lab[d["version"]] == v
              for t in ("before", "after")]
        print(f"{v}: load average {min(l for l, _ in ld):.0f} to "
              f"{max(l for l, _ in ld):.0f}, node 1 idle "
              f"{min(i for _, i in ld):.1f} to "
              f"{max(i for _, i in ld):.1f} percent")

report("pass 1: (a), (c) of hold.csv, (b) of campaign holdonly",
       old + [d for d in new if d["campaign"] == "holdonly"], "abc")
side = [d for d in new if d["campaign"] == "side"]
if side:
    report("pass 2: (b), (c) side by side, campaign side", side, "bc")


def report3(rows):
    """the three builds side by side: per regime and instance the largest
    ratio to A* and the median over all runs, the factors a/b, b/c, a/c
    of both, and the spread between the runs of each point (max / min)"""
    print("\n== pass 3: (a), (b), (c) interleaved, campaign side3")
    bad = [d for d in rows if d["status"] != "solved"]
    for d in bad:
        print("NOT SOLVED", d["version"], d["instance"], d["workers"],
              d["cores"], d["rep"], d["status"], d["cap"],
              f"after {d['expanded']} expansions = "
              f"{int(d['expanded']) / A[d['instance']]:.4g} times A*")
    print(f"{len(rows)} runs, {len(rows) - len(bad)} solved, costs " +
          " ".join(sorted({f"{d['instance']}:{d['cost']}" for d in rows})))
    S, P = {}, {}
    for d in rows:
        if d["status"] != "solved":
            continue
        dom = "w24" if d["instance"] == "w24" else "15p"
        x = int(d["expanded"]) / A[d["instance"]]
        v = lab[d["version"]]
        for key in ((reg(d), d["instance"]), (reg(d), dom)):
            S.setdefault(key + (v,), []).append(
                (x, int(d["expanded"]), d["workers"], d["cores"],
                 d["instance"]))
        P.setdefault((d["instance"], int(d["workers"]), int(d["cores"]),
                      v), []).append(x)
    print("largest ratio to A* (max) and median over the runs (med):")
    print("regime   inst  |  max a    max b   max c  |  a/b    b/c    a/c"
          "   |  med a   med b   med c  |  a/b    b/c    a/c")
    for r in ("fewer", "atleast"):
        for i in ("k42", "k79", "15p", "w24"):
            m = {v: S[(r, i, v)] for v in "abc"}
            hi = {v: max(m[v])[0] for v in "abc"}
            md = {v: st.median(x[0] for x in m[v]) for v in "abc"}
            print(f"{r:8} {i:5} | " +
                  " ".join(f"{hi[v]:7.4g}" for v in "abc") + " | " +
                  " ".join(f"{hi[u] / hi[v]:6.3g}" for u, v in
                           ("ab", "bc", "ac")) + " | " +
                  " ".join(f"{md[v]:7.4g}" for v in "abc") + " | " +
                  " ".join(f"{md[u] / md[v]:6.3g}" for u, v in
                           ("ab", "bc", "ac")))
            for v in "abc":
                x, e, w, c, ins = max(m[v])
                print(f"    max {v}: {e}/{A[ins]} = {x:.6g} "
                      f"({ins}, {w} on {c})")
    print("per point, median [min-max] over the runs of expanded / A*, "
          "and median b/c:")
    for ins, w, c in sorted({k[:3] for k in P}):
        q = {v: P.get((ins, w, c, v), []) for v in "abc"}
        print(f"  {ins} {w} on {c}: " + "  ".join(
            f"{v} {st.median(q[v]):.4g} [{min(q[v]):.4g}-{max(q[v]):.4g}]"
            for v in "abc") +
            f"  b/c {st.median(q['b']) / st.median(q['c']):.3g}")
    print("spread between the runs of a point (max / min), largest per "
          "regime and domain:")
    for r in ("fewer", "atleast"):
        for dom in ("15p", "w24"):
            sp = {}
            for (ins, w, c, v), xs in P.items():
                if (("fewer" if c < w else "atleast") == r and
                        ("w24" if ins == "w24" else "15p") == dom):
                    sp[v] = max(sp.get(v, 0), max(xs) / min(xs))
            print(f"  {r:8} {dom}: " +
                  "  ".join(f"{v} {sp[v]:.3g}" for v in "abc"))
    for v in "abc":
        ld = [(float(d[f"load1_{t}"]), float(d[f"idle1_{t}"]))
              for d in rows if lab[d["version"]] == v
              for t in ("before", "after")]
        print(f"{v}: load average {min(l for l, _ in ld):.0f} to "
              f"{max(l for l, _ in ld):.0f}, node 1 idle "
              f"{min(i for _, i in ld):.1f} to "
              f"{max(i for _, i in ld):.1f} percent")


if three:
    report3(three)


def report4(rows):
    """the four builds side by side, in the order a, d, b, c in which each
    adds one part: per regime and instance the largest ratio to A* and the
    median over all runs, the factors a/d, d/b, b/c and a/c of both, and
    the spread between the runs of each point (max / min); a run stopped
    at the node limit enters with the expansions it made, so that the max
    and the median of its group are lower bounds (marked >=, and a factor
    with one in the denominator <=)"""
    print("\n== pass 4: (a), (d), (b), (c) interleaved, campaign side4")
    vs = "adbc"
    pairs = ("ad", "db", "bc", "ac")
    bad = [d for d in rows if d["status"] != "solved"]
    for d in bad:
        print("NOT SOLVED", d["version"], d["instance"], d["workers"],
              d["cores"], d["rep"], d["status"], d["cap"],
              f"after {d['expanded'] or '?'} expansions" +
              (f" = {int(d['expanded']) / A[d['instance']]:.4g} times A*"
               if d["expanded"] else ""))
    print(f"{len(rows)} runs, {len(rows) - len(bad)} solved, costs " +
          " ".join(sorted({f"{d['instance']}:{d['cost']}" for d in rows
                           if d["status"] == "solved"})))
    S, P = {}, {}
    for d in rows:
        if not d["expanded"]:
            continue
        lb = d["status"] != "solved"
        dom = "w24" if d["instance"] == "w24" else "15p"
        x = int(d["expanded"]) / A[d["instance"]]
        v = lab[d["version"]]
        for key in ((reg(d), d["instance"]), (reg(d), dom)):
            S.setdefault(key + (v,), []).append(
                (x, lb, int(d["expanded"]), d["workers"], d["cores"],
                 d["instance"], d["rep"]))
        P.setdefault((d["instance"], int(d["workers"]), int(d["cores"]),
                      v), []).append((x, lb))

    def med(m):
        """median and whether it is only a lower bound (some run of the
        group stopped at the limit, and would have needed more)"""
        return st.median(x[0] for x in m), any(x[1] for x in m)

    def fac(u, v):
        """u / v with its mark: >= if u is a lower bound, <= if v is"""
        mk = {(False, False): "", (True, False): ">=", (False, True): "<=",
              (True, True): "?"}[(u[1], v[1])]
        return f"{mk}{u[0] / v[0]:.3g}"

    def num(y):
        return ("" if not y[1] else ">=") + f"{y[0]:.4g}"

    print("largest ratio to A* (max) and median over the runs (med):")
    print("regime   inst  | " + " ".join(f"{'max ' + v:>9}" for v in vs) +
          " | " + " ".join(f"{u + '/' + v:>7}" for u, v in pairs) + " | " +
          " ".join(f"{'med ' + v:>9}" for v in vs) + " | " +
          " ".join(f"{u + '/' + v:>7}" for u, v in pairs))
    for r in ("fewer", "atleast"):
        for i in ("k42", "k79", "15p", "w24"):
            m = {v: S[(r, i, v)] for v in vs}
            hi = {v: (max(m[v])[0], any(x[1] for x in m[v])) for v in vs}
            md = {v: med(m[v]) for v in vs}
            print(f"{r:8} {i:5} | " +
                  " ".join(f"{num(hi[v]):>9}" for v in vs) + " | " +
                  " ".join(f"{fac(hi[u], hi[v]):>7}" for u, v in pairs) +
                  " | " + " ".join(f"{num(md[v]):>9}" for v in vs) +
                  " | " +
                  " ".join(f"{fac(md[u], md[v]):>7}" for u, v in pairs))
            for v in vs:
                x, lb, e, w, c, ins, rep = max(m[v])
                print(f"    max {v}: {'>=' if lb else ''}{e}/{A[ins]} = "
                      f"{x:.6g} ({ins}, {w} on {c}, run {rep})")
    print("per point, median [min-max] over the runs of expanded / A* "
          "(* = some run stopped at the limit), and the factors of the "
          "medians:")
    for ins, w, c in sorted({k[:3] for k in P}):
        q = {v: P.get((ins, w, c, v), []) for v in vs}
        md = {v: (st.median(x for x, _ in q[v]), any(lb for _, lb in q[v]))
              for v in vs}
        print(f"  {ins} {w} on {c}: " + "  ".join(
            f"{v} {md[v][0]:.4g} "
            f"[{min(x for x, _ in q[v]):.4g}-{max(x for x, _ in q[v]):.4g}]"
            + ("*" if md[v][1] else "") for v in vs) + "  | " +
            "  ".join(f"{u}/{v} {fac(md[u], md[v])}" for u, v in pairs))
    print("spread between the runs of a point (max / min), largest per "
          "regime and domain:")
    for r in ("fewer", "atleast"):
        for dom in ("15p", "w24"):
            sp = {}
            for (ins, w, c, v), xs in P.items():
                if (("fewer" if c < w else "atleast") == r and
                        ("w24" if ins == "w24" else "15p") == dom):
                    y = [x for x, _ in xs]
                    sp[v] = max(sp.get(v, 0), max(y) / min(y))
            print(f"  {r:8} {dom}: " +
                  "  ".join(f"{v} {sp[v]:.3g}" for v in vs))
    for v in vs:
        ld = [(float(d[f"load1_{t}"]), float(d[f"idle1_{t}"]))
              for d in rows if lab[d["version"]] == v
              for t in ("before", "after")]
        print(f"{v}: load average {min(l for l, _ in ld):.0f} to "
              f"{max(l for l, _ in ld):.0f}, node 1 idle "
              f"{min(i for _, i in ld):.1f} to "
              f"{max(i for _, i in ld):.1f} percent")


if four:
    report4(four)
