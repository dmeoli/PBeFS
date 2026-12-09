#!/usr/bin/env python3
# rows by class of the Pisinger knapsacks: classes 1-2 all 100 instances of
# each file, classes 3-5 the first 10 (the user's choice of 06/12)
import csv, os, collections
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs"))
r = {}
for x in csv.DictReader(open("pisinger-all.csv")):
    c, k = int(x["class"]), int(x["id"])
    if c >= 3 and k > 10:
        continue
    r[(c, int(x["n"]), int(x["R"]), k, x["algo"])] = x
for c in range(1, 6):
    keys = {(n, R, k) for (cc, n, R, k, a) in r if cc == c}
    st = {a: collections.Counter(r[(c,) + key + (a,)]["status"] for key in keys if (c,) + key + (a,) in r) for a in ("seq", "st16")}
    both = [key for key in keys if all(r.get((c,) + key + (a,), {}).get("status") == "solved" for a in ("seq", "st16"))]
    es = sum(int(r[(c,) + k + ("seq",)]["expanded"]) for k in both)
    ep = sum(int(r[(c,) + k + ("st16",)]["expanded"]) for k in both)
    bad = [k for k in both if r[(c,) + k + ("seq",)]["cost"] != r[(c,) + k + ("st16",)]["cost"]]
    print(f"class {c}: {len(keys)} instances; seq {dict(st['seq'])}; st16 {dict(st['st16'])}; "
          f"both solved {len(both)}, nodes seq {es}, st16 {ep} ({ep/es:.3f}); cost mismatches {len(bad)}")
