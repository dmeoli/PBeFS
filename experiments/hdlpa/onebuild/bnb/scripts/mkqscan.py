#!/usr/bin/env python3
# the callgrind jobs of the scan under the lock (section sec:locality):
# builds jump and walk x seeds 1..3 x (baseline textbook only, locked_scan
# 1, 16), plus an A/A rerun of the seed 3; callgrind serializes the threads
import os
Q = os.environ["ROOT"] + "/build-bnb-qscan"
CG = os.environ["ROOT"] + "/runs/bnb/cg"
for v in ("jump", "walk"):
    for s, pre in ((1, ""), (2, ""), (3, ""), (3, "aa-")):
        for L in (("base", "1", "16") if not pre else ("1", "16")):
            var, l = ("none", "1") if L == "base" else ("lazy-local", L)
            n = f"qs-{pre}{v}-s{s}-{L}"
            print(f"{n} 1 16 14400 valgrind --tool=callgrind --callgrind-out-file={CG}/{n}.out "
                  f"{Q}/build-{v}/tools/BranchAndBoundCounts --domains knapsack --items 1000 "
                  f"--classes 1 --first {s} --instances {s} --threads 16 --schemes shared "
                  f"--variants {var} --locked_scan {l}")
