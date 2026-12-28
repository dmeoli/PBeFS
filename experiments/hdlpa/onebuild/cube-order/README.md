# Family cube-order: the successors by f in IDA* on Rubik's cube (tab:rubik)

Status: done (28/12/2026, 03:10 to 10:36 CET on fenchel, NUMA node 1,
load average 74 to 171; counts only, which do not depend on the load).

## Runs

Build of PBeFS feature/ida-child-order (1792d66, on 6a5fb6e), Release
with the flags of `../build.sh` and the tests on (`src/build.sh`); tool
`PDBBench` with the 8-edge tables modulo 3 of `../rubik` (the cache
`$ROOT/cache/rubik-pdb`, copied from `pbefs-onebuild` and read, not
rebuilt), every run through `../run1.sh cube-order` (NUMA node 1,
`ulimit -v 16000000`, `timeout 60h`), all at once (`src/go.sh`,
`src/queue.txt`). The binary that ran is byte-identical (`cmp`) to one
rebuilt from clean afterwards.

1. `s8-plain-12`: `--mode search --ids 1-2 --child-order 0`, the order of
   generation, as in `../rubik`: 566471344 and 1122426186 nodes, equal to
   tab:rubik.
2. `i8-order-<k>`: `--mode iter --bound <length> --ids <k>
   --child-order 1`, each iteration alone up to the optimal length, with
   the successors of each node entered in increasing f (ties in the order
   of generation). The iterations below the length are complete, so their
   counts do not depend on the order: they equal those of `../rubik/cpdb.csv`
   up to 16 (0 differences), and give the complete iteration 17 of the
   instances 5-10, which `../rubik` extrapolated as g16^2 / g15 (the
   extrapolation is within 1.3 percent of the count).

`src/collect.py <copy of runs/cube-order>` writes `order.csv` (one line per
iteration) and `summary.csv`, whose `last_generation` is the total of
tab:rubik less the iterations below the length.

## Results

Last iteration by f over the order of generation, per instance: 1.38,
1.04, 1.30, 0.40, 2.12, 0.57, 0.10, 0.08, 0.85, 1.18 (5 better, 5 worse,
median 0.95); over the 10, 1.093e11 against 2.478e11 nodes (0.44). Mean
total per instance 16.85e9 by f against 30.70e9, i.e., 36 percent below
the 26.37e9 of table 4 of BrKo10 instead of 16 percent above, with the
same heuristic. The share of the last iteration is 80.7 percent of all
the nodes (73.9 on average per instance), now measured.

Raw outputs (.out, .err, runs.log, queue.txt) are in `src/runs.tar.xz`.
