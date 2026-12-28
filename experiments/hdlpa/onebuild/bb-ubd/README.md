# The bounds of the knapsack after a rise of its capacity

The rows of tab:incbb of the knapsacks of class 2 (`knapsack --size
1:150:1000`), of class 3 (`--size 2:60:100`) and of the flowshops (`flowshop
--size 14:6`), ids 1-5, 8 batches of 2 changes, sequential and stealing with
16 workers (5 runs), taken by `go.sh` (one `queue.sh <tag> <domain> <size>
[flags]` per folder of `runs`, through `../run1.sh`) on fenchel (NUMA node
1), with the bench of PBeFS branch feature/bb-capacity-rise-bounds
(8dffe180, which adds `--rise-bounds` [see BasicKnapsack::set_capacity()]
on top of the probe of ../bb-incumbent), built as `../build.sh` builds
(CMake Release, `-O3 -DNDEBUG -g1`, g++ 13.3). The counts do not depend on
the load; no time is read.

- `runs/c2-r0`, `c2-r1`, `c2-r2`: class 2 with `--rise-bounds 0`, `1`,
  `2`; `c2-r2-p1`: with 2 and `--probe 1`;
- `runs/c3-r0`, `c3-r1`, `c3-r2`: class 3 with 0, 1, 2;
- `runs/fs-r2`: the flowshops, which ignore the option.

`summary.py runs/*` gives `summary.csv`: per run, the nodes evaluated over
the batches 1 to 8 by the kept tree, the rule on the whole tree and the
root, their ratios, the restarts, and over the batches without a restart
the leaves, the seeds and the bounds made unknown and corrected; then the
means of the 16 workers, their ratios as in tab:incbb.
