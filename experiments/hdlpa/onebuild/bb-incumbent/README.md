# The incumbent of the kept tree on the knapsacks of class 2

The rows of class 2 of tab:incbb (`knapsack --size 1:150:1000 --changes
8:2 --ids 1-5`), sequential and stealing with 16 workers (5 runs), taken by
`queue.sh <tag> [flags]` through `../run1.sh` on fenchel (NUMA node 1), with
the bench of PBeFS branch feature/bb-kept-incumbent (6a5fb6e plus the
option `--details 1`, which prints the incumbent with which each search
starts, the first one it finds, the nodes evaluated up to it and the bounds
that the repair corrected or made unknown, and `--probe d` [see
IncrementalBranchAndBound::set_probe()]), built as `../build.sh` builds
(CMake Release, `-O3 -DNDEBUG -g1`, g++ 13.3, only the target
BranchAndBoundBench). The counts do not depend on the load; no time is
read.

- `runs/base`: before the probe (the option was then `--incumbents 1`,
  with the columns start, first and before only); the sequential counts are
  those of tab:incbb (86942, 199119, 70037, 8 restarts).
- `runs/det-probe0`, `runs/det-probe1`: `--details 1` with `--probe 0` and
  `1`; `runs/probe1`, `runs/probe10`: an earlier build of the branch with
  the probe and without the columns corrected and lost.

`incumbents.py runs/*` prints, per run and repair, the nodes evaluated over
the 40 batches, the restarts, the mean gap to the optimum of the incumbent
at the start and of the first one found, and the batches in which the kept
tree starts below the first incumbent of the search from the root; then,
for the runs with the columns corrected and lost, the sequential leaf
repair split by restart.
