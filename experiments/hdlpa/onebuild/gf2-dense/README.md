# GF(2) distributions on grids of 2000 x 2000 with 35 percent blocked

The simulated efficiency of the distributions of fig:gf2 (section on the
distributions over GF(2), the paragraph on the grids and the alignments) on
5 random grids of 2000 x 2000 cells, each blocked with probability 0.35,
4 moves, from the bottom-left cell to the bottom-right one (`gf2sim grid4
2000x2000:0.35:<seed>`): the exception to "CZ:AZ beats AZ on the grids".

- Instances. `onebuild/gf2/jobs.txt` ran seeds 1 to 5, and A* solved only
  seed 3. `reach <WxH:prob:seed>...` (`reach.cpp`, a BFS from the start on
  `GridMap::random`, as gf2sim builds the grid) gives the reason in
  `reach.csv`: on the other four the goal is not reachable, so A* stops
  with its open list empty, well within its limit, and gf2sim prints
  `astar-limit` for any unsolved search. On seeds 2 and 4 the start is
  enclosed in 3 and 9 cells; on seeds 1 and 5 the start is in the large
  component (about 2.47 million of the 2.6 million free cells) and the
  goal is not. Both are corner cells with two neighbors, each blocked with
  probability 0.35. The series was continued with the same generator:
  of seeds 1 to 23, the goal is reachable on 3, 13, 14, 17 and 23 (shortest
  paths of 2913, 2953, 2887, 2933 and 2913 moves), which are the 5
  instances here; `reach.csv` also holds seeds 24 to 30 and, for the
  record, the grids of `onebuild/gf2` with 25 percent blocked, whose
  unsolved ones (1000x1000 seed 4, 3000x3000 seeds 1 and 3) are also
  unreachable (start enclosed in 1, 1 and 3 cells).
- Builds. Z, AZ, GAZ, GRAZ, OZ, DAHDA, KZ, CZ0, CZ, CZ0:GRAZS and CZ:GRAZS
  on PBeFS 5b25732, the build of `onebuild` with the gf2sim of that commit
  (`build.sh`, as `onebuild/gf2/build.sh`, which also builds `reach`);
  Z, AZ, CZ, CZ:GRAZS, CZ0:AZ and CZ:AZ on PBeFS 26eca10, the build of
  `gf2/czaz`, built again from local sources (`build-czaz.sh`: git archive of
  PBeFS 26eca10 and of the ADS it pins, f58eda3, bliss 0.77 of the onebuild,
  FetchContent fully disconnected, Highway off as in the onebuild, g++ 13.3,
  `-O3 -DNDEBUG -g1`) with `gf2/gf2sim.cpp`. The rows of Z, AZ, CZ and
  CZ:GRAZS are equal on the two builds on the 5 instances (60 rows), and
  those of seed 3 are equal to the runs of `onebuild/gf2` and `gf2/czaz`;
  a second run of `jobs.txt` gave the same outputs.
- Runs. `ROOT=<onebuild> run.sh gf2dense $ROOT/build-gf2/gf2sim jobs.txt`
  and `run.sh gf2dense-czaz <26eca10>/build-gf2/gf2sim jobs-czaz.txt`, each
  job through `onebuild/run1.sh` (node 1 of fenchel, `numactl -N 1 -m 1`,
  `ulimit -v` 6 GB, timeout 4 h), p = 8, 16 and 64, the limit of 40 million
  nodes of the other grids of fig:gf2 (none reached; peak resident memory
  47 MB). The runs count and do not time: they ran on 29/12/2026 with load
  average 110 to 118 and node 1 idle 71 to 89 percent (`runs.log` in the
  raw archive), which does not change the counts of the synchronous
  simulation.
- Outputs. `raw.tar.xz` holds the outputs, the logs of the builds and of the
  runs and `reach.csv`; `table.py <raw unpacked>` checks the equal rows,
  writes `gf2-dense.csv` and prints `table.txt`, by p the mean, least and
  largest efficiency and the instances on which CZ:AZ is above, equal to
  and below AZ, as `gf2/czaz/compare.py`.

Here AZ is the most efficient at p = 8 and 16 (0.826 and 0.652), above
CZ:AZ (0.685 and 0.637, below AZ on 5 and 3 of the 5 grids), while at
p = 64 CZ:AZ is the most efficient (0.500, above AZ on all 5 grids; AZ
0.444). The second phase leaves the communication overhead of AZ (0.009)
and raises its search overhead at p = 8 and 16 (0.458 and 0.567 against
0.201 and 0.525), lowering it at p = 64 (1.004 against 1.249).
