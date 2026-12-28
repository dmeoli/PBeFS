# CZ:AZ, CZHDA* started from the projection of AZHDA*

The simulated efficiency of CZ:AZ (CZHDA* from the subspace of the
projection of AZ, `make_distribution( m , "CZ:AZ" )`) and of CZ0:AZ (its
phase 1 only), against Z, AZ, CZ and CZ:GRAZS, on the sets of fig:gf2 and
on the grids and alignments of its paragraph.

- Build: PBeFS 26eca10 (branch feature/czhda-from-az), as `onebuild/build.sh`
  (Release, `-O3 -DNDEBUG -g1`, g++ 13.3, static), and `../gf2sim.cpp`
  linked to its `libPBeFS.a` as in `onebuild/gf2/build.sh`.
- Runs: `jobs.txt`, the jobs of `onebuild/gf2/jobs.txt` with the
  distributions `Z,AZ,CZ,CZ:GRAZS,CZ0:AZ,CZ:AZ`, by
  `JOBS=<this folder>/jobs.txt python3 ../../onebuild/gf2/sched.py` on node 1
  of fenchel; the outputs are in `runs.tgz`.
- `compare.py <runs/gf2>` writes `compare.txt`: by set and $p$, the mean,
  least and largest efficiency, and the instances on which CZ:AZ is above,
  equal to and below AZ.

The runs count and do not time. The rows of Z, AZ, CZ and CZ:GRAZS are
equal to those of `onebuild/gf2` (PBeFS 5b25732) on every instance (1092
rows). As there, the runs that ended with status 134 died of memory and
were run again with a larger `ulimit -v`, except the grid of
`data/grid/ethan_unit_four-way_1`, which is not in the format of Moving AI
and is in no set.

CZ:AZ is above AZ on the grids (0.795, 0.775 and 0.721 against 0.751,
0.574 and 0.648 at $p$ = 8, 16 and 64) and on the alignments (0.706,
0.684 and 0.633 against 0.692, 0.663 and 0.630), and below CZ:GRAZS on the
puzzles and on the planning tasks; it is above AZ on the puzzles, and on
the planning tasks above it at $p$ = 8 (0.659 against 0.615), level at 16
(0.596 against 0.598) and below at 64 (0.489 against 0.507).
