# LM-cut with the supporters of Fast Downward

The A* counts of PBeFS on the 28 tasks of `data/planning` against those of
Fast Downward, with h^max and with LM-cut, the latter with the supporters of
PBeFS (`sorted`, the default) and with those of Fast Downward
(`AStarBench --supporters fd`, `LMCut::Supporters::fast_downward`), and the
LM-cut values of PBeFS on every state that the A* of Fast Downward evaluates.
They separate, in the planning row of `tab:astarsets`, what comes from the
values of LM-cut from what comes from the order of the ties.

- PBeFS: branch `feature/lmcut-fd-supporters` at 074df390 (6a5fb6e and the
  option), built by `build.sh` (Release, `-O3 -DNDEBUG -g1`, static, ADS
  f58eda3d, Highway 1.4.0 installed in `$HWY_ROOT`, g++ 13.3) into
  `$ROOT/build`.
- Fast Downward: 00e3620, whose LM-cut, open lists and A* are those of the
  a744e44 of `../raw/e10` (the two differ only in a status message of
  `search_algorithm.cc`), with `fd-dump.patch`, which writes the values of
  the variables and LM-cut of each evaluated state to `$LMCUT_DUMP`; built
  with its CMake Release into `$ROOT/fd/builds/release`.
- `hcheck.cpp` evaluates both LM-cuts of PBeFS on the states of a dump
  (`g++ -O3 -DNDEBUG -std=c++20 -I$ROOT/src/include hcheck.cpp -o
  $ROOT/hcheck $ROOT/build/libPBeFS.a -lhwy -lhwloc -latomic -lpthread`).
- `run.sh` runs everything one at a time on NUMA node 1, waiting while
  the file `$MARKER` exists (outputs in
  `out.tar.xz`), and `compare.py out results.csv` writes `results.csv` and
  prints `results.txt`. Only counts are taken, which do not depend on the
  load.
