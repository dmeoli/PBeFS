# The runs of the paper on HD-LPA*

This folder holds what produced the tables and figures of the paper on
HD-LPA* (the parallel incremental A* with observers and typed modifications,
the compact layout, the distributions over GF(2), the sorted delayed
duplicate detection and the compressed pattern databases): the plans of the
runs as they were launched, the runners, the outputs and the scripts that
turn them into the tables. All the runs count (expansions, generated nodes,
evaluations, messages, bytes, instructions) and none of them measures a
time, so that their values do not depend on the load of the machine, except
for the interleaving of the threads, which is why the runs with threads are
repeated 5 times. They were taken on one NUMA node of a machine with two AMD
EPYC 9654 (96 cores each, 1.5 TB of memory, Ubuntu 24.04), under `numactl`,
`ulimit -v` and `timeout`, with g++ 13.3; the instructions are counted by
callgrind of valgrind 3.22.

Most of the numbers come from one build, in `onebuild/`: PBeFS 5b25732, CMake
build type Release with `-O3 -DNDEBUG -g1` (the line tables read by
callgrind, with the same code), static (`onebuild/build.sh`, its output in
`$ROOT/build.log`). Each run goes through `onebuild/run1.sh <family> <name>
<timeout> <vmem-kB> <cmd...>`, which logs the load average and the idle share
of the node before and after the run (columns `load1`, `idle1` of the CSVs).
The scripts take their folders from variables: `ROOT` holds a clone of PBeFS
at the commit in `src/`, the build in `build/`, the pattern databases in
`cache/` and the outputs in `runs/`; `HOLD` holds the other builds of
`hold` and their outputs, `MOVINGAI` the maps of Moving AI, `LEMON_ROOT`
the LEMON of `milp`;
`MARKER`, a file whose presence makes the runs wait, and `NODE` (default 1)
are optional. The instance paths are relative to `$ROOT/src`.

Table by table, single build:

- cpdb, rubik, fig:rubik and the rows of Rubik's cube of astarsets:
  `onebuild/rubik/src/go.sh` (the 8 tables built once in `$ROOT/cache/rubik-pdb`,
  then the iterations 14 to 16 of IDA* for the 8 encodings and the 10
  searches with 8 edges mod 3, one process per instance), then `collect.py`
  writes `cpdb.csv`, `cpdb-tables.csv` and `rubik.csv`; `diff-rubik.csv`
  compares every number with the paper (all equal); the outputs are in
  `src/runs.tar.xz`, and `onebuild/rubik/README.md` gives the details.
- astarsets and the text of section fromscratch:
  `onebuild/astarsets/lists/q.sh lists/<q>.txt` for each list (`qA` and `qI`
  A* and IDA* on the 15-puzzle, `q24`, `q24r` and `q24i` the 24-puzzle and
  its iterations, `qG` the grids and the planning tasks, `qM`, `qM2` and
  `qMT1` to `qMT6` HDA* with 8 workers on the alignments of `data/msa/papers`,
  interleaved and on threads), then `collect.py <runs> <old raw> <out>` and
  `msa.py <runs> <out>` print the numbers and write `astarsets.csv`,
  `astarsets-iter.csv` and `alignment.csv`; the outputs are in `out.tar.xz`.
  The comparisons with Burns' search, HOG2 and Fast Downward read their old
  outputs, `astarsets/raw/*.tar.xz` unpacked: Burns' search at 3f9b846 and
  HOG2 at af9d42d (built by `tools/bench/sota/fetch.sh`), Fast Downward at
  a744e44 (the clone `refcodes/downward` of the lists `e10.txt`, not the
  commit of `refs.txt`). `msainter.cpp` runs HDA* on
  the interleaved executor, so that its counts are the same at every run; it
  is compiled with the flags, defines and includes of AStarBench in the build
  and linked to its `libPBeFS.a`, and so is `memory/subject.cpp`.
- compact, sddd and the instructions of section mods:
  `onebuild/memory/launch.sh` (the queues `q-compact.sh` and two workers of
  `q-sddd.sh`; its queue `q-hold.sh`, campaign `memory` of `hold.csv`, is
  not used by the paper, and `q-hold-w24.sh` ran its walk again once its
  tables were cached). In `compact.csv` the bytes per stored
  node are the sum of `bytes` over that of `stored` on the 100 instances; the
  columns of `sddd.csv` are taken over the 99 instances other than 88,
  those that all the searches solved at 5b25732, and its RSS is the peak
  resident memory of `/usr/bin/time` in GiB;
  `subject.csv` is `valgrind --tool=callgrind --separate-threads=yes
  ./subject <plain|subject> 5000x5000:0.35:1` (inclusive Ir of
  `HDAStar::solve`). `small.txt` holds the walks of the 24-puzzle,
  `tools/bench/sota/instances.py` with `walk(25, 5, 40, s)`, s = 1, 2. The
  outputs are in `raw.tar.xz`.
- the hold and the yields (fig:hold and the numbers of section fromscratch
  come from campaign `side4`, below; campaign `side3` and the build (a)
  are not reported in the paper): `onebuild/hold/side3/launch3.sh`,
  campaign `side3` of `side3.csv`
  (`parse3.py <$HOLD/runs> side3.csv`), on three builds: (a) ab343b6, the
  parent of the commit that introduces the hold, which has neither the hold
  nor the two rules of the yields (introduced by 5d288ef and ea9a019); (b)
  5b25732 with `onebuild/hold/hold-off.patch`, which only skips the check of
  the hold in `HDAStar::Worker::turn()`, so the yields without the hold (no
  option of 5b25732 disables the hold); (c) 5b25732, the hold and the yields.
  `side3/build.sh` builds (a) and (b) in `$HOLD/ab343b6` and `$HOLD/holdonly`
  with the flags of `onebuild/build.sh` (each downloads the ADS that its
  commit pins), `launch3.sh` runs A* on them and then the two lanes of
  `lane3.sh`, which on each point run the three builds one after the other,
  in an order that rotates with the run, so that they share the load; 5 runs,
  each through `onebuild/hold/run1.sh` (405 of HDA*, all solved but one of
  (a), stopped at the node limit; load average 84 to 213). Campaign
  `side4` of `side4/side4.csv` (`side4/launch4.sh`, `lane4.sh`,
  `parse4.py <$HOLD/runs> side4.csv`) runs the same grid on (a), (b), (c)
  and (d) 5b25732 with `onebuild/hold/yields-off.patch`, which also skips
  the DEFER after each flush period and the WAIT of `urgent()`, so neither
  the hold nor the yields (label `noyields`): a/d are the other changes
  made to HDA* since ab343b6, d/b the yields, b/c the hold (540 runs of
  HDA*, all solved but 16 with 1 core on the 15-puzzle, 2 of (a) and 14 of
  (d), stopped at the node limit; load average 50 to 358).
  `onebuild/hold/factors.py hold.csv side3/hold-only.csv side3/side3.csv
  side4/side4.csv` prints the factors (`factors.txt`: pass 3 is side3,
  pass 4 side4; passes 1 and 2 read `hold-only.csv`, two earlier campaigns
  of (b) not used by the paper). The rows of campaign `hold` of
  `onebuild/hold/hold.csv` (`launch.sh`, (a) and (c) at another load, 3 runs)
  and those of campaign `memory` (`memory/q-hold.sh`) are not used by the
  paper.
- gf2: `gf2/build.sh` compiles `experiments/hdlpa/gf2/gf2sim.cpp` of the
  clone, `gf2/sched.py` runs `jobs.txt` (the commands of `gf2/run15.sh` and
  `gf2/fenchel-gf2*.sh`); the outputs are in `runs.tgz` and `gf2.csv`, and
  `nums.py <runs.tgz unpacked>` prints the rows (`gf2-summary.txt`).
  `gf2/czaz` compares CZ:AZ with AZ on the same sets (its README).
  `onebuild/gf2-dense` runs every distribution of fig:gf2 on 5 grids of
  2000 x 2000 with 35 percent blocked, those of seeds 1 to 23 whose goal is
  reachable, on 5b25732 and 26eca10 (its README).
- ratios, samples, fig:ratios, fig:episode and the setting of KoLF04:
  `dynamic/queue.sh` (the configurations of `tools/bench/dynamic.sh` at
  5a199dd, the gridworld of figure 8 of KoLF04, callgrind on one thread);
  `collect.py <runs> header.txt <out>` writes `dynamic.csv`, `episode.csv`
  and `kolf.csv`, `analyze.py` and `analyze_ep.py` the rows of the tables
  (column `new`) and `cgsplit.py` the instructions of the repair
  (`episode-cg-split.csv`). The outputs (150 MB) were not kept.
- incbb: `incbb/queue.sh`; `incbb.csv` has one row per line of output. Kept
  tree, whole tree and root are the repairs `leaf`, `batch` and `root`,
  summed over the 5 instances and the batches 1 to 8; the restarts are the
  sum of `restart` of `leaf`. The cliques with 100 changes per batch are the
  rows `clique-150_60-c100`.
- the incumbent of the kept tree on the knapsacks of class 2 (section
  bbresults): `onebuild/bb-incumbent`, whose README gives the build and the
  runs.
- milp, knapgap and the MILP-based B&B of section bbresults: the code of
  Frangioni (2026), the reference of the paper for it, at the commits of its
  runs (repository 693162d, with BranchAndXSolver 4e4e9e8, its core d971d2f,
  LagrangianDualSolver 29ee9eb, BundleSolver ab38f0e, MILPSolver 8256a78,
  GeneralizedAssignmentBlock c1bb141, BinaryKnapsackBlock f1b48cd,
  SubGradSolver 7dec072 and tests 406f0b2; the incremental re-solves at the
  repository 693162d as it is). `milp/build-milp.sh <folder>` builds it
  against the clone of PBeFS, `queue.sh`, `ctl.sh` (the control with PBeFS ba9ec30)
  and `e3.sh` run it on the configurations and instances of `bkb/` (the 12
  knapsacks of JoLD22), `bkb-develop/` (the same with the option renamed)
  and `gap/` (the instances of YaIG06); `milp.csv` and `milp-inc.csv` hold
  the counts, `raw.tar.xz` the outputs. The counts with the values offered
  only at the extraction come from the same trees with a one-line patch,
  which makes `BXWorker::branch()` hand the children to PBeFS without their
  value: `milp/extract-old.patch` on BranchAndXSolver 4e4e9e8 and
  `milp/extract-develop.patch` on 854d58c, applied by `git apply <patch>` in
  the BranchAndXSolver of the tree before the build, then
  `build-milp.sh build-milp-old-extract` (and `build-milp-extract`); in
  `milp.csv` they are the variants `old-modules+extraction-patch` and
  `develop+extraction-patch`, with the same counts.
  The kept tree of our scheme on 1 worker in the re-solves is in
  `milp/inc1`: the tree of `build-milp` with its `BSPar-fast.txt` (the 9th
  Solver added) in `tests/BinaryKnapsackBlock` and the files of the
  Pisinger classes in `BinaryKnapsackBlock/data/txt`, built by `build.sh`,
  run twice by `run.sh` (phase 4 of `queue.sh`), and `collect.py` writes
  `milp-inc1.csv` and prints the ratios kept over root of the re-solves.
- bbseq: `BranchAndBoundCounts` with no options, deterministic;
  `bbseq/bbseq.csv` is its output at 5b25732, equal cell by cell to that of
  6ffd4fb. A cell is evaluations / moved, summed per domain over the rows of
  scheme sequential.
- taillard, dimacs, pisinger and the scan under the lock of section
  locality: `onebuild/bnb/` (its README lists the files). The jobs of
  `scripts/jobs.txt` (`mkjobs.py`, `mkqscan.py`) run through `run1.sh` under
  `scripts/sched.py`; `BranchAndBoundBench` gives `taillard.csv`,
  `dimacs.csv` and `pisinger.csv`, one row per run, the runs with 16
  workers repeated 5 times (mean and range in the tables), every knapsack
  under a limit of 10^9 nodes. The scan is counted by callgrind on 5b25732
  with `qscan/measure.patch` and the flags of the single build
  (`scripts/qscan-build.sh`), 6 runs of the seed 3 per variant, since
  callgrind serializes the 16 threads in an order that changes from run to
  run; `scripts/qscan.py` writes `qscan-derived.csv`, and `qscan.csv` adds
  the load. `diff-bnb.csv` compares every number of these tables and of the
  text around them with the earlier builds, with the cause of each change.
  These are counts taken on a loaded machine: the sequential ones do not
  depend on the load, those with 16 workers and the instructions of the scan
  depend on the interleaving, and no time is taken from them.

The families ratios, samples, fig:ratios, fig:episode and incbb were run
again on 33acca4 (1b15468 with the second key of the ties deep made
2 k_1 - m + 1) by the same queues, in `onebuild/rerun-33acca4/`
(`ROOT` with that build; `collect.py` reads its lpaworld lines with
`rerun-33acca4/dynamic/header-1b15468.txt`, which adds the five columns that
AStarBench prints since 5a7e3d7). Every sequential count equals that of 5b25732; the
threaded ones vary with the interleaving (`diff-dynamic.csv`,
`diff-incbb.csv`: the numbers of the paper, of 5b25732 and of 33acca4);
`ir-p11.csv` gives the instructions of AStarBench at 1b15468 and 33acca4.
The CSVs of `incbb/counts` are those of the branch incremental-bnb, before
the restart of the incremental B&B was decided by the recompute policy
(35 restarts of 40 on the flowshops); tab:incbb is that of 5b25732 (40),
which 33acca4 gives back.

The same families (dynamic, episode and the setting of KoLF04, i.e.,
`dynamic/queue.sh`) were run again on PBeFS 05aad4f, the branch of 33acca4
rebased on the main branch, in `onebuild/rerun-r20/` (scripts there, `ROOT`
= `~/pbefs-r20`), with the `collect.py` that keeps the counters frozen,
matched, excess_beyond, excess_reexpanded and excess_lowered: every
sequential count equals that of 5b25732 again, `diff-dynamic.csv` puts the
paper, 5b25732, 33acca4 and 05aad4f side by side, and `frozen-split.csv`
gives the exact split of the expansions of HD-LPA* per episode
(`split.py`). The same folder holds the run of d20200 that the single build
had left out (the build of tab:milp, both searches stopped at the limit of
1800 s with the gap open, `d20200.csv`); the raw outputs of the counts are
kept outside the repository, `raw-small.tar.xz` holds those of d20200 and
the logs.
`onebuild/lambda/` holds the counts on 5b25732, the single build, of the
variants of the adaptive policy ($\lambda$ = `--beta` 1 or 2, $\gamma$ 1 or
$\infty$, the prediction uniform or by bucket) on the gridworlds and the
configurations with 100 changes near the path (section incpaths, the
choice of $\lambda = 2$ and $\gamma = \infty$); its README gives the ratios.
`onebuild/lambda-05aad4f/` holds the same runs on 05aad4f, the build of
fig:ratios, with the defaults of the paper (the deep ties of HD-LPA* at 2
workers passed as `--ties deep`); the paper gives those ratios.
`onebuild/ties-deep/` holds the counts on the same build of the
sequential LPA* with the ties of HD-LPA* and of HD-LPA* with the ties
swapped (the least ratio of the total work and the gap of "as LPA*" on the
gridworlds, section incpaths); its README gives the numbers.
`onebuild/ties-p2/` holds the counts on the same build of HD-LPA* and
HD-D* Lite with the ties of LPA* and the deep ties at 2 and 4 workers on
all the configurations of section incpaths (the thresholds of the deep
ties, 2 workers in HD-LPA* and 4 in HD-D* Lite); its README gives the
ratios. Both halves were run again on 05aad4f, the build of fig:ratios,
whose deep ties order the states otherwise after a move of the robot: the
protocol of D* Lite in `onebuild/ties-p2/robot-05aad4f/`, the start fixed
in `onebuild/ties-p2/start-05aad4f/` (both built as `p2-deep`); the paper
gives those counts. `onebuild/p2-deep/` holds the runs of HD-LPA* with 2 workers and
the deep ties, its default: on 05aad4f those that replace the runs at
$p = 2$ of `rerun-r20` in fig:ratios and section incpaths, on 5b25732 those
that replace the runs at $p = 2$ of `onebuild/lambda`, whose ratios with
them are in `p2-deep/lambda/summary.csv` (for the record, since
`lambda-05aad4f` replaces both); its README gives the numbers.
`onebuild/robot-lpa-ties/` holds the runs of HD-D* Lite with 4, 8 and 16
workers of `rerun-r20` and of `lambda-05aad4f` done again with the ties of
LPA* (`--ties lpa`), the default of HD-D* Lite at any number of workers,
on 05aad4f: they replace those runs in fig:ratios, tab:ratios, tab:split,
section incpaths and the introduction; its README gives the numbers of the
paper and the new ones side by side.

Other builds:

- earlier (before the single build): cpdb, rubik and the earlier taillard, dimacs and pisinger: build a193461; `lanes/build.sh`,
  then `lanes/lane.sh <plan>` for each plan (lines: name, hours, binary,
  options), outputs `lanes/runs/<name>.csv`; `collect.py` prints the rows by
  2, by 4, by 8 and two by 8 of cpdb, the instances 7 and 8 of rubik and
  ta005 of taillard, `pl9.py` and then `pl9rows.py` the rows of pisinger.
  The plans `rA` to `rD` are the iterations of IDA* on Rubik's cube with the
  tables of 6 edges compressed by division, `rE` the instances 7 and 8 with
  the tables of 8 edges modulo 3, `fF` to `fI` the flowshops of Taillard
  (the row ta005 of the sequential search is the depth-first run, since the
  best-first one did not end), `fJ` and `fK` the DIMACS graphs, `fL` to `fP`
  the knapsacks of Pisinger (classes 1 and 2 with the 100 instances of each
  file, classes 3 to 5 with the first 10, under a limit of 10^9 evaluated
  nodes per instance; `fN` replaces the part of `fM` that ran under a limit
  per file). The plan `fF` also holds runs of the incremental B&B, not those
  of the table incbb.
- earlier: the rows of cpdb and rubik and the points of fig:rubik recounted: build
  fffa2f3; `recount/go.sh` builds PDBBench and runs each line of `pA.txt`
  (cpdb: 4 bits and mod 3 with 6, 7 and 8 edges) and `pB.txt` (instances 1-6,
  9 and 10 of rubik, 8 edges mod 3) as a lane of its own; outputs
  `recount/runs/<name>.csv`.
- the earlier counts of the scan under the lock: PBeFS d4a1c9f with
  `qscan/measure.patch` (the options `--locked_scan` and `--first` of
  BranchAndBoundCounts, the two pops of the queue out of line, and the walk
  along the parents under `-DPBEFS_QSCAN_WALK`), Release plus `-g`;
  `qscan/build.sh`, `qscan/runs.sh`, the outputs of the tool in `qscan/csv/`,
  the inclusive Ir and calls by `cgfn.py` in `callgrind.csv` and those inside
  the scan by `cgedge.py` in `pop_near.csv`. Per node: (total - baseline) /
  evaluations with `--locked_scan 1`; per extraction: Ir per call of
  `pop_near` minus that of `pop`.
- the simulator of section algorithm: `hdlpa-sim/sim.cpp`, which simulates
  the workers of HD-LPA* on one thread and does not use the library
  (`g++ -O2 -std=c++20`, g++ 13.3); `runs.sh` holds the runs and seeds, whose
  outputs are `runs1.txt` (20 of 5000 random graphs and 1 of 2000 grids
  without termination with one phase, 795, 35, 347 and 0 of 3000 failures
  with the four negative controls, none with the two phases) and `runs2.txt`
  (the counts on the grids).
- the check of Theorem term with one worker: `hdlpa-sim/p1deep-sim.py`
  expands by the rule of HD-LPA* with p = 1 (integer costs, ties `deep` or
  those of LPA*, the rule on the goals) and checks that in each episode a
  state is expanded at most once underconsistent and once overconsistent,
  and not after the latter, with (Rhs) and B equal to Dijkstra's; run
  `python3 p1deep-sim.py deep - 20000 9` (or `lpa`, or `deep over_first`,
  the negative control, which fails), 0 failures with the two ties;
  `p1deep-sim.out` holds the outputs of the three runs: the negative
  control fails on 143 of the 20000 graphs, 79 with a state expanded
  after an overconsistent expansion and 64 with a final B other than
  the cost of Dijkstra's algorithm.

The folders `astarsets`, `compact`, `dynamic`, `gf2`, `hold`, `incbb` and
`sddd` hold the same tables taken on earlier builds (5924592 and a38b4b5,
caad34f, 5a199dd, a355a72, 977d6d2, the branch incremental-bnb and 6ffd4fb,
the last one through the workflow Counts of this repository); the single
build reuses their plans, `astarsets/parse.py`, `gf2/gf2sim.cpp`,
`gf2/summary.py` and the outputs of the reference codes in `astarsets/raw`.
Their scripts take the folder of the run from `PBEFS_WORK` (and
`hold/counts.sh` that of the instances from `PBEFS_INST`), whose defaults
are the folders on fenchel where they ran.

The commits behind each table and figure of the paper (PBeFS, then the
other codes), all built by g++ 13.3 with `-O3 -DNDEBUG -g1` unless stated:

| figure or table | commit |
|---|---|
| astarsets to pisinger and incbb; fig:hold, the bars with the hold and the yields; fig:gf2 and fig:rubik; the instructions of section mods | PBeFS 5b25732 |
| ratios to samples; fig:ratios and fig:episode; the other counts of section incpaths | PBeFS 05aad4f (to be replaced by the main commit once the branch is merged) |
| the choice of lambda and gamma, section incpaths (`onebuild/lambda-05aad4f`) | PBeFS 05aad4f |
| the threshold of the deep ties, section incpaths (`onebuild/ties-p2/start-05aad4f` and `ties-p2/robot-05aad4f`) | PBeFS 05aad4f |
| HD-LPA* at p = 2 with the deep ties, in fig:ratios and section incpaths (`onebuild/p2-deep`) | PBeFS 05aad4f |
| HD-D* Lite at p = 4, 8 and 16 with the ties of LPA*, in fig:ratios, tab:ratios, tab:split and section incpaths (`onebuild/robot-lpa-ties`) | PBeFS 05aad4f |
| for the record, not in the paper: `onebuild/lambda`, `onebuild/ties-p2` (its own csv), the runs `lam` and `dyn-5b25732` of `onebuild/p2-deep` | PBeFS 5b25732 |
| fig:hold, the bars with the yields without the hold (campaign side4) | PBeFS 5b25732 with `onebuild/hold/hold-off.patch` |
| fig:hold, the bars without the hold and the yields (campaign side4) | PBeFS 5b25732 with `onebuild/hold/yields-off.patch` |
| build (a) of campaigns side3 and side4, not reported | PBeFS ab343b6 |
| tab:rubik, the column "generated, by f" (`onebuild/cube-order`) | PBeFS 1792d66 (branch feature/ida-child-order, on 6a5fb6e) |
| tab:incbb and fig:incbb, the rows LP (`onebuild/bb-ubd`) | PBeFS 8dffe180 |
| the evaluation of the root before the re-solve, section bbresults (`onebuild/bb-incumbent`) | PBeFS 6a5fb6e (branch feature/bb-kept-incumbent) with the options of its README, `--probe` among them |
| fig:gf2 and its text, CZ:AZ and CZ0:AZ, i.e., CZHDA* started from AZ (`gf2/czaz`) | PBeFS 26eca10 (branch feature/czhda-from-az) |
| the grids of 2000 x 2000 with 35 percent blocked of section gf2 (`onebuild/gf2-dense`) | PBeFS 5b25732, and 26eca10 for CZ:AZ and CZ0:AZ |
| A* with the supporters of Fast Downward and with h^max, section fromscratch (`astarsets/fd-supporters`) | PBeFS 074df390 (branch feature/lmcut-fd-supporters); Fast Downward 00e3620 |
| scan under the lock (section locality) | PBeFS 5b25732 with `qscan/measure.patch` |
| data structures of the builds 5b25732 (as it is, with `hold-off.patch` and with `yields-off.patch`) and 05aad4f | ADS 832fea8 |
| data structures of the build ab343b6 | ADS 4206b4a |
| Fast Downward (section fromscratch) | a744e44, its Release build |
| search code of Burns et al. (section fromscratch) | 3f9b846, built by our script with `-O3 -march=native -DNDEBUG` and jemalloc 5.3.0 |
| HOG2 (section fromscratch) | af9d42d, built by our script with `-O3 -march=native -DNDEBUG` |
| flowshop code of Gmys et al. (section bbseqres, `onebuild/bnb/pbb`) | c94bfd0, its own build |
| relaxation-based B&B of SMS++, milp and knapgap, with PBeFS 5b25732 and Gurobi 13.0.0 (`/opt/gurobi/linux64`, `libgurobi130.so`, which the CMake of SMS++ finds on fenchel; the build trees of `milp` are no longer there, and no output of the runs prints the version) | SMS++ d971d2f, BranchAndXSolver 4e4e9e8, LagrangianDualSolver 29ee9eb, BundleSolver ab38f0e, MILPSolver 8256a78, GeneralizedAssignmentBlock c1bb141, BinaryKnapsackBlock f1b48cd, SubGradSolver 7dec072, tests 406f0b2 (umbrella 693162d) |
| the same, re-solves of section bbresults | SMS++ 307ea9c, BranchAndXSolver 854d58c, LagrangianDualSolver 0e67990, tests be67dbf (umbrella 693162d) |
| values at the extraction (section bbseqres) | the build of milp and knapgap with `milp/extract-old.patch` applied to BranchAndXSolver (and the build of the re-solves with `milp/extract-develop.patch`, same counts), built by `build-milp.sh build-milp-old-extract` |

On the configurations that both ran, the later builds of PBeFS give the
counts of 5b25732: the sequential counts of section incpaths (05aad4f),
those of section bbresults without `--rise-bounds` and `--probe` (8dffe180
with `--rise-bounds 0` and the runs `base` of 6a5fb6e: 86942, 199119,
70037 and 40603835, 71429210, 59325600), Z, AZ, CZ and CZ:GRAZS (26eca10,
1092 rows), A* with LM-cut and the supporters of the library and with
h^max (074df390: 89085 and 989103 expansions over the 28 tasks), and the
instances 1 and 2 of tab:rubik in the order of generation (1792d66).

The GAP rows of milp and knapgap use LagrangianDualSolver 29ee9eb, which is
on the SMS++ branch `feature/gap-primal-penalties` and not in develop (the
GAP configuration needs its `dblPenaltyRecoveryFrac`); the branch is kept
until the paper is published.

ADS is downloaded by the CMake of PBeFS at the commit that it pins
(`pbefs_pin(PBEFS_ADS_COMMIT ...)`), which is why ab343b6 has another ADS.

Instances: the Korf instances, the 24-puzzle, Rubik's cube, the planning
tasks and the alignments are in `data/`, the flowshops of Taillard are
generated by `include/PBeFS/bnb/Flowshop.h`, the maps of Moving AI come from
`tools/bench/fetch_movingai.sh`. The 10 DIMACS graphs of the clique are the
`.clq.b` files of the DIMACS challenge converted by `lanes/bin2asc.py`, the
knapsacks are the `smallcoeff` set of Pisinger, and the tables of Rubik's
cube (5.4 GB) are rebuilt in `cache/` by the first run.

Not here: the timings, still to be taken. The value 10 instead of 12
of section algorithm came from an earlier version of the simulator, without
the strict inequality for the goals, which was not kept.
