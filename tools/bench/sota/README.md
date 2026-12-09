# PBeFS against the reference codes

This directory holds the campaign that times PBeFS against the codes whose
papers define the state of the art of parallel best-first search, on the
benchmarks of those papers, and the dry run of the same campaign in the CI.
`fetch.sh` fetches the reference codes at the commits of `refs.txt` and
builds them out of tree (with the drivers of `drivers/` where a repository
has no main program, see the header of `fetch.sh` for every change made to
the copies), together with PBeFS itself; `instances.py` writes the instances
in the format of each code; `campaign.py` makes the runs under the protocol
below and writes one line per run in `sota.csv`, whose columns are those of
`tools/AStarBench` preceded by the run and its process and followed by the
counters of `perf stat`; `tools/bench/tables.py` turns that file into the
tables of the comparison.

## Reference codes and what they reproduce

| code | commit | papers | benchmarks of the campaign |
|---|---|---|---|
| `pbnf` | 36e291c | Burns, Lemons, Ruml and Zhou, JAIR 39 (2010) | 15-puzzle, grids |
| `pbnf-jinnai` | d197723 | Jinnai and Fukunaga, JAIR 60 (2017), section 3 | 15-puzzle, grids |
| `hda` | 142a676 | Jinnai and Fukunaga, AAAI 2016 and JAIR 60 (2017), section 4 | 15-puzzle, 24-puzzle, MSA |
| `search` | 3f9b846 | Burns, Hatem, Leighton and Ruml, SoCS 2012 | 15-puzzle (A*, IDA*) |
| `hog2` | af9d42d | Sturtevant (Moving AI), no table of times | 15-puzzle, Moving AI maps |
| `path-planning` | d8f9eda | Koenig and Likhachev (LPA*, D* Lite), the library of vss2sn | the worlds of Koenig et al. |
| `fast-downward` | 00e3620 | Helmert, JAIR 26 (2006); LM-cut of Helmert and Domshlak, ICAPS 2009 | the tasks of `data/planning` (block `lmcut`) |

`pbnf` runs A*, Safe PBNF (blank, 1 and 2 tiles, i.e., 3360 nblocks, 16
expansions at least per nblock), AHDA* (the abstraction on tiles 1, 2 and 3,
sends flushed every 32 expansions), and the HDA* of that paper (a perfect
hash, HDA*[P] in JAIR 2017); on the grids the nblocks are 10000 (100 x 100
blocks), with 32 and 64 expansions, the values of the scripts of its
repository for these grids (its 6400 nblocks are for the grids of 1200 x
2000 cells, since its coarse projection needs a number of blocks per side
that divides the side of the grid). The grids are those of section 4.3 (5000 x 5000 cells,
blocked with probability 0.35, 4 moves, start and goal in the bottom
corners, 20 instances for each cost), drawn again by `instances.py` with
fixed seeds (and drawn again if A* finds no path), since the original
files are not public; neither are the 250
random 15-puzzles of section 4.4 (solvable by A* within 3 million
expansions), so that the 15-puzzle is the set of 100 instances of Korf, on
which JAIR 2017 ran the same code. The 8-way grids and the STRIPS planning
of that paper are not in the campaign (the planner, written in C apart from
this code, was never published).

`pbnf-jinnai` is the fork of PBNF in which Jinnai and Fukunaga added
HDA*[Z] and HDA*[Z, A] (the two halves of the board) for section 3 of JAIR
2017; the campaign runs both on the 100 instances of Korf, and HDA*[Z] on
60 grids of 5000 x 5000 cells (start and goal drawn as by `grid_gen.cc` of
the repository of their instances) blocked with probability 0.4, the value
of the grid of that size in that repository, since with the 0.45 written in
the paper the free cells are below the threshold of percolation of 4 moves
(about 0.593) and start and goal are almost never connected, where
AHDA* with blocks of 100 x 100 cells, the best of their Table 3, is the
`ahdastar` of `pbnf` with 2500 nblocks. Their bucket version of the open
list is not in the fork, which keeps the binary heaps of PBNF.

`hda` is the code of section 4 of JAIR 2017 (and of AAAI 2016), with its
2-level buckets: A* and HDA* with Zobrist hashing, with the abstract
features of the paper (the two halves of the 15-puzzle, four blocks of six
cells around the center of the 24-puzzle, which we take to be the partition
of Figure 8d, and four positions per sequence in MSA) and with the
abstraction on tiles 1 to 5 of the 24-puzzle, and its HDA* over MPI on the
15-puzzle. Its 24-puzzle reads the two tables of Korf and Felner (AIJ 2002),
which `drivers/korf24pdb.cpp` writes by the `PatternTable` of PBeFS with the
blank ignored (the maximum of the four tables and of their reflections);
these are consistent, as its A* needs, since it does not reopen the closed
states, and `drivers/pdbcheck24.cc` checks them through its own heuristic
after `fetch.sh` writes them (the heuristic of the goal is 0, and no move
of 1000 random walks of 200 moves changes it by more than 1). PBeFS runs
the same tables (`astar-ignored`, which compares with it at the same
heuristic) and those with the blank minimized (`astar`, larger and not
consistent, its A* reopening the states). Before 04/12/2026 the tables of
`hda` were built with the blank minimized, which made its A* find longer
paths (83 instead of 81 on the instance 1, with 81757963 expansions and the
message "f decreases"): its rows of the 24-puzzle in the results of before
are not valid, and the costs above the optimal ones of its HDA* on the
random walks noted below have presumably the same cause. The instances are
the first 20 of the 100 of section 4.1.2 (all of them by
`--ids tiles24=1-100`, about 5 times longer), and for MSA the 10 of
BAliBASE 3.0 named in section 4.1.3 with 50 random ones made by its rule,
the original ones not being public. Two limits of this code bound the
comparison: its HDA* over MPI ends by a ring of tokens that does not always
close (it never did with 2 processes, and it did not with 3 on the instance
12 of Korf, the processes spinning after the search until the timeout), so
that its runs are made only with `--hda-mpi`, and the HDAstar of
the commit only expands planning tasks, so that the threads run its
HDAstarComb, the same search with a single lock per inbox (whose threads
sleep 5 s at their end, after the search: `fetch.sh` takes the sleep out). The 15-puzzle of
section 4.1.1 (100 random instances, which the paper does not list) and the
planning of section 6 (on Fast Downward) are not in the campaign.

`search` is the later code of Burns et al. that holds the solver of their
SoCS 2012 paper (A* with nested buckets, Table 3, and IDA*, Table 1); `hog2`
gives A*, IDA* and the parallel IDA* of hog2 on the 15-puzzle, and A* on
the hardest 10 buckets of the scenarios of five maps of Dragon Age: Origins
(8 moves, no corner cut), as a reference of implementation with no
published times to reproduce; on these maps PBeFS also runs A* with the keys
of f compared exactly (`astar-exact`, `--open heap`, the default before the
rounded keys of section 3.5 of the manual) and with the goal test at the
generation (`astar-gengoal`, `--gengoal 1`).

The Rubik's cube runs PBeFS alone, with the tables of Korf (AAAI 1997):
IDA* on the instances 1 and 2 of Korf, the parallel IDA* on 16, 96 and 192
cores on the instances 1 to 4 and on 192 cores on 5 to 10, each run capped
at 8 hours (`--rubik-cap`). The optimal lengths are checked against Table 2
of that paper. Since the parallel IDA* stops the last iteration at the first
solution it finds, its expansions in that iteration depend on the order of
the search and make some speedups superlinear; the runs of kind `count`
therefore expand once, sequentially, the iterations of bound d - 1 and d - 2
(the earlier ones are below 1% of them), and the tables give, for every run,
the complete iterations apart from the part of the last one. Those counts do
not depend on the load and can be made before the campaign on any machine
(`campaign.py counts`), and `campaign.py run --skip-counts` leaves them,
with the runs of kind `rss`, out of the timed campaign. The disk-based search of Korf (2008), the compressed
tables of Breyer and Korf (2010) and the GPU searches DeepCubeA and BWAS are
not run; their published figures are only a term of comparison.

Fast Downward (GPL) is run as an external binary, whose source is neither
read nor copied: `fetch.sh` fetches it and builds it by its own script only
when named (`fetch.sh <work> fast-downward`), and the campaign runs it, in
the block `lmcut`, once it is built (or with `--fd`); its time is the
"Search time" it prints, its expansions the last count it prints.

## The variants of PBeFS against the state of the art

The campaign also measures the variants of PBeFS that the papers do not
have, each against the best reference available, so that the tables say
by how much each one improves over the state of the art (the column "best
reference over it", the time of the fastest reference code at the same
cores over that of the variant, above 1 when PBeFS is faster):

- the distribution of HDA* by a code of GF(2) built on a sample of the
  instance (`hda-CZ`, `--dist CZ`), next to Z and AZ at the same cores on
  the 15-puzzle, the 24-puzzle (`PDBBench --dist CZ`, on the tables
  6-6-6-6) and the grids, with its messages (CO) and its balance (LB);
- the layout of the nodes and of CLOSED, compact (the default) against wide
  (`astar-wide`, `hda-Z-wide`, `--layout wide`), on the 15-puzzle and the
  24-puzzle: the tables give the bytes per stored node (on the 15-puzzle
  only, since `PDBBench` prints no bytes of the search) and the peak
  resident memory of both;
- A* with delayed duplicate detection on the 15-puzzle: DDD-A* (External A*
  with the detection by hashing, its files on disk) and PEM-A* on p
  workers, against the sorted DDD-A* in memory taking first the bucket of
  largest g (`sddd`, sequential and on p workers) or of least g
  (`sddd-least`), and against A*, with the peak resident memory of each;
- the incremental searches on the worlds of Koenig, Likhachev and Furcy
  (AIJ 2004, figures 8 and 9, 51 x 51 cells, 100 worlds of 100 episodes):
  LPA*, D* Lite and HD-LPA* with the start fixed, D* Lite and HD-D* Lite
  with the robot that walks, against A* (and HDA*) from scratch at each
  episode; the tables give the time and the expansions of the replanning
  of the search from scratch over those of each incremental search. Every
  run checks each episode against A* from scratch, and the robot follows
  the path of that A*, so that all the codes see the same episodes, which
  the first run of A* of each world writes (`AStarBench --dump`); the
  reference is the LPA* and the D* Lite of the library `vss2sn/path_planning`
  (BSD-3), which `drivers/pathplanning.cpp` drives on those episodes,
  calling the procedures of the papers (`Initialize`, `UpdateVertex` on the
  changed cells and their neighbours, `ComputeShortestPath`, and for D* Lite
  the move of the robot with the increase of k_m) and not its `Plan`, which
  prints the grid at every step, adds obstacles only, moves the robot by its
  own path and, in D* Lite, takes the last start from its argument instead
  of the current one. `fetch.sh` makes the procedures public, gives the
  heuristic the Manhattan distance of the 4 moves (the library has the
  Euclidean one, weaker on these worlds) and counts the extractions from U.
  What remains different from our searches is the order of the ties of U
  (a priority queue of the standard library with lazy removals) and the
  counter, which in D* Lite also counts the extractions that only reinsert
  a node with its new key; the costs must agree. The library has unit costs
  and blocked cells only, so that it runs on the worlds of figure 9
  (`lpa-fig9`, `lpa-robot`) and not on those of figure 8, whose arcs change
  their costs; the published figures of Koenig et al. are reproduced by
  `tools/bench/dynamic.sh` (counts);
- the bounds of the maximum clique (the greedy coloring, the
  infra-chromatic bound of BBMCX, the maximum satisfiability of IncMaxCLQ
  and MoMC, the filtering of CliSAT), each without and with the initial
  clique, in the depth-first search with `prune_level` of the papers, and
  the work stealing with the bound of maximum satisfiability, on 25 DIMACS
  graphs of the tables of CliSAT (San Segundo, Furini, Alvarez and
  Pardalos, EJOR 307, 2023), against CliSAT itself with its two orderings
  and its initial heuristic. CliSAT is released only as a binary (the
  repository `psanse/CliSAT`, Unlicense, holds the binaries, the instances
  and no source): `fetch.sh` fetches it only when named (`fetch.sh <work>
  clisat`, checked by its git hash) and the campaign runs it only with
  `--clisat`, so that running a binary on the machine is a choice made by
  hand; the instances come from the same repository;
- the B&B schemes on the problems of `BranchAndBoundBench` (knapsacks of
  Pisinger, traveling salesperson problems, flowshops of Taillard and a
  knapsack whose evaluations are slow): the sequential search, the shared
  queue, the work stealing and the affinity, and the selection by locality
  (`-local`, `-local25`), with no reference code;
- the incremental B&B (`IncrementalBranchAndBound`) on batches of random
  changes of knapsacks, cliques and flowshops, against the search from the
  root of each changed instance, which `BranchAndBoundBench` makes in the
  same process: runs of kind `count`, whose evaluations do not depend on
  the load.

The check of the dry run compares the costs of all the codes on every
instance (the size of a clique, the profit of a knapsack, the sum of the
costs of the episodes of a world), the repair of the incremental B&B with
the root at every batch, and every episode of a world with A* from scratch
where the run checks them.

## The blocks added to the campaign

The runs above are those of the campaign of before; `--blocks` selects
the blocks of runs added to them (all by default, none in the dry run unless
named; `--blocks none` gives the plan of before, run by run), each named
below with the hours that `campaign.py estimate` gives it on dantzig (2 x 96
cores) and what it measures. Their variants have names of their own, so
that no run of before changes its name, and a run that a block repeats is
made once.

| block | runs | hours | what |
|---|---|---|---|
| `nblocks` | 3390 | 1.0 | Safe PBNF of PBeFS with the nblocks of `pbnf` on the grids (`safepbnf-nb10000`, `--nblock 50`, and `safepbnf-nb2500`, `--nblock 100`; the default of 20 x 20 cells makes 62500), at 1 to 192 cores |
| `single` | 1328 | 2.9 | Safe PBNF of both codes on 1 core (the 15-puzzle, the grids) and the work stealing of the B&B on 1 core |
| `hard` | 876 | 5.2 | the strong scaling on instances of 30 s or more on one core: the knapsacks 2:90:1000/3, 8, 13 with evaluations slowed by about 3 microseconds (`bnb-knapsack-slow90`) and the flowshops ta008, ta010 and ta020 (`bnb-flowshop-hard`, 13.9, 10.2 and 4.9 million evaluations, about 1 to 3 minutes) with the four schemes at all the cores, and the 24-puzzle of `--hard-tiles24` (3) by HDA*[Z] of both codes at the cores that the main runs leave out; the instances 17, 49, 60, 66, 82 and 88 of Korf (A* of 71 to 273 million expansions) are among the main runs at all the cores |
| `algos` | 1438 | 2.0 | on those 6 instances of Korf at the cores of `--key-threads`: SPA* (8 and 32 cores), MQA* (stickiness 1, the only one it has), PSDD bounded by the optimal length, the farm (a master and t - 1 workers), HDA*[Z] and the farm on FastFlow, HDA*[Z] and Safe PBNF on OpenMP, HDA*[Z] with batches of 16 and 256 nodes; PA*SE, HDA*[Z] and SPA* on the instance 79 with expansions slowed by 10^3, 10^4 and 10^5 iterations (`korf100-slow<k>`), PA*SE, ePA*SE and GePA*SE on two maps of nav2d; the MultiQueue B&B on the problems of the B&B schemes |
| `pida` | 31 | 3.4 | the parallel IDA* on the cube of `--rubik-pida` (1) on 1, 2, 4, 8, 16 and 32 cores, twice each (the A/A), and A*+IDA* of Bu and Korf (IJCAI 2019), i.e., the parallel IDA* on one worker with an A* frontier of 4 million nodes looked up 4 levels below each unit (`astar-ida`), on that cube and on the 6 instances of Korf |
| `rubik8` | 8 | 1.2 | IDA* on the cubes 1 and 2 of Korf with the corners and two tables of 8 edges stored mod 3 (`PDBBench`), whose nodes per second compare with Breyer and Korf (AAAI 2010); a run of kind `count` builds the tables on all the cores of `--node`, the variant `load` only reads them, and since `PDBBench` gives no time of the search on the cube, its time is the wall time of IDA* less that of `load` |
| `lmcut` | 94 | 0.1 | A* with LM-cut of PBeFS against that of Fast Downward on the 28 tasks of `data/planning`, for the time per expansion |
| `placement` | 721 | 1.2 | at fixed cores, on the 6 instances of Korf (HDA*[Z] and [AZ], Safe PBNF and the parallel IDA* of PBeFS, the HDA*[Z] of `hda`, the Safe PBNF of `pbnf`), on the 24-puzzle 3 and on the slowed knapsacks (work stealing): 96 cores taken 48 + 48 on two nodes (`@split`) against 96 on one, 192 with the memory interleaved (`@interleave`) against bound, the threads not pinned (`@nopin`) on 8, 96 and 192 cores, the 192 logical CPUs of one node (`@smt`) against 192 cores of two; the A/A at 96 cores of the parallel IDA* on the cube 1; and `perf stat` also at 192 cores |
| `rss` | 315 | 0.2 | the peak resident memory (`maxrss_kb`) of A* in the compact and the wide layouts against the A* of `search` on the 100 instances of Korf, once each and twice on the first 5, of kind `rss`: like the counts, it does not depend on the load, and `campaign.py counts` makes it on any machine |

With all the blocks the campaign has about 8200 runs (316 of them not
timed: the tables of the cube and the peak memory) and 17 hours more than
the runs of before. The A/A of every family comes from the 3
repetitions of each run (2 for the cube); the speedup of the parallel IDA*
on the complete iterations apart from the last one cannot be given by
these runs, since `ParallelIDAStar` counts and times only the whole search
(the counts of the complete iterations are the runs `dfs-<d-1>` and
`dfs-<d-2>`), and the 24-puzzle has no parallel IDA* in `PDBBench`.

## The protocol

Every run is a process of its own on one instance, started as

    ulimit -v <cap>; timeout --kill-after=60 <timeout> \
      numactl --physcpubind=<cores> --membind=<nodes> <program> ...

with one logical CPU per physical core, the first `t` cores of the NUMA node
`--node` for `t` up to the cores of a node and the cores of the nodes
`--nodes` beyond (`OPENBLAS_NUM_THREADS=1` and `PBEFS_PIN=1` in its
environment), except for the runs of the block `placement`, whose placement
ends with the name of its layout; a run over MPI is `mpirun --bind-to none` around one
`numactl --physcpubind --membind` per process, which binds the rank r to
the r-th of those cores (the versions of Open MPI read `--cpu-set`
differently), with the cap divided by the processes. The cap
is three quarters of the memory of a node (`--mem-gb`); the timeouts are of
the benchmark, scaled by `--timeout-scale`. The time of a run is the one
its code measures around the search, which leaves out the reading of the
instance and of the tables; the wall, user and system time of the process,
its peak memory and its exit code are kept too.

`campaign.py run` refuses to start while `~/TIMED-RUN-IN-PROGRESS` is held
by another campaign or the machine is not at rest (the other processes
keeping more than `--busy-max` cores busy over 5 s, by `/proc/stat`, or a
load average above `--load-max`), waiting at most `--wait-max` seconds;
then it writes the marker, removed at its end, and checks the machine again
before each run. During a run it counts the CPU seconds of the whole
machine that its process did not use: a run where the others kept more than
`--busy-max` cores busy is written to `disturbed.csv` instead of `sota.csv`
and made again, and after three such runs in a row, or a machine busy for
`--wait-max` seconds, or a file `STOP` in the directory of the results, the
campaign stops itself; it stops as well, with the run it is making, on
`kill <PID>` (the PID that `launch.sh` writes in `launch.pid`). A run
already in `sota.csv` is not made again, so that the same command resumes
the campaign, and `--core-offset` leaves out the first cores of the node
when they are not free; the runs of `hda` on the 24-puzzle whose output is
older than the tables that `fetch.sh` marks with `blank-ignored` (those of
before 04/12/2026, made with the tables with the blank minimized) are
moved from `sota.csv` to `stale.csv` at the start, and so made again.

Every run is repeated `--reps` times (3 by default, each in a process of
its own), and the tables give, for each code, variant and number of cores,
the median over the instances (with the interquartile interval) of the
median of its repetitions, of its time over that of PBeFS at the same cores,
and of its speedup over the sequential search of the same code; the gaps
between the repetitions of the same run give the A/A noise of the machine,
with its median and 90th percentile. One more repetition under
`perf stat` (cycles, instructions, LLC and dTLB load misses, stalled cycles,
those that the machine counts) on the first 10 instances of each benchmark,
on 1 and 96 cores, gives these counters per expansion, i.e., how much of the
time of each code goes in waiting for the memory; `perf` counts them for a
user only if `kernel.perf_event_paranoid` is at most 2 (Ubuntu sets 4), and
otherwise the campaign writes `perf events: none` in its log and skips these
repetitions.

## The campaign on dantzig

From a clone of this branch, with the results in `~/sota-campaign`:

    cd PBeFS
    JOBS=32 tools/bench/sota/fetch.sh ~/sota-campaign/work
    python3 tools/bench/sota/instances.py ~/sota-campaign/work
    tools/bench/launch.sh ~/sota-campaign/out python3 \
      tools/bench/sota/campaign.py run --work ~/sota-campaign/work \
      --out ~/sota-campaign/out --node 0 --nodes 0,1

`campaign.py reparse --out <out>` reads again the raw outputs of the runs
of PBeFS with the parsers of today and writes `sota.csv` again (the old one
kept as `sota.csv.before-reparse`), so that a parser fixed after a campaign
loses none of its runs, and `campaign.py check` then compares the costs.
`campaign.py estimate` gives the runs and a rough duration (from the
expansion rates of the papers, not from a measure, and therefore within a
factor of 2 at best), `plan` lists them, and `--only bench=...,code=...`,
`--ids <bench>=<ids>`, `--reps`, `--threads` and `--threads2` reduce them.
With the defaults (and `--clisat`), without the blocks, the timed runs are
about 90000, for about 124 hours (31 on the 15-puzzle, 26 on the cliques, 17 on the cube, 16
on the 24-puzzle, 15 on the alignments, 11 on the grids, 5 on the
incremental searches, 2 on the B&B schemes, 0.5 on the maps of Moving AI);
the counts of the cube (`campaign.py counts`, about 90
hours on one core, of which 85 for the instances 5 to 10) do not need an
idle machine, and their lines, made elsewhere with the same `--node`, are
taken as done once appended to `sota.csv` (otherwise `run` makes them
too, about 90 hours more on one core). The work directory takes about
6 GB (2.5 GB of grids, 2 GB of builds, 1.1 GB of tables), the results about
0.3 GB. The results go back by

    rsync -a dantzig.unipi.it:sota-campaign/out/ \
      ~/ext/GDrive/ricerca-pbefs/sota/
    python3 tools/bench/tables.py ~/ext/GDrive/ricerca-pbefs/sota

## The dry run

The job `sota` of the CI builds every reference code and PBeFS as above,
writes the small instances (`instances.py --small`), makes every run of the
plan on 1 and 2 cores twice (`campaign.py smoke`), and fails if a
sequential run does not solve its instance or expands a different number of
nodes when it is repeated, if two sequential runs of an instance find
different costs, if a run of PBeFS finds another cost or ends in an error,
or if a variant of a code never solves an instance; it then writes the
tables, so that neither the builds nor the parsers can make the campaign
fail. A parallel run of a reference code that ends with another cost, or
does not end, is reported without failing the job, since some of them do so
on small instances (the HDA* of Jinnai and Fukunaga on 2 threads found the
costs 40 to 46 on two random walks of the 24-puzzle of cost 36 and 40, and
crashed once); the tables count such runs apart and leave them out of the
medians.
