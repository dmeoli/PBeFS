# The timed campaign of the paper on HD-LPA*

This folder prepares the campaign that fills the timing TODOs of
`~/GDrive/papers/HDLPA/HDLPA.tex` (section 7.5 and the TODOs of sections 7.2
and 7.3 that ask for a run on an idle machine). Nothing here has been run:
the scripts are `build.sh`, `run.sh`, `campaign.sh` and `collect.py`, with
`milp-tree.commits` (the module commits of the relaxation-based B&B, copied
from `dantzig:~/win/tree.commits`) and `pbb-base.ini` (the configuration of
the flowshop code of Gmys et al. of the count runs).

## The TODOs and the runs behind each

Line numbers of HDLPA.tex as of 27/12/2026; "loaded" is the duration of the
count campaign of `ricerca-pbefs/onebuild` on fenchel node 1 (load average
130 to 500), "at rest" the range I expect on dantzig with nothing else on
the machine (sequential runs 1 to 2 times faster, threaded ones 1 to 3
times; the lower end for the reference codes is the estimate of
`tools/bench/sota/campaign.py`, which its README says is within a factor of
2 at best). Repetitions: 2 passes for the times (the A/A), 5 for the counts
with 16 workers, as in the paper.

| line | cell | runs (name in the lists) | build | reps | loaded | at rest |
|---|---|---|---|---|---|---|
| 3504 | time to build the tables of the cube (8 edges mod 3) and to read them | `rk-tables16`: `PDBBench --puzzle rubik --file data/rubik/korf10.txt --edges 8 --enc mod3 --mode table --ids 1 --samples 1 --build 16` in an empty cache, 16 cores; `rk-load-1..3`: the same with the cache and `--mode iter --ids 1 --bound 0`, 1 core | 5b25732 | 2 + 6 | 0.16 h per build | 0.3-0.5 h |
| 3665 | idle rerun of the GAP counts with the heuristic limited to 60 s | `g-d10100-{r60,st1}`, `g-e*-{r60,st1}` (6 instances of type E): native search and ours, p = 1 | milp | 2 | 0.5 h | 0.4-0.6 h |
| 3679 | d20200 within 1800 s on an idle machine | `g-d20200-{r60,st1}`, `dblMaxTime 1800` | milp | 1 | 1 h (both at the limit) | 1 h (limit) |
| 3686 and Table 10 (6 cells) | nodes with 16 workers, 5 runs per scheme, mean and range | `k-<12 knapsacks>-{shared,stealing,affinity}16`, `g-d10100-{sh,st,af}16`, 16 cores | milp | 5 | 1.0 h | 0.4-1.0 h |
| 3717 | e10400 within 1800 s | `g-e10400-r60`; only if it closes, `g-e10400-st1` and 5 x `st16` (`milpE` in campaign.sh) | milp | 1 (5) | 0.5 h | 0.5 h, 3.5 h at most |
| Table 13 (12 cells) | type E, ours on 16 workers, mean and range of 5 | `g-<e05100..e20200>-st16`, 16 cores | milp | 5 | 0.5 h | 0.2-0.5 h |
| 4168 | the cost of a barrier with 16 threads | `bar-gw-hdlpa-{2,4,8,16}`: `AStarBench --domain lpaworld --size 51:0 --ids 1-10 --episodes 500 --change 0 --check 0 --algo hdlpa --threads p` (episodes with no change), `bar-gw-lpa-1` as baseline | 05aad4f | 5 (2) | -- | 0.1 h |
| 4334 | 15-puzzle, 100 | ours A* (`--algo astar`), ours HDA*[Z] 16; codes: `search-15md astar` (Burns et al.), `pbnf-tiles_search safepbnf-1-16-16-3360`, `hda tiles ... hdastar 16 0` (Jinnai and Fukunaga) | 5b25732, refs | 2 | 0.8 h (ours A*) | 0.4-1.3 h |
| 4335 | 24-puzzle, 4 (ids 7, 11, 10, 9) | ours IDA* (`PDBBench --heur 6666 --blank minimized --algo ida`; twice on 7 and 11 only), ours `--algo pida --threads 16`; no code of the authors (Korf and Felner's is not public, and A* or HDA* would store every node) | 5b25732 | 1-2, 2 | 4.8 h + 0.6 h | 3-6.5 h |
| 4336 | grid maps, 500 problems of 5 maps | ours A*, ours HDA*[Z] 16; HOG2 A* (`hog2 map <map> sx sy gx gy astar`), the points of `onebuild/astarsets/lists/qG.txt` | 5b25732, refs | 2 | 0.3 h per code and pass | 0.8-1.7 h |
| 4337 | planning tasks, 28 | ours A* with LM-cut, ours HDA* 16; Fast Downward a744e44 `--search 'astar(lmcut())'` (its "Search time") | 5b25732, fd | 2 | 0.05 h per code and pass | 0.1-0.2 h |
| 4338 | alignment, 10 of JiFu17 | ours A*, ours HDA*[Z] 16; `hda msa ... hdastar 16 1` (and its A* on BB12021 and BBS12016 only, to check that the parallel one is its best) | 5b25732, refs | 2 | 4 h per pass of A* | 5-11 h |
| 4339 | Rubik's cube, 10 | ours IDA* (B4a-c), ours `--algo pida --threads 16` (twice on 1-4); time = wall less the median wall of `rk-load`; no code of the authors | 5b25732 | 1 (2 on 1-4) | 72 h (IDA*) | IDA* 38-76 h, pida 3-6.5 h |
| 4340 | flowshop ta001-ta010 | ours best-first LB2 forward (`--incumbent opt`; ta005 depth-first, B4d), ours stealing 16; pbb `-t 1` and `-t 16` (`--primary-bound j --bound 0 --branch -2`, the arguments that gave the node sets of pbb equal to ours) | 5b25732, pbb | 2 (1 on ta005 sequential) | 15 h (ta005) + 1.6 h | ours 9-19 h, pbb unknown (5-20 h) |
| 4341 | DIMACS cliques, 10 | ours sequential, ours stealing 16; no code of the authors (MCR is not public; CliSAT is another algorithm, a binary to be run only if the authors want it) | 5b25732 | 2 | 0.02 h | 0.1 h |
| 4342 | knapsack and GAP | from the runs of Table 10: ours p = 1 (`stealing1`, `st1`), the native search as "codes of the authors", ours stealing 16, on the 12 knapsacks and d10100 | milp | 2 / 5 | in B1 | in B1 |
| 4359-4362 | Table 20, 4 worlds x 9 columns | the worlds of Table 17: `AStarBench --domain lpaworld --ids 1-5 --episodes 50 --runtime thread` with `--size 51:0 --change 0.006` (fig8), `--file <map> --scale 1 --changes 100 --where near:5` (Berlin_0_512, brc202d), `--rgraph 40000:3 --changes 100 --where near:5`; astar, lpa, dstarlite on 1 core; hda 16; hdlpa 2, 4, 8, 16 | 05aad4f | 2 (seq), 5 (threads) | 0.4 h | 0.2-0.4 h |

Not timing, left out: 4465 (acknowledgements) and 4626 (the seeds of the
batches of the relaxation-based B&B, a check of the files).

The text of section 7.5 also promises runs that no cell asks for: the road
graphs of the 9th DIMACS challenge with batches of cost changes and a
parallel GAA*, and the B&B schemes on the sets of section 7.2 (the
relaxation-based B&B with and without the selection by locality and the
affinity is covered by the three schemes of Table 10). They are not in the
lists; if the authors keep the sentence, the first needs a decision on the
graphs and on the parallel GAA* (`GAAStar.h` is sequential at 5b25732).

## How each cell is computed (collect.py)

- The time of a run is the one its code measures around the search:
  the column `seconds` of AStarBench, PDBBench (tiles) and
  BranchAndBoundBench, the "BranchAndXSolver = ... <t> s" line of the
  testers of SMS++, the parsers of `tools/bench/sota/campaign.py` for
  search, PBNF, hda, HOG2 and Fast Downward. It leaves out the start of the
  process, the reading of the instance and of the tables, and the
  construction of the pattern databases. On the cube PDBBench gives no time,
  so the time of IDA* and of the parallel IDA* is the wall time of the
  process less the median wall time of `rk-load` (the start and the reading
  of the tables), as the block rubik8 of `campaign.py` does. pbb: its own
  time if its output has one, otherwise the wall time (to be checked on the
  dry run).
- Table 19, seconds per instance: for each code, the mean over the instances
  solved by every code of the row of the mean of its 2 passes; "codes of the
  authors" is the code of the authors with the least such mean (its name
  goes in a footnote or in the caption); "--" where no code of the authors
  applies (24-puzzle, cube, cliques). "knapsack and GAP": the 12 knapsacks
  and d10100 together.
- A/A noise (Table 19 and Table 20): for each pair of passes of the same
  run, |t1 - t2| over their mean; the cell is the median over the pairs of
  the row (all its codes), and the 90th percentile goes in the text. A
  difference between two cells below the A/A of their row is called a tie.
- Table 20, seconds per episode: the mean of the column `seconds` over the
  episodes after the first of the 5 worlds (the clock of AStarBench at
  05aad4f, from the close of the batch of the changes to the end of the
  solve, which is the protocol of section 7.5), mean over the 2 runs of the
  sequential searches and the 5 of the threaded ones.
- Tables 10 and 13: per run, the nodes evaluated (summed over the 12
  knapsacks); the cell is the mean over the 5 runs, the range their least
  and largest.
- 4168: seconds per episode with no change, its phases per episode, and the
  seconds per phase (a barrier and its wake-up), for p = 2 to 16; the
  sentence can then say what a repair must save to pay its barriers.
- 3504: the wall time of the build in an empty cache (16 workers) and the
  median wall time of the reads.
- 3665, 3679, 3717: the counts, the status (closed, or stopped at 1800 s)
  and the time of every run, against the loaded ones (2197; 51, 87, 161,
  659, 101, 393; d20200 13867 and 13515 nodes at the limit).
- The canary (A* on the instances 12, 17, 42, 49, 79 of Korf) opens and
  closes every block: its total time, block by block, shows any drift of the
  machine between the blocks, which can be days apart.

## Protocol on dantzig

Checked read-only on 27/12/2026: 2 x AMD EPYC 9654 (96 cores each, SMT 2),
2 NUMA nodes (node 0: CPUs 0-95 and 192-287; node 1: 96-191 and 288-383),
1.5 TB of memory (about 470 GB free per node), g++ 13.3, CMake 3.28, Gurobi
13.0 in `/opt/gurobi`, `numactl` and `valgrind` installed; `/home` has 130 GB
free (97 percent used), against about 25 GB that the campaign needs. The
marker `~/TIMED-RUN-IN-PROGRESS` is held by the campaign c6 of ADS (b5, two
runs on node 0, about 2 days from 26/12 19:20 CET), and the session on
CSPBlock is queued after it (t4, about 6 h, then 166 LBBD jobs). The
waiter of the full campaign of `tools/bench/sota` (`~/sota-campaign`, 124
h) has been waiting for its go file since 08/12; the two campaigns cannot
run together.

- Builds (`build.sh`), in `$TROOT` (default `~/hdlpa-timings`), each with its
  own `FETCHCONTENT_BASE_DIR`, `ulimit -v`, `timeout`, `numactl -N 1 -m 1`,
  `OPENBLAS_NUM_THREADS=1`, `-j 32`, and nothing downloaded: every source is
  copied beforehand into `$TROOT/src` (or is a folder already on dantzig),
  and FetchContent is fully disconnected, so that a missing source stops its
  part with the name of the file instead of being fetched. PBeFS 5b25732
  (the commit of the counts, built as the reference codes: Release, `-O3
  -march=native -DNDEBUG`, static; AStarBench, PDBBench,
  BranchAndBoundBench) and PBeFS 05aad4f (AStarBench), from one bundle of
  the local repository, `src/pbefs-hdlpa.bundle` (the branch hdlpa-5b25732
  and the tag hdlpa-counts-05aad4f, which keeps 05aad4f since the branch
  feature/hdlpa-frozen-counter is gone), with ADS 832fea8
  (`src/ads-832fea8.bundle`) and bliss 0.77 (`src/bliss-0.77.zip`, the
  archive of the count build of fenchel, checked by the sha256 that the
  CMakeLists.txt of PBeFS pins); the relaxation-based B&B (umbrella 693162d
  with `milp-tree.commits`, unpacked from the git archives
  `src/milp/<module>-<commit>.tar.gz` made from the local checkouts, against 5b25732, ADS 832fea8 and FastFlow
  d476f66, `src/fastflow-d476f66.tar.gz`, the master of FastFlow that the
  core fetches, LEMON of `~/abLEMON`, as `onebuild/rerun-r20/milp-*.sh`);
  the reference codes copied from `$REFS_FROM` (default
  `~/pbefs-sota-slides/work`, built by `tools/bench/sota/fetch.sh` on
  2026-12-02 with g++ 13.3, `-O3 -march=native -DNDEBUG`, jemalloc 5.3.0, at
  the commits of `refs.txt`, which `build.sh` checks against its
  `bin/VERSIONS`; pbnf finds jemalloc by the RUNPATH of that folder, which
  has to stay); Fast Downward a744e44 (the commit of the counts, by its
  `build.py`, from `src/fd-a744e44.bundle`, made from the clone of
  fenchel); pbb c94bfd0 (its CMake Release, from a clone in `src/pbb` or a
  bundle `src/pbb-c94bfd0.bundle`, neither of which exists yet); the 7 maps
  of Moving AI (`src/maps`, from `~/movingai` of fenchel, checked by their
  sha256); the 10 DIMACS graphs (brock200_1 from `data/dimacs` of PBeFS,
  the other 9 from `src/dimacs`, as `.clq` or `.clq.b`, not there yet).
  Each block makes the builds it needs before its runs (B1: pbefs, pbefs05,
  milp, maps; B2: pbefs, refs, fd, pbb, maps, dimacs; B3: pbefs, refs; B4d:
  pbefs, pbb), so that B1 does not wait for pbb. About 2 to 3.5 hours in
  all, under the marker (no timed run of others may overlap a build).
- Each run (`run.sh`): one process, alone on the machine; before it, the
  whole machine must keep at most 2 CPUs busy over 1 s (`/proc/stat`, never
  the processes), at the start of a block over 10 minutes with a load
  average below 2; the threads on the first p physical cores of node 1 (no
  SMT sibling, `numactl --physcpubind --membind=1`, `PBEFS_PIN=1`),
  `ulimit -v` and `timeout` per run (in the lists), `/usr/bin/time` for the
  wall, user and system time and the peak memory. During the run the CPUs
  kept busy by the other processes are measured (all the busy time of the
  machine less that of the run): above 2 the run is set aside
  (`disturbed.log`) and made again, and the campaign stops after 3 in a row.
  The load average and the busy CPUs before, and the load average after,
  are in `runs.log`.
- The queue of dantzig: `campaign.sh run` first waits for
  `$QUEUE_AFTER` (default `~/queue/ec-bds.done`, the end of the session
  before it), then for the marker `~/TIMED-RUN-IN-PROGRESS` to be absent,
  and writes it atomically (noclobber) with the text "Sessione pbefs
  interrotta (HDLPA timings): campaign.sh pid ... blocks ..."; at every
  exit (the end, a failed build, `$TROOT/STOP`, 3 disturbed runs, INT, TERM,
  HUP) it removes the marker if it is still ours and then touches
  `$QUEUE_DONE` (default `~/queue/pbefs-hdlpa.done`), in this order, since
  the next session takes the marker as soon as that file appears. A signal
  that arrives during a run is served when the run ends. Both files are
  disabled by an empty value (`QUEUE_AFTER= QUEUE_DONE=`), as for the
  blocks B4 placed later in the gaps of the other campaigns. `$TROOT/STOP`
  stops it between two runs, and the same command resumes it (a run in
  `runs.log` is not made again).
- Launch, after the review (the copies into `src/` are done, 30/12; pbb and
  the 9 DIMACS graphs still need a download, which is not allowed yet):

      # done on 30/12: src/ of dantzig:~/hdlpa-timings holds the bundles
      # pbefs-hdlpa, ads-832fea8, fd-a744e44, bliss-0.77.zip,
      # fastflow-d476f66.tar.gz, milp/ (34 archives) and maps/ (7 maps)
      # still to do, once the downloads are allowed (on the local machine):
      #   git clone https://github.com/jangmys/pbb.git pbb && git -C pbb checkout c94bfd0
      #   rsync -a pbb/ meoli@dantzig.unipi.it:hdlpa-timings/src/pbb/
      #   for g in brock200_2 brock200_3 brock200_4 hamming8-4 keller4 MANN_a27 \
      #            p_hat300-1 p_hat300-2 p_hat300-3; do
      #     curl -fsSLO http://archive.dimacs.rutgers.edu/pub/challenge/graph/benchmarks/clique/$g.clq.b; done
      #   scp *.clq.b meoli@dantzig.unipi.it:hdlpa-timings/src/dimacs/
      rsync -a ~/smspp-wt/pbefs-exp/experiments/hdlpa/ meoli@dantzig.unipi.it:hdlpa-timings/exp/
      ssh meoli@dantzig.unipi.it 'cd hdlpa-timings && TROOT=$PWD EXP=$PWD/exp \
        setsid nohup exp/timings/campaign.sh run B1 B2 B3 > campaign.out 2>&1 < /dev/null &'

  and at the end `collect.py $TROOT <out>` on dantzig (or on a copy of
  `runs/`), then `rsync` of `runs/` (without the large `.out` of the
  episodes) into this folder.

Things to check on the first minutes (a dry run of each list with
`--ids` reduced is not in the scripts; I suggest launching B1 first and
reading its first lines): that the copy of `$REFS_FROM` leaves
`search-15md`, `pbnf-tiles_search`, `hda`, `hog2` in `refs/bin` and the
instances of Burns in `refs/inst/tiles15/burns` (`build.sh` checks that they
exist); that hda reads `data/msa/papers/*.tfa` and finds
`refs/inst/msa/PAM250`; what pbb prints as its time; that the testers of
SMS++ time `compute()` only; that `--change 0` gives episodes with no
change and nonzero phases.

## The machine and what the numbers leave out (for section 7.5)

dantzig, 2 x AMD EPYC 9654, Ubuntu 24.04, g++ 13.3, the threads on one NUMA
node, one run at a time on an otherwise idle machine. Of course, a run on 1
core gets a higher boost clock than one on 16 cores: the frequency cannot be
fixed without root, and the sentence of the setup should say so. PBeFS is
built for the times with the flags of the reference codes, `-O3
-march=native -DNDEBUG`, and not with those of the counts (decision 5
below, and `build.sh`).

## Estimate

The builds take 2 to 3.5 hours and the timed blocks, one run at a time, B1
(Table 20, the barrier, Tables 10 and 13 and the text TODOs of the
relaxation-based B&B) 3.5 to 5.5 hours (8.5 if e10400 closes), B2 (the short
rows of Table 19 and the tables of the cube) 4 to 11, B3 (alignments,
parallel IDA* on the cube, IDA* on the 24-puzzle) 10 to 23, and B4a to B4d
(IDA* on the 10 cubes and ta005, ours and pbb, the only sequential runs of
more than a few hours) 50 to 106, i.e., 70 to 150 hours in all, about 105 in
the middle of the ranges (4.5 days), of which about 75 for B4. The campaign
splits into blocks that each run under the marker on their own and
resume where they stopped: B1 to B3 (about 20 to 40 hours) give every cell
but the sequential cube and ta005, and B4a (8 to 17 hours), B4b (13 to 27),
B4c (16 to 32) and B4d (12 to 30) can then be placed in the gaps of the
other campaigns of dantzig, each starting with its own idle check and
canary. Running the sequential cubes several at once, one per CCD of node 1,
would bring B4 down to about one day, but they compete for the memory
bandwidth (the tables are 1 GB), so I would not do it for the paper unless
an A/A of a cube alone against the same cube among the others shows a gap
below the noise.

## Decisions on the open points (27/12)

1. 05aad4f goes to dantzig in a bundle, from the local tag
   hdlpa-counts-05aad4f (the branch feature/hdlpa-frozen-counter is gone).
2. Times of PDBBench on the cube: process time minus a table-only run, as
   in the rubik8 block of the sota campaign.
3. Caption of tab:timings2: "A* or IDA*" (IDA* on the 24-puzzle and the
   cube), fixed in the paper.
4. Cells as proposed: the fastest code of the authors with its name in a
   note; "--" where no public code exists; knapsack and GAP together.
5. The timing builds of PBeFS use the flags of the reference codes
   (-march=native, -O3, same compiler), so that the comparison is fair;
   the count builds stay as they are, and the setup says so.
6. The setup states that the clock frequency is not pinned (no root) and
   that a run on 1 core may get more turbo than one on 16.
7. Runs promised by section 7.5 without a cell (parallel GAA* on DIMACS
   road graphs, the B&B schemes on the sets of 7.2) are dropped from the
   text, not added: no table reports them.
8. First minutes of B1: check that pbb prints its own time and that
   --change 0 gives episodes without changes; otherwise process time.
9. The runs of tab:knapgap log, for each primal recovery, whether it
   stopped on dblMaxTime (1 s), so that the TODO on type E can be closed.
