# Rerun of section 7.3 on the rebased frozen-counter branch (round 20)

Build: PBeFS 05aad4f (feature/hdlpa-frozen-counter rebased on origin/main
920e22e, which brings the fixed `bb_merge_objective` of aa1d56f; the
branch commit 4df1f34 was dropped in the rebase, since main has the same
change as 67d4d98), on fenchel in a folder of its own, with the flags of
`onebuild/build.sh` (CMake Release, `-O3 -DNDEBUG -g1`, g++ 13.3, static,
no MPI, Sylvan or FastFlow, ADS 832fea8 and bliss as pinned by the
repository, `FETCHCONTENT_BASE_DIR` of its own) plus the tests, `-j 16` on
node 1. `ctest -C Release`: 170 of 170 tests passed. Plan: exactly
`onebuild/dynamic/queue.sh` through `onebuild/run1.sh` (node 1,
`MARKER=~/TIMED-RUN-IN-PROGRESS`, `MOVINGAI=~/movingai`), i.e., the
families dynamic (fig:ratios, tab:ratios, tab:samples), episode
(fig:episode, callgrind on one thread) and the setting of KoLF04; all 2657
runs ended with rc 0, from 14:11 to 19:55 UTC of 26/12. Counts only, no
timing. `collect.py` is the fixed one (b88b317 of the experiments branch),
which keeps frozen, matched, excess_beyond, excess_reexpanded and
excess_lowered; `header.txt` is the header of the lpaworld lines of this
build.

Load (load average and idle share of node 1, before and after each run,
from `runs-dynamic.log`): threaded runs of dynamic load 51 to 1809 (median
122), idle 0.2 to 91.8 percent (median 72.3); episode (gw-*, cg-*) load 100
to 840 (median 120), idle 8.4 to 89.9 percent (median 68.3); KoLF04 load
109 to 135, idle 84.4 to 89.7 percent. The node was thus far less loaded
than in the first campaign (median idle 7.85 percent, 7.5 before the runs
and 8.1 after) and in the rerun on 33acca4 (21.5 percent).

## Result

- Sequential counts: identical cell by cell to those of 33acca4 (and so of
  5b25732): dynamic.csv 156 of 156 rows with p = 1, episode.csv 40 of 40,
  kolf.csv 3 of 3; no episode has a cost different from A* in any of the 5
  repetitions (83925 episodes of the incremental searches and 159690 with A*
  and HDA* per repetition).
- Threaded counts: `diff-dynamic.csv` gives, for the 178 numbers of the
  family, the paper, 5b25732, 33acca4 and this build, with the relative
  change of the mean and whether the ranges of the 5 repetitions overlap.
  Against 33acca4, 6 numbers with a range have ranges disjoint from those of
  33acca4 (marked below), all of them within 8.3 percent; the others that
  move by more than 1 percent do so within overlapping ranges, or are single
  values of threaded runs (the gridworld points of fig:ratios, the least and
  largest worlds of fig:episode, the callgrind runs). The ranges are much
  narrower than in both earlier campaigns, e.g., brc202d HD-LPA* total
  5979 [5956, 6007] against 6021 [5906, 6261] and 6762 [6319, 7198], which
  goes with the lighter load. Among the disjoint ones, three are HDA*, whose
  code changed between 8dfc933 and 05aad4f only in the rethrow of the
  exception of a callback (b9f9e91), so that they too move with the
  interleaving and not with the code; the HD-LPA* code is that of 33acca4
  plus the same rethrow and the doc. The numbers of the paper that come from
  5b25732 (e.g., near p = 16 (ii) min 3.84 [2.61, 4.55]) are now 5.41 [4.60,
  5.68], as on 33acca4.
- The row "A* from scratch, Ir per episode / LPA*" (6.99, the 7.0 of the
  text, i.e., instructions per expansion times expansions per episode, as
  for HD-LPA*) replaced in round 32 the row "Ir of the repair / LPA*"
  (6.82), which divides the instructions of all the repairs, the first
  search of each world included; the latter stays as a row of its own,
  with no number of the paper. Both keys are new, so that their columns
  5b25732 and 33acca4 are empty.
- The excess near the path is smaller than on 33acca4 at p = 16 (1269
  [1254, 1284] against 1414 [1282, 1490] expansions per episode, ranges
  overlapping), and so are HD reexpanded and beyond.
- The rows "coalescing merged/sent %", here and in
  `../rerun-33acca4/dynamic/diff-dynamic.csv`, are merged / sent, since
  sent counts the merged messages too (05aad4f,
  `HDLPAStar::Worker::send()`); `coalescing.py` recomputes them from the
  three `dynamic.csv` and fails if a row differs (`--fix` rewrites them).

Numbers that change by more than 1 percent against 33acca4, or whose ranges
are disjoint from those of 33acca4 (the split rows are in the next
section; every row in `diff-dynamic.csv`):

| where | row | column | paper | 5b25732 | 33acca4 | new | new/33acca4 - 1 |
|---|---|---|---|---|---|---|---|
| fig:ratios | near p=4 | (i) total work min | 1.01 | 0.8876 [0.8333, 0.9211] | 0.8842 [0.8043, 0.9282] | 0.8097 [0.6611, 0.915] | -8.4% |
| fig:ratios | near p=4 | (i) total work max | 7.79 | 1.881 [1.677, 2.178] | 1.786 [1.671, 1.966] | 1.863 [1.765, 1.99] | +4.3% |
| fig:ratios | near p=4 | (ii) seq/load min | 0.51 | 1.872 [1.506, 2.181] | 2.075 [1.839, 2.212] | 1.905 [1.764, 2.032] | -8.2% |
| fig:ratios | near p=4 | (ii) seq/load max | 3.69 | 4.302 [4.08, 4.58] | 4.343 [4.14, 4.728] | 4.713 [4.194, 5.547] | +8.5% |
| tab:ratios | near p=4 | restarts % | 4.9 | 2.544 [2.476, 2.774] | 2.574 [2.513, 2.65] | 2.671 [2.569, 2.919] | +3.8% |
| text sec:incpaths | near p=4 | coalescing merged/sent % | 3 | 5.583 [5.515, 5.631] | 5.562 [5.522, 5.588] | 5.501 [5.442, 5.579] | -1.1% |
| fig:ratios | near p=16 | (i) total work gm | 1.97 | 1.372 [1.301, 1.454] | 1.303 [1.274, 1.324] | 1.275 [1.261, 1.306] | -2.1% |
| fig:ratios | near p=16 | (i) total work min | 1.03 | 0.8976 [0.8296, 0.9576] | 0.9536 [0.9285, 0.9836] | 0.9813 [0.9527, 1.002] | +2.9% |
| fig:ratios | near p=16 | (i) total work max | 7.78 | 2.191 [1.725, 2.869] | 1.776 [1.718, 1.883] | 1.738 [1.71, 1.815] | -2.1% |
| fig:ratios | near p=16 | (ii) seq/load gm | 6.63 | 8.818 [8.276, 9.493] | 9.429 [9.152, 9.762] | 9.763 [9.565, 9.892] | +3.5% |
| fig:ratios | near p=16 | (ii) seq/load min | 1.99 | 3.843 [2.61, 4.545] | 5.123 [4.554, 5.641] | 5.411 [4.603, 5.678] | +5.6% |
| fig:ratios | near p=16 | (ii) seq/load max | 11.2 | 14.75 [14.04, 15.78] | 14.1 [13.88, 14.35] | 13.74 [13.38, 14.3] | -2.5% |
| tab:ratios | near p=16 | HDA* / load | 71 | 34.56 [33.1, 36.02] | 35.08 [34.69, 35.46] | 34.72 [34.2, 35.04] | -1.0% |
| tab:ratios | near p=16 | A* / load | 250 | 333 [312.5, 358.4] | 356.1 [345.6, 368.6] | 368.6 [361.2, 373.5] | +3.5% |
| tab:ratios | near p=16 | restarts % | 4.6 | 1.952 [1.489, 2.517] | 2.335 [2.124, 2.563] | 2.514 [2.391, 2.577] | +7.7% |
| text sec:incpaths | near p=16 | coalescing merged/sent % | 1 | 1.618 [1.551, 1.686] | 1.553 [1.513, 1.597] | 1.493 [1.473, 1.518] | -3.9% |
| fig:ratios | far p=4 | (i) total work min | 1.04 | 0.8522 [0.8097, 0.8892] | 0.8053 [0.7606, 0.8235] | 0.8135 [0.7614, 0.8613] | +1.0% |
| fig:ratios | far p=4 | (i) total work max | 1.42 | 1.572 [1.382, 2.055] | 1.463 [1.386, 1.589] | 1.507 [1.405, 1.795] | +3.0% |
| fig:ratios | far p=4 | (ii) seq/load min | 2.32 | 2.102 [1.664, 2.326] | 2.278 [2.039, 2.354] | 2.159 [1.611, 2.328] | -5.2% |
| tab:ratios | far p=4 | HDA* / load | 556 | 267.3 [257.5, 272.4] | 273.4 [272.3, 275.5] | 269.3 [262.6, 273.1] | -1.5% |
| text sec:incpaths | far p=4 | coalescing merged/sent % | 3 | 4.149 [3.943, 4.353] | 4.043 [4.028, 4.068] | 3.96 [3.869, 4.046] | -2.0% |
| fig:ratios | far p=16 | (i) total work gm | 1.18 | 1.186 [1.167, 1.203] | 1.171 [1.156, 1.186] | 1.15 [1.144, 1.157] | -1.8% |
| fig:ratios | far p=16 | (i) total work min | 1.04 | 0.8356 [0.8108, 0.8747] | 0.8843 [0.757, 1.008] | 0.9132 [0.8748, 0.9932] | +3.3% |
| fig:ratios | far p=16 | (i) total work max | 1.45 | 1.515 [1.419, 1.607] | 1.526 [1.417, 1.649] | 1.43 [1.42, 1.446] | -6.3% |
| fig:ratios | far p=16 | (ii) seq/load gm | 8.0 | 7.707 [7.48, 7.921] | 7.945 [7.728, 8.115] | 8.182 [8.127, 8.218] | +3.0% (disjoint) |
| tab:ratios | far p=16 | HDA* / load | 688 | 217.3 [205.6, 227.3] | 211.7 [206.5, 216.9] | 207.5 [206.4, 210.6] | -2.0% |
| tab:ratios | far p=16 | A* / load | 2190 | 2111 [2049, 2169] | 2176 [2116, 2222] | 2241 [2226, 2251] | +3.0% (disjoint) |
| text sec:incpaths | far p=16 | coalescing merged/sent % | 1 | 1.425 [1.355, 1.473] | 1.368 [1.31, 1.412] | 1.308 [1.279, 1.323] | -4.4% |
| tab:ratios | gridworlds p=16 | hda | 54 | 21.34 [20.11, 22.93] | 20.75 [20.19, 21.7] | 19.85 [19.39, 20.18] | -4.3% (disjoint) |
| tab:ratios | gridworlds p=16 | astar | 38 | 49.97 [42.43, 57.19] | 54.11 [44.96, 57.51] | 55.6 [54.63, 56.27] | +2.8% |
| text sec:incpaths | HDA*/load | largest | 688 | 217.3 [205.6, 227.3] | 211.7 [206.5, 216.9] | 207.5 [206.4, 210.6] | -2.0% |
| text sec:incpaths | Berlin fixed 1:near p=4 | (i) 7.79 | 7.79 | 0.8907 [0.8333, 0.9278] | 0.8853 [0.8043, 0.9282] | 0.8097 [0.6611, 0.915] | -8.5% |
| tab:samples | gridworld fig8 | HDA* load | 264 | 60.452 [47.936, 83.164] | 51.3888 [46.884, 66.84] | 46.7984 [46.336, 47.42] | -8.9% |
| tab:samples | gridworld fig8 | HD-LPA* total | 23.5 | 17.8224 [16.528, 20.02] | 17.5392 [16.448, 18.916] | 17.0856 [16.876, 17.256] | -2.6% |
| tab:samples | Berlin_0_512 | HDA* load | 16795 | 6078.55 [5853.03, 6574.85] | 5835.74 [5752.2, 5909.43] | 5769.95 [5757.45, 5790.22] | -1.1% |
| tab:samples | Berlin_0_512 | HD-LPA* total | 37685 | 27661.8 [26963.1, 29688.8] | 26507.2 [25886.8, 27441.7] | 26087.2 [25593.2, 26905.9] | -1.6% |
| tab:samples | Berlin_0_512 | HD-LPA* load | 2420 | 1822.11 [1753.29, 2009.66] | 1729.92 [1681.98, 1789.3] | 1697.92 [1666.53, 1749.27] | -1.8% |
| tab:samples | brc202d | HDA* load | 6359 | 3263.54 [2848.05, 3680.9] | 2852.68 [2768.2, 2976.24] | 2750.81 [2742.74, 2759.9] | -3.6% (disjoint) |
| tab:samples | brc202d | HD-LPA* load | 467 | 469.027 [437.02, 500.74] | 409.46 [402.08, 427.456] | 402.682 [400.928, 404.704] | -1.7% |
| tab:samples | random digraph | HDA* load | 5548 | 1272.88 [1181.63, 1526.59] | 1267.01 [1192.13, 1464.36] | 1162.05 [1157.42, 1166.91] | -8.3% (disjoint) |
| tab:samples | random digraph | HD-LPA* total | 6547 | 4904.83 [4604.24, 5240.85] | 4748.65 [4595.47, 5086.29] | 4600.22 [4586.92, 4621.1] | -3.1% |
| tab:samples | random digraph | HD-LPA* load | 448 | 365.034 [323.532, 421.472] | 342.394 [322.38, 393.688] | 321.765 [320.852, 323.496] | -6.0% |
| fig:episode(a) | HD-LPA* p=4 | least world | 1.3 | 1.1776 | 1.2076 | 1.2504 | +3.5% |
| fig:ratios | gridworld p=4 (8 worlds) | (i) gm | 1.10587 | 1.11277 | 1.11423 | 1.09973 | -1.3% |
| fig:ratios | gridworld p=4 | (i) max | 1.17241 | 1.18406 | 1.21877 | 1.15939 | -4.9% |
| fig:ratios | gridworld p=4 | (ii) gm | 2.74785 | 2.73299 | 2.72868 | 2.75976 | +1.1% |
| fig:ratios | gridworld p=4 | (ii) min | 2.46705 | 2.44225 | 2.29343 | 2.48297 | +8.3% |
| fig:ratios | gridworld p=4 hollow world 1 | (i) | 1.08484 | 1.1557 | 1.17256 | 1.09327 | -6.8% |
| fig:ratios | gridworld p=4 hollow world 1 | (ii) | 2.509 | 2.40509 | 2.38656 | 2.49441 | +4.5% |
| fig:ratios | gridworld p=4 hollow world 5 | (i) | 1.95514 | 1.83427 | 1.881 | 1.94766 | +3.5% |
| fig:ratios | gridworld p=4 hollow world 5 | (ii) | 1.50563 | 1.57972 | 1.54179 | 1.5 | -2.7% |
| fig:episode(a) | HD-LPA* p=16 | expansions/ep | 24.4 | 25.26 [24.32, 27.94] | 24.46 [24.25, 24.79] | 25.01 [24.8, 25.39] | +2.2% (disjoint) |
| fig:episode(a) | HD-LPA* p=16 | least world | 1.2 | 1.368 | 1.2676 | 1.3588 | +7.2% |
| fig:episode(a) | HD-LPA* p=16 | largest world | 57.7 | 59.3992 | 58.1936 | 59.3452 | +2.0% |
| fig:ratios | gridworld p=16 (8 worlds) | (i) gm | 1.07835 | 1.11919 | 1.08987 | 1.10713 | +1.6% |
| fig:ratios | gridworld p=16 | (i) min | 1.02676 | 1.06768 | 1.02496 | 1.05032 | +2.5% |
| fig:ratios | gridworld p=16 | (ii) gm | 6.58675 | 6.41239 | 6.56496 | 6.48403 | -1.2% |
| fig:ratios | gridworld p=16 | (ii) max | 7.97277 | 7.73339 | 7.9057 | 7.80938 | -1.2% |
| text sec:incpaths | gridworld p=16 | (i) gm per rep | 1.08 | 1.119 [1.079, 1.224] | 1.089 [1.074, 1.126] | 1.107 [1.099, 1.118] | +1.7% |
| fig:ratios | gridworld p=16 hollow world 1 | (ii) | 5.10531 | 4.95115 | 5.03159 | 4.90325 | -2.5% |
| fig:ratios | gridworld p=16 hollow world 5 | (i) | 1.88287 | 2.13084 | 1.97445 | 2.11651 | +7.2% |
| fig:ratios | gridworld p=16 hollow world 5 | (ii) | 3.16568 | 2.92883 | 3.00562 | 2.88669 | -4.0% |
| text sec:incpaths | callgrind HD-LPA* p=4 | expansions/ep | 98.7 | 97.671 | 94.4404 | 97.1314 | +2.9% |
| text sec:incpaths | callgrind HD-LPA* p=16 | expansions/ep | 87.8 | 92.1818 | 85.143 | 94.582 | +11.1% |
| fig:episode(b) | cg-hdlpa16 | Ir per expansion of the repair | 11545 | 11860.8 | 12053.5 | 11588.3 | -3.9% |
| text sec:incpaths | cg-hdlpa16 | polls % of the repair | 38 | 41.3753 | 68.0294 | 66.9 | -1.7% |
| text sec:incpaths | HD-LPA* p=16 | Ir per episode / LPA* | 3.5 | 3.60682 | 3.5662 | 3.5182 | -1.4% |
| text sec:incpaths | HD-LPA* p=16 | Ir per episode / LPA* without polls | 2.2 | 2.11449 | 1.14014 | 1.16452 | +2.1% |

## Split of the expansions (`frozen-split.csv`, `frozen-split-configs.csv`)

The six counters split the expansions of each episode exactly: expanded =
aborted_work + excess_beyond + excess_reexpanded + frozen + excess_lowered
+ matched holds in every run (residual 0 up to rounding of the means).
`frozen-split.csv` gives, per set (near and far over the 29 and 17
configurations of fig:ratios, the gridworld of fig:episode over 10 worlds)
and p, the arithmetic mean over the configurations of the means per episode,
then mean and range over the 5 repetitions, with seq_expanded (LPA* or D*
Lite), the excess (expanded - seq_expanded), matched - seq_expanded, and the
share of each class in the excess; `frozen-split-configs.csv` has one row
per configuration and repetition. Expansions per episode, mean of 5
repetitions:

    set        p   seq     HD      excess  matched  aborted  beyond  reexp.  frozen  lowered
    near       4   2742.6  4052.5  1309.9  2255.7   1243.6   53.8    470.1   23.4    5.9
    near      16   2742.6  4011.2  1268.6  2305.3   1189.7   52.6    429.9   26.8    6.8
    far        4    104.9   121.8    16.8   104.5      0.0    0.02    17.2    0.04    0.01
    far       16    104.9   122.4    17.5   103.3      0.0    0.01    19.1    0.03    0.01
    gridworld  4     22.78   24.89    2.12   20.33     0.0    1.54     2.76   0.14    0.12
    gridworld 16     22.78   25.01    2.24   20.43     0.0    1.43     2.90   0.14    0.11

(aborted = aborted_work, beyond = excess_beyond, reexp. = excess_reexpanded,
lowered = excess_lowered.) The raises undone (frozen) are 27 expansions per
episode near the path at p = 16, 2.1 percent of the excess (1.8 at p = 4);
the excess near the path is the work of the repairs stopped by their budget
(aborted_work, 94 percent of the excess at p = 16) plus the reexpansions
other than the lowering after a raise (34 percent), and matched falls short
of the expansions of LPA* by 437 per episode, i.e., the restarts that follow
a stopped repair do less than the repairs of LPA*; far from the path the
excess is the reexpansions alone. With p = 2 near the path: 1666 excess,
aborted_work 1306, excess_reexpanded 639, frozen 12.7.

## d20200 (`d20200.csv`, `runs-milp.log`)

The run of l. 3363-3365 of the paper that the single build had not made
(README-milp.md, "Not rerun"): GeneralizedAssignmentBlock_test on
d20200 of YaIG06 with the configs of the d10100 rows,
`A-bxpennode-r60-full.txt` (the native search) and
`A-bxpennode-st1-full.txt` (our search on one worker), `-v 2`, timeout 2400
s under `ulimit -v` 32 GB, on the tree of `build-milp-old` (umbrella
693162d with the modules of `tree.commits`) built against PBeFS 5b25732 and
ADS 832fea8, i.e., the build of tab:milp. Both stop at dblMaxTime 1800 s
without closing the gap: the native search with [12231.759, 12262] after
13867 nodes, ours with [12231.755, 12262] after 13515 nodes. The sentence
"did not solve it to optimality in our runs" therefore holds on the single
build, with the time limit of 1800 s and node 1 at load 88 to 134, idle 71
to 86 percent; the limit is of wall clock, so the counts at the stop depend
on the machine.

## Files

`dynamic.csv`, `episode.csv`, `kolf.csv`, `episode-cg-split.csv` (the
outputs of collect.py and cgsplit.py), `diff-dynamic.csv`,
`frozen-split.csv`, `frozen-split-configs.csv`, `d20200.csv`, `header.txt`,
`runs-dynamic.log`, `runs-milp.log`, `queue-dynamic.log`; the scripts of
this rerun (`build-r20.sh`, `milp-src.sh`, `milp-build.sh`, `go-dynamic.sh`,
`go-d20200.sh`, with `ROOT=~/pbefs-r20`), `split.py` and `diff4.py` (in
`experiments/hdlpa/onebuild/rerun-r20`); `raw-r20.tar.xz` (only in
`ricerca-pbefs/onebuild/rerun-r20`, 28 MB) holds the raw outputs of every
run (`.out`, `.err`, the callgrind files), the logs of the build, of ctest
and of the MILP build; `raw-small.tar.xz` (in
`experiments/hdlpa/onebuild/rerun-r20`) the same without the `.out` of
dynamic and episode.
