# HD-D* Lite at 4, 8 and 16 workers with the ties of LPA*

The runs of HD-D* Lite (protocol of D* Lite) with 4 workers or more behind
the numbers of HDLPA.tex, done again with `--ties lpa`, the default of the
paper since HD-D* Lite never takes the ties toward the larger $g$ by
default (PBeFS feature/hdlpa-ties-per-algorithm, `HDDStarLite::deep_ties_from`
= `IncrementalOptions::deep_never`, chosen on `../ties-p2/robot-05aad4f`).
The builds of the paper, 05aad4f and 5b25732, have the deep ties from 4
workers in both searches, so that every such run had them. HD-LPA* and
every other run keep their numbers. They replace, in HDLPA.tex:

- fig:ratios, the points at $p = 4$, 8 and 16 near and far from the path
  (HD-LPA* pooled with HD-D* Lite), whose numbers are in `ratios()` of
  `figures/datafigs.py`;
- tab:ratios, the rows near and far at $p = 4$ and 16;
- tab:split, the rows near and far at $p = 4$ and 16, and the numbers of
  the text after it (the shortfall of "as LPA*", the re-expansions and the
  raises undone near the path);
- section incpaths: the ranges of A* and of HDA* over our largest load
  (also in the conclusions), the measures (i) and (ii) at $p = 4$ and 16
  near and far from the path with their largest values and where they
  fall, the coalescing far from the path at 16 workers, the excess near the
  path with the repairs stopped and the restarts, the load of the runs, and
  the paragraph on lambda and gamma (protocol of D* Lite);
- the polls per expansion of the paragraph on the key window (16 workers
  far from the path) and the total work of the introduction (1.14 to 1.18
  far, 1.27 to 1.28 near).

tab:samples and fig:episode (start fixed, HD-LPA*), the least ratios of the
total work (start fixed), the whiskers far from the path, the counts of the
ties at 2 and 4 workers (`../ties-p2`, explicit ties) and the runs at
$p = 2$ (the default of 05aad4f was already the ties of LPA* in HD-D* Lite)
do not change.

Build: `../p2-deep/build-05aad4f.sh` with `ROOT=~/pbefs-lpaties`
(`r20/src` the `git archive` of 05aad4f, `r20/fetch` the `ads-src`, ADS
832fea8, and `bliss-src` of the single build, FetchContent disconnected:
nothing downloaded). Each run goes through `onebuild/run1.sh` on NUMA node 1
of fenchel.

    MOVINGAI=... ./mkjobs.sh dyn > jobs-dyn.txt
    MOVINGAI=... ./mkjobs.sh lam > jobs-lam.txt
    ./queue.sh       # ROOT=~/pbefs-lpaties: dyn one at a time, lam 4 lanes
    ../dynamic/collect.py $ROOT/runs/dyn-lpa ../rerun-r20/header.txt .
    ./merge.py ../rerun-r20/dynamic.csv ../p2-deep/dynamic-05aad4f.csv \
        > paper-runs.csv
    ./merge.py paper-runs.csv dynamic-lpa.csv > new-runs.csv
    ./allstats.py paper-runs.csv > paper.csv
    ./allstats.py new-runs.csv > new.csv
    ./compare.py paper.csv new.csv > items.csv
    ../rerun-r20/split.py new-runs.csv ../rerun-r20/episode.csv \
        frozen-split.csv frozen-split-configs.csv
    ./splitx.py frozen-split-configs.csv > as-lpa-shortfall.csv
    ./lamcombine.sh $ROOT/runs/lam-lpa lambda

(`collect.py` writes `dynamic.csv`, here renamed `dynamic-lpa.csv`; the two
merged files are not kept.) `dyn`: the 450 runs of HD-D* Lite at $p = 4$,
8 and 16 of phase B of `../dynamic/queue.sh` (30 configurations, 5
repetitions), with their names and options plus `--ties lpa`, one at a
time; `lam`: the 450 runs of HD-D* Lite at $p = 4$, 8 and 16 of
`../lambda-05aad4f` (5 configurations, 6 variants, 5 repetitions) plus
`--ties lpa`, 4 lanes. All 900 runs ended with rc 0, 29/12/2026 from 08:55
to 09:54 UTC, every episode returned the cost of A*, and every run has the
episodes of the run it replaces.

`allstats.py` gives the numbers of fig:ratios, tab:ratios and section
incpaths by the classes of `../dynamic/analyze.py`; on the runs of the
paper (`rerun-r20` with the runs of HD-LPA* at $p = 2$ of `../p2-deep`) it
gives every number of the paper, and `split.py` gives tab:split to the
last digit (`paper.csv`). `items.csv` puts the paper and the new runs side
by side. `lamcombine.sh` replaces the 450 runs in the outputs of
`../lambda-05aad4f` and runs `../lambda/collect.py` (which gives
`../lambda-05aad4f/summary.csv` byte by byte on its outputs): `lambda/`
here. Raw outputs, with `runs.log` and `queue.log` of each family, in
`raw.tar.xz`.

Load: counts only; `dyn` load average 61 to 242 (median 181) and idle
share of node 1 21.8 to 95.8 percent (median 50.5); `lam` 70 to 139 and
64.9 to 93.3 percent. Over all the threaded runs of fig:ratios and
tab:ratios: load 51 to 1809 (median 128, in the paper 125), idle 0.6 to
95.8 percent (median 70.4; in the paper 0.2 to 91.8, median 71.3).

Numbers of the paper (deep ties in HD-D* Lite from 4 workers) and new
(ties of LPA*); means over the 5 runs as in the paper:

| item | paper | new |
|---|---|---|
| fig:ratios near (i) gm, least, largest, p = 4 | 1.289, 0.810, 1.863 | 1.275, 0.810, 1.746 |
| p = 8 | 1.259, 0.926, 1.661 | 1.268, 0.926, 1.734 |
| p = 16 | 1.275, 0.981, 1.738 | 1.285, 0.981, 1.762 |
| fig:ratios near (ii), p = 4 | 2.863, 1.905, 4.713 | 2.910, 2.220, 4.713 |
| p = 8 | 5.476, 4.041, 7.914 | 5.464, 4.040, 7.914 |
| p = 16 | 9.763, 5.411, 13.74 | 9.753, 5.411, 13.74 |
| fig:ratios far (i), p = 4 | 1.146, 0.814, 1.507 | 1.137, 0.814, 1.399 |
| p = 8 | 1.147, 0.907, 1.407 | 1.148, 0.907, 1.396 |
| p = 16 | 1.150, 0.913, 1.430 | 1.161, 0.913, 1.430 |
| fig:ratios far (ii), p = 4 | 2.910, 2.159, 3.662 | 2.941, 2.351, 3.650 |
| p = 8 | 5.042, 3.384, 6.437 | 5.055, 3.384, 6.409 |
| p = 16 | 8.182, 4.107, 11.57 | 8.099, 4.107, 11.57 |
| largest (i) near, where (each run) | p = 4 Berlin\_0\_512 1 change, p = 16 ost003d 100 changes, robot | ost003d 100 changes, robot, at both |
| tab:ratios near p = 4 | 37.1, 108, 3.10, 2.7 | 37.7, 110, 3.09, 2.7 |
| tab:ratios near p = 16 | 34.7, 369, 3.86, 2.5 | 34.7, 368, 3.86, 2.7 |
| tab:ratios far p = 4 | 269, 797, 2.88, 0 | 272, 806, 2.86, 0 |
| tab:ratios far p = 16 | 208, 2241, 3.57, 0 | 205, 2218, 3.57, 0 |
| A* / load, HDA* load / load (ranges) | 56 to 2241, 19.8 to 269 | 56 to 2218, 19.8 to 272 |
| (ii) far / p, p = 4 and 16 | 0.73, 0.51 | 0.74, 0.51 |
| merged / sent, far p = 16 | 1.3 percent | 1.3 percent |
| polls per expansion, far p = 16 | 4.8 | 4.7 |
| excess near, p = 4 and 16 | 1310, 1269 | 1368, 1317 |
| of the stopped repairs | 1244, 1190 | 1273, 1234 |
| restarts per configuration; of all near episodes (percent) | 2.7, 2.5; 1.4, 1.3 | 2.7, 2.7; 1.5, 1.4 |
| tab:split near p = 4 | 2743, 4053, 1244, 54, 470, 23, 5.9, 2256 | 2743, 4111, 1273, 59, 486, 22, 7.85, 2263 |
| tab:split near p = 16 | 2743, 4011, 1190, 53, 430, 27, 6.8, 2305 | 2743, 4059, 1234, 53, 441, 26, 6.91, 2299 |
| tab:split far p = 4 | 104.9, 121.8, 0, 0.02, 17.2, 0.04, 0.01, 104.5 | 104.9, 120.8, 0, 0.01, 17.6, 0.04, 0.00, 103.2 |
| tab:split far p = 16 | 104.9, 122.4, 0, 0.01, 19.1, 0.03, 0.01, 103.3 | 104.9, 123.2, 0, 0.00, 19.4, 0.03, 0.00, 103.8 |
| shortfall of "as LPA*" near, p = 4 and 16 (of which with stopped repairs) | 487, 437 (482, 434) | 480, 444 (474, 441) |
| raises undone near, share of the excess | 23, 27; 1.8, 2.1 percent | 22, 26; 1.6, 2.0 percent |
| total work over p = 2 to 16 (introduction), far; near | 1.15 to 1.18; 1.26 to 1.29 | 1.14 to 1.18; 1.27 to 1.28 |
| lambda 1, gamma 1 uniform, gamma 1 bucket / default, robot | 0.95, 0.88, 0.92 | 0.94, 0.88, 0.91 |
| A/A of the default, robot | 0.94 to 1.07 | 0.98 to 1.03 |

Far from the path no repair is stopped with either ties, and the A/A of
the default on the maps and the digraph stays up to 1.12 (start fixed).
