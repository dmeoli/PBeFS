# HD-LPA* at 2 workers with the deep ties

The reruns of HD-LPA* (start fixed) at $p = 2$ with the ties toward the
larger $g$ (`--ties deep`), which the threshold per search of PBeFS
(feature/hdlpa-ties-per-algorithm: `Ties::automatic` deep from 2 workers
in `HDLPAStar`, from 4 in `HDDStarLite`, chosen on `onebuild/ties-p2`)
makes the default at every number of workers of the paper. HD-D* Lite and
every other run keep their numbers. They replace, in HDLPA.tex:

- fig:ratios, the points at $p = 2$ near and far from the path (HD-LPA*
  pooled with HD-D* Lite, whose runs are those of `rerun-r20`);
- section incpaths, the least ratio of the total work at $p = 2$, the
  share of the messages merged at 2 workers near the path (the top of
  "1.3 to 11.0 percent" and the "22 percent" of one configuration), the
  polls per expansion at 2 workers near the path (the bottom of "0.38 to
  4.8", in the paragraph on the key window), and the numbers of the
  paragraph on lambda and gamma with the start fixed, which pool 2, 4, 8
  and 16 workers (and the same numbers in the explanations of the
  checklist).

No table of the paper has a column at $p = 2$ (tab:ratios and tab:samples
give 4 and 16, or 16), and fig:episode and the gridworlds of fig:ratios
have no run at $p = 2$.

Builds. fig:ratios and the other counts of section incpaths come from PBeFS
05aad4f (`rerun-r20`), whose build is no longer on fenchel, so the runs
`dyn` ran twice: on 05aad4f, built again by `build-05aad4f.sh` (the flags of
`onebuild/build.sh`, AStarBench only, ADS 832fea8 and bliss copied from the
single build, FetchContent disconnected), whose numbers are those for the
paper, and on the single build 5b25732 (`BUILD` = its `build/`, read only),
for the record. The runs `lam` ran on 5b25732, the build of
`onebuild/lambda`; in the paper they are replaced by `../lambda-05aad4f`,
all the runs of `onebuild/lambda` on 05aad4f. Both builds have `--ties`.

Protocol. `dyn`: the 160 runs of HD-LPA* at $p = 2$ of phase B of
`dynamic/queue.sh` (32 configurations with the start fixed, 5
repetitions), with their names and options plus `--ties deep`, one at a
time; `lam`: the 210 runs of HD-LPA* at $p = 2$ of `lambda/mkjobs.sh` (7
configurations, 6 variants, 5 repetitions) plus `--ties deep`, 4 lanes as
`lambda/run.sh`. Each run goes through `onebuild/run1.sh` on NUMA node 1 of
fenchel.

    MOVINGAI=... ./mkjobs.sh dyn > jobs-dyn.txt
    MOVINGAI=... ./mkjobs.sh lam > jobs-lam.txt
    ROOT=... ./build-05aad4f.sh
    ./queue.sh     # ROOT=~/pbefs-p2deep, MARKER=~/TIMED-RUN-IN-PROGRESS
    ../dynamic/collect.py $ROOT/runs/dyn-05aad4f ../rerun-r20/header.txt .
    ../dynamic/collect.py $ROOT/runs/dyn-5b25732 ../dynamic/header.txt .
    ./lamcombine.sh $ROOT/runs/lam-5b25732 lambda
    ./compare.py p2-items.csv

(`collect.py` writes `dynamic.csv`, here renamed `dynamic-05aad4f.csv` and
`dynamic-5b25732.csv`.) All 530 runs ended with rc 0, 28/12/2026 from
20:56 to 21:42 UTC, and every episode returned the cost of A*.
`p2stats.py` gives the numbers of the paper at $p = 2$ by the classes of
`dynamic/analyze.py` (it gives those of `rerun-r20/dynamic.csv` to the
last digit), with the runs of HD-LPA* at $p = 2$ replaced by the reruns;
`compare.py` puts the ties of LPA* and the deep ones side by side on both
builds (`p2-items.csv`). `lamcombine.sh` replaces the 210 runs in the
outputs of `onebuild/lambda` and runs `lambda/collect.py` (which gives
`lambda/summary.csv` byte by byte on the old outputs): `lambda/` here.
`datafigs-ratios-p2.patch` is the change of `ratios()` in
`figures/datafigs.py` of the paper (the new points, and the axis of (a)
down to 0.42 for the least ratio, 0.48). Raw outputs in `raw.tar.xz`.

Load: counts only; load average 155 to 234 and idle share of node 1 25 to
60 percent (`runs.log` of each family), within the ranges of `rerun-r20`
(51 to 1809, 0.2 to 91.8 percent).

Numbers of the paper at $p = 2$, ties of LPA* (05aad4f, the paper) and deep
ties (05aad4f, this rerun; in parentheses 5b25732):

| item | ties of LPA* | deep ties |
|---|---|---|
| fig:ratios near (i) gm, least, largest | 1.371, 1.001, 1.891 | 1.278, 0.480, 1.891 (1.276, 0.471, 1.959) |
| fig:ratios near (ii) | 1.416, 1.029, 1.962 | 1.517, 1.029, 4.068 (1.518, 0.992, 4.148) |
| fig:ratios far (i) | 1.197, 1.037, 1.429 | 1.182, 0.701, 1.849 (1.158, 0.712, 1.694) |
| fig:ratios far (ii) | 1.563, 1.357, 1.761 | 1.584, 1.076, 2.555 (1.616, 1.231, 2.524) |
| least (i), mean of 5 runs, near | 1.00 (Berlin\_0\_512, 1 change) | 0.48, each run 0.44 to 0.52 (0.47) |
| least (i), mean of 5 runs, far | 1.04 (Berlin\_0\_512, 100 changes) | 0.95 on ost003d, 10 changes, each run 0.92 to 0.96 (0.79 on Berlin\_0\_512, 100 changes) |
| merged / sent, near, gm | 11.0 percent | 11.2 (11.2) |
| merged / sent, largest configuration | 22.5 percent | 22.8 (22.7) |
| polls per expansion, near, gm | 0.38 | 0.36 (0.37) |
| lambda 1 / lambda 2, start fixed, gridworlds and near (gm) | 1.10, 1.04 | 1.10, 1.04 |
| lambda 1 / lambda 2, single runs, start fixed | 0.81 to 1.36 | 0.81 to 1.39 |
| gamma 1 uniform / default, gridworlds and near | 1.01, 1.00 | 1.01, 1.01 |
| gamma 1 bucket / default, gridworlds and near | 1.41, 0.97 | 1.36, 0.98 |
| A/A of the default, maps and digraph; gridworlds | up to 1.07; 1.41 | up to 1.11; 1.41 |

The least ratio far from the path is a mean over the 5 runs per
configuration; the whisker of fig:ratios is the mean of the least value of
each run, 0.70, lower since on Berlin\_0\_512 and den520d with 100 changes
far from the path the deep ties are bimodal (0.78 to 0.80 in three runs and
2.00 to 2.16 in two on Berlin\_0\_512, 0.62 to 0.66 in three and 1.38 and
2.22 in two on den520d, against 1.04 to 1.07 in each run with the ties of
LPA*), the heavier tail of section 6.9 of the manual of PBeFS.
