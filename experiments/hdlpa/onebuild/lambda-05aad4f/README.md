# lambda, gamma and the prediction on 05aad4f (round 44)

The runs of `../lambda` done again on PBeFS 05aad4f, the build of
fig:ratios and of the other counts of section incpaths, with the defaults
of the paper: the deep ties in HD-LPA* from 2 workers and in HD-D* Lite
from 4. The default of 05aad4f is the deep ties from 4 workers in both
searches, so the runs of HD-LPA* at 2 workers get `--ties deep`, as those
of `../p2-deep` (jobs `lam`); the others run with the default of the
build. They replace `../lambda` with `../p2-deep/lambda` in the paragraph
on lambda and gamma of section incpaths and in the explanations of the
checklist, whose deep ties after a move of the robot were those of
5b25732.

Build: `../p2-deep/build-05aad4f.sh` with `ROOT=~/pbefs-start05`, the
build of `../ties-p2/start-05aad4f`. Each run goes through
`onebuild/run1.sh` on NUMA node 1 of fenchel.

    MOVINGAI=... ./mkjobs.sh > jobs.txt
    ./queue.sh       # after ../ties-p2/start-05aad4f, 4 lanes
    ../lambda/collect.py $ROOT/runs/lambda05 ../rerun-r20/header.txt .

`jobs.txt` (1452 jobs) is `../lambda/jobs.txt` with `--ties deep` on the
210 runs of HD-LPA* at 2 workers. All the runs ended with rc 0 and every
episode returned the cost of A*, 28-29/12/2026 from 23:41 to 00:20 UTC;
the 12 sequential counts equal those of 5b25732. The files are those of
`../lambda` (`lambda.csv`, `summary.csv`, `per-config.csv`). Raw outputs
in `raw.tar.xz`.

Load: counts only; load average 56 to 185 and idle share of node 1 38 to
96 percent (`runs.log`). A/A of the default, a repetition over the next:
up to 1.12 times on the digraph and the maps, 1.07 on the gridworlds.

Ratios to the default (geometric mean over 4 worker counts x 5 repetitions
x configurations; in parentheses `../p2-deep/lambda`, 5b25732):

| setting | lambda 1 | gamma 1, uniform | gamma 1, bucket |
|---|---|---|---|
| gridworlds, start fixed (2 configs) | 1.09 (1.10) | 1.01 (1.01) | 1.37 (1.36) |
| 100 near, start fixed (5) | 1.04 (1.04) | 1.00 (1.01) | 0.98 (0.98) |
| 100 near, robot (5) | 0.95 (0.95) | 0.88 (0.88) | 0.92 (0.92) |

With the start fixed the single runs of lambda 1 expand 0.78 to 1.35 times
the default (0.81 to 1.39), and Berlin\_0\_512 is the only configuration in
which lambda 1 expands fewer (0.83, as before).
