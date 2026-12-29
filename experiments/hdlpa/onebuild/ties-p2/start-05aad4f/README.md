# The threshold of the deep ties of HD-LPA* on 05aad4f (round 44)

The runs of `ties-p2` with the start fixed (protocol of LPA*, HD-LPA*) done
again on PBeFS 05aad4f, the build of fig:ratios, tab:ratios and section
incpaths, so that both halves of the comparison of the ties in section
incpaths run on that build (the half in the protocol of D* Lite is in
`../robot-05aad4f/`). With the start fixed $k_m = 0$ and the deep ties of
the two builds order the states alike; the threaded counts still vary with
the interleaving, so the verdicts within the noise may change.

Build: `../../p2-deep/build-05aad4f.sh` with `ROOT=~/pbefs-start05`
(`r20/src` the `git archive` of 05aad4f, `r20/fetch` the `ads-src`, ADS
832fea8, and `bliss-src` of the single build, FetchContent disconnected:
nothing downloaded). Each run goes through `onebuild/run1.sh` on NUMA node 1
of fenchel.

    MOVINGAI=... ./mkjobs.sh > jobs.txt
    ./queue.sh       # ROOT=~/pbefs-start05, BUILD=$ROOT/r20/build, 4 lanes
    ../collect.py $ROOT/runs/start05 ../../rerun-r20/header.txt .
    ../robot-05aad4f/compare.py ../per-config.csv per-config.csv compare.csv

`jobs.txt` (672 jobs) is the list of `ties-p2` restricted to the 32
configurations with the start fixed (HD-LPA* at 2 and 4 workers with
`--ties lpa` and `--ties deep`, 5 repetitions, LPA* once). All the runs
ended with rc 0 and every episode returned the cost of A*, 28/12/2026 from
23:22 to 23:40 UTC. `collect.py` is that of `ties-p2` (same criterion: a
configuration wins or loses beyond the noise when its 5 ratios lie on the
same side of 1 and their geometric mean lies farther from 1 than all its 8
A/A ratios), with the header of the lpaworld lines of 05aad4f; its
`ties-p2.csv` is here `start-05aad4f.csv`, and the columns `aa_default_*`
of `summary.csv` are those of the ties of LPA* at $p = 2$, as in
`ties-p2`. `compare.csv` puts each configuration next to its row of
`../per-config.csv` (5b25732). Raw outputs in `raw.tar.xz`.

Load: counts only; load average 128 to 204 and idle share of node 1 36 to
75 percent (`runs.log`). A/A of the ties of LPA*: 0.92 to 1.07 at $p = 2$,
0.92 to 1.10 at $p = 4$; of the deep ties 0.88 to 1.50 at $p = 2$ but on
Berlin\_0\_512 and den520d with 100 changes far from the path (0.38 to
2.69, 0.44 to 1.07), and 0.69 to 1.55 at $p = 4$ but on Berlin\_0\_512
with 10 changes far from the path (0.02 to 63), where a run of the deep
ties now and then expands far more than the others.

The 32 sequential counts equal those of 5b25732, and the 4 configurations
run as a check in `../robot-05aad4f/` win here too (0.465, 0.888, 0.909,
0.968 against 0.473, 0.897, 0.918, 0.966).

Ratio deep / lpa with the start fixed (geometric mean over the
configurations and the runs; wins, losses and level beyond the noise), on
05aad4f and, in parentheses, on 5b25732:

| p | all 32 configurations | 25 with at least 5 states per episode |
|---|---|---|
| 2 | 0.82, 23 / 0 / 9 (0.83, 23 / 0 / 9) | 0.90, 17 / 0 / 8 (0.89, 19 / 0 / 6) |
| 4 | 0.93, 22 / 0 / 10 (0.94, 25 / 0 / 7) | 0.93, 19 / 0 / 6 (0.94, 21 / 0 / 4) |

As on 5b25732, the deep ties never expand more beyond the noise. 11
verdicts change between the builds, all between a win and a level (7 at
$p = 4$), with geometric means on the same side of 1 but on Berlin\_0\_512
with 10 changes far at $p = 2$ and 100 changes far at $p = 4$ (0.79 and
0.86 here, wins; 1.17 and 1.14 there, level) and on brc202d with 1 change
near at $p = 2$ (1.004 here, level; 0.986 there, a win).
