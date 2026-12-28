# The threshold of the deep ties of HD-D* Lite on 05aad4f (round 44, item I2)

The runs of `ties-p2` in the protocol of D* Lite (robot, HD-D* Lite) done
again on PBeFS 05aad4f, the build of fig:ratios, tab:ratios and section
incpaths, whose deep ties have the second key $2 k_1 - m + 1$ and order the
states otherwise after a move of the robot than those of 5b25732, on which
`ties-p2` ran. With the start fixed $k_m = 0$ and the two builds give the
same ties, so the half of HD-LPA* in `ties-p2` stands; 4 of its
configurations at $p = 2$ ran here as a check.

Build: `../../p2-deep/build-05aad4f.sh` with `ROOT=~/pbefs-ties05`
(`r20/src` the `git archive` of 05aad4f, `r20/fetch` the `ads-src`, ADS
832fea8, and `bliss-src` of the single build, FetchContent disconnected:
nothing downloaded). Each run goes through `onebuild/run1.sh` on NUMA node 1
of fenchel.

    MOVINGAI=... ./mkjobs.sh > jobs.txt
    ./queue.sh       # ROOT=~/pbefs-ties05, BUILD=$ROOT/r20/build, 4 lanes
    ../collect.py $ROOT/runs/robot05 ../../rerun-r20/header.txt .
    ./compare.py ../per-config.csv per-config.csv compare.csv

`jobs.txt` (674 jobs) is the list of `ties-p2` restricted to the 30
configurations with `--robot 1` (HD-D* Lite at 2 and 4 workers with
`--ties lpa` and `--ties deep`, 5 repetitions, D* Lite once) plus
Berlin\_0\_512 with 1 change near the path, fig8, ost003d with 10 changes
far and the digraph with 100 changes near, start fixed, at 2 workers. All
the runs ended with rc 0 and every episode returned the cost of A*, 28/12/2026
from 22:27 to 22:46 UTC. `collect.py` is that of `ties-p2` (same criterion:
a configuration wins or loses beyond the noise when its 5 ratios lie on
the same side of 1 and their geometric mean lies farther from 1 than all
its 8 A/A ratios), with the header of the lpaworld lines of 05aad4f; its
`ties-p2.csv` is here `robot-05aad4f.csv`. `compare.csv` puts each
configuration next to its row of `../per-config.csv` (5b25732). Raw outputs
in `raw.tar.xz`.

Load: counts only; load average 144 to 234 and idle share of node 1 9 to
60 percent (`runs.log`).

The 34 sequential counts equal those of 5b25732. The 4 configurations with
the start fixed win beyond the noise on both builds, with ratios 0.473,
0.897, 0.918 and 0.966 against 0.484, 0.889, 0.904 and 0.967, within the
ranges of the repetitions.

Ratio deep / lpa in the protocol of D* Lite (geometric mean over the
configurations and the runs; wins, losses and level beyond the noise), on
05aad4f and, in parentheses, on 5b25732:

| p | all 30 configurations | 24 with at least 5 states per episode |
|---|---|---|
| 2 | 1.71, 6 / 10 / 14 (1.75, 7 / 12 / 11) | 1.06, 6 / 5 / 13 (1.09, 7 / 6 / 11) |
| 4 | 1.54, 14 / 7 / 9 (1.54, 11 / 6 / 13) | 1.01, 14 / 3 / 7 (1.01, 11 / 2 / 11) |

The losses at 2 workers are 8 configurations with the changes far from the
path and Berlin\_0\_512 and den520d with 1 change near it; at 4 workers, 6
far from the path (Berlin\_0\_512 and den520d, 1, 10 and 100 changes) and
Berlin\_0\_512 with 1 change near it. The largest is 269 times at 2 workers
and 224 at 4, on Berlin\_0\_512 with 1 change far from the path, where the
ties of LPA* expand 0.16 states per episode.
