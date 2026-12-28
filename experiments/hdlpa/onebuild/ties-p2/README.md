# The threshold of the deep ties (round 43 of the review, item I1)

The runs behind the threshold of 4 workers of the ties toward the larger
$g$ of HD-LPA* and HD-D* Lite (`Ties::automatic`; HDLPA.tex, section
hdlpa at lines 2198-2199, section incpaths at 4101-4104, the explanations
of the checklist at 4986-4988). Build: the single build, PBeFS 5b25732
with `onebuild/build.sh` (`BUILD` = its `build/`, used read only); each run
goes through `onebuild/run1.sh` on NUMA node 1 of fenchel.

Instances and protocol are those of `onebuild/dynamic/queue.sh`: the
gridworlds of figures 8 and 9 of KoLF04 (fixed start), and the random
digraph and the 4 maps with 1, 10 and 100 changes per episode within 5
arcs of the path and farther, in the protocol of LPA* (fixed start,
HD-LPA*) and in that of D* Lite (robot, HD-D* Lite); 5 instances of 50
episodes, 2 and 4 workers with `--ties lpa` and `--ties deep` one after
the other, 5 repetitions, and LPA* or D* Lite once. Below 4 workers the
default is `lpa`, from 4 on `deep`. All the episodes returned the cost of
A*.

    MOVINGAI=... ./mkjobs.sh > jobs.txt
    ROOT=... BUILD=... MARKER=~/TIMED-RUN-IN-PROGRESS ./run.sh jobs.txt 4
    ./collect.py $ROOT/runs/tiesp2 ../dynamic/header.txt .

`jobs.txt` is the list as run (1302 jobs, 4 lanes, 28/12/2026, 18:50 to
19:22 UTC). `ties-p2.csv` has one row per run (expansions per episode
after the first), `per-config.csv` per configuration and number of
workers the ratio deep / lpa of the same repetition (geometric mean and
range over the 5 repetitions), the A/A of each variant (a repetition over
the next) and the verdict, `summary.csv` the same per protocol and group
with the A/A of the default and the counts of the verdicts. A
configuration wins (loses) beyond the noise when its 5 ratios lie below
(above) 1 and their geometric mean lies farther from 1 than all its 8 A/A
ratios; `all5` keeps the configurations in which the ties of LPA* expand
at least 5 states per episode. Raw outputs in `raw.tar.xz`.

Load: counts only; load average 63 to 140 and idle share of node 1 55 to
96 percent (`runs.log`). A/A of the default: 0.94 to 1.06 at $p = 2$, and
at $p = 4$ 0.70 to 1.85 but on Berlin\_0\_512 with 10 and 100 changes far
from the path and the start fixed (0.02 to 60 and 0.20 to 4.9), where a
run of the deep ties now and then expands far more than the others.

Ratio deep / lpa (geometric mean over the configurations and the runs;
wins, losses and level beyond the noise):

| p | protocol | all configurations | at least 5 states per episode |
|---|---|---|---|
| 2 | fixed start | 0.83, 23 / 0 / 9 of 32 | 0.89, 19 / 0 / 6 of 25 |
| 2 | robot | 1.75, 7 / 12 / 11 of 30 | 1.09, 7 / 6 / 11 of 24 |
| 4 | fixed start | 0.94, 25 / 0 / 7 of 32 | 0.94, 21 / 0 / 4 of 25 |
| 4 | robot | 1.54, 11 / 6 / 13 of 30 | 1.01, 11 / 2 / 11 of 24 |

With the start fixed the deep ties never expand more beyond the noise, at
either number of workers. In the protocol of D* Lite they lose on the
maps with the changes far from the path (up to 269 times on
Berlin\_0\_512 with 1 change, where the ties of LPA* expand 0.16 states
per episode) and with 1 or 10 changes near it, and win with 100 changes
near it and on the digraph.

The deep ties of 5b25732 have an older second key than those of 05aad4f,
the build of fig:ratios and section incpaths, and order the states
otherwise after a move of the robot; with the start fixed the two coincide.
The half in the protocol of D* Lite was therefore run again on 05aad4f in
`robot-05aad4f/`, whose counts are those of the paper: at $p = 2$ 1.71,
6 / 10 / 14 of 30 (1.06, 6 / 5 / 13 of 24), at $p = 4$ 1.54, 14 / 7 / 9 of
30 (1.01, 14 / 3 / 7 of 24). The rows with the start fixed above stand.
