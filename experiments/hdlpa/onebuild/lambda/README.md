# lambda, gamma and the prediction of the adaptive policy

The runs behind the choice of $\lambda = 2$ (option `--beta`) and $\gamma =
\infty$ of the adaptive policy of HD-LPA* and HD-D* Lite (HDLPA.tex,
section incpaths, the paragraph on the default options, and the
explanations of the checklist; the paper now gives those of
`../lambda-05aad4f`, the same runs on 05aad4f). Build: the single build,
PBeFS 5b25732 with `onebuild/build.sh` (`BUILD` = its `build/`); each run
goes through `onebuild/run1.sh` on NUMA node 1.

Instances and protocol are those of `onebuild/dynamic/queue.sh`: the
gridworlds of figures 8 and 9 of KoLF04 (fixed start), and the random
digraph and the 4 maps with 100 changes per episode within 5 arcs of the
path, in the protocol of LPA* (fixed start, HD-LPA*) and in that of D* Lite
(robot, HD-D* Lite); 5 instances of 50 episodes, 2, 4, 8 and 16 workers, 5
repetitions, and LPA* or D* Lite once. The 6 variants of each point run one
after the other: `b2-ginf` the default, `b1-ginf` = `--beta 1`, `b*-g1-uni`
and `b*-g1-bkt` add `--gamma 1` with `--predictor uniform` or `bucket` (with
$\gamma = \infty$ the prediction is not used). All the episodes returned the
cost of A*.

    MOVINGAI=... ./mkjobs.sh > jobs.txt
    ROOT=... BUILD=... MARKER=~/TIMED-RUN-IN-PROGRESS ./run.sh jobs.txt 4
    ./collect.py $ROOT/runs/lambda ../dynamic/header.txt .

`jobs.txt` is the list as run (1452 jobs, 4 lanes, 28/12/2026, 12:41 to
13:21 UTC; the first `start` of `queue.log` is a trial of one job, kept).
`lambda.csv` has one row per run (expansions per episode after the first),
`summary.csv` the ratio of each variant to the default of the same
repetition (geometric mean, range, points below and above 1) and to LPA* or
D* Lite, with the A/A rows (the default of a repetition over that of the
next one), `per-config.csv` the same ratio per configuration. Raw outputs
in `raw.tar.xz`.

Load: counts only; load average 51 to 163 and idle share of node 1 29 to
94 percent (`runs.log`). The threaded counts vary with the interleaving:
A/A 0.94 to 1.07 on the digraph and the maps, 0.71 to 1.11 on the
gridworlds.

Ratios to the default (geometric mean, range over 4 worker counts x 5
repetitions x configurations):

| setting | lambda 1 | gamma 1, uniform | lambda 1, gamma 1, uniform | gamma 1, bucket | lambda 1, gamma 1, bucket |
|---|---|---|---|---|---|
| gridworlds (2 configs) | 1.10 [0.82, 1.36] | 1.01 [0.79, 1.15] | 1.10 [0.94, 1.66] | 1.41 [0.75, 2.00] | 1.52 [0.94, 2.31] |
| 100 near, fixed start (5) | 1.04 [0.81, 1.19] | 1.00 [0.83, 1.12] | 1.04 [0.81, 1.19] | 0.97 [0.83, 1.11] | 1.04 [0.89, 1.22] |
| 100 near, robot (5) | 0.95 [0.81, 1.14] | 0.88 [0.57, 1.30] | 0.95 [0.78, 1.14] | 0.92 [0.63, 1.45] | 0.89 [0.62, 1.51] |
