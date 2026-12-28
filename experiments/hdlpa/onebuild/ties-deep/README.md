# The ties of HD-LPA* (round 36 of the review)

Counts on PBeFS 05aad4f, built by `build.sh` (the flags of
`rerun-r20/build-r20.sh`, target AStarBench only, `ROOT` =
`~/pbefs-ties-deep`), node 1 of fenchel, load average 89 to 163 with 57 to
90 percent of the node idle (`runs.log` in `raw.tar.xz`).

- `run.sh`: on the 12 configurations of Berlin_0_512 and den520d in the
  protocol of LPA*, the sequential LPA* with the ties of HD-LPA* at 4
  workers or more (`--algo lpa-same --ties deep`), with `--policy repair`
  and with the default policy, and LPA* as a check of the build (equal to
  `rerun-r20/dynamic.csv` in every configuration); the same on the 10
  gridworlds of fig:episode.
- `run-hd.sh`: HD-LPA* with the ties swapped (`--ties lpa` at 4 workers,
  `--ties deep` at 2), 5 runs per configuration.
- `collect.py raw ../rerun-r20 .`, after `tar xJf raw.tar.xz`, gives `ties-deep.csv` (per configuration
  and variant, over LPA* and over HD-LPA* of rerun-r20),
  `ties-deep-gw.csv` (per world and the mean), `ties-deep-hd.csv` and
  `ties-deep-least.csv` (the least ratio over the configurations in which
  LPA* expands at least 5 states per episode, mean and range over the 5
  runs, as in section incpaths; `auto` is rerun-r20).

All the episodes return the cost of A*. The least ratio is 0.81 near the
path and 0.81 far from it at 4 workers with the default ties, as in the
text, 0.99 and 1.04 with the ties of LPA*, and 0.48 and 1.14 at 2 workers
with the deep ties. The sequential LPA* with the deep ties and the repair
expands 0.16 to 0.80 times LPA* near the path and 10.6 and 26.3 times far
from it (the two configurations with at least 5 states per episode); on
the gridworlds it expands 18.86 states per episode (19.05 with the default
policy), against 22.78 of LPA* and 20.33 of the class "as LPA*".
