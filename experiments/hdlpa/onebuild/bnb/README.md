# taillard, dimacs, pisinger and the scan under the lock (single build)

How these files were made is in `../../README.md`.

- `taillard.csv`, `dimacs.csv`, `pisinger.csv`: one row per run of
  `BranchAndBoundBench` (nodes: `reexpanded` for the flowshops, `expanded`
  otherwise), with `rc`, the load before and after and the peak RSS.
- `qscan.csv`, `qscan-derived.csv`: one row per callgrind run (`qs-<v>-s<s>-
  <locked_scan>`, `aa*-` the reruns of the seed 3, `base` the textbook-only
  baseline).
- `diff-bnb.csv`: old and new value of every number of the tables and of
  the text, with the likely cause of each change.
- `scripts/`: the jobs, the scheduler and the readers (`pisold.py` checks
  the sequential counts of Pisinger against the earlier runs instance by
  instance). They take the folder of the run from `ROOT`.
