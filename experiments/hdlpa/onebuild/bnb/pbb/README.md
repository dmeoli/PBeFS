# The flowshop code of Gmys et al. against our counts

pbb c94bfd0 (the public code of GMMT20), built by `pbb-build.sh` (its own
CMake Release build) on fenchel, sequential, on ta001 to ta020 with the
upper bound set to the optimum, 600 seconds per run; `pbb-base.ini` is its
base configuration. `fs3.csv`: instance, bound (LB1 or LB2),
branching, status, makespan, the nodes that our B&B branches, the nodes that
pbb counts as decomposed.

The paper uses the rows of LB2 with the forward branching on ta001 to
ta010, those of `../taillard.csv` (section bbseqres). There ours - pbb is 1,
since pbb does not count the root, which our search counts when it branches
it, and 0 on ta001, whose root has the bound of the optimum; on ta005 pbb
did not end within 600 seconds. The other rows are not used in the paper.
