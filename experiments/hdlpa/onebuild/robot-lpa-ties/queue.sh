#!/bin/bash
# queue.sh: the runs dyn one at a time, as phase B of ../dynamic/queue.sh,
# then the runs lam in 4 lanes, as ../lambda-05aad4f/queue.sh, on the
# build of ../p2-deep/build-05aad4f.sh in $ROOT/r20 (ROOT = ~/pbefs-lpaties)
H=$(cd "$(dirname "$0")" && pwd)
export ROOT=$HOME/pbefs-lpaties MARKER=$HOME/TIMED-RUN-IN-PROGRESS NODE=1
export BUILD=$ROOT/r20/build OPENBLAS_NUM_THREADS=1
while ! grep -qs BUILD-DONE $ROOT/build.log; do sleep 30; done
$H/run.sh dyn-lpa $H/jobs-dyn.txt 1
$H/run.sh lam-lpa $H/jobs-lam.txt 4
