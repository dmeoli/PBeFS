#!/bin/bash
# queue.sh: the runs of jobs.txt in 4 lanes once ../../p2-deep/build-05aad4f.sh
# has written BUILD-DONE in $ROOT/r20/build.log (ROOT = ~/pbefs-start05)
H=$(cd "$(dirname "$0")" && pwd)
export ROOT=$HOME/pbefs-start05 MARKER=$HOME/TIMED-RUN-IN-PROGRESS NODE=1
export BUILD=$ROOT/r20/build OPENBLAS_NUM_THREADS=1
while ! grep -q "BUILD-DONE\|FAILED" $ROOT/r20/build.log; do sleep 30; done
grep -q BUILD-DONE $ROOT/r20/build.log || exit 1
$H/run.sh $H/jobs.txt 4
