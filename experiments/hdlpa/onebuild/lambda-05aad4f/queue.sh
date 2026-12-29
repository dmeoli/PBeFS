#!/bin/bash
# queue.sh: the runs of jobs.txt in 4 lanes once those of
# ../ties-p2/start-05aad4f are done (ALL-DONE in their queue.log), on the
# build of ../p2-deep/build-05aad4f.sh in $ROOT/r20 (ROOT = ~/pbefs-start05)
H=$(cd "$(dirname "$0")" && pwd)
export ROOT=$HOME/pbefs-start05 MARKER=$HOME/TIMED-RUN-IN-PROGRESS NODE=1
export BUILD=$ROOT/r20/build OPENBLAS_NUM_THREADS=1
while ! grep -qs ALL-DONE $ROOT/runs/start05/queue.log; do sleep 30; done
$H/run.sh $H/jobs.txt 4
