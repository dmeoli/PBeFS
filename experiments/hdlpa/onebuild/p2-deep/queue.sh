#!/bin/bash
# queue.sh: the reruns of p2-deep one after the other once the builds are
# done: dyn on the single build (one lane, as phase B of dynamic/queue.sh),
# lam on it (4 lanes, as lambda/run.sh), dyn on the build of 05aad4f
H=$(cd "$(dirname "$0")" && pwd)
export ROOT=$HOME/pbefs-p2deep MARKER=$HOME/TIMED-RUN-IN-PROGRESS NODE=1
while ! grep -q "BUILD-DONE\|FAILED" $ROOT/r20/build.log; do sleep 30; done
BUILD=$HOME/pbefs-onebuild/build $H/run.sh $H/jobs-dyn.txt 1 dyn-5b25732
BUILD=$HOME/pbefs-onebuild/build $H/run.sh $H/jobs-lam.txt 4 lam-5b25732
grep -q BUILD-DONE $ROOT/r20/build.log &&
  BUILD=$ROOT/r20/build $H/run.sh $H/jobs-dyn.txt 1 dyn-05aad4f
echo "$(date -u +%FT%TZ) QUEUE-DONE" >> $ROOT/runs/queue.log
