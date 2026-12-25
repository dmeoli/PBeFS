#!/bin/bash
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
M=$ROOT/runs/memory
while ! grep -q BUILD-DONE $ROOT/build.log; do sleep 60; done
$H/q-compact.sh > $M/q-compact.log 2>&1 &
$H/q-hold.sh > $M/q-hold.log 2>&1 &
$H/q-sddd.sh 1 > $M/q-sddd1.log 2>&1 &
$H/q-sddd.sh 2 $M/compact.done > $M/q-sddd2.log 2>&1 &
wait
