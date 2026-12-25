#!/bin/bash
# A* and the tables of ab343b6 first, then two lanes: A on CPUs 96-99
# with 8 workers, B on CPUs 100-103 with 2 and 4 workers (at most 12
# threads and 2 x 16 GB of address space at a time)
: "${HOLD:?set HOLD, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
cd $HOLD
while ! grep -q BUILD-DONE build.log; do sleep 30; done
$H/prep.sh > runs/prep.log 2>&1
$H/lane.sh A 96 8 > runs/laneA.log 2>&1 &
$H/lane.sh B 100 2 4 > runs/laneB.log 2>&1 &
wait
touch runs/all.done
