#!/bin/bash
# campaign side4: the builds (a) ab343b6, (b) 5b25732 + hold-off.patch and
# (d) 5b25732 + yields-off.patch (by ../side3/build.sh, side by side), A*
# and the tables of 6666 of each, then lane A on CPUs 96-99 with 8 workers
# and lane B on 100-103 with 2 and 4; (c) is the build $ROOT/build
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
: "${HOLD:?set HOLD, see experiments/hdlpa/README.md}"
export ROOT HOLD MARKER OPENBLAS_NUM_THREADS=1
H=$(cd "$(dirname "$0")" && pwd)
mkdir -p $HOLD/runs
$H/../side3/build.sh $HOLD/ab343b6 ab343b6 > $HOLD/build-ab343b6.log 2>&1 &
$H/../side3/build.sh $HOLD/holdonly 5b25732 $H/../hold-off.patch > $HOLD/build-holdonly.log 2>&1 &
$H/../side3/build.sh $HOLD/yieldsoff 5b25732 $H/../yields-off.patch > $HOLD/build-yieldsoff.log 2>&1 &
wait
for b in ab343b6 holdonly yieldsoff; do
 [ -x $HOLD/$b/build/tools/AStarBench ] && [ -x $HOLD/$b/build/tools/PDBBench ] || { echo "build $b failed"; exit 1; }
done
cd $ROOT/src
for v in ab343b6:nohold holdonly:yields yieldsoff:noyields; do
 d=$HOLD/${v%:*}; n=${v#*:}; mkdir -p $d/cache
 for id in 42 79; do
  $H/../run1.sh astar-$n-k$id 8388608 600 96 $d/build/tools/AStarBench --domain tiles15 --file data/15-puzzle/korf100.txt --ids $id --algo astar --threads 1 --header
 done
 $H/../run1.sh astar-$n-w24 16777216 7200 96-99 $d/build/tools/PDBBench --puzzle 24 --file $H/../../memory/small.txt --ids 1 --heur 6666 --enc nibble --blank minimized --reflect 1 --cache $d/cache --build 4 --algo astar --header
done
touch $HOLD/runs/astar.done
$H/lane4.sh A 96 8 > $HOLD/runs/laneA.log 2>&1 &
$H/lane4.sh B 100 2 4 > $HOLD/runs/laneB.log 2>&1 &
wait
touch $HOLD/runs/all.done
