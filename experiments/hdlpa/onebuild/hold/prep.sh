#!/bin/bash
# A* on the three instances with the baseline build ab343b6 (the counts of
# A* do not depend on the hold; a check that the two builds search alike),
# and the tables of 6666 of ab343b6 built once in $HOLD/cache
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
: "${HOLD:?set HOLD, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
cd $ROOT/src
R=$H/run1.sh; B=$HOLD/build/tools
K=data/15-puzzle/korf100.txt; T24=$H/../memory/small.txt
mkdir -p $HOLD/cache
for id in 42 79; do
 $R astar-nohold-k$id 8388608 600 96 $B/AStarBench --domain tiles15 --file $K --ids $id --algo astar --threads 1 --header
done
$R astar-nohold-w24 16777216 7200 96-99 $B/PDBBench --puzzle 24 --file $T24 --ids 1 --heur 6666 --enc nibble --blank minimized --reflect 1 --cache $HOLD/cache --build 4 --algo astar --header
touch $HOLD/runs/prep.done
