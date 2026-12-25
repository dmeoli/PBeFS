#!/bin/bash
# the queue of tab:compact: A* wide and compact, then HDA* 8 threads x 5
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
cd $ROOT/src
R=$H/../run1.sh; B=$ROOT/build/tools/AStarBench
W=$H/waitmem.sh
K=data/15-puzzle/korf100.txt
for lay in wide compact; do
 $W 38
 $R memory compact-astar-$lay 6h 42000000 $B --domain tiles15 --file $K --algo astar --threads 1 --layout $lay --limit 600000000 --ids 1-100 --header
done
for r in 1 2 3 4 5; do for lay in wide compact; do
 $W 38
 $R memory compact-hda-$lay-r$r 6h 42000000 $B --domain tiles15 --file $K --algo hda --threads 8 --layout $lay --limit 600000000 --ids 1-100 --header
done; done
touch $ROOT/runs/memory/compact.done
