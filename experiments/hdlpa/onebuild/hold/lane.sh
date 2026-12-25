#!/bin/bash
# lane.sh <lane> <first cpu> <workers...>
# fig:hold, with the hold (5b25732, $ROOT/build) and without it
# (ab343b6, $HOLD/build), one after the other on each point of the
# grid of experiments/hdlpa/hold/counts.sh restricted to the instances of
# the figure (Korf 42, Korf 79, walk 1 of the 24-puzzle), 3 runs
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
: "${HOLD:?set HOLD, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
lane=$1; base=$2; shift 2
cd $ROOT/src
R=$H/run1.sh
K=data/15-puzzle/korf100.txt
T24=$H/../memory/small.txt
VM=16777216; TO=300; LIM=25000000
cpus() { case $1 in 1) echo $base;; 2) echo $base,$((base+1));; 4) echo $base-$((base+3));; esac; }
bin() { case $1 in hold) echo $ROOT/build/tools;; nohold) echo $HOLD/build/tools;; esac; }
cache() { case $1 in hold) echo $ROOT/cache/pdb-memory;; nohold) echo $HOLD/cache;; esac; }
for r in 1 2 3; do for c in 1 2 4; do for p in "$@"; do
 for v in hold nohold; do
  B=$(bin $v)
  for id in 42 79; do
   $R $v-k$id-p$p-c$c-r$r $VM $TO $(cpus $c) $B/AStarBench --domain tiles15 --file $K --ids $id --algo hda --dist Z --threads $p --limit $LIM
  done
  $R $v-w24-p$p-c$c-r$r $VM $TO $(cpus $c) $B/PDBBench --puzzle 24 --file $T24 --ids 1 --heur 6666 --enc nibble --blank minimized --reflect 1 --cache $(cache $v) --build 1 --algo hda --threads $p --limit $LIM
 done
done; done; done
touch $HOLD/runs/lane$lane.done
