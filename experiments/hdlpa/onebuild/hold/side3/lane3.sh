#!/bin/bash
# lane3.sh <lane> <first cpu> <workers...>: on each point of the grid of
# ../lane.sh, one run of each of the three builds, in an order
# that rotates with the run (nohold = ab343b6, yields = 5b25732 +
# hold-off.patch, hold = 5b25732), so that a drift of the load hits the
# three alike; 5 runs
: "${ROOT:?}" "${HOLD:?}"
H=$(cd "$(dirname "$0")" && pwd)
lane=$1; base=$2; shift 2
cd $ROOT/src
R=$H/../run1.sh
K=data/15-puzzle/korf100.txt
T24=$H/../../memory/small.txt
VM=16777216; TO=300; LIM=25000000
cpus() { case $1 in 1) echo $base;; 2) echo $base,$((base+1));; 4) echo $base-$((base+3));; esac; }
bin() { case $1 in hold) echo $ROOT/build/tools;; yields) echo $HOLD/holdonly/build/tools;; nohold) echo $HOLD/ab343b6/build/tools;; esac; }
cache() { case $1 in hold) echo $ROOT/cache/pdb-memory;; yields) echo $HOLD/holdonly/cache;; nohold) echo $HOLD/ab343b6/cache;; esac; }
order() { case $(( $1 % 3 )) in 1) echo nohold yields hold;; 2) echo yields hold nohold;; 0) echo hold nohold yields;; esac; }
for r in 1 2 3 4 5; do for c in 1 2 4; do for p in "$@"; do
 for v in $(order $r); do
  B=$(bin $v)
  for id in 42 79; do
   $R t-$v-k$id-p$p-c$c-r$r $VM $TO $(cpus $c) $B/AStarBench --domain tiles15 --file $K --ids $id --algo hda --dist Z --threads $p --limit $LIM
  done
  $R t-$v-w24-p$p-c$c-r$r $VM $TO $(cpus $c) $B/PDBBench --puzzle 24 --file $T24 --ids 1 --heur 6666 --enc nibble --blank minimized --reflect 1 --cache $(cache $v) --build 1 --algo hda --threads $p --limit $LIM
 done
done; done; done
touch $HOLD/runs/lane$lane.done
