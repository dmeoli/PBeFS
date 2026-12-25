#!/bin/bash
# the queue of fig:hold: A* on the three instances, then HDA* (with the
# hold, the only version at 5b25732) on the grid of counts.sh, on node-1
# CPUs from 96, 8 GB, 60 s, 3 runs; then the callgrind runs of prop:zero
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
cd $ROOT/src
M=$ROOT/runs/memory; R=$H/../run1.sh; mkdir -p $M
A=$ROOT/build/tools/AStarBench; P=$ROOT/build/tools/PDBBench
K=data/15-puzzle/korf100.txt; T24=$H/small.txt; C=$ROOT/cache/pdb-memory
mkdir -p $C; out=$M/hold.csv
base=96
cpus() { case $1 in 1) echo $base;; 2) echo $base,$((base+1));; 4) echo $base-$((base+3));; esac; }
# A* and the tables of 6666 (built once in the cache)
for id in 42 79; do
 $R memory hold-astar-k$id 10m 8388608 $A --domain tiles15 --file $K --ids $id --algo astar --threads 1 --header
done
$H/waitmem.sh 16
$R memory hold-astar-w24 2h 16000000 $P --puzzle 24 --file $T24 --ids 1 --heur 6666 --enc nibble --blank minimized --reflect 1 --cache $C --algo astar --header
run() { # name inst p c r cmd...
 local n=$1 inst=$2 p=$3 c=$4 r=$5; shift 5
 $R memory $n 90s 8388608 /usr/bin/time -f "MAXRSS %M" -o $M/$n.rss timeout 60 numactl --physcpubind=$(cpus $c) --membind=1 "$@"
 local rc=$?
 local line=$(grep -E "^(tiles15|[0-9]+,)" $M/$n.out | tail -1)
 local rss=$(awk '/^MAXRSS/{print $2}' $M/$n.rss 2>/dev/null)
 local ba=$(grep -q bad_alloc $M/$n.err && echo bad_alloc)
 echo "after,$inst,$p,$c,$r,$rc,${rss:-},$ba,\"$line\"" >> $out
}
for r in 1 2 3; do for c in 1 2 4; do for p in 2 4 8; do
 for id in 42 12 79; do
  run hold-k$id-p$p-c$c-r$r k$id $p $c $r $A --domain tiles15 --file $K --ids $id --algo hda --dist Z --threads $p
 done
 run hold-w24-p$p-c$c-r$r w24 $p $c $r $P --puzzle 24 --file $T24 --ids 1 --heur 6666 --enc nibble --blank minimized --reflect 1 --cache $C --algo hda --threads $p
done; done; done
touch $M/hold.done
