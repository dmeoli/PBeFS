#!/bin/bash
# a worker of the queue of tab:sddd: takes the next line of (a copy of)
# sddd-jobs.txt (algo threads dive rep puzzle) under a lock and runs
# tools/bench/sddd.sh of 5b25732 on it, MEM 14000000 and TIME 3000 as the
# old runs; the
# 24-puzzle: COUNT=8 walks of WALK=60 moves (the default of the script)
# usage: q-sddd.sh <worker> [<file whose existence starts it>]
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
M=$ROOT/runs/memory; R=$H/../run1.sh; mkdir -p $M
flock $M/sddd.lock bash -c "[ -e $M/sddd-jobs.txt ] || cp $H/sddd-jobs.txt $M/"
[ -n "$2" ] && while [ ! -e "$2" ]; do sleep 120; done
cd $ROOT/src
while :; do
 job=$(flock $M/sddd.lock bash -c "head -1 $M/sddd-jobs.txt; sed -i 1d $M/sddd-jobs.txt")
 [ -z "$job" ] && break
 set -- $job; a=$1; t=$2; dv=$3; rp=$4; pz=$5
 n=sddd-$a-$t-$dv-r$rp-p$pz
 $H/waitmem.sh 15
 MEM=14000000 TIME=3000 ALGOS=$a THREADS=$t DIVE=$dv PUZZLE=$pz WALK=60 COUNT=8 \
  $R memory $n 7d 16000000 tools/bench/sddd.sh $M/sddd/$n $ROOT/build $( [ $pz = 15 ] && echo 1-100 || echo 1-8 )
 rm -rf $M/sddd/$n/files
done
touch $M/sddd.done-w$1
