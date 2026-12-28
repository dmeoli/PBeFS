#!/bin/bash
# run.sh <jobs file> <lanes> <family>: the jobs of mkjobs.sh in <lanes>
# parallel lanes, in the order of the list, each through onebuild/run1.sh
# (outputs in $ROOT/runs/<family>), with the AStarBench of $BUILD
: "${ROOT:?set ROOT}" "${BUILD:?set BUILD}"
H=$(cd "$(dirname "$0")" && pwd)
export R1=$H/../run1.sh B=$BUILD/tools/AStarBench D=$ROOT/runs/$3 F=$3
mkdir -p $D; echo "$(date -u +%FT%TZ) start" >> $D/queue.log
one() { local n=${1%%|*} o=${1#*|}
  [ -s $D/$n.out ] && return
  $R1 $F $n 3600 8000000 $B $o < /dev/null; }
export -f one
cd $ROOT
xargs -a "$1" -d '\n' -P "$2" -I{} bash -c 'one "$1"' _ {}
echo "$(date -u +%FT%TZ) ALL-DONE" >> $D/queue.log
