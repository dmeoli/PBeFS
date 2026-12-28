#!/bin/bash
# go.sh: the queue of cube-order (lines: name timeout vmem-kB cmd...), all
# at once, each through run1.sh (NUMA node 1, ulimit -v, timeout)
: "${ROOT:?set ROOT}"
cd $ROOT/src
R=$ROOT/runs/cube-order
mkdir -p $R
cp $ROOT/queue.txt $R/
one() { n=$1; t=$2; v=$3; shift 3
  [ -e $R/$n.done ] && return
  $ROOT/run1.sh cube-order $n $t $v "$@" && touch $R/$n.done; }
export -f one; export R ROOT
xargs -P 12 -L 1 bash -c 'one "$@"' _ < $R/queue.txt
echo QUEUE-DONE >> $R/go.log
