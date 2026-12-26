#!/bin/bash
# go.sh: the tables of rubik built once (mode table, one after the other),
# then the queue of the iterations and searches, 16 runs at once at most,
# each through run1.sh (NUMA node 1); lines: name timeout vmem-kB cmd...
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
cd $ROOT/src
R=$ROOT/runs/rubik
mkdir -p ../cache/rubik-pdb
while ! grep -q BUILD-DONE ../build.log; do sleep 60; done
one() { n=$1; t=$2; v=$3; shift 3
  [ -e $R/$n.done ] && return
  $ROOT/run1.sh rubik $n $t $v "$@" && touch $R/$n.done; }
export -f one; export R
while read -r l; do
  # the build of the 8 edges needs memory: wait for 40 GB + need on node 1
  while [ $(numactl -H | awk '/node 1 free/ {print $4}') -lt 60000 ]; do sleep 120; done
  one $l < /dev/null
done < $R/tables.txt
echo TABLES-DONE >> $R/go.log
xargs -P 16 -L 1 bash -c 'one "$@"' _ < $R/queue.txt
echo QUEUE-DONE >> $R/go.log
