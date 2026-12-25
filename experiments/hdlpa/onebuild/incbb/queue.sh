#!/bin/bash
# incbb queue of the HDLPA single-build campaign: the incremental B&B
# (--changes) on 5b25732; sequential runs in parallel (5 threads), then
# stealing p = 16 one at a time, 5 repetitions (16 threads)
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
R=$H/../run1.sh
B=$ROOT/build/tools/BranchAndBoundBench
D=$ROOT/runs/incbb; mkdir -p $D
until grep -q BUILD-DONE $ROOT/build.log && [ -x $B ]; do sleep 120; done
cd $ROOT/src
declare -A DOM=(
 [knapsack-1_150_1000]="knapsack --size 1:150:1000 --changes 8:2"
 [knapsack-2_60_100]="knapsack --size 2:60:100 --changes 8:2"
 [clique-150_60]="clique --size 150:60 --changes 8:1500"
 [clique-150_60-c100]="clique --size 150:60 --changes 8:100"
 [flowshop-14_6]="flowshop --size 14:6 --changes 8:2" )
ORDER="knapsack-2_60_100 knapsack-1_150_1000 clique-150_60 clique-150_60-c100 flowshop-14_6"
for t in $ORDER; do
 vm=4194304; [ $t = knapsack-2_60_100 ] && vm=16777216
 $R incbb seq-$t 6h $vm $B --header --domain ${DOM[$t]} --ids 1-5 --algo sequential --threads 1 &
done
wait
echo SEQ-DONE > $D/SEQ-DONE
for rep in 1 2 3 4 5; do
 for t in $ORDER; do
  $R incbb st16-$t-r$rep 6h 33554432 $B --header --domain ${DOM[$t]} --ids 1-5 --algo stealing --threads 16
 done
done
echo DONE > $D/DONE
