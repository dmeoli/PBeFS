#!/bin/bash
# queue.sh <tag> [bench flags...]: the knapsacks of class 2 of tab:incbb
# (knapsack --size 1:150:1000, ids 1-5, 8 batches of 2 changes) with
# --details 1 and the given flags, sequential and stealing with 16
# workers (5 runs), through ../run1.sh; outputs in $ROOT/runs/bbinc-<tag>
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
R=$H/../run1.sh
B=${BENCH:-$ROOT/build/tools/BranchAndBoundBench}
tag=$1; shift
A="--header --domain knapsack --size 1:150:1000 --changes 8:2 --ids 1-5 --details 1"
cd $ROOT/src
$R bbinc-$tag seq 1h 4194304 $B $A --algo sequential --threads 1 "$@"
for rep in 1 2 3 4 5; do
 $R bbinc-$tag st16-r$rep 1h 33554432 $B $A --algo stealing --threads 16 "$@"
done
echo DONE > $ROOT/runs/bbinc-$tag/DONE
