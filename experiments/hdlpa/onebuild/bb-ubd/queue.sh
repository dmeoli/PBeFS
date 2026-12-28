#!/bin/bash
# queue.sh <tag> <domain> <size> [bench flags...]: the rows of tab:incbb
# of <domain> --size <size> (ids 1-5, 8 batches of 2 changes) with
# --details 1 and the given flags, sequential and stealing with 16
# workers (5 runs), through ../run1.sh; outputs in $ROOT/runs/ubd-<tag>
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
R=$H/../run1.sh
B=${BENCH:-$ROOT/build/tools/BranchAndBoundBench}
tag=$1; dom=$2; size=$3; shift 3
A="--header --domain $dom --size $size --changes 8:2 --ids 1-5 --details 1"
cd $ROOT/src
$R ubd-$tag seq 2h 16777216 $B $A --algo sequential --threads 1 "$@"
for rep in 1 2 3 4 5; do
 $R ubd-$tag st16-r$rep 2h 33554432 $B $A --algo stealing --threads 16 "$@"
done
echo DONE > $ROOT/runs/ubd-$tag/DONE
