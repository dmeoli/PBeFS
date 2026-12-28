#!/bin/bash
# go.sh: the runs of this folder, one queue at a time [see README.md]
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
Q=$H/queue.sh
K2="knapsack 1:150:1000"; K3="knapsack 2:60:100"
$Q c2-r0 $K2 --rise-bounds 0
$Q c2-r1 $K2 --rise-bounds 1
$Q c2-r2 $K2 --rise-bounds 2
$Q c2-r2-p1 $K2 --rise-bounds 2 --probe 1
$Q c3-r0 $K3 --rise-bounds 0
$Q c3-r1 $K3 --rise-bounds 1
$Q c3-r2 $K3 --rise-bounds 2
$Q fs-r2 flowshop 14:6 --rise-bounds 2
echo GO-DONE > $ROOT/runs/GO-DONE
