#!/bin/bash
# callgrind runs: build (jump/walk) x instance seed (1..3) x locked_scan
# (1, 16), plus the baseline (textbook only)
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
export OPENBLAS_NUM_THREADS=1
ulimit -v 16000000
cd $ROOT; mkdir -p cg
for v in jump walk; do
 for s in 1 2 3; do
  for ls in base 1 16; do
   var=lazy-local; l=$ls; [ $ls = base ] && { var=none; l=1; }
   timeout 3600 numactl -N 1 -m 1 valgrind --tool=callgrind --callgrind-out-file=cg/$v-s$s-$ls.out \
     build-$v/tools/BranchAndBoundCounts --domains knapsack --items 1000 --classes 1 \
     --first $s --instances $s --threads 16 --schemes shared --variants $var --locked_scan $l \
     > cg/$v-s$s-$ls.csv 2> cg/$v-s$s-$ls.err
  done
 done
done
echo RUNS-DONE
