#!/bin/bash
# run.sh: the incremental re-solves of milp-inc (-K 2,1 on the Pisinger
# classes 1 and 6) with BSPar-fast.txt plus its 9th Solver (the kept tree
# of the scheme on 1 worker), twice, as in phase 4 of milp/queue.sh
: "${D:?}"
export OPENBLAS_NUM_THREADS=1
B=$D/build/tests/BinaryKnapsackBlock/BinaryKnapsackBlock_test
K=$D/src/tests/BinaryKnapsackBlock; R=$D/runs; mkdir -p $R; cd $K
for r in 1 2; do for c in knapPI_1_50_1000 knapPI_1_100_1000 knapPI_1_200_1000 knapPI_1_500_1000 knapPI_6_100_1000; do
 n=inc1-$c-r$r; [ -s $R/$n.out ] && continue
 l0=$(cut -d" " -f1 /proc/loadavg); s=$(date -u +%FT%TZ)
 ( ulimit -v 16000000; exec timeout --kill-after=60 3600 numactl -N 1 -m 1 taskset -c 96-111 $B -S BSPar-fast.txt -E ,,6e-1 -K 2,1 -C ../../BinaryKnapsackBlock/data/txt/$c.csv ) > $R/$n.out 2> $R/$n.err
 rc=$?; echo "$n,$rc,$s,$(date -u +%FT%TZ),$l0" >> $R/runs.log
done; done
echo RUNS-DONE >> $R/runs.log
