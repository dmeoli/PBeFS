#!/bin/bash
# queue of the milp family: all jobs in sequence (16 threads at most)
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
R=$ROOT/runs/milp; P=$ROOT; cd $R
log(){ echo "$(date -u +%FT%TZ) $*" >> $R/queue.log; }
export OPENBLAS_NUM_THREADS=1
OLD=$P/build-milp-old/build/tests; NEW=$P/build-milp/build/tests
OLDX=$P/build-milp-old-extract/build/tests; NEWX=$P/build-milp-extract/build/tests
BKB=BinaryKnapsackBlock/BinaryKnapsackBlock_test
GAB=GeneralizedAssignmentBlock/GeneralizedAssignmentBlock_test
# keeps the lines that are not the per-node log, and empties the .out
strip(){ grep -v "^[0-9]" $ROOT/runs/milp/$1.out > $ROOT/runs/milp/$1.sum && : > $ROOT/runs/milp/$1.out; }
job(){ # name dir timeout vmem cmd...
 local n=$1 d=$2 to=$3 vm=$4; shift 4
 [ -s $R/$n.out ] || [ -s $R/$n.sum ] && return 1
 ( cd $d && $H/../run1.sh milp $n $to $vm "$@" ); log "$n rc=$?"; return 0; }
# phase 0: builds of the extraction tree and of the MILP plugins
until grep -q BUILD-DONE $P/build-milp-old-extract/make.log 2>/dev/null; do sleep 60; done
for b in build-milp-old-extract build-milp; do
 ( ulimit -v 32000000; timeout 1h numactl -N 1 -m 1 cmake --build $P/$b/build -j 8 --target GRBMILPSolver HiGHSMILPSolver CPXMILPSolver > $P/$b/make-backends.log 2>&1 ); log "backends $b rc=$?"
done
I="n_1000_c_1000000_g_10_f_0.3_eps_0.01_s_100 n_1000_c_1000000_g_10_f_0.3_eps_0.01_s_200 n_1000_c_1000000_g_14_f_0.1_eps_0.001_s_100 n_1000_c_1000000_g_14_f_0.2_eps_0.1_s_300 n_1000_c_1000000_g_2_f_0.1_eps_0.01_s_100 n_1000_c_1000000_g_2_f_0.2_eps_0_s_300 n_1000_c_1000000_g_2_f_0.2_eps_1e-05_s_200 n_1000_c_1000000_g_2_f_0.3_eps_1e-05_s_100 n_800_c_1000000_g_2_f_0.1_eps_1e-05_s_300 n_800_c_1000000_g_2_f_0.2_eps_0.001_s_300 n_800_c_1000000_g_2_f_0.3_eps_0.0001_s_300 n_800_c_1000000_g_2_f_0.3_eps_0.01_s_200"
# phase 1-2: the 12 knapsacks of JoLD22, old modules (o) and develop (n)
for t in o n; do
 if [ $t = o ]; then D=$H/bkb; B=$OLD; X=$OLDX; else D=$H/bkb-develop; B=$NEW; X=$NEWX; fi
 for i in $I; do
  for v in serial stealing1; do job k$t-$i-$v $D 1800 8000000 $B/$BKB -S BSPar-hpo-$v.txt -v 2 -E inf, -C $i.csv && strip k$t-$i-$v; done
  job k$t-$i-xstealing1 $D 1800 8000000 $X/$BKB -S BSPar-hpo-stealing1.txt -v 2 -E inf, -C $i.csv && strip k$t-$i-xstealing1
 done
 for r in 1 2 3 4 5; do for i in $I; do for v in shared16 stealing16 affinity16; do
  job k$t-$i-$v-r$r $D 1800 8000000 $B/$BKB -S BSPar-hpo-$v.txt -v 2 -E inf, -C $i.csv && strip k$t-$i-$v-r$r
 done; done; done
done
log "knapsacks done"
# phase 3: GAP d10100, old modules
G=$H/gap
job g-d10100-r60 $G 2400 32000000 $OLD/$GAB -S A-bxpennode-r60-full.txt -v 2 yag/d/d10100
job g-d10100-st1 $G 2400 32000000 $OLD/$GAB -S A-bxpennode-st1-full.txt -v 2 yag/d/d10100
job g-d10100-xst1 $G 2400 32000000 $OLDX/$GAB -S A-bxpennode-st1-full.txt -v 2 yag/d/d10100
for r in 1 2 3 4 5; do for v in sh16 st16 af16; do
 job g-d10100-$v-r$r $G 2400 32000000 $OLD/$GAB -S A-bxpennode-$v-full.txt -v 2 yag/d/d10100
done; done
log "d10100 done"
# phase 4: the incremental re-solves (-K 2,1) of the Pisinger classes, develop
K=$P/build-milp/src/tests/BinaryKnapsackBlock
for r in 1 2 3 4 5; do for c in knapPI_1_50_1000 knapPI_1_100_1000 knapPI_1_200_1000 knapPI_1_500_1000 knapPI_6_100_1000; do
 job inc-$c-r$r $K 3600 16000000 taskset -c 96-111 $NEW/$BKB -S BSPar-fast.txt -E ,,6e-1 -K 2,1 -C ../../BinaryKnapsackBlock/data/txt/$c.csv
done; done
log "incremental done"
# phase 5: GAP type E, old modules: the caller first, the rest if it closes
for e in e05100 e05200 e10100 e10200; do
 job g-$e-r60 $G 2400 32000000 $OLD/$GAB -S A-bxpennode-r60-full.txt -v 2 yag/e/$e
 grep -q -- "-> OK" $R/g-$e-r60.out || { log "$e: caller did not close, skipped"; continue; }
 job g-$e-st1 $G 2400 32000000 $OLD/$GAB -S A-bxpennode-st1-full.txt -v 2 yag/e/$e
 for r in 1 2 3 4 5; do job g-$e-st16-r$r $G 2400 32000000 $OLD/$GAB -S A-bxpennode-st16-full.txt -v 2 yag/e/$e; done
done
log "QUEUE-DONE"
