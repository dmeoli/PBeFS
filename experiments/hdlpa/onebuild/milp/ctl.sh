#!/bin/bash
# control of the milp family: the old modules with PBeFS ba9ec30 (the PBeFS
# of the paper's runs), same flags, after the main queue; the 16-worker
# knapsack runs again, 5 times, to tell the PBeFS changes from the load
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
R=$ROOT/runs/milp; P=$ROOT; C=$P/build-milp-ctl
log(){ echo "$(date -u +%FT%TZ) $*" >> $R/queue.log; }
export OPENBLAS_NUM_THREADS=1
until grep -q QUEUE-DONE $R/queue.log; do sleep 120; done
while [ -n "${MARKER:-}" ] && [ -e "$MARKER" ]; do sleep 60; done
[ -d $C/src ] || cp -a $P/build-milp-old/src $C/src
( ulimit -v 32000000
  cmake -S $C/src -B $C/build -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
    -DFETCHCONTENT_SOURCE_DIR_PBEFS=$C/pbefs-ba9ec30 \
    -DBUILD_tools=OFF -DBUILD_tests=ON \
    -DBUILD_BinaryKnapsackBlock=ON -DBUILD_GeneralizedAssignmentBlock=ON \
    -DBUILD_BranchAndXSolver=ON -DBUILD_LagrangianDualSolver=ON \
    -DBUILD_BundleSolver=ON -DBUILD_SubGradSolver=ON -DBUILD_MILPSolver=ON \
    > $C/cmake.log 2>&1 &&
  timeout 2h numactl -N 1 -m 1 cmake --build $C/build -j 8 --target BinaryKnapsackBlock_test > $C/make.log 2>&1 ); log "ctl build rc=$?"
B=$C/build/tests/BinaryKnapsackBlock/BinaryKnapsackBlock_test; D=$H/bkb
I="n_1000_c_1000000_g_10_f_0.3_eps_0.01_s_100 n_1000_c_1000000_g_10_f_0.3_eps_0.01_s_200 n_1000_c_1000000_g_14_f_0.1_eps_0.001_s_100 n_1000_c_1000000_g_14_f_0.2_eps_0.1_s_300 n_1000_c_1000000_g_2_f_0.1_eps_0.01_s_100 n_1000_c_1000000_g_2_f_0.2_eps_0_s_300 n_1000_c_1000000_g_2_f_0.2_eps_1e-05_s_200 n_1000_c_1000000_g_2_f_0.3_eps_1e-05_s_100 n_800_c_1000000_g_2_f_0.1_eps_1e-05_s_300 n_800_c_1000000_g_2_f_0.2_eps_0.001_s_300 n_800_c_1000000_g_2_f_0.3_eps_0.0001_s_300 n_800_c_1000000_g_2_f_0.3_eps_0.01_s_200"
for i in $I; do n=kc-$i-serial
 [ -s $R/$n.sum ] || { ( cd $D && $H/../run1.sh milp $n 1800 8000000 $B -S BSPar-hpo-serial.txt -v 2 -E inf, -C $i.csv ); log "$n rc=$?"; grep -v "^[0-9]" $R/$n.out > $R/$n.sum && : > $R/$n.out; }
done
for r in 1 2 3 4 5; do for i in $I; do for v in shared16 stealing16 affinity16; do n=kc-$i-$v-r$r
 [ -s $R/$n.sum ] && continue
 ( cd $D && $H/../run1.sh milp $n 1800 8000000 $B -S BSPar-hpo-$v.txt -v 2 -E inf, -C $i.csv ); log "$n rc=$?"
 grep -v "^[0-9]" $R/$n.out > $R/$n.sum && : > $R/$n.out
done; done; done
log "CTL-DONE"
