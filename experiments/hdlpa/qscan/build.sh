#!/bin/bash
# the two builds of the scan under the lock: PBeFS at d4a1c9f in $ROOT/PBeFS
# with measure.patch applied, Release plus -g, the walk with -DPBEFS_QSCAN_WALK
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
export OPENBLAS_NUM_THREADS=1
ulimit -v 16000000
cd $ROOT
for v in jump walk; do
  fl="-g"; [ $v = walk ] && fl="-g -DPBEFS_QSCAN_WALK"
  timeout 3600 numactl -N 1 -m 1 cmake -S PBeFS -B build-$v -DCMAKE_BUILD_TYPE=Release "-DCMAKE_CXX_FLAGS=$fl" -DPBEFS_BUILD_TESTS=OFF -DPBEFS_BUILD_EXAMPLES=OFF -DPBEFS_WITH_MPI=OFF -DPBEFS_WITH_SYLVAN=OFF -DPBEFS_WITH_FASTFLOW=OFF -DBUILD_TESTING=OFF > cfg-$v.log 2>&1 || { echo cfgfail $v; exit 1; }
  timeout 3600 numactl -N 1 -m 1 cmake --build build-$v --target BranchAndBoundCounts -j4 > bld-$v.log 2>&1 || { echo bldfail $v; exit 1; }
done
echo BUILD-DONE
