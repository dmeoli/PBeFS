#!/bin/bash
# measurement-only builds of the scan under the lock: PBeFS 5b25732 plus
# ../../qscan/measure.patch, the flags of the one
# build; jump = code of main, walk = -DPBEFS_QSCAN_WALK
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
set -eu
export OPENBLAS_NUM_THREADS=1
ulimit -v 32000000
cd $ROOT/build-bnb-qscan
D=$ROOT/build/_deps
for v in jump walk; do
  while [ -n "${MARKER:-}" ] && [ -e "$MARKER" ]; do sleep 60; done
  ex=""; [ $v = walk ] && ex="-DPBEFS_QSCAN_WALK"
  numactl -N 1 -m 1 cmake -S src -B build-$v -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" -DCMAKE_CXX_FLAGS="$ex" \
    -DPBEFS_BUILD_TESTS=OFF -DPBEFS_BUILD_EXAMPLES=OFF -DPBEFS_BUILD_TOOLS=ON \
    -DPBEFS_WITH_SYLVAN=OFF -DPBEFS_WITH_FASTFLOW=OFF -DPBEFS_WITH_MPI=OFF \
    -DBUILD_SHARED_LIBS=OFF -DFETCHCONTENT_SOURCE_DIR_ADS=$D/ads-src \
    -DFETCHCONTENT_SOURCE_DIR_BLISS=$D/bliss-src > cfg-$v.log 2>&1
  timeout 3h numactl -N 1 -m 1 cmake --build build-$v -j 8 \
    --target BranchAndBoundCounts > bld-$v.log 2>&1
  echo "$v built" >> build.log
done
echo BUILD-DONE >> build.log
