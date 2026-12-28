#!/bin/bash
# build.sh: PBeFS of feature/lmcut-fd-supporters in $ROOT/src, its
# AStarBench and tests in $ROOT/build, ADS in $ROOT/ads, bliss in
# $ROOT/bliss, Highway installed in $HWY_ROOT
set -eu
export OPENBLAS_NUM_THREADS=1
ulimit -v 64000000
R=${ROOT:?set ROOT}
cd $R
while [ -n "${MARKER:-}" ] && [ -e "$MARKER" ]; do sleep 60; done
cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
  -DFETCHCONTENT_BASE_DIR=$R/fc -DFETCHCONTENT_SOURCE_DIR_ADS=$R/ads \
  -DFETCHCONTENT_FULLY_DISCONNECTED=ON -DBLISS_ROOT=$R/bliss \
  -DPBEFS_BUILD_TESTS=ON -DPBEFS_BUILD_EXAMPLES=OFF -DPBEFS_BUILD_TOOLS=ON \
  -DPBEFS_WITH_SYLVAN=OFF -DPBEFS_WITH_FASTFLOW=OFF -DPBEFS_WITH_MPI=OFF \
  -DBUILD_SHARED_LIBS=OFF -DCMAKE_PREFIX_PATH=${HWY_ROOT:?set HWY_ROOT}
timeout 3h numactl -N 1 -m 1 cmake --build build -j 8 \
  --target AStarBench PBeFS_test
echo BUILD-DONE
