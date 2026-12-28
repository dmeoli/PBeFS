#!/bin/bash
set -u
export OPENBLAS_NUM_THREADS=1
ulimit -v 32000000
R=$HOME/pbefs-ties-deep; cd $R
while [ -e $HOME/TIMED-RUN-IN-PROGRESS ]; do sleep 60; done
echo "$(date -u +%FT%TZ) configure"
numactl -N 1 -m 1 cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
  -DFETCHCONTENT_BASE_DIR=$R/fetch \
  -DPBEFS_BUILD_TESTS=OFF -DPBEFS_BUILD_EXAMPLES=OFF -DPBEFS_BUILD_TOOLS=ON \
  -DPBEFS_WITH_SYLVAN=OFF -DPBEFS_WITH_FASTFLOW=OFF -DPBEFS_WITH_MPI=OFF \
  -DBUILD_SHARED_LIBS=OFF || { echo CONFIGURE-FAILED; exit 1; }
echo "$(date -u +%FT%TZ) build"
timeout 3h numactl -N 1 -m 1 cmake --build build -j 8 --target AStarBench || { echo BUILD-FAILED; exit 1; }
echo "$(date -u +%FT%TZ) BUILD-DONE"
