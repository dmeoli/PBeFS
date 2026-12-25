#!/bin/bash
# The one build of the HDLPA counts: PBeFS 5b25732, CMake Release,
# CXX flags of Release "-O3 -DNDEBUG -g1" (-g1 adds line tables for
# callgrind and does not change the generated code), g++ 13.3, static.
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
set -eu
export OPENBLAS_NUM_THREADS=1
ulimit -v 64000000
cd $ROOT
while [ -n "${MARKER:-}" ] && [ -e "$MARKER" ]; do sleep 60; done
cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
  -DPBEFS_BUILD_TESTS=OFF -DPBEFS_BUILD_EXAMPLES=OFF -DPBEFS_BUILD_TOOLS=ON \
  -DPBEFS_WITH_SYLVAN=OFF -DPBEFS_WITH_FASTFLOW=OFF -DPBEFS_WITH_MPI=OFF \
  -DBUILD_SHARED_LIBS=OFF
timeout 4h numactl -N 1 -m 1 cmake --build build -j 16 --target AStarBench BranchAndBoundBench BranchAndBoundCounts PDBBench MOABench TraceSearch
echo BUILD-DONE
