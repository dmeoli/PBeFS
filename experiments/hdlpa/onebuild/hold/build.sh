#!/bin/bash
# the baseline build of fig:hold: PBeFS ab343b6 (parent of 5d288ef, the
# first commit of the hold, in the history of 5b25732), same flags as
# $ROOT/build.sh
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
: "${HOLD:?set HOLD, see experiments/hdlpa/README.md}"
set -eu
export OPENBLAS_NUM_THREADS=1
ulimit -v 32000000
cd $HOLD
while [ -n "${MARKER:-}" ] && [ -e "$MARKER" ]; do sleep 60; done
cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
  -DPBEFS_BUILD_TESTS=OFF -DPBEFS_BUILD_EXAMPLES=OFF -DPBEFS_BUILD_TOOLS=ON \
  -DPBEFS_WITH_SYLVAN=OFF -DPBEFS_WITH_FASTFLOW=OFF -DPBEFS_WITH_MPI=OFF \
  -DBUILD_SHARED_LIBS=OFF
timeout 4h numactl -N 1 -m 1 cmake --build build -j 8 --target AStarBench PDBBench
echo BUILD-DONE
