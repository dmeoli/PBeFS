#!/bin/bash
# build.sh <dir> <commit> [patch]: clone of $ROOT/src in <dir>/src at
# <commit> (with the patch, if any), built with the flags of
# onebuild/build.sh and its own FETCHCONTENT_BASE_DIR <dir>/deps, which
# downloads the ADS that <commit> pins
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
set -eu
D=$1; C=$2; P=${3:-}
export OPENBLAS_NUM_THREADS=1
export FETCHCONTENT_BASE_DIR=$D/deps
ulimit -v 32000000
mkdir -p $D
exec 9> $D/.lock; flock 9   # a second call waits for the first, then finds the build done
[ -d $D/src ] || git clone -q $ROOT/src $D/src
cd $D/src
git checkout -q $C
[ -z "$P" ] || git apply --reverse --check $P 2> /dev/null || git apply $P
git log -1 --oneline; git status --short
cd $D
while [ -n "${MARKER:-}" ] && [ -e "$MARKER" ]; do sleep 60; done
cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
  -DFETCHCONTENT_BASE_DIR=$FETCHCONTENT_BASE_DIR \
  -DPBEFS_BUILD_TESTS=OFF -DPBEFS_BUILD_EXAMPLES=OFF -DPBEFS_BUILD_TOOLS=ON \
  -DPBEFS_WITH_SYLVAN=OFF -DPBEFS_WITH_FASTFLOW=OFF -DPBEFS_WITH_MPI=OFF \
  -DBUILD_SHARED_LIBS=OFF
timeout 4h numactl -N 1 -m 1 cmake --build build -j 8 --target AStarBench PDBBench
grep -h "PBEFS_ADS_COMMIT\b" build/CMakeCache.txt || true
echo BUILD-DONE
