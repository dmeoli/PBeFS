#!/bin/bash
# The build of 05aad4f for the reruns of p2-deep: the flags of
# onebuild/build.sh (and of rerun-r20/build-r20.sh), AStarBench only;
# $ROOT/r20/src is PBeFS 05aad4f (git archive), $ROOT/r20/fetch holds the
# ads-src (ADS 832fea8) and bliss-src of the single build, used with
# FetchContent disconnected
: "${ROOT:?set ROOT}"
set -u
export OPENBLAS_NUM_THREADS=1
ulimit -v 64000000
R=$ROOT/r20; cd $R
while [ -e $HOME/TIMED-RUN-IN-PROGRESS ]; do sleep 60; done
numactl -N 1 -m 1 cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
  -DFETCHCONTENT_BASE_DIR=$R/fetch -DFETCHCONTENT_FULLY_DISCONNECTED=ON \
  -DPBEFS_BUILD_TESTS=OFF -DPBEFS_BUILD_EXAMPLES=OFF -DPBEFS_BUILD_TOOLS=ON \
  -DPBEFS_WITH_SYLVAN=OFF -DPBEFS_WITH_FASTFLOW=OFF -DPBEFS_WITH_MPI=OFF \
  -DBUILD_SHARED_LIBS=OFF || { echo CONFIGURE-FAILED; exit 1; }
timeout 4h numactl -N 1 -m 1 cmake --build build -j 16 --target AStarBench || { echo BUILD-FAILED; exit 1; }
echo BUILD-DONE
