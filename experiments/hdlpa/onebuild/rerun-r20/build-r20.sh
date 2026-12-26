#!/bin/bash
# build of the round-20 rerun: the flags of onebuild/build.sh (Release,
# -O3 -DNDEBUG -g1, static, no MPI/Sylvan/FastFlow), tests on for ctest,
# FetchContent in a folder of its own
set -u
export OPENBLAS_NUM_THREADS=1
ulimit -v 64000000
R=$HOME/pbefs-r20; cd $R
while [ -e $HOME/TIMED-RUN-IN-PROGRESS ]; do sleep 60; done
echo "$(date -u +%FT%TZ) configure load $(cut -d' ' -f1 /proc/loadavg)"
numactl -N 1 -m 1 cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
  -DFETCHCONTENT_BASE_DIR=$R/fetch \
  -DPBEFS_BUILD_TESTS=ON -DPBEFS_BUILD_EXAMPLES=OFF -DPBEFS_BUILD_TOOLS=ON \
  -DPBEFS_WITH_SYLVAN=OFF -DPBEFS_WITH_FASTFLOW=OFF -DPBEFS_WITH_MPI=OFF \
  -DBUILD_SHARED_LIBS=OFF || { echo CONFIGURE-FAILED; exit 1; }
echo "$(date -u +%FT%TZ) build"
timeout 6h numactl -N 1 -m 1 cmake --build build -j 16 || { echo BUILD-FAILED; exit 1; }
echo "$(date -u +%FT%TZ) ctest load $(cut -d' ' -f1 /proc/loadavg)"
( cd build && timeout 4h numactl -N 1 -m 1 ctest -C Release -j 8 --output-on-failure > $R/ctest.log 2>&1; echo "ctest rc=$?" >> $R/ctest.log )
tail -5 $R/ctest.log
echo "$(date -u +%FT%TZ) BUILD-DONE"
