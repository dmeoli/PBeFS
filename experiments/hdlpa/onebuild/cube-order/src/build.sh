#!/bin/bash
# build.sh: PBeFS feature/ida-child-order (rsync of the worktree in
# $HOME/pbefs-imp-cube/src), Release as in ../build.sh, tests on
set -eu
export OPENBLAS_NUM_THREADS=1
ulimit -v 64000000
R=$HOME/pbefs-imp-cube
cd $R
[ -e $HOME/TIMED-RUN-IN-PROGRESS ] && { echo MARKER; exit 3; }
find src -type f -exec touch {} +   # rsync -a keeps the old times
timeout 2h numactl -N 1 -m 1 cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
  -DFETCHCONTENT_BASE_DIR=$R/deps \
  -DPBEFS_BUILD_TESTS=ON -DPBEFS_BUILD_EXAMPLES=OFF -DPBEFS_BUILD_TOOLS=ON \
  -DPBEFS_WITH_SYLVAN=OFF -DPBEFS_WITH_FASTFLOW=OFF -DPBEFS_WITH_MPI=OFF \
  -DBUILD_SHARED_LIBS=OFF
timeout 4h numactl -N 1 -m 1 cmake --build build -j 8 --target PDBBench AStarBench PBeFS_test
echo BUILD-DONE
