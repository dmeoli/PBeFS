#!/bin/bash
# build-milp.sh [<folder>]: build of the MILP-based B&B, whose tree is in
# $ROOT/<folder>/src (default build-milp), against PBeFS 5b25732 = $ROOT/src
# and its ADS (832fea8, the _deps of the one build), Release
# "-O3 -DNDEBUG -g1", g++ 13.3, -j 8 on NUMA node 1
# The builds of the values offered only at the extraction
# (build-milp-old-extract, build-milp-extract) are trees in which
# extract-old.patch, or extract-develop.patch, was applied by git apply in
# BranchAndXSolver first.
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
: "${LEMON_ROOT:?set LEMON_ROOT, see experiments/hdlpa/README.md}"
set -eu
export OPENBLAS_NUM_THREADS=1
ulimit -v 32000000
B=$ROOT/${1:-build-milp}
while [ -n "${MARKER:-}" ] && [ -e "$MARKER" ]; do sleep 60; done
cmake -S $B/src -B $B/build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
  -DFETCHCONTENT_SOURCE_DIR_PBEFS=$ROOT/src \
  -DFETCHCONTENT_SOURCE_DIR_ADS=$ROOT/build/_deps/ads-src \
  -DLEMON_ROOT=$LEMON_ROOT -DBUILD_tools=OFF -DBUILD_tests=ON \
  -DBUILD_BinaryKnapsackBlock=ON -DBUILD_GeneralizedAssignmentBlock=ON \
  -DBUILD_BranchAndXSolver=ON -DBUILD_LagrangianDualSolver=ON \
  -DBUILD_BundleSolver=ON -DBUILD_SubGradSolver=ON -DBUILD_MILPSolver=ON \
  > $B/cmake.log 2>&1
timeout 4h numactl -N 1 -m 1 cmake --build $B/build -j 8 --target BinaryKnapsackBlock_test GeneralizedAssignmentBlock_test > $B/make.log 2>&1
echo BUILD-DONE >> $B/make.log
