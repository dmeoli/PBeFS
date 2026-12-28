#!/bin/bash
# build.sh: the build of milp-inc (umbrella 693162d with its pins, PBeFS
# 5b25732, ADS 832fea8), Release "-O3 -DNDEBUG -g1", g++ 13.3, -j 8 on NUMA
# node 1, in $D (own source tree in $D/src, own FETCHCONTENT_BASE_DIR)
: "${D:?}" "${PB:?the root of the one build, with src/ and build/_deps}"
set -eu
export OPENBLAS_NUM_THREADS=1
ulimit -v 32000000
cmake -S $D/src -B $D/build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
  -DFETCHCONTENT_BASE_DIR=$D/deps \
  -DFETCHCONTENT_SOURCE_DIR_PBEFS=$PB/src \
  -DFETCHCONTENT_SOURCE_DIR_ADS=$PB/build/_deps/ads-src \
  -DLEMON_ROOT=$HOME/abLEMON -DBUILD_tools=OFF -DBUILD_tests=ON \
  -DBUILD_BinaryKnapsackBlock=ON -DBUILD_GeneralizedAssignmentBlock=ON \
  -DBUILD_BranchAndXSolver=ON -DBUILD_LagrangianDualSolver=ON \
  -DBUILD_BundleSolver=ON -DBUILD_SubGradSolver=ON -DBUILD_MILPSolver=ON \
  > $D/cmake.log 2>&1
timeout 4h numactl -N 1 -m 1 cmake --build $D/build -j 8 \
  --target BinaryKnapsackBlock_test HiGHSMILPSolver > $D/make.log 2>&1
echo BUILD-DONE >> $D/make.log
