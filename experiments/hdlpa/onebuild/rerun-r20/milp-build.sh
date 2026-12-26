#!/bin/bash
# the old modules of tab:milp against PBeFS 5b25732 (copied from the single
# build) and its ADS 832fea8, as onebuild/milp/build-milp.sh: Release
# "-O3 -DNDEBUG -g1", shared, g++ 13.3, -j 8 on node 1
set -u
export OPENBLAS_NUM_THREADS=1
ulimit -v 32000000
M=$HOME/pbefs-r20/milp; cd $M
while [ -e $HOME/TIMED-RUN-IN-PROGRESS ]; do sleep 60; done
rsync -a $HOME/pbefs-onebuild/src/ $M/pbefs-5b25732/
rsync -a $HOME/pbefs-onebuild/build/_deps/ads-src/ $M/ads-832fea8/
git -C $M/pbefs-5b25732 rev-parse HEAD
numactl -N 1 -m 1 cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
  -DFETCHCONTENT_BASE_DIR=$M/fetch \
  -DFETCHCONTENT_SOURCE_DIR_PBEFS=$M/pbefs-5b25732 \
  -DFETCHCONTENT_SOURCE_DIR_ADS=$M/ads-832fea8 \
  -DLEMON_ROOT=$HOME/abLEMON -DBUILD_tools=OFF -DBUILD_tests=ON \
  -DBUILD_BinaryKnapsackBlock=ON -DBUILD_GeneralizedAssignmentBlock=ON \
  -DBUILD_BranchAndXSolver=ON -DBUILD_LagrangianDualSolver=ON \
  -DBUILD_BundleSolver=ON -DBUILD_SubGradSolver=ON -DBUILD_MILPSolver=ON \
  > $M/cmake.log 2>&1 || { echo CONFIGURE-FAILED; exit 1; }
timeout 4h numactl -N 1 -m 1 cmake --build build -j 8 --target GeneralizedAssignmentBlock_test > $M/make.log 2>&1 || { echo BUILD-FAILED; exit 1; }
for t in GRBMILPSolver HiGHSMILPSolver CPXMILPSolver; do
  timeout 1h numactl -N 1 -m 1 cmake --build build -j 8 --target $t >> $M/make-backends.log 2>&1; echo "backend $t rc=$?"
done
echo MILP-BUILD-DONE
