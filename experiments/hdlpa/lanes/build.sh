#!/bin/bash
# build of PBeFS main for the counts of the TODOs of HDLPA, NUMA node 1 only
cd "$(dirname "$0")"
[ -e ~/TIMED-RUN-IN-PROGRESS ] && { echo marker > build.err; exit 3; }
[ -d src/.git ] || git clone -q https://github.com/dmeoli/PBeFS.git src
cd src && git fetch -q origin && git checkout -q a193461 && cd ..
ulimit -v 64000000
export OPENBLAS_NUM_THREADS=1
numactl -N 1 -m 1 cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
  > build.log 2>&1 || exit 1
numactl -N 1 -m 1 timeout 3h cmake --build build -j 16 \
  --target PDBBench BranchAndBoundBench AStarBench >> build.log 2>&1
echo "rc $?" >> build.log
