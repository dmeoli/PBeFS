#!/bin/bash
# reach.cpp and gf2sim of experiments/hdlpa/gf2 against PBeFS 5b25732 (the
# clone and the build of onebuild, in $ROOT), with the flags of
# onebuild/gf2/build.sh, in $ROOT/build-gf2
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
HERE=$(cd "$(dirname "$0")" && pwd)
export OPENBLAS_NUM_THREADS=1; ulimit -v 16000000
mkdir -p $ROOT/build-gf2 && cd $ROOT/build-gf2
B=$ROOT/build; S=$ROOT/src
F="-O3 -DNDEBUG -g1 -std=c++20 -DADS_POINTERTABLE_BOOST=0 -DADS_WITH_BOOST"
F="$F -DADS_WITH_HWLOC -I$S/include -I$B -I$B/_deps/ads-src/include"
F="$F -I$B/_deps/ads-build/include"
set -ex
timeout 3600 numactl -N 1 -m 1 g++ $F "-DDATA=\"$S/data\"" \
  -c $S/experiments/hdlpa/gf2/gf2sim.cpp -o gf2sim.o
g++ -O3 -DNDEBUG -g1 gf2sim.o -o gf2sim $B/libPBeFS.a \
  -latomic -lhwloc -lpthread
timeout 3600 numactl -N 1 -m 1 g++ $F -c $HERE/reach.cpp -o reach.o
g++ -O3 -DNDEBUG -g1 reach.o -o reach $B/libPBeFS.a \
  -latomic -lhwloc -lpthread
echo BUILD-EXIT 0
