#!/bin/bash
# gf2sim of experiments/hdlpa/gf2 against PBeFS 5b25732, the flags of the one
# build (-O3 -DNDEBUG -g1) with -std=c++20, linked to its libPBeFS.a,
# in $ROOT/build-gf2
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
export OPENBLAS_NUM_THREADS=1; ulimit -v 16000000
mkdir -p $ROOT/build-gf2 && cd $ROOT/build-gf2
while [ -n "${MARKER:-}" ] && [ -e "$MARKER" ]; do sleep 60; done
B=$ROOT/build; S=$ROOT/src
set -x
timeout 3600 numactl -N 1 -m 1 g++ -O3 -DNDEBUG -g1 -std=c++20 \
  -DADS_POINTERTABLE_BOOST=0 -DADS_WITH_BOOST -DADS_WITH_HWLOC \
  "-DDATA=\"$S/data\"" -I$S/include -I$B -I$B/_deps/ads-src/include -I$B/_deps/ads-build/include \
  -c $S/experiments/hdlpa/gf2/gf2sim.cpp -o gf2sim.o && \
g++ -O3 -DNDEBUG -g1 gf2sim.o -o gf2sim $B/libPBeFS.a -latomic -lhwloc -lpthread
echo GF2-BUILD-EXIT $?
