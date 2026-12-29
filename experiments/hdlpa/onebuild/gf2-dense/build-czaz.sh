#!/bin/bash
# The build of gf2/czaz again, from local sources and without downloads:
# PBeFS 26eca10 (git archive in $R26/src), the ADS it pins, f58eda3 (git
# archive in $R26/ads-src), bliss 0.77 (the sources of the onebuild in
# $R26/bliss-src), FetchContent fully disconnected and Highway off, as in
# the onebuild; the flags of onebuild/build.sh, and gf2sim.cpp of gf2/czaz
# ($R26/gf2sim-czaz.cpp) as in onebuild/gf2/build.sh, in $R26/build-gf2
: "${R26:?set R26}"
set -eu
export OPENBLAS_NUM_THREADS=1
ulimit -v 64000000
cd $R26
cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -g1" \
  -DPBEFS_BUILD_TESTS=OFF -DPBEFS_BUILD_EXAMPLES=OFF -DPBEFS_BUILD_TOOLS=OFF \
  -DPBEFS_WITH_SYLVAN=OFF -DPBEFS_WITH_FASTFLOW=OFF -DPBEFS_WITH_MPI=OFF \
  -DPBEFS_WITH_HIGHWAY=OFF -DBUILD_SHARED_LIBS=OFF \
  -DFETCHCONTENT_FULLY_DISCONNECTED=ON \
  -DFETCHCONTENT_SOURCE_DIR_ADS=$R26/ads-src \
  -DFETCHCONTENT_SOURCE_DIR_BLISS=$R26/bliss-src
timeout 4h numactl -N 1 -m 1 cmake --build build -j 16 --target PBeFS
B=$R26/build; S=$R26/src
mkdir -p build-gf2 && cd build-gf2
timeout 3600 numactl -N 1 -m 1 g++ -O3 -DNDEBUG -g1 -std=c++20 \
  -DADS_POINTERTABLE_BOOST=0 -DADS_WITH_BOOST -DADS_WITH_HWLOC \
  "-DDATA=\"$S/data\"" -I$S/include -I$B -I$R26/ads-src/include \
  -I$B/_deps/ads-build/include \
  -c $R26/gf2sim-czaz.cpp -o gf2sim.o
g++ -O3 -DNDEBUG -g1 gf2sim.o -o gf2sim $B/libPBeFS.a \
  -latomic -lhwloc -lpthread
echo BUILD-DONE
