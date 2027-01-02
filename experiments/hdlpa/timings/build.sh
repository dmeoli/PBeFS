#!/bin/bash
# build.sh [<part>...]: the builds of the timed campaign of HDLPA in $TROOT
# (parts: pbefs pbefs05 milp refs fd pbb maps dimacs; all by default), each
# with the flags of the reference codes of tools/bench/sota/fetch.sh (CMake
# Release, "-O3 -march=native -DNDEBUG", g++ 13.3) and its own
# FETCHCONTENT_BASE_DIR, under numactl on the node $NODE, ulimit -v and
# timeout. Nothing is downloaded: every source comes from the folder $SRCS
# (default $TROOT/src, filled as PLAN.md says) or from $REFS_FROM, and
# FetchContent is fully disconnected, so that a missing source stops its
# part instead of being fetched. A part already built is skipped. To be run
# by campaign.sh, which holds the marker of the timed runs; the log of each
# part is in $TROOT/log/build-<part>.log, the commits in $TROOT/VERSIONS.
#   pbefs    PBeFS 5b25732 (AStarBench, PDBBench, BranchAndBoundBench),
#            static, from $PBEFS_BUNDLE, with ADS 832fea8 ($ADS_BUNDLE) and
#            bliss 0.77 ($BLISS_ZIP)
#   pbefs05  PBeFS 05aad4f (AStarBench, the clock from the close of the batch
#            of tab:timings), static, from the same bundle (its tag
#            hdlpa-counts-05aad4f)
#   milp     the relaxation-based B&B of tab:milp and tab:knapgap: umbrella
#            693162d with the modules of milp-tree.commits, from the git
#            archives of $SRCS/milp, against PBeFS 5b25732, ADS 832fea8 and
#            FastFlow d476f66 ($FASTFLOW_TAR), shared, as onebuild/milp
#   refs     the codes of tools/bench/sota/refs.txt (search, pbnf, hda, hog2,
#            jemalloc) and the instances of instances.py, copied from
#            $REFS_FROM, a work folder of fetch.sh whose bin/VERSIONS has
#            the commits of refs.txt
#   fd       Fast Downward a744e44 (the commit of the counts) from
#            $FD_BUNDLE, its own build
#   pbb      the flowshop code of Gmys et al. c94bfd0 from $PBB_SRC (a clone)
#            or $PBB_BUNDLE, its own Release build
#   maps     the 7 maps of Moving AI (dao, street) of $MAPS_FROM, checked by
#            their sha256
#   dimacs   the 10 graphs of tab:dimacs: brock200_1 of data/dimacs of
#            PBeFS, the others from $DIMACS_FROM, as .clq or as the .clq.b
#            of the DIMACS challenge converted by lanes/bin2asc.py
: "${TROOT:?set TROOT, see timings/PLAN.md}"
: "${EXP:?set EXP, the folder experiments/hdlpa, see timings/PLAN.md}"
: "${LEMON_ROOT:=$HOME/abLEMON}"
NODE=${NODE:-1}
JOBS=${JOBS:-32}
SRCS=${SRCS:-$TROOT/src}
PBEFS_BUNDLE=${PBEFS_BUNDLE:-$SRCS/pbefs-hdlpa.bundle}
ADS_BUNDLE=${ADS_BUNDLE:-$SRCS/ads-832fea8.bundle}
BLISS_ZIP=${BLISS_ZIP:-$SRCS/bliss-0.77.zip}
FASTFLOW_TAR=${FASTFLOW_TAR:-$SRCS/fastflow-d476f66.tar.gz}
FD_BUNDLE=${FD_BUNDLE:-$SRCS/fd-a744e44.bundle}
PBB_SRC=${PBB_SRC:-$SRCS/pbb}
PBB_BUNDLE=${PBB_BUNDLE:-$SRCS/pbb-c94bfd0.bundle}
REFS_FROM=${REFS_FROM:-$HOME/pbefs-sota-slides/work}
MAPS_FROM=${MAPS_FROM:-$SRCS/maps}
DIMACS_FROM=${DIMACS_FROM:-$SRCS/dimacs}
H=$(cd "$(dirname "$0")" && pwd)
set -u
export OPENBLAS_NUM_THREADS=1
mkdir -p $TROOT/log
cd $TROOT
NUMA="numactl -N $NODE -m $NODE"
# the flags of the reference codes (decision 5 of PLAN.md), not those of
# the counts; no FetchContent may download
FLAGS=(-DCMAKE_BUILD_TYPE=Release
       -DCMAKE_CXX_FLAGS_RELEASE="-O3 -march=native -DNDEBUG"
       -DFETCHCONTENT_FULLY_DISCONNECTED=ON)
PBEFS_OPTS=(-DPBEFS_BUILD_TESTS=OFF -DPBEFS_BUILD_EXAMPLES=OFF
            -DPBEFS_BUILD_TOOLS=ON -DPBEFS_WITH_SYLVAN=OFF
            -DPBEFS_WITH_FASTFLOW=OFF -DPBEFS_WITH_MPI=OFF
            -DBUILD_SHARED_LIBS=OFF)
done_(){ grep -q "^$1 " $TROOT/VERSIONS 2>/dev/null; }
note(){ echo "$1 $2" >> $TROOT/VERSIONS; }
need(){ [ -s "$1" ] || [ -d "$1" ] || { echo "missing $1, see PLAN.md"; return 1; }; }

# a clone of a bundle at a commit: src <dir> <commit> <bundle>
src(){ [ -d $1/.git ] || { need $3 && git clone -q $3 $1; } || return 1
  git -C $1 checkout -q $2 && [ "$(git -C $1 rev-parse --short=7 HEAD)" = $2 ]; }

# what the builds of PBeFS share: ADS 832fea8 and bliss 0.77 (checked by
# the sha256 that the CMakeLists.txt of PBeFS checks)
deps(){ src $TROOT/src-ads 832fea8 $ADS_BUNDLE || return 1
  [ -s $TROOT/src-bliss/bliss-0.77/src/graph.hh ] && return 0
  need $BLISS_ZIP &&
  echo "acc8b98034f30fad24c897f365abd866c13d9f1bb207e398d0caf136875972a4  $BLISS_ZIP" | sha256sum -c --quiet &&
  mkdir -p $TROOT/src-bliss && python3 -m zipfile -e $BLISS_ZIP $TROOT/src-bliss; }

# the tools of PBeFS: tools <name> <src> <targets...>
tools(){ local n=$1 s=$2; shift 2
  ( ulimit -v 64000000
    $NUMA cmake -S $s -B $TROOT/build-$n "${FLAGS[@]}" "${PBEFS_OPTS[@]}" \
      -DFETCHCONTENT_BASE_DIR=$TROOT/fetch-$n \
      -DFETCHCONTENT_SOURCE_DIR_ADS=$TROOT/src-ads \
      -DBLISS_ROOT=$TROOT/src-bliss/bliss-0.77 &&
    timeout 4h $NUMA cmake --build $TROOT/build-$n -j $JOBS --target "$@" ); }

part_pbefs(){
  deps && src $TROOT/src-5b 5b25732 $PBEFS_BUNDLE &&
  tools 5b $TROOT/src-5b AStarBench PDBBench BranchAndBoundBench &&
  note pbefs "PBeFS 5b25732, ADS $(git -C $TROOT/src-ads rev-parse --short=7 HEAD), bliss 0.77"; }

part_pbefs05(){
  deps && src $TROOT/src-05 05aad4f $PBEFS_BUNDLE &&
  tools 05 $TROOT/src-05 AStarBench &&
  note pbefs05 "PBeFS 05aad4f, ADS $(git -C $TROOT/src-ads rev-parse --short=7 HEAD), bliss 0.77"; }

# the tree of the umbrella is unpacked from git archives (no .git: each
# module takes its version from the VERSION.txt of its archive), one per
# line of milp-tree.commits, named <module>-<commit>.tar.gz
part_milp(){
  local M=$TROOT/milp A=$SRCS/milp; mkdir -p $M; cp $H/milp-tree.commits $M/tree.commits
  deps && src $TROOT/src-5b 5b25732 $PBEFS_BUNDLE || return 1
  [ -s $TROOT/src-fastflow/ff/ff.hpp ] || { need $FASTFLOW_TAR &&
    mkdir -p $TROOT/src-fastflow &&
    tar -xzf $FASTFLOW_TAR -C $TROOT/src-fastflow --strip-components=1; } || return 1
  [ -d $M/src ] || ( need $A/umbrella-693162d.tar.gz &&
    rm -rf $M/src.part && mkdir -p $M/src.part &&
    tar -xzf $A/umbrella-693162d.tar.gz -C $M/src.part &&
    while read mod sha; do
      case $mod in pySMSpp|pypsa2smspp|vcpkg-registry|experiments) continue;; esac
      need $A/$mod-${sha:0:7}.tar.gz &&
        tar -xzf $A/$mod-${sha:0:7}.tar.gz -C $M/src.part || exit 1
      echo "$mod ${sha:0:7}" >> $M/src.part/.tree.built
    done < $M/tree.commits && mv $M/src.part $M/src ) || return 1
  ( ulimit -v 32000000
    $NUMA cmake -S $M/src -B $M/build "${FLAGS[@]}" \
      -DFETCHCONTENT_BASE_DIR=$M/fetch \
      -DFETCHCONTENT_SOURCE_DIR_PBEFS=$TROOT/src-5b \
      -DFETCHCONTENT_SOURCE_DIR_ADS=$TROOT/src-ads \
      -DFETCHCONTENT_SOURCE_DIR_FASTFLOW=$TROOT/src-fastflow \
      -DLEMON_ROOT=$LEMON_ROOT -DBUILD_tools=OFF -DBUILD_tests=ON \
      -DBUILD_BinaryKnapsackBlock=ON -DBUILD_GeneralizedAssignmentBlock=ON \
      -DBUILD_BranchAndXSolver=ON -DBUILD_LagrangianDualSolver=ON \
      -DBUILD_BundleSolver=ON -DBUILD_SubGradSolver=ON -DBUILD_MILPSolver=ON &&
    timeout 4h $NUMA cmake --build $M/build -j $JOBS --target \
      BinaryKnapsackBlock_test GeneralizedAssignmentBlock_test \
      GRBMILPSolver HiGHSMILPSolver CPXMILPSolver ) &&
  cp $M/src/.tree.built $M/tree.built &&
  note milp "umbrella 693162d, modules in milp/tree.built, PBeFS 5b25732, ADS 832fea8, FastFlow d476f66"; }

# the codes of refs.txt as fetch.sh built them in $REFS_FROM: each commit
# of its bin/VERSIONS must be that of refs.txt; bin/ and jemalloc/ are
# copied, inst/ hard-linked (copied on another file system); pbnf finds
# jemalloc by the RUNPATH of $REFS_FROM, which therefore has to stay
part_refs(){ local R=$TROOT/refs n c f
  need $REFS_FROM/bin/VERSIONS && need $REFS_FROM/inst || return 1
  src $TROOT/src-5b 5b25732 $PBEFS_BUNDLE || return 1
  for n in pbnf pbnf-jinnai hda search hog2 instances jemalloc dao-map dao-scen; do
    c=$(awk -v n=$n '$1 == n { print $2 }' $TROOT/src-5b/tools/bench/sota/refs.txt)
    grep -q "^$n $c\$" $REFS_FROM/bin/VERSIONS ||
      { echo "refs: $n is not at $c in $REFS_FROM"; return 1; }
  done
  mkdir -p $R && cp -a $REFS_FROM/bin $REFS_FROM/jemalloc $R/ &&
  { cp -al $REFS_FROM/inst $R/ 2>/dev/null || cp -a $REFS_FROM/inst $R/; } || return 1
  for f in bin/search-15md bin/pbnf-tiles_search bin/hda bin/hog2 \
           inst/tiles15/burns/1 inst/tiles15/burns/100 inst/msa/PAM250; do
    need $R/$f || return 1; done
  for f in $R/bin/*; do
    [ -x $f ] && ldd $f 2>&1 | grep -q "not found" &&
      { echo "refs: $f lacks a library"; return 1; }
  done
  note refs "from $REFS_FROM: $(grep -v '^#' $R/bin/VERSIONS | tr '\n' ';')"; }

part_fd(){
  src $TROOT/fd a744e44 $FD_BUNDLE &&
  ( cd $TROOT/fd && ulimit -v 32000000 &&
    timeout 2h $NUMA python3 build.py release -j $JOBS ) &&
  note fd "Fast Downward a744e44, build.py release"; }

part_pbb(){
  if [ -d $PBB_SRC/.git ]; then
    [ -d $TROOT/pbb/.git ] || git clone -q $PBB_SRC $TROOT/pbb || return 1
  elif [ ! -s $PBB_BUNDLE ]; then
    echo "no source of pbb: a clone of https://github.com/jangmys/pbb.git holding c94bfd0 in $PBB_SRC, or a bundle in $PBB_BUNDLE (see PLAN.md)"
    return 1
  fi
  src $TROOT/pbb c94bfd0 $PBB_BUNDLE &&
  ( ulimit -v 32000000
    $NUMA cmake -S $TROOT/pbb -B $TROOT/pbb/build -DCMAKE_BUILD_TYPE=Release \
      -DFETCHCONTENT_FULLY_DISCONNECTED=ON &&
    timeout 1h $NUMA cmake --build $TROOT/pbb/build -j $JOBS ) &&
  note pbb "pbb c94bfd0, its CMake Release"; }

part_maps(){ local m s
  while read -r m s; do
    mkdir -p $TROOT/maps/${m%/*} && need $MAPS_FROM/$m.map &&
    cp $MAPS_FROM/$m.map $TROOT/maps/$m.map &&
    echo "$s  $TROOT/maps/$m.map" | sha256sum -c --quiet || return 1
  done <<'EOF'
dao/brc202d ee4f1b89431452b6a07f7a56c6ca653edd7f9f9f32906ab8280fb1a76e4b8a24
dao/brc203d 1695b540c444f8d7e3693c48bb4481dfe0333046dd8754848d6c82850941779d
dao/den520d 06575cc259ea90e6dad003a72f891ab9f82cc9f5e5de4a5f46b90125a46e5f90
dao/hrt201n 93db40955080660737b8e406768924927e5d284b53506b016bf567a1127970f9
dao/lak503d 94b1fac51ae126ff9beb95531cfa30bedb3ea131371df53e6ccb74043e551fc0
dao/ost003d 2081e15b565f6285eb59308b3626a61843763a0df14756ff5906ab0bb8f34c3d
street/Berlin_0_512 668bc902c07623fa2d0863247b7c2c1b44669868e05f10bcf84ba86ac8537b47
EOF
  note maps "Moving AI dao (of dao-map.zip 229393a), street, 7 maps"; }

part_dimacs(){ local g miss=
  src $TROOT/src-5b 5b25732 $PBEFS_BUNDLE || return 1
  mkdir -p $TROOT/dimacs && cd $TROOT/dimacs &&
  cp $TROOT/src-5b/data/dimacs/brock200_1.clq . || return 1
  for g in brock200_2 brock200_3 brock200_4 hamming8-4 keller4 MANN_a27 \
           p_hat300-1 p_hat300-2 p_hat300-3; do
    [ -s $g.clq ] && continue
    if [ -s $DIMACS_FROM/$g.clq ]; then cp $DIMACS_FROM/$g.clq .
    elif [ -s $DIMACS_FROM/$g.clq.b ]; then
      python3 -I $EXP/lanes/bin2asc.py $DIMACS_FROM/$g.clq.b > $g.clq || return 1
    else miss="$miss $g"; fi
  done
  [ -z "$miss" ] || { echo "no graph$miss in $DIMACS_FROM: the .clq.b of http://archive.dimacs.rutgers.edu/pub/challenge/graph/benchmarks/clique, see PLAN.md"; return 1; }
  note dimacs "DIMACS cliques, 10 graphs"; }

PARTS=${*:-pbefs pbefs05 milp refs fd pbb maps dimacs}
for p in $PARTS; do
  done_ $p && continue
  echo "$(date -u +%FT%TZ) build $p"
  part_$p > $TROOT/log/build-$p.log 2>&1 || { echo "BUILD-FAILED $p"; exit 1; }
done
echo BUILD-DONE
