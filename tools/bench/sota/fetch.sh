#!/bin/bash
###############################################################################
#                                                                             #
#   fetch.sh: the reference codes of the campaign, fetched and built          #
#                                                                             #
#   Usage:  fetch.sh <work> [<names>...]                                      #
#                                                                             #
#   Fetches each code of refs.txt (all, or those named) at its commit into    #
#   <work>/src/<name>, copies it into <work>/build/<name>, where the few      #
#   changes listed below are made to the copy, and compiles it there with     #
#   commands of this script (never with the makefiles or the scripts of the   #
#   code), the binaries going to <work>/bin. Every compilation runs under     #
#   ulimit -v (BUILD_MEM kB, default 8000000) and timeout (BUILD_TIME,        #
#   default 30m), JOBS at a time (default 4); CXX, CC and MPICXX name the     #
#   compilers (g++, gcc, mpicxx) and FLAGS the optimization, the same for     #
#   every code (default -O3 -march=native -DNDEBUG), to which each code adds  #
#   only what it needs to compile. The searches of Burns et al. and of Jinnai #
#   and Fukunaga are linked with jemalloc, as in their papers, built from its #
#   release 5.3.0 in <work>/jemalloc. The log is <work>/build.log, and        #
#   <work>/bin/VERSIONS lists the commits, the compilers and the flags. The   #
#   name pbefs builds PBeFS from this source tree (AStarBench, AStarBenchMPI, #
#   PDBBench and BranchAndBoundBench) with the same flags, and with           #
#   PBEFS_FLATTEN_SEARCH as the timed runs want unless FLATTEN is 0, installs #
#   its package for drivers/korf24pdb and writes with it the tables of the    #
#   24-puzzle of hda in <work>/pdb/korf24, with the blank ignored, which      #
#   drivers/pdbcheck24 checks through the heuristic of hda; the names dao-map #
#   and dao-scen fetch the maps of Moving AI; dimacs-clique fetches the       #
#   DIMACS graphs of the maximum clique from the repository of CliSAT into    #
#   <work>/inst/dimacs-clique, and clisat, only when named, the binary        #
#   release of CliSAT into <work>/bin/CliSAT (a file of a repository is       #
#   checked by its git hash), and fast-downward, only when named, the planner #
#   Fast Downward, built by its own script in <work>/src/fast-downward and    #
#   run by the campaign as an external binary (block lmcut).                  #
#                                                                             #
#   The changes to the copies:                                                #
#   - pbnf, pbnf-jinnai: the alarm of tiles_search and grid_search (120 s and #
#     180 s) is raised to 10^6 s, the campaign giving its own timeout to each #
#     run;                                                                    #
#   - hda: dist_hash.hpp, missing from the repository, is added from          #
#     drivers/shim, and the main program is drivers/hda.cc (threads) or       #
#     drivers/hda_mpi.cc (MPI), main/ being missing too, and the logging of   #
#     the order of every expansion (ANALYZE_ORDER, defined at this commit in  #
#     hdastar_comb.hpp, an analysis of section 3.1 of JAIR 2017) is turned    #
#     off, as the sleep of 5 s with which each of its threads ends after the  #
#     search;                                                                 #
#   - search: the solver of the 15-puzzle is tiles/main_mdist.cc compiled     #
#     with -DWIDTH=4 -DHEIGHT=4, as tiles/defs.sh gives;                      #
#   - hog2: the main program is drivers/hog2.cpp, over the few sources of     #
#     hog2 it needs;                                                          #
#   - path-planning: the main program is drivers/pathplanning.cpp, over the   #
#     LPA*, the D* Lite and the utilities of the library, whose members are   #
#     made public (the driver calls the procedures of the papers, not Plan),  #
#     whose heuristic is the Manhattan distance of its 4 moves instead of the #
#     Euclidean one, and whose ComputeShortestPath counts the extractions     #
#     from U in pbefs_pops.                                                   #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

set -Eeu
WORK=$(realpath -m "$1")
shift
HERE=$(realpath "$(dirname "$0")")
DRV=$HERE/drivers
CXX=${CXX:-g++}
CC=${CC:-gcc}
MPICXX=${MPICXX:-mpicxx}
FLAGS=${FLAGS:--O3 -march=native -DNDEBUG}
JOBS=${JOBS:-4}
FLATTEN=${FLATTEN:-1}
BUILD_MEM=${BUILD_MEM:-8000000}
BUILD_TIME=${BUILD_TIME:-30m}
BIN=$WORK/bin
LOG=$WORK/build.log
mkdir -p "$WORK/src" "$WORK/build" "$BIN"
export CXX CC MPICXX FLAGS BUILD_MEM BUILD_TIME LOG

# the records of refs.txt: name, commit or sha256, url
declare -A COMMIT URL
name=
while read -r a b _; do
  case $a in
    ''|'#'*) ;;
    http*) URL[$name]=$a ;;
    *) name=$a; COMMIT[$a]=$b ;;
  esac
done < "$HERE/refs.txt"
NAMES=("$@")
[ ${#NAMES[@]} -gt 0 ] ||
  NAMES=(jemalloc pbnf pbnf-jinnai hda search hog2 path-planning instances
         dao-map dao-scen dimacs-clique pbefs)

say() { echo "[fetch $(date +%T)] $*" | tee -a "$LOG" >&2; }
trap 'say "failed at line $LINENO: $BASH_COMMAND"' ERR

# a command under the caps of a compilation, its output in the log
capped() {
  ( ulimit -v "$BUILD_MEM"; exec timeout "$BUILD_TIME" "$@" ) >> "$LOG" 2>&1
  }
export -f capped

# compiles the sources (relative to the current directory) into objects of
# the directory obj/, JOBS at a time: compile <compiler> <flags> -- <files>
compile() {
  local cc=$1 fl=$2
  shift 3
  mkdir -p obj
  printf '%s\n' "$@" | xargs -P "$JOBS" -I{} bash -c \
    'o=obj/$(echo "{}" | tr / _).o; [ -s "$o" ] ||
     capped '"$cc"' '"$fl"' -c "{}" -o "$o" || { echo "failed: {}" >&2;
     exit 255; }'
  }

# the source of a git code at its commit, in $WORK/src/<name>
fetch_git() {
  local n=$1 d=$WORK/src/$1
  if [ -d "$d/.git" ] &&
     [ "$(git -C "$d" rev-parse HEAD 2>/dev/null)" = "${COMMIT[$n]}" ]; then
    return
  fi
  rm -rf "$d"
  git init -q "$d"
  git -C "$d" fetch -q --depth 1 "${URL[$n]}" "${COMMIT[$n]}"
  git -C "$d" -c advice.detachedHead=false checkout -q FETCH_HEAD
  [ "$(git -C "$d" rev-parse HEAD)" = "${COMMIT[$n]}" ]
  }

# a fresh copy of the source of <name>, without its history
fresh() {
  rm -rf "$WORK/build/$1"
  mkdir -p "$WORK/build/$1"
  (cd "$WORK/src/$1" && tar --exclude=.git -cf - .) |
    (cd "$WORK/build/$1" && tar -xf -)
  }

# a file of a URL checked by its sha256, or by its git hash (blob:), in
# $WORK/src
fetch_file() {
  local n=$1 f=$WORK/src/$(basename "${URL[$1]}")
  [ -s "$f" ] || curl -sSfL -o "$f" "${URL[$n]}"
  case ${COMMIT[$n]} in
    blob:*) [ "$(git hash-object "$f")" = "${COMMIT[$n]#blob:}" ] || {
              say "$n: $f has not the git hash of refs.txt"; rm -f "$f"
              exit 1; } ;;
    *) echo "${COMMIT[$n]}  $f" | sha256sum -c --quiet ;;
  esac
  }

# the DIMACS graphs of the maximum clique: the files .clq of the archive of
# CliSAT, by their base names, in $WORK/inst/dimacs-clique
fetch_cliques() {
  fetch_file dimacs-clique
  local d=$WORK/inst/dimacs-clique
  mkdir -p "$d"
  python3 -I - "$WORK/src/dimacs.zip" "$d" <<'EOF'
import os, sys, zipfile
z, d = sys.argv[1], sys.argv[2]
with zipfile.ZipFile(z) as f:
    for m in f.infolist():
        b = os.path.basename(m.filename)
        if b.endswith('.clq') and not m.is_dir():
            with f.open(m) as i, open(os.path.join(d, b), 'wb') as o:
                o.write(i.read())
EOF
  }

# the binary release of CliSAT, in $WORK/bin/CliSAT
fetch_clisat() {
  fetch_file clisat
  cp "$WORK/src/CliSAT_2024_07_06" "$BIN/CliSAT"
  chmod +x "$BIN/CliSAT"
  }

# Fast Downward, only when named: a planner under the GPL that the
# campaign runs as an external binary (its driver fast-downward.py, in
# $WORK/src/fast-downward), built in its own tree by its own build script,
# as its users build it; nothing of it is copied, changed or read
build_fd() {
  fetch_git fast-downward
  (cd "$WORK/src/fast-downward" &&
     CMAKE_BUILD_PARALLEL_LEVEL=$JOBS capped python3 build.py release)
  }

JE=$WORK/jemalloc
JELINK="-L$JE/lib -Wl,-rpath,$JE/lib -ljemalloc"

build_jemalloc() {
  [ -s "$JE/lib/libjemalloc.so" ] && return
  local t=$WORK/src/jemalloc-5.3.0.tar.bz2
  fetch_file jemalloc
  rm -rf "$WORK/build/jemalloc"
  mkdir -p "$WORK/build/jemalloc"
  tar -xjf "$t" -C "$WORK/build/jemalloc" --strip-components 1
  (cd "$WORK/build/jemalloc" &&
     capped ./configure --prefix="$JE" --disable-stats --disable-doc \
       --disable-cxx CC="$CC" &&
     capped make -j "$JOBS" build_lib_shared &&
     capped make install_lib_shared install_include)
  }

# PBNF and its fork: the library lockfree, the sources of the makefile and
# the two solvers, in the standard of C++ of each makefile (none, i.e.,
# C++98 for the g++ of its time, and C++11 for the fork)
build_pbnf() {
  local n=$1 std=$2 b=$WORK/build/$1/src
  fresh "$n"
  cd "$b"
  sed -i 's/timelimit = [0-9]*;/timelimit = 1000000;/' tiles_search.cc \
    grid_search.cc
  grep -q 'timelimit = 1000000;' tiles_search.cc grid_search.cc
  (cd lockfree && compile "$CC" "$FLAGS -w -Iinclude" -- src/mem.c \
     src/queue.c src/prio_queue.c src/hashtbl.c src/ordlist_harris.c \
     src/atomic_x86_64.c && capped ar crs liblockfree.a obj/*.o)
  local src
  src=$(sed -n '/^SRC=/,/^$/p' Makefile | tr -d '\\' | tr ' \t' '\n\n' |
        grep '\.cc$')
  # shellcheck disable=SC2086
  compile "$CXX" "-std=$std $FLAGS -D_64_BIT_LONG -w -pthread" -- \
    $src util/x86_64_atomic_int.cc
  for p in tiles_search grid_search; do
    capped "$CXX" -std=$std $FLAGS -D_64_BIT_LONG -w -pthread \
      -o "$BIN/$n-$p" $p.cc obj/*.o lockfree/liblockfree.a $JELINK
  done
  cd - > /dev/null
  }

# Hash-Distributed-Astar: the threads and, with MPI, the processes
build_hda() {
  local b=$WORK/build/hda/src
  fresh hda
  cp "$DRV/shim/dist_hash.hpp" "$b/"
  cd "$b"
  sed -i -e 's|^#define ANALYZE_ORDER|// #define ANALYZE_ORDER|' \
         -e 's|^\t\tsleep(5);|\t\t// sleep(5);|' hdastar_comb.hpp
  if grep -q -e '^#define ANALYZE_ORDER' -e '^\s*sleep(5);' hdastar_comb.hpp
  then
    say "hda: hdastar_comb.hpp not changed"
    exit 1
  fi
  local fl="-std=c++11 $FLAGS -w -pthread -include cassert -I$b"
  compile "$CXX" "$fl" -- tiles.cc tiles24.cc msa/msa.cc utils.cc fatal.cc
  capped "$CXX" $fl -o "$BIN/hda" "$DRV/hda.cc" obj/*.o $JELINK
  capped "$CXX" $fl -o "$BIN/pdbcheck24" "$DRV/pdbcheck24.cc" \
    obj/tiles24.cc.o obj/utils.cc.o obj/fatal.cc.o
  if command -v "$MPICXX" > /dev/null; then
    capped "$MPICXX" $fl -o "$BIN/hda-mpi" "$DRV/hda_mpi.cc" \
      obj/tiles.cc.o obj/utils.cc.o obj/fatal.cc.o $JELINK
  else
    say "hda: no $MPICXX, hda-mpi not built"
  fi
  cd - > /dev/null
  }

# the search code of Burns et al. (SoCS 2012): the A* and IDA* of the
# 15-puzzle with the Manhattan distance
build_search() {
  local b=$WORK/build/search
  fresh search
  cd "$b"
  # the headers that the libstdc++ of its time included by other headers
  local fl="-std=c++11 $FLAGS -w -DWIDTH=4 -DHEIGHT=4 -include algorithm"
  fl="$fl -include cstdint -include cstring -include limits"
  compile "$CC" "-std=c99 $FLAGS -w" -- utils/hash.c
  compile "$CXX" "$fl" -- utils/fatal.cc utils/time.cc utils/datafile.cc \
    utils/testing.cc utils/rand.cc utils/encode.cc \
    utils/geom2d.cc utils/rank.cc utils/math.cc utils/mem.cc utils/fs.cc \
    utils/str.cc structs/stn.cc rdb/rdb.cc search/search.cc \
    search/anyprof/profile.cc tiles/tiles.cc tiles/mdist.cc tiles/pdb.cc \
    tiles/main_mdist.cc
  capped "$CXX" $fl -o "$BIN/search-15md" obj/*.o -lrt
  cd - > /dev/null
  }

# hog2: the driver over the sources it needs
build_hog2() {
  local b=$WORK/build/hog2
  fresh hog2
  cd "$b"
  local inc fl
  inc=$(find . -type d \( -name .git -o -name demos -o \
          -name apps -o -name deprecated -o -name tests -o -name web \
          -o -name docs -o -name build \) -prune -o -type d -print |
        grep -v ' ' | sed 's/^/-I/' | tr '\n' ' ')
  fl="-std=c++17 $FLAGS -w -pthread -DNO_OPENGL $inc"
  # shellcheck disable=SC2086
  compile "$CXX" "$fl" -- $(cat "$DRV/hog2.sources")
  # shellcheck disable=SC2086
  capped "$CXX" $fl -o "$BIN/hog2" "$DRV/hog2.cpp" obj/*.o
  cd - > /dev/null
  }

# the LPA* and the D* Lite of vss2sn/path_planning under drivers/
# pathplanning.cpp, each change of the copy checked by the number of lines
# it changes
build_pathplanning() {
  fresh path-planning
  local b=$WORK/build/path-planning
  # edit <lines that must match> <regular expression> <sed script> <files>
  edit() {
    local want=$1 re=$2 script=$3 n
    shift 3
    n=$(cat "$@" | grep -c -- "$re")
    [ "$n" = "$want" ] || { say "path-planning: $re matched $n lines"
                           exit 1; }
    sed -i "$script" "$@"
    }
  local lpa=src/lpa_star.cpp dsl=src/d_star_lite.cpp
  local euclid='std::sqrt(std::pow(n1.x_ - n2.x_, 2) + '
  euclid+='std::pow(n1.y_ - n2.y_, 2))'
  local manhattan='std::abs(n1.x_ - n2.x_) + std::abs(n1.y_ - n2.y_)'
  cd "$b"
  # some sources of the library end their lines by CR LF, which the anchored
  # expressions below would not match
  sed -i 's/\r$//' "$lpa" "$dsl" include/path_planning/lpa_star.hpp \
    include/path_planning/d_star_lite.hpp lib/utils/include/utils/utils.hpp \
    include/path_planning/planner.hpp
  edit 2 '^ private:' 's/^ private:/ public:/' \
    include/path_planning/lpa_star.hpp include/path_planning/d_star_lite.hpp
  # the grid of the base class, which the driver reads and changes
  edit 1 '^ protected:' 's/^ protected:/ public:/' \
    include/path_planning/planner.hpp
  edit 2 "$euclid" "s|$euclid|$manhattan|" "$lpa" "$dsl"
  edit 2 '^    U_\.pop();$' \
    's/^    U_\.pop();$/    U_.pop();\n    ++pbefs_pops;/' "$lpa" "$dsl"
  edit 1 '^#endif  // UTILS_H' \
    's|^#endif  // UTILS_H|inline long long pbefs_pops = 0;\n&|' \
    lib/utils/include/utils/utils.hpp
  local fl="-std=c++17 $FLAGS -w -DRUN_TESTS -Iinclude -Ilib/utils/include"
  # shellcheck disable=SC2086
  compile "$CXX" "$fl" -- "$lpa" "$dsl" lib/utils/src/utils.cpp
  # shellcheck disable=SC2086
  capped "$CXX" $fl -o "$BIN/pathplanning" "$DRV/pathplanning.cpp" obj/*.o
  cd - > /dev/null
  }


# PBeFS from this source tree: AStarBench, AStarBenchMPI and PDBBench with
# the flags FLAGS (Release and the options of PBEFS_CXX_OPTIONS), the
# package installed in $WORK/pbefs-install for drivers/korf24pdb, and the
# two tables of the 24-puzzle of the solver of Jinnai in $WORK/pdb/korf24
build_pbefs() {
  local b=$WORK/pbefs src
  src=$(realpath "$HERE/../../..")
  local opts
  opts=$(echo "$FLAGS" | tr ' ' '\n' | grep -v -e '^-O' -e '^-DNDEBUG$' |
         paste -sd';')
  capped cmake -S "$src" -B "$b" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_COMPILER="$CXX" -DPBEFS_CXX_OPTIONS="$opts" \
    -DPBEFS_BUILD_TESTS=OFF -DPBEFS_BUILD_EXAMPLES=OFF \
    -DPBEFS_WITH_SYLVAN=OFF -DPBEFS_FLATTEN_SEARCH=$([ "$FLATTEN" = 0 ] &&
                                                     echo OFF || echo ON)
  local t=AStarBench
  cmake --build "$b" --target help > "$b/targets.txt"
  grep -q AStarBenchMPI "$b/targets.txt" &&
    t="$t AStarBenchMPI"
  # shellcheck disable=SC2086
  capped cmake --build "$b" -j "$JOBS" --target $t PDBBench \
    BranchAndBoundBench
  # the package from a build of the library alone, since the install rules
  # of the tools want all of them built
  capped cmake -S "$src" -B "$WORK/pbefs-lib" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_COMPILER="$CXX" -DPBEFS_BUILD_TESTS=OFF \
    -DPBEFS_BUILD_EXAMPLES=OFF -DPBEFS_BUILD_TOOLS=OFF -DPBEFS_WITH_SYLVAN=OFF
  capped cmake --build "$WORK/pbefs-lib" -j "$JOBS"
  capped cmake --install "$WORK/pbefs-lib" --prefix "$WORK/pbefs-install"
  capped cmake -S "$DRV" -B "$WORK/build/drivers" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER="$CXX" \
    -DCMAKE_PREFIX_PATH="$WORK/pbefs-install"
  capped cmake --build "$WORK/build/drivers"
  cp "$WORK/build/drivers/korf24pdb" "$BIN/"
  # the tables with the blank ignored (blank-ignored marks them: those of
  # before, with the blank minimized, are not consistent and are built
  # again), checked through the heuristic of the solver itself
  local k=$WORK/pdb/korf24
  mkdir -p "$k"
  if [ ! -e "$k/blank-ignored" ] ||
     [ ! -s "$k/pat24.34891314.tab" ]; then
    rm -f "$k/blank-ignored"
    capped "$BIN/korf24pdb" "$k" "$JOBS"
    touch "$k/blank-ignored"
  fi
  if [ -x "$BIN/pdbcheck24" ]; then
    capped "$BIN/pdbcheck24" "$k" 1000 200 || {
      say "hda: the tables of the 24-puzzle are not consistent"
      exit 1
    }
  fi
  # the tables of PBeFS for the 24-puzzle and the cube, built once here so
  # that no run of the campaign builds them
  for blank in minimized ignored; do
    capped "$b/tools/PDBBench" --mode table --puzzle 24 --heur 6666 \
      --enc nibble --blank "$blank" --reflect 1 --samples 1 \
      --build "$JOBS" --cache "$WORK/pdb/pbefs" > /dev/null
  done
  capped "$b/tools/AStarBench" --domain rubik --size 1 --ids 1 --pdb korf \
    --cache "$WORK/pdb/rubik" --algo ida > /dev/null
  }

for n in "${NAMES[@]}"; do
  say "$n ${COMMIT[$n]:-}"
  case $n in
    jemalloc) build_jemalloc ;;
    pbnf) fetch_git pbnf; build_jemalloc; build_pbnf pbnf gnu++98 ;;
    pbnf-jinnai) fetch_git "$n"; build_jemalloc; build_pbnf "$n" gnu++11 ;;
    hda) fetch_git hda; build_jemalloc; build_hda ;;
    search) fetch_git search; build_search ;;
    hog2) fetch_git hog2; build_hog2 ;;
    path-planning) fetch_git path-planning; build_pathplanning ;;
    instances) fetch_git instances ;;
    dao-map|dao-scen) fetch_file "$n" ;;
    dimacs-clique) fetch_cliques ;;
    clisat) fetch_clisat ;;
    fast-downward) build_fd ;;
    pbefs) build_pbefs ;;
    *) say "unknown code $n"; exit 1 ;;
  esac
done

{
  echo "# $(date -Iseconds) on $(hostname)"
  echo "# CXX $($CXX --version | head -1)"
  echo "# MPICXX $($MPICXX --showme:version 2>/dev/null || echo none)"
  echo "# FLAGS $FLAGS"
  for n in "${!COMMIT[@]}"; do echo "$n ${COMMIT[$n]}"; done | sort
  echo "pbefs $(git -C "$HERE" rev-parse HEAD 2>/dev/null || echo unknown)"
} > "$BIN/VERSIONS"
say "done: $(ls "$BIN" | tr '\n' ' ')"

###############################################################################
############################### End of fetch.sh ###############################
###############################################################################
