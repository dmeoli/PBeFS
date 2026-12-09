#!/bin/bash
###############################################################################
#                                                                             #
#   structures.sh: A* on the data structures of ADS, std and Boost            #
#                                                                             #
#   Usage:  structures.sh <out> <build ads> <build std> <build boost>         #
#                         [<first core> <NUMA node>]                          #
#                                                                             #
#   Runs tools/AStarBench of the three builds, made with PBEFS_STRUCTURES     #
#   ads, std and boost, on instances of growing size: the 15-puzzle in four   #
#   bands of the instances of Korf, by the nodes that A* expands (about 1e5,  #
#   1e6, 1e7 and above 7e7; the band all is the 100 instances, or those of    #
#   KORFIDS, e.g., 1,5,9), random grids of 2000 to 20000 cells a side, 35%    #
#   blocked, with 4 and 8 moves (the first three seeds whose corners connect, #
#   which A* of the build ads finds), and the Moving AI maps of MAPS with 8   #
#   moves, each entry <map>@<sx>,<sy>,<gx>,<gy> as in a line of its           #
#   scenarios. Each instance is solved by sequential A* (with both OPEN lists #
#   on the 15-puzzle, with the one of its cost on the grids) and by the       #
#   parallel searches of PAR (default HDA*, whose structures are those of     #
#   each thread, and SPA*, whose CLOSED is shared) on each number of threads  #
#   of THREADS (default 1 2 4 8 16), once for each repetition of REPS         #
#   (default 1 2) with every set, the sets taking turns so that a drift of    #
#   the machine falls on all of them; structures.py makes the tables. Each    #
#   run is a process of its own, pinned to the cores <first core> , ... of    #
#   the NUMA node <NUMA node> (default 96 and 1, and a first core - binds the #
#   run to the node alone) with its memory on that node, at most TLIM seconds #
#   if given, and the two runs of a set are its A/A; its line ends with the   #
#   peak resident memory of the process in KB. With GRIND=1 the runs are      #
#   those of A* alone under the cache simulator of Valgrind (cachegrind), and #
#   the line ends with its counts of instructions, reads, writes and misses   #
#   of the first level and of the last level, the caches being those of       #
#   CACHES (default 32 KB and 8 ways for the first level of instructions and  #
#   of data, 32 MB and 16 ways for the last, lines of 64 bytes, i.e., a core  #
#   of AMD Zen 4 with the L3 of its CCD). Each instance is then solved by A*  #
#   once more with each set from its goal, in a line whose repetition is      #
#   base, whose counts (the start of the process, the reading of the instance #
#   and the construction of the domain and of the empty structures)           #
#   structures.py subtracts. The campaign holds a lock (flock) on each of its #
#   cores, as many as the largest number of THREADS, in LOCKS (default        #
#   /tmp/pbefs-bench-locks), so that a second campaign on the same cores      #
#   waits for it. BANDS, SIDES and MAPS restrict the instances, PAR and       #
#   THREADS the parallel runs. Linux only: numactl places the runs; launch.sh #
#   starts it detached, with its PID saved.                                   #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

set -u
OUT=$(realpath -m "$1")
declare -A BUILD=( [ads]=$(realpath "$2") [std]=$(realpath "$3")
                   [boost]=$(realpath "$4") )
C0=${5:-96}
NODE=${6:-1}
SRC=$(realpath "$(dirname "$0")/../..")
K=$SRC/data/15-puzzle/korf100.txt
BANDS=${BANDS-"1e5 1e6 1e7 1e8"}
SIDES=${SIDES-"2000 5000 10000 20000"}
MAPS=${MAPS-}
PAR=${PAR-"hda spa"}
THREADS=${THREADS:-"1 2 4 8 16"}
TMAX=$(printf '%s\n' $THREADS | sort -n | tail -1)
REPS=${REPS:-"1 2"}
TLIM=${TLIM:-0}
GRIND=${GRIND:-0}
[ "$GRIND" = 1 ] && PAR=""
SETS="ads std boost"
LOCKS=${LOCKS:-/tmp/pbefs-bench-locks}
mkdir -p "$OUT" "$LOCKS"
export PBEFS_PIN=1

# a lock on each of the cores of the campaign, held until it ends
if [ "$C0" != - ]; then
  for c in $(seq "$C0" $(( C0 + TMAX - 1 ))); do
    exec {fd}> "$LOCKS/core$c"
    flock -n "$fd" || { echo "core $c is busy, waiting" >&2; flock "$fd"; }
  done
fi

# the instances of Korf in each band, by the nodes that A* expands
declare -A KORF=( [1e5]=48,55,19,85,47,73,97,31,86,30
                  [1e6]=65,6,39,96,18,74,23,46,62,83
                  [1e7]=98,84,27,52,22,1,32,10,91,33
                  [1e8]=66,49,17,60,82,88
                  [all]=${KORFIDS:-$(seq -s, 1 100)} )

header="set,rep,size,domain,instance,algo,runtime,dist,threads,batch,flush,"
header+="open,status,cost,expanded,reexpanded,generated,duplicates,sent,"
header+="messages,stored,LB,CO,seconds,weight,bound,paths,evaluated,"
header+="iterations,LBstored,SO,estCO,estLB,sparsity,effesti,chosen,layout,"
header+="bytes,sent_bytes,bytes_nodes,bytes_closed,bytes_open,rss_kb"
EVENTS="Ir I1mr ILmr Dr D1mr DLmr Dw D1mw DLmw"
CACHES=${CACHES:-"--I1=32768,8,64 --D1=32768,8,64 --LL=33554432,16,64"}
[ "$GRIND" = 1 ] && header+=",${EVENTS// /,}"
[ -f "$OUT/structures.csv" ] || echo "$header" > "$OUT/structures.csv"

# runs AStarBench of the set s on t cores, the line prefixed by set, rep
# and size and followed by the peak resident memory of the process (and by
# the counts of cachegrind with GRIND=1)
run() { # set rep size cores options...
  local s=$1 rep=$2 size=$3 t=$4 place line extra rc
  shift 4
  if [ "$C0" = - ]; then
    place="--cpunodebind=$NODE"
  else
    place="--physcpubind=$C0-$(( C0 + t - 1 ))"
  fi
  local tmp=$OUT/run.$$
  if [ "$GRIND" = 1 ]; then
    line=$(numactl $place --membind="$NODE" \
             /usr/bin/time -f %M -o "$tmp.rss" timeout "$TLIM" \
             valgrind -q --tool=cachegrind --cache-sim=yes $CACHES \
             --cachegrind-out-file="$tmp.cg" "${BUILD[$s]}/tools/AStarBench" \
             "$@" 2>> "$OUT/errors.log")
    rc=$?
    # the counts of the summary, in the order of EVENTS
    extra=$(awk -v want="$EVENTS" '
      /^events:/  { for( i = 2 ; i <= NF ; ++i ) col[ $i ] = i - 1 }
      /^summary:/ { n = split( want , w , " " ) ; s = ""
                    for( i = 1 ; i <= n ; ++i )
                     s = s "," $( col[ w[ i ] ] + 1 )
                    print s }' "$tmp.cg" 2> /dev/null)
  else
    line=$(numactl $place --membind="$NODE" \
             /usr/bin/time -f %M -o "$tmp.rss" timeout "$TLIM" \
             "${BUILD[$s]}/tools/AStarBench" "$@" 2>> "$OUT/errors.log")
    rc=$?
    extra=
  fi
  [ $rc -eq 0 ] || echo "$s,$rep,$size,$*: exit $rc" >> "$OUT/errors.log"
  [ -n "$line" ] &&
    echo "$line" |
      sed "s/^/$s,$rep,$size,/; s/\$/,$(tail -1 "$tmp.rss")$extra/" \
        >> "$OUT/structures.csv"
  rm -f "$tmp.rss" "$tmp.cg"
  }

# an instance with every search, once for each of REPS with every set in
# turn; the parallel searches take the OPEN list of the cost, and the
# 15-puzzle runs A* with both
all() { # size options...
  local size=$1
  shift
  for rep in $REPS; do
    for s in $SETS; do
      if [ "$size" != "${size#1e}" ] || [ "$size" = all ]; then
        run "$s" "$rep" "$size" 1 "$@" --algo astar --open buckets
        run "$s" "$rep" "$size" 1 "$@" --algo astar --open heap
      else
        run "$s" "$rep" "$size" 1 "$@" --algo astar
      fi
      for a in $PAR; do
        for t in $THREADS; do
          if [ "$a" = hda ]; then
            run "$s" "$rep" "$size" "$t" "$@" --algo hda --threads "$t" \
                --dist Z
          else
            run "$s" "$rep" "$size" "$t" "$@" --algo "$a" --threads "$t"
          fi
        done
      done
    done
  done
  # with GRIND=1, the run of each set whose start is its goal, whose counts
  # (the start of the process, the reading of the instance, the domain and
  # the empty structures) structures.py subtracts
  [ "$GRIND" = 1 ] || return
  for s in $SETS; do
    if [ "$size" != "${size#1e}" ] || [ "$size" = all ]; then
      run "$s" base "$size" 1 "$@" $GOAL --algo astar --open buckets
      run "$s" base "$size" 1 "$@" $GOAL --algo astar --open heap
    else
      run "$s" base "$size" 1 "$@" $GOAL --algo astar
    fi
  done
  }

# the options that make the start of an instance its goal
[ "$GRIND" = 1 ] &&
  echo "0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 0" > "$OUT/goal15.txt"
GOAL="--file $OUT/goal15.txt --ids 1"
for b in $BANDS; do
  for i in ${KORF[$b]//,/ }; do
    all "$b" --file "$K" --ids "$i"
  done
done

# the first three seeds whose grid of the given side connects its corners
# with 4 moves, and hence with 8 too
seeds() { # side
  local n=0 seed
  for seed in $(seq 1 50); do
    if "${BUILD[ads]}/tools/AStarBench" --domain grid4 --algo astar \
         --random "$1x$1:0.35:$seed" | grep -q ',solved,'; then
      echo "$seed"
      n=$(( n + 1 ))
      [ $n -eq 3 ] && return
    fi
  done
  }

for m in $MAPS; do
  p=${m#*@}
  GOAL="--points ${p%,*,*},${p%,*,*}"
  all "$(basename "${m%@*}" .map)@${p//,/-}" --domain grid8 --file "${m%@*}" \
      --points "$p"
done

for side in $SIDES; do
  S=$(seeds "$side")
  GOAL="--points 0,$(( side - 1 )),0,$(( side - 1 ))"
  for moves in 4 8; do
    for seed in $S; do
      all "$side" --domain grid$moves --random "${side}x$side:0.35:$seed"
    done
  done
done
