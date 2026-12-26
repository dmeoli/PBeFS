#!/bin/bash
# counts of the incremental B&B (no timings): run on fenchel, NUMA node 0,
# from $PBEFS_WORK (default ~/pbefs-ci-incbnb, where it ran), one bench
# at a time; writes counts-*.csv here
W=${PBEFS_WORK:-~/pbefs-ci-incbnb}
B=$W/build/tools/BranchAndBoundBench
OUT=${1:-$W/counts}
mkdir -p "$OUT"
run() {   # name, args...
 local n=$1; shift
 [ -e ~/TIMED-RUN-IN-PROGRESS ] && { echo "timed run marker: stop"; exit 1; }
 local free=$(numactl -H | awk '/node 0 free/{print $4}')
 [ "$free" -lt 200000 ] && { echo "node 0 free $free MB < 200 GB: stop"; exit 1; }
 ( ulimit -v 67108864; timeout 3h numactl -N 0 -m 0 "$B" "$@" ) >> "$OUT/$n.csv" 2>> "$OUT/$n.err"
 }
for dom in \
           "clique --size 150:60 --changes 8:1500"; do
 tag=$(echo $dom | awk '{print $1"-"$3}' | tr ':' '_')
 run "$tag" --header --domain $dom --ids 1-5 --algo sequential --threads 1
 for s in distributed stealing; do
  for p in 2 4 8 16; do
   run "$tag" --domain $dom --ids 1-5 --algo $s --threads $p
  done
 done
done
echo done > "$OUT/DONE"
