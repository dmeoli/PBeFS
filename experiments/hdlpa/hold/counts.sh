#!/bin/bash
# counts of HDA*[Z] before and after the fix: one stream per version
# usage: counts.sh <before|after> <cpu base>
v=$1; base=$2
W=${PBEFS_WORK:-~/pbefs-ci-hdaover}
I=${PBEFS_INST:-~/pbefs-ci-sota-run/work/inst}
K=$I/tiles15/korf100.txt
T24=$I/tiles24/small.txt
A=$W/build-$v/tools/AStarBench; P=$W/build-$v/tools/PDBBench
out=$W/counts-$v.csv
cpus() { case $1 in 1) echo $base;; 2) echo $base,$((base+1));; 4) echo $base-$((base+3));; esac; }
ok() {
 test -e ~/TIMED-RUN-IN-PROGRESS && { echo marker >> $W/counts-$v.stop; exit 1; }
 while [ $(numactl -H | awk "/node 0 free/{print \$4}") -lt 205000 ]; do sleep 60; done
}
run() {  # inst p c rep cmd...
 local inst=$1 p=$2 c=$3 r=$4; shift 4; ok
 local o; o=$( (ulimit -v 8388608; exec /usr/bin/time -f "MAXRSS %M" timeout 60 numactl --physcpubind=$(cpus $c) --membind=0 "$@") 2>&1 ); local rc=$?
 local rss=$(echo "$o" | awk "/^MAXRSS/{print \$2}")
 local line=$(echo "$o" | grep -E "^(tiles15|[0-9]+,6666)" | tail -1)
 local st cost ex
 if [ "$inst" = w24 ]; then st=$(echo $line | cut -d, -f9); cost=$(echo $line | cut -d, -f10); ex=$(echo $line | cut -d, -f11)
 else st=$(echo $line | cut -d, -f10); cost=$(echo $line | cut -d, -f11); ex=$(echo $line | cut -d, -f12); fi
 echo "$v,$inst,$p,$c,$r,$rc,${st:-none},${cost:-},${ex:-},${rss:-}$(echo "$o" | grep -q bad_alloc && echo ,bad_alloc)" >> $out
}
for r in 1 2 3; do
 for c in 1 2 4; do
  for p in 2 4 8; do
   for id in 42 12 79; do
    run k$id $p $c $r $A --domain tiles15 --file $K --ids $id --algo hda --dist Z --threads $p
   done
   run w24 $p $c $r $P --puzzle 24 --file $T24 --ids 1 --heur 6666 --enc nibble --blank minimized --reflect 1 --cache $W/pdb --algo hda --threads $p
  done
 done
done
echo done > $W/counts-$v.end
