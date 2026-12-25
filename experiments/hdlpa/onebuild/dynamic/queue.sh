#!/bin/bash
# queue.sh: the runs of the family dynamic of the HDLPA single-build campaign
# (fig:ratios, tab:ratios, tab:samples, fig:episode, KoLF04 setting), each
# through run1.sh; phase A sequential and callgrind runs (at most 6 threads),
# phase B the threaded runs one at a time (at most 16 threads), 5 repetitions
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
: "${MOVINGAI:?set MOVINGAI, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
cd $ROOT/src
R1=$H/../run1.sh
B=$ROOT/build/tools/AStarBench
D=$ROOT/runs/dynamic
M=$MOVINGAI
MAPS="$M/street/Berlin_0_512.map $M/dao/brc202d.map $M/dao/den520d.map $M/dao/ost003d.map"
mkdir -p $D; echo "$(date -u +%FT%TZ) start" >> $D/queue.log
while ! grep -q BUILD-DONE $ROOT/build.log; do sleep 60; done
[ -x $B ] || { echo "no AStarBench" >> $D/queue.log; exit 1; }
VM=4000000
# the configurations of dynamic.sh at 5a199dd:
# <world> <protocol> <changes> <options>
configs() {
  echo "fig8|fixed|0.006|--size 51:0 --change 0.006"
  echo "fig9|fixed|8|--size 51:0.2 --flips 8"
  for k in 1 10 100; do for wh in near:5 far:5; do
    echo "rgraph:40000:3|fixed|$k:$wh|--rgraph 40000:3 --changes $k --where $wh"
    echo "rgraph:40000:3|robot|$k:$wh|--rgraph 40000:3 --changes $k --where $wh --robot 1"
  done; done
  for m in $MAPS; do for k in 1 10 100; do for wh in near:5 far:5; do
    n=$(basename $m .map)
    echo "$n|fixed|$k:$wh|--file $m --scale 1 --changes $k --where $wh"
    echo "$n|robot|$k:$wh|--file $m --scale 1 --changes $k --where $wh --robot 1"
  done; done; done
}
dyn() {   # dyn <rep> <algo> <threads> <world> <protocol> <changes> <options>
  local rep=$1 a=$2 t=$3 w=$4 p=$5 c=$6 o=$7
  local n="dyn-r$rep-$(echo "$w-$p-$c" | tr ':.' '__')-$a-$t"
  [ -s $D/$n.out ] && return
  $R1 dynamic $n 3600 $VM $B --domain lpaworld --ids 1-5 --episodes 50 \
      --runtime thread $o --algo $a --threads $t < /dev/null
}
seqA() {
  configs | while IFS='|' read w p c o; do
    if [ $p = robot ]; then s="astar dstarlite"; else s="astar lpa dstarlite"; fi
    for a in $s; do dyn 1 $a 1 "$w" $p "$c" "$o"; done
  done
  echo "$(date -u +%FT%TZ) A1-DONE" >> $D/queue.log
}
GW="--domain lpaworld --size 51:0 --ids 1-10 --episodes 500 --change 0.006 --check 0"
gwA() {
  $R1 dynamic gw-astar 3600 $VM $B $GW --algo astar
  $R1 dynamic gw-lpa 3600 $VM $B $GW --algo lpa
  K="--domain lpaworld --size 51:0 --ids 1-1000 --episodes 500 --change 0.006"
  $R1 dynamic kolf-fig8k-astaropenlowg 7200 $VM $B $K --algo astar --open lowg
  $R1 dynamic kolf-fig8k-astar 7200 $VM $B $K --algo astar
  $R1 dynamic kolf-fig8k-lpa 7200 $VM $B $K --algo lpa
  echo "$(date -u +%FT%TZ) A2-DONE" >> $D/queue.log
}
cg() { n=$1; shift
  $R1 dynamic $n 21600 8000000 valgrind --tool=callgrind --fair-sched=yes \
      --callgrind-out-file=$D/$n.cg $B $GW "$@"; }
cgA() {
  cg cg-astar --algo astar & cg cg-lpa --algo lpa & wait
  cg cg-hdlpa4 --algo hdlpa --threads 4 & cg cg-hdlpa16 --algo hdlpa --threads 16 & wait
  echo "$(date -u +%FT%TZ) A3-DONE" >> $D/queue.log
}
seqA & gwA & cgA & wait
echo "$(date -u +%FT%TZ) PHASE-A-DONE" >> $D/queue.log
VM=8000000
for rep in 1 2 3 4 5; do
  configs | while IFS='|' read w p c o; do
    if [ $p = robot ]; then par="hda hddstarlite"; else par="hda hdlpa"; fi
    for t in 2 4 8 16; do for a in $par; do dyn $rep $a $t "$w" $p "$c" "$o"; done; done
  done
  for t in 4 16; do
    [ -s $D/gw-hdlpa$t-r$rep.out ] || $R1 dynamic gw-hdlpa$t-r$rep 3600 $VM $B $GW --algo hdlpa --threads $t
  done
  echo "$(date -u +%FT%TZ) REP$rep-DONE" >> $D/queue.log
done
for t in 4 16; do
  $R1 dynamic gw-ck-hdlpa$t 3600 $VM $B ${GW% --check 0} --check 1 --algo hdlpa --threads $t
done
echo "$(date -u +%FT%TZ) ALL-DONE" >> $D/queue.log
