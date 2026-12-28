#!/bin/bash
# mkjobs.sh: the job list of the runs on the threshold of the deep ties of
# HD-LPA* and HD-D* Lite, one line per run, <name>|<options of AStarBench>;
# all the configurations of onebuild/dynamic/queue.sh (the gridworlds of
# figures 8 and 9 of KoLF04, the random digraph and the 4 maps with 1, 10
# and 100 changes near and far, fixed start and robot), at 2 and 4 workers
# with --ties lpa and --ties deep one after the other, 5 repetitions, and
# LPA* or D* Lite once
: "${MOVINGAI:?set MOVINGAI, see experiments/hdlpa/README.md}"
M=$MOVINGAI
MAPS="$M/street/Berlin_0_512.map $M/dao/brc202d.map $M/dao/den520d.map $M/dao/ost003d.map"
configs() {
  echo "fig8|fixed|0.006|--size 51:0 --change 0.006"
  echo "fig9|fixed|8|--size 51:0.2 --flips 8"
  for k in 1 10 100; do for wh in near:5 far:5; do
    echo "rgraph:40000:3|fixed|$k:$wh|--rgraph 40000:3 --changes $k --where $wh"
    echo "rgraph:40000:3|robot|$k:$wh|--rgraph 40000:3 --changes $k --where $wh --robot 1"
  done; done
  for m in $MAPS; do n=$(basename $m .map); for k in 1 10 100; do for wh in near:5 far:5; do
    echo "$n|fixed|$k:$wh|--file $m --scale 1 --changes $k --where $wh"
    echo "$n|robot|$k:$wh|--file $m --scale 1 --changes $k --where $wh --robot 1"
  done; done; done
}
C="--domain lpaworld --ids 1-5 --episodes 50 --runtime thread"
key() { echo "$1-$2-$3" | tr ':.' '__'; }
configs | while IFS='|' read w p c o; do
  if [ $p = robot ]; then a=dstarlite; else a=lpa; fi
  echo "seq-$(key $w $p $c)-$a-1|$C $o --algo $a --threads 1"
done
for rep in 1 2 3 4 5; do
  configs | while IFS='|' read w p c o; do
    if [ $p = robot ]; then a=hddstarlite; else a=hdlpa; fi
    for t in 2 4; do for v in lpa deep; do
      echo "tp-r$rep-$(key $w $p $c)-$a-$t-$v|$C $o --algo $a --threads $t --ties $v"
    done; done
  done
done
