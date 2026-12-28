#!/bin/bash
# mkjobs.sh dyn | lam: the job lists of the reruns of HD-LPA* (start
# fixed) at p = 2 with --ties deep, one line per run,
# <name>|<options of AStarBench>. dyn: the runs of dynamic/queue.sh with
# hdlpa and --threads 2 (the 32 configurations with the start fixed, 5
# repetitions), with their names; lam: those of lambda/mkjobs.sh with
# hdlpa and --threads 2 (7 configurations, 6 variants, 5 repetitions)
: "${MOVINGAI:?set MOVINGAI, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
M=$MOVINGAI
MAPS="$M/street/Berlin_0_512.map $M/dao/brc202d.map $M/dao/den520d.map $M/dao/ost003d.map"
C="--domain lpaworld --ids 1-5 --episodes 50 --runtime thread"
key() { echo "$1-$2-$3" | tr ':.' '__'; }
case "$1" in
dyn)
  configs() {
    echo "fig8|--size 51:0 --change 0.006|0.006"
    echo "fig9|--size 51:0.2 --flips 8|8"
    for k in 1 10 100; do for wh in near:5 far:5; do
      echo "rgraph:40000:3|--rgraph 40000:3 --changes $k --where $wh|$k:$wh"
    done; done
    for m in $MAPS; do for k in 1 10 100; do for wh in near:5 far:5; do
      echo "$(basename $m .map)|--file $m --scale 1 --changes $k --where $wh|$k:$wh"
    done; done; done
  }
  for rep in 1 2 3 4 5; do
    configs | while IFS='|' read w o c; do
      echo "dyn-r$rep-$(key $w fixed $c)-hdlpa-2|$C $o --algo hdlpa --threads 2 --ties deep"
    done
  done ;;
lam)
  MOVINGAI=$M $H/../lambda/mkjobs.sh | grep -- '-hdlpa-2-' |
    sed 's/ *$//; s/$/ --ties deep/' ;;
*) echo "mkjobs.sh dyn | lam" >&2; exit 1 ;;
esac
