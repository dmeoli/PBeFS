#!/bin/bash
# mkjobs.sh dyn | lam: the runs of HD-D* Lite with 4, 8 and 16 workers of
# the paper, with --ties lpa, the default of the paper (never the deep
# ties in HD-D* Lite) where 05aad4f has the deep ties from 4 workers.
# dyn: those of phase B of ../dynamic/queue.sh (protocol of D* Lite, 30
# configurations, 5 repetitions), with their names and options, in the
# order of the queue; lam: those of ../lambda-05aad4f/mkjobs.sh (the 5
# configurations with 100 changes near the path, 6 variants, 5
# repetitions). One line per job: name|options of AStarBench
: "${MOVINGAI:?set MOVINGAI, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
M=$MOVINGAI
case $1 in
dyn)
  MAPS="$M/street/Berlin_0_512.map $M/dao/brc202d.map $M/dao/den520d.map $M/dao/ost003d.map"
  for rep in 1 2 3 4 5; do
    { for k in 1 10 100; do for wh in near:5 far:5; do
        echo "rgraph:40000:3|$k:$wh|--rgraph 40000:3 --changes $k --where $wh --robot 1"
      done; done
      for m in $MAPS; do for k in 1 10 100; do for wh in near:5 far:5; do
        echo "$(basename $m .map)|$k:$wh|--file $m --scale 1 --changes $k --where $wh --robot 1"
      done; done; done; } | while IFS='|' read w c o; do
      for t in 4 8 16; do
        n="dyn-r$rep-$(echo "$w-robot-$c" | tr ':.' '__')-hddstarlite-$t"
        echo "$n|--domain lpaworld --ids 1-5 --episodes 50 --runtime thread $o --algo hddstarlite --threads $t --ties lpa"
      done
    done
  done ;;
lam)
  $H/../lambda-05aad4f/mkjobs.sh |
    grep -E -- '-hddstarlite-(4|8|16)-' | sed 's/ *$//; s/$/ --ties lpa/' ;;
*) echo "mkjobs.sh dyn | lam" >&2; exit 1 ;;
esac
