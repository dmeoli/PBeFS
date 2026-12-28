#!/bin/bash
# mkjobs.sh: the job list of the runs on lambda (--beta), gamma and the
# prediction of HD-LPA* and HD-D* Lite, one line per run,
# <name>|<options of AStarBench>; the configurations of
# onebuild/dynamic/queue.sh with 100 changes near the path, and the
# gridworlds of figures 8 and 9 of KoLF04, the variants of each point
# one after the other so that they share the load
: "${MOVINGAI:?set MOVINGAI, see experiments/hdlpa/README.md}"
M=$MOVINGAI
MAPS="$M/street/Berlin_0_512.map $M/dao/brc202d.map $M/dao/den520d.map $M/dao/ost003d.map"
configs() {
  echo "fig8|fixed|0.006|--size 51:0 --change 0.006"
  echo "fig9|fixed|8|--size 51:0.2 --flips 8"
  echo "rgraph:40000:3|fixed|100:near:5|--rgraph 40000:3 --changes 100 --where near:5"
  echo "rgraph:40000:3|robot|100:near:5|--rgraph 40000:3 --changes 100 --where near:5 --robot 1"
  for m in $MAPS; do n=$(basename $m .map)
    echo "$n|fixed|100:near:5|--file $m --scale 1 --changes 100 --where near:5"
    echo "$n|robot|100:near:5|--file $m --scale 1 --changes 100 --where near:5 --robot 1"
  done
}
# variant label and options: lambda (--beta) 2 or 1, gamma infinite (the
# prediction then unused) or 1 with the prediction uniform (the default)
# or by bucket
variants() {
  echo "b2-ginf|"
  echo "b1-ginf|--beta 1"
  echo "b2-g1-uni|--gamma 1 --predictor uniform"
  echo "b1-g1-uni|--beta 1 --gamma 1 --predictor uniform"
  echo "b2-g1-bkt|--gamma 1 --predictor bucket"
  echo "b1-g1-bkt|--beta 1 --gamma 1 --predictor bucket"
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
    for t in 2 4 8 16; do
      variants | while IFS='|' read v vo; do
        echo "lam-r$rep-$(key $w $p $c)-$a-$t-$v|$C $o --algo $a --threads $t $vo"
      done
    done
  done
done
