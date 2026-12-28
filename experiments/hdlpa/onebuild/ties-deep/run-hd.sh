#!/bin/bash
# run-hd.sh: HD-LPA* with the ties swapped, i.e., --ties lpa at p = 4 and
# --ties deep at p = 2, 5 runs on the 12 configurations of run.sh, to see
# whether the total work below 1 at p = 4 follows the ties or the workers
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
: "${MOVINGAI:?set MOVINGAI, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
cd $ROOT/src
R1=$H/../run1.sh
B=$ROOT/build/tools/AStarBench
M=$MOVINGAI
VM=8000000
for rep in 1 2 3 4 5; do
 for m in street/Berlin_0_512 dao/den520d; do
  for k in 1 10 100; do for wh in near:5 far:5; do
    for tt in 4:lpa 2:deep; do
      n="hd-r$rep-$(basename $m)-$k-${wh%:5}-p${tt%:*}-${tt#*:}"
      [ -s $ROOT/runs/tiesdeep/$n.out ] && continue
      $R1 tiesdeep $n 3600 $VM $B --domain lpaworld --ids 1-5 --episodes 50 \
        --runtime thread --file $M/$m.map --scale 1 --changes $k --where $wh \
        --algo hdlpa --threads ${tt%:*} --ties ${tt#*:} < /dev/null
    done
  done; done
 done
done
echo HD-DONE >> $ROOT/runs/tiesdeep/runs.log
