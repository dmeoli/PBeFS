#!/bin/bash
# run.sh: sequential LPA* with the ties of HD-LPA* (lpa-same --ties deep),
# with and without --policy repair, on (a) the 12 configurations of
# Berlin_0_512 and den520d in the protocol of LPA* and (b) the gridworlds
# of Figure 15, and LPA* as a check of the build; the options of dynamic/queue.sh, each run through run1.sh
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
: "${MOVINGAI:?set MOVINGAI, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
cd $ROOT/src
R1=$H/../run1.sh
B=$ROOT/build/tools/AStarBench
M=$MOVINGAI
VM=4000000
for m in street/Berlin_0_512 dao/den520d; do
  for k in 1 10 100; do for wh in near:5 far:5; do
    for v in repair adaptive lpa; do
      A="--algo lpa-same --ties deep"; [ $v = repair ] && A="$A --policy repair"
      [ $v = lpa ] && A="--algo lpa"
      n="td-$(basename $m)-$k-${wh%:5}-$v"
      $R1 tiesdeep $n 3600 $VM $B --domain lpaworld --ids 1-5 --episodes 50 \
        --runtime thread --file $M/$m.map --scale 1 --changes $k --where $wh \
        $A < /dev/null
    done
  done; done
done
GW="--domain lpaworld --size 51:0 --ids 1-10 --episodes 500 --change 0.006 --check 0"
$R1 tiesdeep gw-lpasame-deep-repair 3600 $VM $B $GW --algo lpa-same --ties deep --policy repair
$R1 tiesdeep gw-lpasame-deep-adaptive 3600 $VM $B $GW --algo lpa-same --ties deep
$R1 tiesdeep gw-lpa 3600 $VM $B $GW --algo lpa
echo ALL-DONE >> $ROOT/runs/tiesdeep/runs.log
