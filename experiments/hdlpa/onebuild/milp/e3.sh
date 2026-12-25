#!/bin/bash
# type E e20100 and e20200: the caller first; p = 1 and 5 times p = 16 only
# if the caller closes (no "(stop)": the tester prints OK also at the limit)
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
R=$ROOT/runs/milp; P=$ROOT; G=$H/gap
OLD=$P/build-milp-old/build/tests/GeneralizedAssignmentBlock/GeneralizedAssignmentBlock_test
log(){ echo "$(date -u +%FT%TZ) $*" >> $R/queue.log; }
export OPENBLAS_NUM_THREADS=1
job(){ local n=$1; shift; [ -s $R/$n.out ] && return 0; ( cd $G && $H/../run1.sh milp $n 2400 32000000 $OLD "$@" ); log "$n rc=$?"; }
for e in e20100 e20200; do
 job g-$e-r60 -S A-bxpennode-r60-full.txt -v 2 yag/e/$e
 if grep -q -- "(stop)" $R/g-$e-r60.out || ! grep -q -- "-> OK" $R/g-$e-r60.out; then log "$e: caller did not close, skipped"; continue; fi
 job g-$e-st1 -S A-bxpennode-st1-full.txt -v 2 yag/e/$e
 for r in 1 2 3 4 5; do job g-$e-st16-r$r -S A-bxpennode-st16-full.txt -v 2 yag/e/$e; done
done
log "E3-DONE"
