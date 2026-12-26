#!/bin/bash
# two queues of simulated HDA* counts on NUMA node 0, stopping if the
# marker of a timed run appears or node 0 falls below 200 GB free
R=${PBEFS_WORK:-~/pbefs-ci-gf2}; B=$R/sim/gf2sim; O=$R/out; mkdir -p $O
D=Z,AZ,GAZ,GRAZ,OZ,DAHDA,KZ,CZ0,CZ,CZ0:GRAZS,CZ:GRAZS
P=8,16,64
ok() { [ ! -e ~/TIMED-RUN-IN-PROGRESS ] && [ "$(numactl -H | awk '/node 0 free/{print $4}')" -gt 200000 ]; }
run() { ok || { echo "stopped before $2" >> $O/log; return 1; }
 ( ulimit -v 64000000; timeout 4h numactl -N 0 -m 0 nice "$B" "$@" ) > "$O/$1-$(echo $2 | tr '/:' '__').csv" 2>&1; }
qa() { for s in 1 2 3 4 5 6 7 8 9 10 11 12; do run tiles24 100:$s $P $D 4000000 || break; done; echo qa done >> $O/log; }
qb() { for f in $R/data/grid/*_1 $R/data/grid/grid_500-500-0.7_0; do run grid4 $f $P $D 4000000 || break; done
 for f in $R/data/msa/easy/*.tfa; do run msa $f $P $D 4000000 || break; done
 for f in $R/data/planning/*.sas; do run planning $f $P $D 4000000 || break; done
 echo qb done >> $O/log; }
qa & echo $! > $O/qa.pid
qb & echo $! > $O/qb.pid
wait
