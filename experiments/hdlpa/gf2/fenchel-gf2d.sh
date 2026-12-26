#!/bin/bash
# after the queue c: the larger instances, two queues, 40 million stored
R=${PBEFS_WORK:-~/pbefs-ci-gf2}; B=$R/sim/gf2sim; O=$R/out2; mkdir -p $O
D=Z,AZ,GAZ,GRAZ,OZ,DAHDA,KZ,CZ0,CZ,CZ0:GRAZS,CZ:GRAZS
P=8,16,64
until grep -q "qc done\|stopped" $R/out/log; do sleep 60; done
ok() { [ ! -e ~/TIMED-RUN-IN-PROGRESS ] && [ "$(numactl -H | awk '/node 0 free/{print $4}')" -gt 200000 ]; }
run() { ok || { echo "stopped before $2" >> $O/log; return 1; }
 ( ulimit -v 64000000; timeout 6h numactl -N 0 -m 0 nice "$B" "$@" ) > "$O/$1-$(basename $2 | tr '/:' '__').csv" 2>&1; }
qa() { for w in 60:3 64:2 64:3 68:2 68:3 72:2 72:3 76:1 76:2 76:3; do run tiles24 $w $P $D 40000000 || return; done; echo qa done >> $O/log; }
qb() { for s in 1 2 3 4 5; do run grid4 1000x1000:0.25:$s $P $D 40000000 || return; done
 for s in 1 2 3; do run grid4 3000x3000:0.25:$s $P $D 40000000 || return; done
 for f in BB11004 BB11009 BB11010 BB11013 BB11024 BB12009 BB12018; do run msa $R/data/msa/balibase/$f.tfa $P $D 40000000 || return; done
 echo qb done >> $O/log; }
qa & qb & wait
