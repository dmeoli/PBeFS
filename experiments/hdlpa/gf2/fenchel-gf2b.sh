#!/bin/bash
# one queue: 24-puzzle walks, random grids, BAliBASE alignments
R=${PBEFS_WORK:-~/pbefs-ci-gf2}; B=$R/sim/gf2sim; O=$R/out; mkdir -p $O
D=Z,AZ,GAZ,GRAZ,OZ,DAHDA,KZ,CZ0,CZ,CZ0:GRAZS,CZ:GRAZS
P=8,16,64
ok() { [ ! -e ~/TIMED-RUN-IN-PROGRESS ] && [ "$(numactl -H | awk '/node 0 free/{print $4}')" -gt 200000 ]; }
run() { ok || { echo "stopped before $2" >> $O/log; return 1; }
 ( ulimit -v 64000000; timeout 4h numactl -N 0 -m 0 nice "$B" "$@" ) > "$O/$1-$(basename $2 | tr '/:' '__').csv" 2>&1; }
for w in 60:1 60:2 60:3 64:1 64:2 64:3 68:1 68:2 68:3 72:1 72:2 72:3; do run tiles24 $w $P $D 4000000 || exit; done
for s in 1 2 3 4 5; do run grid4 2000x2000:0.35:$s $P $D 8000000 || exit; done
for f in $R/data/msa/balibase/*.tfa; do run msa $f $P $D 4000000 || exit; done
echo qc done >> $O/log
