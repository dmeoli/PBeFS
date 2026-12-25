#!/bin/bash
# run1.sh <family> <name> <timeout> <vmem-kB> <cmd...>
# One count run of the single build: waits while the file $MARKER exists,
# records the load average and the idle share of the NUMA node $NODE
# (default 1; /proc/stat over 2 s) before and after, runs the command under
# numactl -N $NODE -m $NODE, ulimit -v and timeout, stdout in
# $ROOT/runs/<family>/<name>.out, stderr in .err, and one line in
# $ROOT/runs/<family>/runs.log:
# name,rc,start_utc,end_utc,load1_before,idle1_before,load1_after,idle1_after
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
NODE=${NODE:-1}
fam=$1; name=$2; to=$3; vm=$4; shift 4
D=$ROOT/runs/$fam; mkdir -p $D
export OPENBLAS_NUM_THREADS=1
while [ -n "${MARKER:-}" ] && [ -e "$MARKER" ]; do sleep 60; done
snap() { awk -v L="$(cat /sys/devices/system/node/node$NODE/cpulist)" '
 BEGIN { n = split( L , r , "," )
         for( k = 1 ; k <= n ; k++ ) { if( split( r[ k ] , x , "-" ) == 1 ) x[ 2 ] = x[ 1 ]
                                       for( c = x[ 1 ] ; c <= x[ 2 ] ; c++ ) S[ "cpu" c ] = 1 } }
 ( $1 in S ) { i += $5 + $6; for( k = 2 ; k <= 9 ; k++ ) t += $k }
 END { print i , t }' /proc/stat; }
idle1() { local a b; a=$(snap); sleep 2; b=$(snap); echo $a $b | awk '{printf "%.1f", 100*($3-$1)/($4-$2)}'; }
l0=$(cut -d" " -f1 /proc/loadavg); i0=$(idle1); s=$(date -u +%FT%TZ)
( ulimit -v $vm; exec timeout --kill-after=60 $to numactl -N $NODE -m $NODE "$@" ) > $D/$name.out 2> $D/$name.err
rc=$?
l1=$(cut -d" " -f1 /proc/loadavg); i1=$(idle1); e=$(date -u +%FT%TZ)
echo "$name,$rc,$s,$e,$l0,$i0,$l1,$i1" >> $D/runs.log
exit $rc
