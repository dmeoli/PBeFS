#!/bin/bash
# run1.sh <name> <vmem-kB> <timeout-s> <cpus> <cmd...>
# One count run of the hold comparison: waits while the file $MARKER exists,
# logs the load average and the idle share of NUMA node 1 (/proc/stat
# over 2 s) before and after, runs the command under ulimit -v, timeout and
# numactl on the given node-1 CPUs with memory on node 1, the peak RSS by
# /usr/bin/time (outside timeout, so a killed run has it too); one line in
# runs.log: name,rc,start_utc,end_utc,load1_b,idle1_b,load1_a,idle1_a
: "${HOLD:?set HOLD, see experiments/hdlpa/README.md}"
name=$1; vm=$2; to=$3; cpus=$4; shift 4
D=$HOLD/runs; mkdir -p $D
export OPENBLAS_NUM_THREADS=1
while [ -n "${MARKER:-}" ] && [ -e "$MARKER" ]; do sleep 60; done
snap() { awk -v L="$(cat /sys/devices/system/node/node1/cpulist)" '
 BEGIN { n = split( L , r , "," )
         for( k = 1 ; k <= n ; k++ ) { if( split( r[ k ] , x , "-" ) == 1 ) x[ 2 ] = x[ 1 ]
                                       for( c = x[ 1 ] ; c <= x[ 2 ] ; c++ ) S[ "cpu" c ] = 1 } }
 ( $1 in S ) { i += $5 + $6; for( k = 2 ; k <= 9 ; k++ ) t += $k }
 END { print i , t }' /proc/stat; }
idle1() { local a b; a=$(snap); sleep 2; b=$(snap); echo $a $b | awk '{printf "%.1f", 100*($3-$1)/($4-$2)}'; }
l0=$(cut -d" " -f1 /proc/loadavg); i0=$(idle1); s=$(date -u +%FT%TZ)
( ulimit -v $vm; exec /usr/bin/time -f "MAXRSS %M" -o $D/$name.rss timeout --kill-after=30 $to numactl --physcpubind=$cpus --membind=1 "$@" ) > $D/$name.out 2> $D/$name.err
rc=$?
l1=$(cut -d" " -f1 /proc/loadavg); i1=$(idle1); e=$(date -u +%FT%TZ)
echo "$name,$rc,$s,$e,$l0,$i0,$l1,$i1" >> $D/runs.log
exit $rc
