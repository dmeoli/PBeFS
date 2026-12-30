#!/bin/bash
# run.sh <block> <name> <p> <timeout> <vmem-kB> <cmd...>: one timed run of
# the campaign of HDLPA, from the current directory. It waits until the
# machine is at rest (at most $BUSY_MAX CPUs busy over $IDLE_SEC s, by
# /proc/stat, never by the processes), then runs the command under
# ulimit -v, timeout and numactl on the first <p> physical cores of the NUMA
# node $NODE (no SMT sibling) with the memory of that node, and
# /usr/bin/time; stdout in $TROOT/runs/<block>/<name>.out, stderr in .err,
# and one line in $TROOT/runs/<block>/runs.log:
#   name,rc,start_utc,end_utc,wall,user,sys,maxrss_kB,foreign,
#   load1_before,busy_before,load1_after
# foreign being the CPUs that the other processes of the machine kept busy
# on average during the run (the busy time of all the CPUs less the user
# and system time of the run, over its wall time). A run with foreign above
# $BUSY_MAX is moved to <name>.disturbed-<k> and made again, at most 3
# times (exit 3 after the third); a name already in runs.log is skipped.
: "${TROOT:?set TROOT, see timings/PLAN.md}"
NODE=${NODE:-1}
BUSY_MAX=${BUSY_MAX:-2}
IDLE_SEC=${IDLE_SEC:-1}
blk=$1; name=$2; p=$3; to=$4; vm=$5; shift 5
D=$TROOT/runs/$blk; mkdir -p $D
grep -q "^$name," $D/runs.log 2>/dev/null && exit 0
export OPENBLAS_NUM_THREADS=1 PBEFS_PIN=1
# the first p physical cores of the node (the first sibling of each core)
cores=$(for c in $(seq 0 $(( $(nproc --all) - 1 ))); do
          f=/sys/devices/system/cpu/cpu$c
          [ -d $f/node$NODE ] || continue
          [ "$(cut -d, -f1 $f/topology/thread_siblings_list | cut -d- -f1)" = $c ] && echo $c
        done | head -$p | paste -sd,)
[ $(echo $cores | tr , '\n' | wc -l) = $p ] || { echo "run.sh: $p cores?"; exit 2; }
busy(){ awk '$1 == "cpu" { b = 0; for( k = 2 ; k <= 9 ; k++ ) if( k != 5 && k != 6 ) b += $k; print b }' /proc/stat; }
hz=$(getconf CLK_TCK)
rest(){ local a b; a=$(busy); sleep $IDLE_SEC; b=$(busy)
  awk -v a=$a -v b=$b -v h=$hz -v s=$IDLE_SEC 'BEGIN { printf "%.2f", ( b - a ) / h / s }'; }
for k in 1 2 3; do
  until x=$(rest); awk -v x=$x -v m=$BUSY_MAX 'BEGIN { exit !( x <= m ) }'; do sleep 30; done
  l0=$(cut -d" " -f1 /proc/loadavg); s=$(date -u +%FT%TZ); b0=$(busy)
  ( ulimit -v $vm
    exec /usr/bin/time -f "time %e %U %S %M" -o $D/$name.time \
      timeout --kill-after=60 $to \
      numactl --physcpubind=$cores --membind=$NODE "$@" ) > $D/$name.out 2> $D/$name.err
  rc=$?
  b1=$(busy); e=$(date -u +%FT%TZ); l1=$(cut -d" " -f1 /proc/loadavg)
  read -r _ w u y m < <(grep '^time ' $D/$name.time || echo "time 0 0 0 0")
  f=$(awk -v a=$b0 -v b=$b1 -v h=$hz -v w=$w -v u=$u -v y=$y \
        'BEGIN { printf "%.2f", w > 0 ? ( ( b - a ) / h - u - y ) / w : 0 }')
  if awk -v f=$f -v m=$BUSY_MAX 'BEGIN { exit !( f <= m ) }'; then
    echo "$name,$rc,$s,$e,$w,$u,$y,$m,$f,$l0,$x,$l1" >> $D/runs.log
    exit $rc
  fi
  for t in out err time; do mv $D/$name.$t $D/$name.disturbed-$k.$t; done
  echo "$name,$k,$s,$e,$w,$f" >> $D/disturbed.log
done
exit 3
