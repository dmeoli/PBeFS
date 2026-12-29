#!/bin/bash
# run.sh <family> <gf2sim> <jobs>: runs the jobs (name|timeout|vmem-kB|args)
# of <jobs> in parallel, each through onebuild/run1.sh from $ROOT/src (so
# under numactl -N 1 -m 1, ulimit -v, timeout and the marker), the outputs
# in $ROOT/runs/<family>, maxrss by /usr/bin/time
: "${ROOT:?set ROOT}"
HERE=$(cd "$(dirname "$0")" && pwd)
fam=$1; sim=$(realpath $2); jobs=$(realpath $3)
cd $ROOT/src
while IFS='|' read -r n t v a; do
 [ -n "$n" ] || continue
 $HERE/../run1.sh $fam $n $t $v /usr/bin/time -f 'maxrss_kB %M' $sim $a &
done < $jobs
wait
echo ALL-DONE
