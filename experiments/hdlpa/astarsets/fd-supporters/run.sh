#!/bin/bash
# run.sh: the runs of fd-supporters, one at a time on NUMA node 1, from
# $ROOT holding src (PBeFS), build (its build), fd (Fast Downward with
# fd-dump.patch, built in fd/builds/release) and hcheck; the outputs go
# to $ROOT/out, a run whose output is there is skipped
set -u
: "${ROOT:?set ROOT}"
export OPENBLAS_NUM_THREADS=1
ulimit -v 8000000
O=$ROOT/out
mkdir -p $O $ROOT/tmp
B=$ROOT/build/tools/AStarBench
D=$ROOT/fd/builds/release/bin/downward
run() {
  local name=$1; shift
  [ -s $O/$name.out ] && return
  while [ -n "${MARKER:-}" ] && [ -e "$MARKER" ]; do sleep 60; done
  timeout 3600 numactl -N 1 -m 1 bash -c "$*" > $O/$name.out 2> $O/$name.err
  echo "rc=$?" >> $O/$name.out
}
for f in $ROOT/src/data/planning/*.sas; do
  n=$(basename $f .sas)
  for h in lmcut hmax; do
    run pb-$n-$h $B --domain planning --file $f --heur $h --algo astar \
      --gengoal 0 --header
    w=$(mktemp -d -p $ROOT/tmp)
    run fd-$n-$h "cd $w && LMCUT_DUMP=$O/fd-$n-$h.dump $D --search \
      'astar($h())' --internal-plan-file sas_plan < $f"
  done
  run pbfd-$n-lmcut $B --domain planning --file $f --heur lmcut \
    --supporters fd --algo astar --gengoal 0 --header
  run hc-$n $ROOT/hcheck $f $O/fd-$n-lmcut.dump
done
echo "done $(date -u +%FT%TZ)" >> $O/queue.log
