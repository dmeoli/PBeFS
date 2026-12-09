#!/bin/bash
# lane.sh <list>: runs the lines "name hours binary options..." of <list> one
# after the other on NUMA node 1, each under ulimit -v and timeout; skips the
# runs already done (runs/<name>.done); stops if the timed-run marker appears
cd "$(dirname "$0")"
while read -r n h b o; do
  [ -z "$n" ] && continue
  [ -e runs/$n.done ] && continue
  if [ -e ~/TIMED-RUN-IN-PROGRESS ]; then
    echo "$n marker" >> runs/lane-$(basename $1).log; exit 3
  fi
  ( ulimit -v 64000000
    exec timeout ${h}h numactl -N 1 -m 1 build/tools/$b $o ) \
    > runs/$n.csv 2> runs/$n.err
  rc=$?; echo "$n rc $rc $(date -u +%FT%TZ)" >> runs/lane-$(basename $1).log
  [ $rc -eq 0 ] && touch runs/$n.done
done < "$1"
echo "done $(date -u +%FT%TZ)" >> runs/lane-$(basename $1).log
