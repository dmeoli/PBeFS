#!/bin/bash
# usage: q.sh <listfile> <outdir> ; each line of listfile: <name>\t<timeout s>\t<command...>
# runs the lines one at a time on NUMA node 0, 64 GB cap, output in outdir/<name>.out
L=$1; O=$2; mkdir -p "$O"
while IFS=$'\t' read -r name to cmd; do
  [ -z "$name" ] && continue
  [ -s "$O/$name.out" ] && grep -q '^rc=' "$O/$name.out" && continue
  while :; do
    [ -e ~/TIMED-RUN-IN-PROGRESS ] && { echo "marker, stop" >> "$O/queue.log"; exit 3; }
    free0=$(numactl -H | awk '/node 0 free/{print $4}')
    [ "$free0" -gt 260000 ] && break
    echo "$(date +%T) node0 free $free0 MB, waiting" >> "$O/queue.log"; sleep 300
  done
  ( ulimit -v 64000000; cd "$O"; timeout --kill-after=30 "$to" numactl -N 0 -m 0 nice -n 5 bash -c "$cmd" ) > "$O/$name.out" 2>&1
  echo "rc=$?" >> "$O/$name.out"
done < "$L"
echo done >> "$O/queue.log"
