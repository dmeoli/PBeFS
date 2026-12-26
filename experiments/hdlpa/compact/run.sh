#!/bin/bash
# run.sh <layout> <algo> <threads> <ids> <out>
cd "${PBEFS_WORK:-$HOME/pbefs-ci-compact}"
free=$(numactl -H | awk "/node 0 free/{print \$4}")
if [ "$free" -lt 260000 ] || [ -e ~/TIMED-RUN-IN-PROGRESS ]; then echo "SKIP free=$free" > "$5"; exit 0; fi
ulimit -v 64000000
exec numactl -N 0 -m 0 timeout 4h build/tools/AStarBench --domain tiles15 --file data/15-puzzle/korf100.txt --algo $2 --threads $3 --layout $1 --limit 600000000 --ids $4 --header > "$5" 2> "$5.err"
