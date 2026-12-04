#!/bin/bash
###############################################################################
#                                                                             #
#   sddd.sh: the counts of the A* with delayed duplicate detection by         #
#   sorting against A*, DDD-A* and PEM-A*                                     #
#                                                                             #
#   Usage:  sddd.sh <out> <build> [<ids>]                                     #
#                                                                             #
#   Runs the mode layers of tools/PDBBench of the build <build> on the        #
#   instances <ids> of Korf (all by default), or on PUZZLE=24 with WALK moves #
#   (COUNT walks), one process per search and instance, each under ulimit -v  #
#   of MEM kilobytes (default 14000000) and timeout TIME (default 1800 s),    #
#   with the peak resident memory of /usr/bin/time; the searches are those of #
#   ALGOS (default astar astar-layers sddd ddd pema), with THREADS workers    #
#   for sddd and pema (default 1), sddd taking first the bucket of largest g  #
#   if DIVE is 1 (the default) and of least g if it is 0. Each line of        #
#   <out>/layers.csv is a line of PDBBench and the peak in kilobytes, or the  #
#   instance, the search and timeout or memory. The counts do not depend on   #
#   the machine; no time is written.                                          #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

set -u
OUT=$(realpath -m "$1")
BIN=$(realpath "$2")/tools/PDBBench
IDS=${3:-1-100}
MEM=${MEM:-14000000}
TIME=${TIME:-1800}
ALGOS=${ALGOS:-astar astar-layers sddd ddd pema}
THREADS=${THREADS:-1}
DIVE=${DIVE:-1}
PUZZLE=${PUZZLE:-15}
SRC=$(realpath "$(dirname "$0")/../..")
mkdir -p "$OUT/files"
CSV=$OUT/layers.csv
[ -s "$CSV" ] || echo "instance,algo,threads,dive,status,cost,path,expanded,\
below,last,generated,duplicates,stored,closed_bytes,peak_open_bytes,\
peak_bytes,runs,merges,maxrss_kb" > "$CSV"

if [ "$PUZZLE" = 24 ]; then
    SET=(--puzzle 24 --walk "${WALK:-60}" --count "${COUNT:-10}")
else
    SET=(--file "$SRC/data/15-puzzle/korf100.txt")
fi

# the instances of the list a-b,c,...
expand() {
    local part
    for part in ${1//,/ }; do
        if [[ $part == *-* ]]; then seq "${part%-*}" "${part#*-}"
        else echo "$part"; fi
    done
}

for id in $(expand "$IDS"); do
    for a in $ALGOS; do
        err=$OUT/files/err
        line=$( (ulimit -v "$MEM"
                 /usr/bin/time -f "%M" -o "$OUT/files/rss" \
                     timeout "$TIME" "$BIN" --mode layers "${SET[@]}" \
                     --ids "$id" --algo "$a" --threads "$THREADS" \
                     --dive "$DIVE" --dir "$OUT/files") 2> "$err")
        code=$?
        if [ $code -eq 0 ] && [ -n "$line" ]; then
            echo "$line,$(tail -n 1 "$OUT/files/rss")" >> "$CSV"
        elif [ $code -eq 124 ]; then
            echo "$id,$a,$THREADS,$DIVE,timeout" >> "$CSV"
        else
            echo "$id,$a,$THREADS,$DIVE,memory" >> "$CSV"
        fi
        tail -n 1 "$CSV"
    done
done
