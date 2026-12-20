#!/bin/bash
###############################################################################
#                                                                             #
#   dynamic.sh: the episodes of the incremental searches on dynamic worlds    #
#                                                                             #
#   Usage:  dynamic.sh <AStarBench> <out.csv> [<maps dir>]                    #
#                                                                             #
#   Runs --domain lpaworld of AStarBench with each competitor, A* and HDA*    #
#   from scratch, LPA*, D* Lite, GAA* and HD-LPA* (HD-D* Lite with the        #
#   robot), and LPA* (D* Lite) with the policy and the ties of HD-LPA* for    #
#   each number of workers (lpa-same, dstarlite-same), on the worlds below,   #
#   and appends the line of every episode to <out.csv>, each prefixed by the  #
#   world, the protocol and the changes: (i) the gridworlds of figures 8 and  #
#   9 of Koenig, Likhachev and Furcy (AIJ 2004, 51 x 51, 0.6 percent of the   #
#   arcs redrawn, or 8 cells blocked and 8 freed in a world of 20 percent of  #
#   them blocked); (ii) random geometric digraphs (--rgraph); (iii) the maps  #
#   of <maps dir> (fetch_movingai.sh), scaled by SCALE; on (ii) and (iii), K  #
#   changes per episode near the path or far from it (--where near:R and      #
#   far:R), with the start fixed (protocol of LPA*) and with the robot that   #
#   walks (protocol of D* Lite). Every episode is checked against A* from     #
#   scratch (a cost that differs stops the run). Only counts are compared     #
#   (dynamic_tables.py), never times. THREADS, EPISODES, IDS, K, R, SCALE,    #
#   MAPS and RUNTIME override the defaults; each run is wrapped in the        #
#   command of $WRAP (e.g. numactl and timeout).                              #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

set -eu

bench=$1
out=$2
maps=${3:-}
threads=${THREADS:-"2 4 8"}
episodes=${EPISODES:-50}
ids=${IDS:-1-5}
ks=${K:-"1 10 100"}
r=${R:-5}
scale=${SCALE:-1}
runtime=${RUNTIME:-thread}
wrap=${WRAP:-}
run() {   # run <world> <protocol> <changes> <AStarBench options...>
    local w=$1 p=$2 c=$3
    shift 3
    $wrap "$bench" --domain lpaworld --ids "$ids" --episodes "$episodes" \
        --runtime "$runtime" "$@" | sed "s|^|$w,$p,$c,|"
}
competitors() {   # competitors <world> <protocol> <changes> <options...>
    local w=$1 p=$2 c=$3
    shift 3
    if [ "$p" = robot ]; then
        seq="astar dstarlite gaa" par="hda hddstarlite dstarlite-same"
    else
        seq="astar lpa dstarlite gaa" par="hda hdlpa lpa-same"
    fi
    for a in $seq; do run "$w" "$p" "$c" "$@" --algo $a --threads 1; done
    for t in $threads; do
        for a in $par; do run "$w" "$p" "$c" "$@" --algo $a --threads $t; done
    done
}
[ -s "$out" ] || "$bench" --domain lpaworld --header --size 3:0 \
    --episodes 0 --algo astar | head -1 | sed 's|^|world,protocol,changes,|' \
    > "$out"
{
    competitors fig8 fixed 0.006 --size 51:0 --change 0.006
    competitors fig9 fixed 8 --size 51:0.2 --flips 8
    for k in $ks; do
        for wh in near:$r far:$r; do
            competitors rgraph:40000:3 fixed "$k:$wh" --rgraph 40000:3 \
                --changes "$k" --where "$wh"
            competitors rgraph:40000:3 robot "$k:$wh" --rgraph 40000:3 \
                --changes "$k" --where "$wh" --robot 1
        done
    done
    if [ -n "$maps" ]; then
        for m in ${MAPS:-$(ls "$maps"/*/*.map | head -4)}; do
            for k in $ks; do
                for wh in near:$r far:$r; do
                    competitors "$(basename "$m" .map)" fixed "$k:$wh" \
                        --file "$m" --scale "$scale" --changes "$k" \
                        --where "$wh"
                    competitors "$(basename "$m" .map)" robot "$k:$wh" \
                        --file "$m" --scale "$scale" --changes "$k" \
                        --where "$wh" --robot 1
                done
            done
        done
    fi
} >> "$out"
