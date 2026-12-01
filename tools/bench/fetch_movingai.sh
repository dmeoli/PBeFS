#!/bin/bash
###############################################################################
#                                                                             #
#   fetch_movingai.sh: the maps and scenarios of the Moving AI benchmarks     #
#                                                                             #
#   Usage:  fetch_movingai.sh <dir> [<set>...]                                #
#                                                                             #
#   Downloads into <dir> the maps and the scenarios of the sets given (dao,   #
#   bg512, da2, sc1, street, maze, random, room; dao and street by default)   #
#   of the grid benchmarks of Sturtevant (IEEE TCIAIG 4(2), 2012), from the   #
#   site of the benchmarks, and unpacks each set into <dir>/<set>/. Nothing   #
#   is kept in the tree: AStarBench reads a map with --domain lpaworld        #
#   --file <map> (or grid4 and grid8 with its scenarios), and dynamic.sh      #
#   runs the dynamic episodes on them.                                        #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

set -eu

dir=$1
shift
sets=${*:-dao street}
url=https://movingai.com/benchmarks
mkdir -p "$dir"
for s in $sets; do
    mkdir -p "$dir/$s"
    for kind in map scen; do
        z="$dir/$s-$kind.zip"
        [ -f "$z" ] || curl -fL -o "$z" "$url/$s/$s-$kind.zip"
        unzip -qo "$z" -d "$dir/$s"
    done
done
