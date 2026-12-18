#!/bin/bash
# the 20 Korf instances that A* solves in 0.3 to 1.4 million expansions,
# simulated HDA* with p = 8, 16, 64 and the distributions compared
B=${B:-$HOME/ext/pbefs-build/gf2/obj/gf2sim}
OUT=${OUT:-$(dirname "$0")/sim15.csv}
D=Z,AZ,GAZ,GRAZ,OZ,DAHDA,KZ,CZ0,CZ,CZ0:GRAZS,CZ:GRAZS
first=1
for i in 9 93 57 58 61 45 71 78 81 95 90 38 13 16 28 65 6 39 96 18; do
 ( ulimit -v 4000000; timeout 3600 nice -n 19 "$B" tiles15 $i 8,16,64 $D 3000000 ) > /tmp/claude-1000/gf2-15-$i.csv 2>&1
 if [ $first = 1 ]; then cat /tmp/claude-1000/gf2-15-$i.csv > "$OUT"; first=0; else tail -n +2 /tmp/claude-1000/gf2-15-$i.csv >> "$OUT"; fi
 rm -f /tmp/claude-1000/gf2-15-$i.csv
done
echo done
