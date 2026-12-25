#!/bin/bash
# the w24 runs of fig:hold again, after the tables of 6666 were cached
# (the first ones built them with all the cores and failed)
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
M=$ROOT/runs/memory
while [ ! -e $M/hold.done ]; do sleep 60; done
cd $ROOT/src
R=$H/../run1.sh; P=$ROOT/build/tools/PDBBench
T24=$H/small.txt; C=$ROOT/cache/pdb-memory; out=$M/hold-w24.csv
base=96
cpus() { case $1 in 1) echo $base;; 2) echo $base,$((base+1));; 4) echo $base-$((base+3));; esac; }
for r in 1 2 3; do for c in 1 2 4; do for p in 2 4 8; do
 n=holdw-w24-p$p-c$c-r$r
 $R memory $n 90s 8388608 /usr/bin/time -f "MAXRSS %M" -o $M/$n.rss timeout 60 numactl --physcpubind=$(cpus $c) --membind=1 $P --puzzle 24 --file $T24 --ids 1 --heur 6666 --enc nibble --blank minimized --reflect 1 --cache $C --build 1 --algo hda --threads $p
 rc=$?
 line=$(grep -E "^[0-9]+," $M/$n.out | tail -1); rss=$(awk "/^MAXRSS/{print \$2}" $M/$n.rss)
 ba=$(grep -q bad_alloc $M/$n.err && echo bad_alloc)
 echo "after,w24,$p,$c,$r,$rc,$rss,$ba,\"$line\"" >> $out
done; done; done
touch $M/hold-w24.done
