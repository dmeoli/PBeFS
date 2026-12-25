#!/bin/bash
# runs.sh: the runs of the simulator of HD-LPA*, from this folder after
# g++ -O2 -std=c++20 -o sim sim.cpp; the first three parts print runs1.txt,
# the last one runs2.txt
echo "== correctness, variant 2 (eager local), random order of expansions"
./sim --variant 2 --mode random --trials 5000 --seed 7 --pmin 0 --p 6
./sim --variant 2 --mode grid --trials 2000 --seed 9 --pmin 0 --p 6
./sim --variant 2 --mode random --trials 3000 --seed 11 --nocoalesce
./sim --variant 2 --mode random --trials 3000 --seed 13 --lazylocal
echo "== variant 1"
./sim --variant 1 --mode random --trials 5000 --seed 7 --cap 300000
./sim --variant 1 --mode grid --trials 2000 --seed 9 --cap 300000
echo "== negative controls on variant 2"
for c in --send-before-write --nonfifo --nowake --badcoalesce; do
 echo "-- $c"
 ./sim --variant 2 $c --mode random --trials 3000 --seed 5
done
echo "== counts, grids, seed 21, 500 trials of 11 episodes, least-key order"
for p in 1 2 4 8; do for v in 1 2; do
 echo "p=$p"
 ./sim --variant $v --mode grid --trials 500 --seed 21 --pmin 1 --pfixed $p \
       --episodes 10
done; done
