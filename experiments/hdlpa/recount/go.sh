#!/bin/bash
# go.sh: the build, then each line of pA.txt and pB.txt as a lane of its own,
# all at once on NUMA node 1 (counts only, which do not depend on the load)
cd "$(dirname "$0")"
mkdir -p runs
./build.sh || exit 1
grep -q '^rc 0$' build.log || exit 1
cat pA.txt pB.txt | while read -r l; do
  n=${l%% *}; echo "$l" > runs/plan-$n.txt
  setsid nohup ./lane.sh runs/plan-$n.txt > /dev/null 2>&1 &
done
wait
