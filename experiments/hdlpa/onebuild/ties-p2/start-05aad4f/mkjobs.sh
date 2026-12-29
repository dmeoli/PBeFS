#!/bin/bash
# mkjobs.sh: the jobs of ties-p2/mkjobs.sh with the start fixed (the 32
# configurations of HD-LPA* at 2 and 4 workers with --ties lpa and --ties
# deep, 5 repetitions, and LPA* once), in the order of the list of ties-p2
: "${MOVINGAI:?set MOVINGAI, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
$H/../mkjobs.sh | awk -F'|' '$1 ~ /-fixed-/'
