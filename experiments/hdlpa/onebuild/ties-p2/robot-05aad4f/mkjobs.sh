#!/bin/bash
# mkjobs.sh: the jobs of ties-p2/mkjobs.sh in the protocol of D* Lite (the
# 30 configurations with --robot 1, HD-D* Lite at 2 and 4 workers with
# --ties lpa and --ties deep, 5 repetitions, and D* Lite once), plus, as a
# check of the build, 4 configurations with the start fixed at 2 workers
# (HD-LPA*, both ties, 5 repetitions, and LPA* once), in the order of the
# list of ties-p2
: "${MOVINGAI:?set MOVINGAI, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
C='fig8-fixed-0_006|rgraph_40000_3-fixed-100_near_5'
C="$C|Berlin_0_512-fixed-1_near_5|ost003d-fixed-10_far_5"
$H/../mkjobs.sh | awk -F'|' -v C="^(seq|tp-r[1-5])-($C)-" \
  '$1 ~ /-robot-/ || ($1 ~ C && ($1 ~ /^seq-/ || $1 ~ /-hdlpa-2-/))'
