#!/bin/bash
# mkjobs.sh: the jobs of lambda/mkjobs.sh, with --ties deep added to those
# of HD-LPA* at 2 workers, where the default of 05aad4f (deep ties from 4
# workers in both searches) differs from that of the paper (from 2 workers
# in HD-LPA*, from 4 in HD-D* Lite)
: "${MOVINGAI:?set MOVINGAI, see experiments/hdlpa/README.md}"
H=$(cd "$(dirname "$0")" && pwd)
$H/../lambda/mkjobs.sh | sed '/-hdlpa-2-/{s/ *$//; s/$/ --ties deep/}'
