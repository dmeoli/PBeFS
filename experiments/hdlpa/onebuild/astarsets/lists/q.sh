#!/bin/bash
# q.sh <list>: runs the lines name<TAB>timeout<TAB>vmem-kB<TAB>command of the
# list one at a time through run1.sh astarsets, from $ROOT/src;
# a name already in runs.log is skipped
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
export ROOT MOVINGAI
H=$(cd "$(dirname "$0")" && pwd)
L=$1; R=$ROOT/runs/astarsets; mkdir -p $R
while IFS=$'\t' read -r name to vm cmd; do
  [ -z "$name" ] && continue
  grep -q "^$name," $R/runs.log 2>/dev/null && continue
  $H/../../run1.sh astarsets "$name" "$to" "$vm" bash -c "cd $ROOT/src && exec $cmd"
done < "$L"
echo "done $(date -u +%FT%TZ)" >> $R/queue-$(basename $L .txt).log
