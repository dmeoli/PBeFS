#!/bin/bash
# d20200 of YaIG06 on the old modules against PBeFS 5b25732: the native
# search (r60) and ours on one worker (st1), the configs of the d10100 rows
export ROOT=$HOME/pbefs-r20 MARKER=$HOME/TIMED-RUN-IN-PROGRESS NODE=1
M=$ROOT/milp
until grep -q -E "MILP-BUILD-DONE|FAILED" $ROOT/milp-build.log; do sleep 60; done
grep -q MILP-BUILD-DONE $ROOT/milp-build.log || exit 1
rsync -a $HOME/pbefs-onebuild/runs/milp/old/gap/ $M/gap/
GAB=$M/build/tests/GeneralizedAssignmentBlock/GeneralizedAssignmentBlock_test
[ -x $GAB ] || GAB=$(find $M/build -name GeneralizedAssignmentBlock_test -type f -perm -u+x | head -1)
cd $M/gap
for v in r60 st1; do
  $ROOT/exp/onebuild/run1.sh milp g-d20200-$v 2400 32000000 $GAB -S A-bxpennode-$v-full.txt -v 2 yag/d/d20200
  echo "$(date -u +%FT%TZ) g-d20200-$v rc=$?"
done
echo D20200-DONE
