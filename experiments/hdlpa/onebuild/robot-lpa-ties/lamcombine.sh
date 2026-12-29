#!/bin/bash
# lamcombine.sh <runs dir of lam-lpa> <out dir>: the runs of
# ../lambda-05aad4f (raw.tar.xz) with those of HD-D* Lite at 4, 8 and 16
# workers replaced by the reruns with --ties lpa (outputs and lines of
# runs.log), then ../lambda/collect.py on the result: lambda.csv,
# summary.csv, per-config.csv
set -eu
H=$(cd "$(dirname "$0")" && pwd)
N=$(cd "$1" && pwd); mkdir -p "$2"; O=$(cd "$2" && pwd)
T=$(mktemp -d); trap 'rm -rf $T' EXIT
tar xJf $H/../lambda-05aad4f/raw.tar.xz -C $T
[ $(ls $N/lam-*-hddstarlite-*.out | wc -l) -eq 450 ]
cp $N/lam-*-hddstarlite-*.out $T/lambda05/
cut -d, -f1 $N/runs.log | sort > $T/new.txt
grep -v -F -f <(sed 's/$/,/' $T/new.txt) $T/lambda05/runs.log > $T/runs.log
cat $N/runs.log >> $T/runs.log; mv $T/runs.log $T/lambda05/runs.log
[ $(wc -l < $T/lambda05/runs.log) -eq $(cut -d, -f1 $T/lambda05/runs.log | sort -u | wc -l) ]
python3 $H/../lambda/collect.py $T/lambda05 $H/../rerun-r20/header.txt $O
