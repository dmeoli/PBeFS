#!/bin/bash
# lamcombine.sh <runs dir of lam-5b25732> <out dir>: the runs of
# onebuild/lambda (raw.tar.xz) with those of HD-LPA* at p = 2 replaced by
# the reruns with --ties deep (outputs and lines of runs.log), then
# lambda/collect.py on the result: lambda.csv, summary.csv, per-config.csv
set -eu
H=$(cd "$(dirname "$0")" && pwd)
N=$(cd "$1" && pwd); mkdir -p "$2"; O=$(cd "$2" && pwd)
T=$(mktemp -d); trap 'rm -rf $T' EXIT
tar xJf $H/../lambda/raw.tar.xz -C $T
cp $N/lam-*-hdlpa-2-*.out $T/lambda/
cut -d, -f1 $N/runs.log | sort > $T/new.txt
grep -v -F -f <(sed 's/$/,/' $T/new.txt) $T/lambda/runs.log > $T/runs.log
cat $N/runs.log >> $T/runs.log; mv $T/runs.log $T/lambda/runs.log
[ $(wc -l < $T/lambda/runs.log) -eq $(cut -d, -f1 $T/lambda/runs.log | sort -u | wc -l) ]
python3 $H/../lambda/collect.py $T/lambda $H/../dynamic/header.txt $O
