#!/bin/bash
# waits for the one build, then runs the jobs of the family bnb
: "${ROOT:?set ROOT, see experiments/hdlpa/README.md}"
while ! grep -q BUILD-DONE $ROOT/build.log; do sleep 60; done
cd $ROOT/bnb-data && exec python3 sched.py jobs.txt
