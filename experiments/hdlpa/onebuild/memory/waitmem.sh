#!/bin/bash
# waitmem.sh <GB needed>: waits until node 1 has need + 40 GB free
need=$1
while [ $(numactl -H | awk '/node 1 free/{print $4}') -lt $(( (need + 40) * 1024 )) ]; do sleep 60; done
