#!/bin/bash
set -e
cd ~/pbefs-ci-repro-bnb/codes/pbb
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 12
echo PBBDONE
