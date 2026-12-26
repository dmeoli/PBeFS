#!/bin/bash
# the tree of the MILP-based B&B of tab:milp: umbrella 693162d with the
# module commits of tree.commits (the old modules of build-milp-old)
set -eu
M=$HOME/pbefs-r20/milp; mkdir -p $M; cd $M
git clone -q https://gitlab.com/smspp/smspp-project.git src
cd src
git config url."https://gitlab.com/".insteadOf "git@gitlab.com:"
git checkout -q 693162d
while read mod sha; do
  case $mod in pySMSpp|pypsa2smspp|vcpkg-registry|experiments) continue;; esac
  git submodule update --init -q -- $mod || { echo "INIT-FAIL $mod"; continue; }
  ( cd $mod && { git cat-file -e $sha^{commit} 2>/dev/null || git fetch -q origin $sha || git fetch -q origin '+refs/heads/*:refs/remotes/origin/*'; } && git checkout -q $sha && echo "$mod $(git rev-parse HEAD)" ) || echo "CHECKOUT-FAIL $mod $sha"
done < $M/tree.commits
echo SRC-DONE
