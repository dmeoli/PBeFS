#!/bin/bash
# campaign.sh plan | run [<block>...]: the timed campaign of HDLPA (the
# timing TODOs of the paper, see PLAN.md). plan writes the list of each
# block in $TROOT/lists/<block>.txt, one run per line:
#   name <TAB> cores <TAB> timeout-s <TAB> vmem-kB <TAB> folder <TAB> command
# run waits for the file $QUEUE_AFTER of the session before it in the queue
# of the machine (none if empty), takes the marker of the timed runs
# ($MARKER, written atomically when it is absent and removed at the end
# only if it is still ours), and then, block by block among those given (by
# default B1 B2 B3 B4a B4b B4c B4d), makes the builds that the block needs
# (build.sh, which skips those already made), waits for the machine to be
# at rest for $REST_SEC s and makes the runs of the block, opened and
# closed by the canary aa (A* on 5 instances of Korf, the drift of the
# machine between the blocks). At every exit (end, failure, STOP, INT, TERM,
# HUP) the marker is removed if it is ours and then $QUEUE_DONE is touched
# (none if empty), in this order, for the session after it in the queue;
# every run goes through run.sh, so that a run already made is skipped and
# the same command resumes the campaign. A file $TROOT/STOP stops it
# between two runs. Blocks: prep (the tables of the 24-puzzle, not timed),
# B1 (tab:timings, the barrier, tab:milp, tab:knapgap and the TODOs of the
# relaxation-based B&B), B2 (the short rows of tab:timings2 and the tables
# of Rubik's cube), B3 (the alignments, the parallel IDA* on the cube, the
# 24-puzzle), B4a to B4d (the long sequential runs: IDA* on the cube,
# ta005).
: "${TROOT:?set TROOT, see timings/PLAN.md}"
: "${EXP:?set EXP, the folder experiments/hdlpa, see timings/PLAN.md}"
export TROOT EXP NODE=${NODE:-1}
MARKER=${MARKER:-$HOME/TIMED-RUN-IN-PROGRESS}
TAG="Sessione pbefs interrotta (HDLPA timings)"
QUEUE_AFTER=${QUEUE_AFTER-$HOME/queue/ec-bds.done}
QUEUE_DONE=${QUEUE_DONE-$HOME/queue/pbefs-hdlpa.done}
REST_SEC=${REST_SEC:-600}
YAG=${YAG:-$HOME/win/gap/yag}
H=$(cd "$(dirname "$0")" && pwd)
SRC=$TROOT/src-5b
ASB=$TROOT/build-5b/tools/AStarBench
PDB=$TROOT/build-5b/tools/PDBBench
BBB=$TROOT/build-5b/tools/BranchAndBoundBench
ASB05=$TROOT/build-05/tools/AStarBench
BIN=$TROOT/refs/bin; INST=$TROOT/refs/inst; MAPS=$TROOT/maps
T=$TROOT/milp/build/tests
BKB=$T/BinaryKnapsackBlock/BinaryKnapsackBlock_test
GAB=$T/GeneralizedAssignmentBlock/GeneralizedAssignmentBlock_test
C24=$TROOT/cache/pdb24; C8=$TROOT/cache/rubik8
L(){ printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$@"; }

# --- the canary: A* on 5 instances of Korf, at the start and the end of
# each block (aa-<block>-<start|end>-<i>)
aa(){ for i in 12 17 42 49 79; do
  L aa-$1-$i-r1 1 600 64000000 $SRC "$ASB --domain tiles15 --file data/15-puzzle/korf100.txt --ids $i --algo astar --header"; done; }

# --- prep: the tables of the 24-puzzle (6-6-6-6, blank minimized), not timed
prep(){ L prep-pdb24 16 14400 64000000 $SRC "$PDB --puzzle 24 --file data/24-puzzle/instances50.txt --ids 7 --heur 6666 --blank minimized --reflect 1 --mode table --cache $C24 --build 16"; }

# --- tab:timings: seconds per episode, the worlds of tab:samples (100
# changes near the path, start fixed; the gridworld of figure 8 of KoLF04),
# 5 worlds of 50 episodes, build 05aad4f; then the barrier (episodes with
# no change on the gridworld)
t20(){ local w o a p r
  for r in 1 2 3 4 5; do
  for w in fig8 Berlin_0_512 brc202d rgraph; do
    case $w in
      fig8) o="--size 51:0 --change 0.006" ;;
      Berlin_0_512) o="--file $MAPS/street/$w.map --scale 1 --changes 100 --where near:5" ;;
      brc202d) o="--file $MAPS/dao/$w.map --scale 1 --changes 100 --where near:5" ;;
      rgraph) o="--rgraph 40000:3 --changes 100 --where near:5" ;;
    esac
    c="$ASB05 --domain lpaworld --ids 1-5 --episodes 50 --runtime thread --header $o"
    [ $r -le 2 ] && for a in astar lpa dstarlite; do
      L t20-$w-$a-1-r$r 1 3600 8000000 $SRC "$c --algo $a --threads 1"; done
    L t20-$w-hda-16-r$r 16 3600 8000000 $SRC "$c --algo hda --threads 16"
    for p in 2 4 8 16; do
      L t20-$w-hdlpa-$p-r$r $p 3600 8000000 $SRC "$c --algo hdlpa --threads $p"; done
  done
  c="$ASB05 --domain lpaworld --size 51:0 --ids 1-10 --episodes 500 --change 0 --check 0 --runtime thread --header"
  [ $r -le 2 ] && L bar-gw-lpa-1-r$r 1 3600 8000000 $SRC "$c --algo lpa --threads 1"
  for p in 2 4 8 16; do
    L bar-gw-hdlpa-$p-r$r $p 3600 8000000 $SRC "$c --algo hdlpa --threads $p"; done
  done; }

# --- the relaxation-based B&B on the old modules against PBeFS 5b25732 (the
# configurations of onebuild/milp, old option names): tab:milp, tab:knapgap,
# the TODOs of section bbseqres and the row "knapsack and GAP" of tab:timings2
milp(){ local r i v e K=$TROOT/runs/cfg/bkb G=$TROOT/runs/cfg/gap
  local I="n_1000_c_1000000_g_10_f_0.3_eps_0.01_s_100 n_1000_c_1000000_g_10_f_0.3_eps_0.01_s_200 n_1000_c_1000000_g_14_f_0.1_eps_0.001_s_100 n_1000_c_1000000_g_14_f_0.2_eps_0.1_s_300 n_1000_c_1000000_g_2_f_0.1_eps_0.01_s_100 n_1000_c_1000000_g_2_f_0.2_eps_0_s_300 n_1000_c_1000000_g_2_f_0.2_eps_1e-05_s_200 n_1000_c_1000000_g_2_f_0.3_eps_1e-05_s_100 n_800_c_1000000_g_2_f_0.1_eps_1e-05_s_300 n_800_c_1000000_g_2_f_0.2_eps_0.001_s_300 n_800_c_1000000_g_2_f_0.3_eps_0.0001_s_300 n_800_c_1000000_g_2_f_0.3_eps_0.01_s_200"
  for r in 1 2 3 4 5; do
    for i in $I; do
      [ $r -le 2 ] && for v in serial stealing1; do
        L k-$i-$v-r$r 1 1800 8000000 $K "$BKB -S BSPar-hpo-$v.txt -v 2 -E inf, -C $i.csv"; done
      for v in shared16 stealing16 affinity16; do
        L k-$i-$v-r$r 16 1800 8000000 $K "$BKB -S BSPar-hpo-$v.txt -v 2 -E inf, -C $i.csv"; done
    done
    [ $r -le 2 ] && for v in r60 st1; do
      L g-d10100-$v-r$r 1 2400 32000000 $G "$GAB -S A-bxpennode-$v-full.txt -v 2 yag/d/d10100"; done
    for v in sh16 st16 af16; do
      L g-d10100-$v-r$r 16 2400 32000000 $G "$GAB -S A-bxpennode-$v-full.txt -v 2 yag/d/d10100"; done
    for e in e05100 e05200 e10100 e10200 e20100 e20200; do
      [ $r -le 2 ] && for v in r60 st1; do
        L g-$e-$v-r$r 1 2400 32000000 $G "$GAB -S A-bxpennode-$v-full.txt -v 2 yag/e/$e"; done
      L g-$e-st16-r$r 16 2400 32000000 $G "$GAB -S A-bxpennode-st16-full.txt -v 2 yag/e/$e"
    done
  done
  for v in r60 st1; do
    L g-d20200-$v-r1 1 2400 32000000 $G "$GAB -S A-bxpennode-$v-full.txt -v 2 yag/d/d20200"; done
  L g-e10400-r60-r1 1 2400 32000000 $G "$GAB -S A-bxpennode-r60-full.txt -v 2 yag/e/e10400"; }
# e10400 with our search only if the native search closed the gap (the
# tester prints OK also at the limit, hence the test of "(stop)")
milpE(){ local o=$TROOT/runs/B1/g-e10400-r60-r1.out G=$TROOT/runs/cfg/gap
  grep -q -- "-> OK" $o 2>/dev/null && ! grep -q -- "(stop)" $o || return 0
  L g-e10400-st1-r1 1 2400 32000000 $G "$GAB -S A-bxpennode-st1-full.txt -v 2 yag/e/e10400"
  for r in 1 2 3 4 5; do
    L g-e10400-st16-r$r 16 2400 32000000 $G "$GAB -S A-bxpennode-st16-full.txt -v 2 yag/e/e10400"; done; }

# --- tab:timings2, the short rows: the 15-puzzle (ours, search, pbnf, hda),
# the maps (ours, hog2), the planning tasks (ours, Fast Downward), the
# DIMACS graphs, the flowshops but the sequential ta005 (ours, pbb), the
# parallel IDA* on the 24-puzzle, and the tables of Rubik's cube
short(){ local r i m t n k p c
  for r in 1 2; do
    for i in $(seq 1 100); do
      c="$ASB --domain tiles15 --file data/15-puzzle/korf100.txt --ids $i --header"
      L k15-$i-astar-r$r 1 3600 64000000 $SRC "$c --algo astar"
      L k15-$i-hda16-r$r 16 3600 64000000 $SRC "$c --algo hda --dist Z --threads 16"
      L k15-$i-search-r$r 1 3600 64000000 $SRC "$BIN/search-15md astar < $INST/tiles15/burns/$i"
      L k15-$i-pbnf16-r$r 16 3600 64000000 $SRC "$BIN/pbnf-tiles_search safepbnf-1-16-16-3360 < $INST/tiles15/burns/$i"
      L k15-$i-hdajf16-r$r 16 3600 64000000 $SRC "$BIN/hda tiles data/15-puzzle/korf100.txt $i hdastar 16 0 32057959"
    done
    grep -P '^ma-pb-' $EXP/onebuild/astarsets/lists/qG.txt | while IFS=$'\t' read -r n _ _ cmd; do
      m=$(echo "$cmd" | sed -E 's|.*/(dao/[^ ]*)\.map .*|\1|'); p=$(echo "$cmd" | sed -E 's|.*--points ([0-9,]*).*|\1|')
      c="$ASB --domain grid8 --file $MAPS/$m.map --points $p --header"
      L ${n#ma-pb-}-astar-r$r 1 600 4000000 $SRC "$c --algo astar"
      L ${n#ma-pb-}-hda16-r$r 16 600 4000000 $SRC "$c --algo hda --dist Z --threads 16"
      L ${n#ma-pb-}-hog2-r$r 1 600 4000000 $SRC "$BIN/hog2 map $MAPS/$m.map ${p//,/ } astar"
    done
    for t in $(grep -oP '^pl-\K.*(?=-lmcut\t)' $EXP/onebuild/astarsets/lists/qG.txt); do
      c="$ASB --domain planning --file data/planning/$t.sas --heur lmcut --gengoal 0 --header"
      L pl-$t-astar-r$r 1 3600 8000000 $SRC "$c --algo astar"
      L pl-$t-hda16-r$r 16 3600 8000000 $SRC "$c --algo hda --threads 16"
      L pl-$t-fd-r$r 1 3600 8000000 $SRC "cd \$(mktemp -d) && exec python3 $TROOT/fd/fast-downward.py $SRC/data/planning/$t.sas --search 'astar(lmcut())'"
    done
    for n in brock200_1 brock200_2 brock200_3 brock200_4 hamming8-4 keller4 MANN_a27 p_hat300-1 p_hat300-2 p_hat300-3; do
      c="$BBB --domain clique --file $TROOT/dimacs/$n.clq"
      L dm-$n-seq-r$r 1 3600 16000000 $SRC "$c --algo sequential --threads 1"
      L dm-$n-st16-r$r 16 3600 16000000 $SRC "$c --algo stealing --threads 16"
    done
    for k in 1 2 3 4 5 6 7 8 9 10; do
      c="$BBB --domain flowshop --bound 2 --branch forward --incumbent opt --ids $k"
      [ $k = 5 ] && c="$c --select depth_first"
      [ $k != 5 ] && L ta$k-seq-r$r 1 7200 64000000 $SRC "$c --algo sequential --threads 1"
      L ta$k-st16-r$r 16 14400 64000000 $SRC "$c --algo stealing --threads 16"
      c="$TROOT/pbb/build/multicore/bb -f $H/pbb-base.ini -z p=fsp,i=ta$k,o=f --primary-bound j --bound 0 --branch -2"
      [ $k != 5 ] && L ta$k-pbb1-r$r 1 7200 16000000 $TROOT/pbb/build "$c -t 1"
      L ta$k-pbb16-r$r 16 14400 16000000 $TROOT/pbb/build "$c -t 16"
    done
    for i in 7 11 10 9; do
      L k24-$i-pida16-r$r 16 21600 64000000 $SRC "$PDB --puzzle 24 --file data/24-puzzle/instances50.txt --ids $i --heur 6666 --blank minimized --reflect 1 --cache $C24 --algo pida --threads 16 --header"
    done
    # the tables of the cube (8 edges mod 3): built with 16 workers in an
    # empty folder, then read from the cache (the variant load of
    # tools/bench/sota, whose wall time is that of the start and the tables)
    c="$PDB --puzzle rubik --file data/rubik/korf10.txt --edges 8 --enc mod3"
    L rk-tables16-r$r 16 14400 64000000 $SRC "$c --cache $C8-build$r --mode table --ids 1 --samples 1 --build 16"
    for k in 1 2 3; do
      L rk-load-$k-r$r 1 3600 8000000 $SRC "$c --cache $C8-build1 --mode iter --ids 1 --bound 0"; done
  done; }

# --- the long rows: the alignments (ours sequential and on 16 cores, the
# HDA* of Jinnai and Fukunaga on 16 cores, and its A* on the two smallest),
# the parallel IDA* on the cube, IDA* on the 24-puzzle (twice on 7 and 11)
long(){ local r n k c
  for r in 1 2; do
    for n in BB12021 BB12022 BB12036 BBS11010 BBS11026 BBS11035 BBS11037 BBS12016 BBS12023 BBS12032; do
      c="$ASB --domain msa --file data/msa/papers/$n.tfa --header"
      L msa-$n-astar-r$r 1 21600 96000000 $SRC "$c --algo astar"
      L msa-$n-hda16-r$r 16 7200 96000000 $SRC "$c --algo hda --dist Z --threads 16"
      L msa-$n-hdajf16-r$r 16 7200 96000000 $SRC "$BIN/hda msa data/msa/papers/$n.tfa 1 hdastar 16 1 625002 $INST/msa/PAM250"
      case $n in BB12021|BBS12016)
        L msa-$n-hdajf1-r$r 1 21600 96000000 $SRC "$BIN/hda msa data/msa/papers/$n.tfa 1 astar 1 1 10000019 $INST/msa/PAM250" ;; esac
    done
    for k in 1 2 3 4 5 6 7 8 9 10; do
      [ $r = 2 ] && [ $k -gt 4 ] && continue
      L rk-$k-pida16-r$r 16 86400 16000000 $SRC "$PDB --puzzle rubik --file data/rubik/korf10.txt --edges 8 --enc mod3 --cache $C8-build1 --mode search --algo pida --threads 16 --ids $k --header"
    done
    for i in 7 11 10 9; do
      [ $r = 2 ] && [ $i -ne 7 ] && [ $i -ne 11 ] && continue
      L k24-$i-ida-r$r 1 43200 64000000 $SRC "$PDB --puzzle 24 --file data/24-puzzle/instances50.txt --ids $i --heur 6666 --blank minimized --reflect 1 --cache $C24 --algo ida --header"
    done
  done; }

# --- the long sequential runs, once (twice on the cubes 1 to 4), in four
# blocks of at most about a day each on the machine at rest: IDA* on the
# cube (B4a: 1 to 6 and 1 to 4 again; B4b: 7 and 9; B4c: 8 and 10) and
# ta005 depth-first, ours and pbb (B4d)
rk(){ L rk-$1-ida-r$2 1 259200 16000000 $SRC "$PDB --puzzle rubik --file data/rubik/korf10.txt --edges 8 --enc mod3 --cache $C8-build1 --mode search --ids $1 --jobs 1 --build 1 --header"; }
seqlong(){ local k
  case $1 in
    B4a) for k in 1 2 3 4 5 6; do rk $k 1; done; for k in 1 2 3 4; do rk $k 2; done ;;
    B4b) rk 7 1; rk 9 1 ;;
    B4c) rk 8 1; rk 10 1 ;;
    B4d) L ta5-seq-r1 1 172800 64000000 $SRC "$BBB --domain flowshop --bound 2 --branch forward --incumbent opt --ids 5 --select depth_first --algo sequential --threads 1"
         L ta5-pbb1-r1 1 172800 16000000 $TROOT/pbb/build "$TROOT/pbb/build/multicore/bb -f $H/pbb-base.ini -z p=fsp,i=ta5,o=f --primary-bound j --bound 0 --branch -2 -t 1" ;;
  esac; }

plan(){ mkdir -p $TROOT/lists; cd $TROOT/lists
  prep > prep.txt
  { aa B1-start; t20; milp; aa B1-end; } > B1.txt
  { aa B2-start; short; aa B2-end; } > B2.txt
  { aa B3-start; long; aa B3-end; } > B3.txt
  for b in B4a B4b B4c B4d; do { aa $b-start; seqlong $b; aa $b-end; } > $b.txt; done
  wc -l *.txt; }

# the runs of a list, through run.sh in the block of the list
runlist(){ local b=$1 f=$2
  while IFS=$'\t' read -r name p to vm dir cmd; do
    [ -e $TROOT/STOP ] && { echo "$(date -u +%FT%TZ) STOP" >> $TROOT/campaign.log; exit 4; }
    mkdir -p "$dir"
    ( cd "$dir" && $H/run.sh $b $name $p $to $vm bash -c "$cmd" ) < /dev/null
    rc=$?; [ $rc = 3 ] && { echo "$(date -u +%FT%TZ) $name disturbed 3 times" >> $TROOT/campaign.log; exit 3; }
  done < $f; }

# the start of a block: the whole machine kept at most 2 CPUs busy over
# REST_SEC s (/proc/stat) and a load average below 2
busy(){ awk '$1 == "cpu" { b = 0; for( k = 2 ; k <= 9 ; k++ ) if( k != 5 && k != 6 ) b += $k; print b }' /proc/stat; }
rest(){ local a b
  while :; do
    a=$(busy); sleep $REST_SEC; b=$(busy)
    awk -v a=$a -v b=$b -v h=$(getconf CLK_TCK) -v s=$REST_SEC \
        -v l=$(cut -d" " -f1 /proc/loadavg) \
        'BEGIN { exit !( ( b - a ) / h / s <= 2 && l < 2 ) }' && return
    sleep 300
  done; }

# the queue of the machine: the file of the session before (QUEUE_AFTER),
# then the marker, taken with noclobber when it is absent; at every exit
# the marker, if ours, is removed and then QUEUE_DONE is touched
left(){ grep -q "^$TAG: campaign.sh pid $$ " $MARKER 2>/dev/null && rm -f $MARKER
  [ -n "$QUEUE_DONE" ] && mkdir -p "$(dirname "$QUEUE_DONE")" && touch "$QUEUE_DONE"; }
nap(){ sleep 300 & wait $!; }  # a signal is served at once, not after the sleep
take(){ trap left EXIT; trap 'exit 130' INT; trap 'exit 143' TERM; trap 'exit 129' HUP
  [ -n "$QUEUE_AFTER" ] && until [ -e "$QUEUE_AFTER" ]; do nap; done
  until [ ! -e $MARKER ] && ( set -C; echo "$TAG: campaign.sh pid $$ on $(hostname) since $(date '+%F %T'), blocks $*; see $TROOT/campaign.log" > $MARKER ) 2>/dev/null
        do nap; done; }

# the builds that a block needs (build.sh skips those already made)
parts(){ case $1 in
  prep) echo pbefs ;; B1) echo pbefs pbefs05 milp maps ;;
  B2) echo pbefs refs fd pbb maps dimacs ;; B3) echo pbefs refs ;;
  B4d) echo pbefs pbb ;; *) echo pbefs ;; esac; }
build(){ $H/build.sh $(parts $1) >> $TROOT/campaign.log 2>&1 ||
  { echo "$(date -u +%FT%TZ) builds of $1 failed" >> $TROOT/campaign.log; exit 1; }; }

case $1 in
  plan) plan ;;
  run) shift; B=${*:-B1 B2 B3 B4a B4b B4c B4d}
    mkdir -p $TROOT; take $B
    echo "$(date -u +%FT%TZ) marker taken, blocks $B" >> $TROOT/campaign.log
    mkdir -p $TROOT/runs/cfg $TROOT/dimacs
    rsync -a $EXP/onebuild/milp/bkb/ $TROOT/runs/cfg/bkb/
    rsync -a $EXP/onebuild/milp/gap/ $TROOT/runs/cfg/gap/
    cp -n $YAG/d/d20200 $TROOT/runs/cfg/gap/yag/d/
    plan > /dev/null
    build prep; runlist prep $TROOT/lists/prep.txt
    for b in $B; do
      build $b
      rest; echo "$(date -u +%FT%TZ) block $b" >> $TROOT/campaign.log
      runlist $b $TROOT/lists/$b.txt
      [ $b = B1 ] && { milpE > $TROOT/lists/B1-e10400.txt; runlist B1 $TROOT/lists/B1-e10400.txt; }
      echo "$(date -u +%FT%TZ) block $b done" >> $TROOT/campaign.log
    done
    echo "$(date -u +%FT%TZ) CAMPAIGN-DONE" >> $TROOT/campaign.log ;;
  *) echo "usage: campaign.sh plan | run [<block>...]"; exit 2 ;;
esac
