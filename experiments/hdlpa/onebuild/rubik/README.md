# Family rubik: tab:cpdb, fig:rubik, tab:rubik

Status: done (queue from 25/12/2026 00:46 to 26/12/2026 about 14:00 CET on fenchel, node 1 idle 0 to 40 percent, load average 200 to 500; counts only, which do not depend on the load).

## Runs

Build `$ROOT/build` (PBeFS 5b25732, see `README.md`), tool
`PDBBench`, from `$ROOT/src`, every run through `run1.sh rubik`
(NUMA node 1, `ulimit -v`, `timeout`); the plans and the launcher are in
`src/` (`go.sh`, `tables.txt`, `queue.txt`), the collector is
`src/collect.py <copy of runs/rubik>`.

1. Tables, once, one after the other (`tables.txt`), in
   `$ROOT/cache/rubik-pdb`:
   `PDBBench --puzzle rubik --cache ../cache/rubik-pdb --file data/rubik/korf10.txt --mode table --edges E --enc ENC --compress K [--twin 1] --build 16`
   for the 8 encodings (6 edges nibble, mod3, min 2/4/8, min 8 twin;
   7 and 8 edges mod3). They give mean C, mean E, the bytes and h0 of each
   instance. `--build 16` (16 workers of the construction instead of all
   the CPUs) does not change the tables: the 8 files are byte-identical
   (`cmp`) to those of the old cache `fenchel:~/pbefs-cache/rubik-pdb`.
2. Iterations (`queue.txt`, lines `i*-b16-<k>`):
   `PDBBench ... --mode iter --edges E --enc ENC --compress K [--twin 1] --bound 16 --ids <k> --jobs 1 --build 1 --header`,
   one process per encoding and instance (the old plans ran the 10
   instances in one process with `--jobs 10`; each instance is a sequential
   IDA* of its own, so the counts do not depend on the split); 8 edges:
   one process on the ids 1-10.
3. Searches of tab:rubik (lines `s8-mod3-*`):
   `PDBBench ... --mode search --edges 8 --enc mod3 --compress 1 --ids <k> --jobs 1 --build 1 --header`,
   instances 1-4 in one process, the others one each, instances 7 and 8
   included, with no limit on nodes.

The queue runs at most 16 processes at once (16 threads), the longest
first; the processes of 8 edges hold about 3.6 GB each. Timeout 96 h per
run (the old plans had 48 h for pB and 160 h for rE). The 2-hour stop of
the complete iteration 17 on the instances 5-10 gives no count (the line of
an instance is printed at its end), so, as in the paper, the iteration 17
of these instances is extrapolated from the iteration 16: g17 = g16^2 /
g15 (my reading of "extrapolated from the iteration 16"; the old outputs
of `recount/` were not kept, so the formula cannot be checked on them).

Option mapping: the options of the old plans (fffa2f3, a193461) are all
still there at 5b25732 with the same spelling; `--build` is added only to
choose the workers of the construction.

## Results

Files: `cpdb-tables.csv` (mode table: each table, its mean and largest
value, the bytes, h0 of the 10 instances), `cpdb.csv` (one line per
iteration of each iter run), `rubik.csv` (the 10 searches with 8 edges
mod 3), `diff-rubik.csv` (112 numbers of the paper, old against new);
`load1_*` and `idle1_*` come from `runs.log` of `run1.sh`. All runs ended
with rc 0. The line `probe-min8` of `runs.log` is a short run (instance 2,
by 8, up to the bound 13) to read the rate of the queue; its counts equal
the old ones and are not in the CSVs.

Every count of tab:cpdb, fig:rubik and tab:rubik is equal to the printed
one: the means (8.764, 7.668, ...), the bytes, the sums of h0, the nodes of
the iterations 14, 15 and 16 of the 8 encodings, the lengths, the h0 with 6
and 8 edges and the nodes of the 10 searches (instances 7 and 8 included,
with no limit, 24.6 h for instance 8 on the loaded node). The derived
numbers of the text agree after the rounding of the paper (9.553e9,
8.833e9, 13.1 times, 40 percent, 1.04 GB, 2.4 to 6.29, means within
1.3e-4, 30.7 billion, 16.4 percent), with one exception: the share of the
last iteration on the instances 1 to 4 is 30.5 to 91.9 percent, not 47 to
92. The counts are identical, so this is a slip of the text: on the
instance 2 the iterations 9 to 16 generate 780389295 of its 1122426186
nodes, and 47.9 percent is the share of the instance 5 (extrapolated). The
"about 80 percent over the 10" is the share of all the nodes, 80.7 percent
with g17 = g16^2 / g15 on the instances 5 to 10 (the mean of the 10 shares
is 73.9).

Not rerun: nothing of the counts. The 12-hour and 2-hour limits are times
and give no count; they were not reproduced as such.

The tables stay in `$ROOT/cache/rubik-pdb` (2.9 GB,
shared with the other families).
Raw outputs of the runs (.out, .err, runs.log) are copied in `src/runs.tar.xz, `.
