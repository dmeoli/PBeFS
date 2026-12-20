# Parallel Best-First Search

[![CI](https://github.com/dmeoli/PBeFS/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/dmeoli/PBeFS/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/dmeoli/PBeFS)](https://github.com/dmeoli/PBeFS/releases)
[![Coverage Status](https://coveralls.io/repos/github/dmeoli/PBeFS/badge.svg?branch=main)](https://coveralls.io/github/dmeoli/PBeFS?branch=main)
[![Documentation](https://img.shields.io/badge/docs-online-blue)](https://dmeoli.github.io/PBeFS/)
[![Manual](https://img.shields.io/badge/docs-Manual-blue)](https://dmeoli.github.io/PBeFS/manual/)
[![C++ Standard](https://img.shields.io/badge/C%2B%2B-20-blue)](https://en.cppreference.com/w/cpp/20)
[![Platforms](https://img.shields.io/badge/platforms-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey)](https://github.com/dmeoli/PBeFS/actions/workflows/ci.yml)
[![License: LGPL v3](https://img.shields.io/badge/License-LGPL_v3-blue.svg)](https://www.gnu.org/licenses/lgpl-3.0)
[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/dmeoli/PBeFS/main?urlpath=lab/tree/notebooks/search-8puzzle.ipynb)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/dmeoli/PBeFS/blob/main/notebooks/search-8puzzle.ipynb)
[![JupyterLite](https://jupyterlite.rtfd.io/en/latest/_static/badge.svg)](https://dmeoli.github.io/PBeFS/lite/lab/index.html?path=search-8puzzle.ipynb)

PBeFS is a C++20 library for the sequential and parallel best-first search of
two kinds of problems. The first is the A* search [[9]](#ref-9) of an implicit
state-space graph, i.e., a graph given by an initial state, a goal predicate
and a procedure that generates the successors of a state (cf. [[10]](#ref-10)),
and the second the Branch-and-Bound (B&B) of a tree whose nodes have a bound
and possibly a feasible value. In fact, A* is the special case of B&B in which
the bound of a node is $f = g + h$ and a goal gives a feasible solution of
value g (cf. [[17]](#ref-17)). Thus, the two searches share the parallel
schemes and the runtimes, and they differ in that a graph has duplicates, which
A* detects with a closed list, while a tree has none but has an incumbent. Its
parallel A* searches follow the taxonomy of the survey of Fukunaga et al.
[[1]](#ref-1), and the parallel B&B searches that of Gendron and Crainic
[[16]](#ref-16). They run on C++ threads, [OpenMP](https://www.openmp.org/),
FastFlow [[12]](#ref-12) and [MPI](https://www.mpi-forum.org/), through the
executors and the mailboxes of [ADS](https://github.com/dmeoli/ADS), and hence
one can compare the same algorithm across runtimes and the same runtime across
algorithms. Its headers are in three layers. Here `include/PBeFS/core` holds
the helpers and the parameters of the parallel searches, which do not depend on
the kind of search, `include/PBeFS/astar` the graph searches with their
domains, and `include/PBeFS/bnb` the tree searches. `core.h`, `astar.h` and
`bnb.h` include one layer and `PBeFS.h` all of them, in each case without the
searches over MPI.

<img src="docs/images/taxonomy.svg" width="760"
     alt="The models, the families of the searches and the events">

The concepts of the models, each with the number of its refinements (or the
type of the model, for a search of one type), the families of the searches
that require them, with the number of their classes and of the parallel ones,
and the lists of the events that the incremental searches observe.
`docs/taxonomy.py` draws it from the headers, and the page
[Class taxonomy](https://dmeoli.github.io/PBeFS/generated/taxonomy.html) of
the documentation gives the three graphs in full, concept by concept, search
by search and event by event.

## Manual

The manual gives the algorithms of the library with their invariants, their
proofs, their pseudocode and their code. Its Markdown sources are in
[`manual/`](manual/), and it is built into a PDF,
[`manual/PBeFS-manual.pdf`](manual/PBeFS-manual.pdf), also attached to each
release, and into the web site <https://dmeoli.github.io/PBeFS/manual/>.

## Notebooks

The notebooks of `notebooks/` run the searches of the library from Python,
through the package `pbefs` of `python/` (a binding by nanobind that returns
the result of a search with the events of its `TraceRecorder`), and replay
them with widgets of ipywidgets. The same notebook runs in Jupyter with the
native wheel, on Binder, on Colab and in the browser through JupyterLite
(`lite/`), where the library is compiled to WebAssembly and HDA* runs its
workers in turns on one thread (`InterleavedExecutor`), the same at every run.
`notebooks/search-8puzzle.ipynb` compares A*, IDA* and HDA* with 4 workers on
the 8-puzzle of figure 3.28 of Russell and Norvig, `search-grid.ipynb`
Dijkstra's algorithm, A*, weighted A*, GBFS and IDA* on grid maps and a
maze, `hda-distributions.ipynb` the work distributions of HDA* (the GF(2)
code among them) and the nodes sent between 4 to 16 workers,
`search-15puzzle.ipynb` the heuristics of the 15-puzzle up to the pattern
databases 5-5-5 and 6-6-3, `search-fog.ipynb` a robot that sees
only the cells near it and replans with D* Lite (HD-D* Lite where threads
can be started) and with A* from scratch, and walls added by a click that
LPA* repairs, `search-traffic.ipynb` a city whose traffic raises and
lowers the costs of its roads, the route found again after each change by
LPA* (HD-LPA* where threads can be started), by D* Lite for a car that
drives, and by A* from scratch, and `search-knapsack.ipynb` the tree of the
branch-and-bound of a 0-1 knapsack, by the selections best-first,
depth-first and breadth-first, by the shared queue, the work stealing and
the affinity with the selection by locality on 4 workers, and by the
incremental branch-and-bound after changes of the capacity and of the
profits, against the search from scratch, `search-hanoi.ipynb` the Towers
of Hanoi with four pegs, solved by A* blind and with additive pattern
databases of ranges of disks, and the memory of A* with the wide and the
compact layout and of the sorted DDD-A*, and `search-rubik.ipynb` a
scramble of Rubik's cube solved by IDA* with three heuristics of pattern
databases, the cube turning along the solution, the encodings of the
tables against the nodes they save, and PIDA* on 4 workers.

<img src="docs/images/8puzzle-race.gif" width="760"
     alt="A*, IDA* and HDA* on the 8-puzzle">

The expansions of A*, IDA* and HDA* on the 8-puzzle, the frame of the board of
HDA* coloured by the worker that expands it.

<img src="docs/images/8puzzle-path.gif" width="475"
     alt="The solution path of A*">

The solution path of A* on the 8-puzzle, with the moves of the blank.

<img src="docs/images/grid-race.gif" width="760"
     alt="Dijkstra, A*, weighted A* and GBFS on a grid">

Dijkstra's algorithm, A*, weighted A* and GBFS on a grid with a wall, the
cells shaded by g and the frontier in the complement.

<img src="docs/images/hda-distributions.gif" width="760"
     alt="The distributions of HDA* on a grid">

HDA* with 4 workers and the distributions Z, A, H, P and CZ (the GF(2) code
of coded_kernel()), each cell coloured by the worker that expands it, under
each panel the nodes sent between the workers, and at the end the nodes sent
over those generated, the load balance and the expansions of each.

<img src="docs/images/fog-replanning.gif" width="760"
     alt="A robot in the fog: D* Lite against A* from scratch">

A robot that sees only the cells near it replans at every step: D* Lite
expands the cells whose distance the walls just seen have changed, A* from
scratch the whole region before the robot again.

<img src="docs/images/traffic-replanning.gif" width="760"
     alt="A city with traffic: LPA* against A* from scratch">

The traffic slows down and clears the roads of a city one at a time: LPA*
repairs only the crossings whose distance from the start the change has
altered, and almost nothing for a road off the route, while A* from scratch
searches again the region between the start and the goal.

<img src="docs/images/knapsack-bnb.gif" width="760"
     alt="The branch-and-bound of a knapsack by three selections">

The tree of the branch-and-bound of a knapsack of 14 items, built by
best-first, depth-first and breadth-first selection: a disk for a node
branched, a ring for one pruned by its bound, and the path of the optimum
in gold at the end.

<img src="docs/images/hanoi.gif" width="760"
     alt="The Towers of Hanoi with four pegs, heuristics and memory">

The 33 moves of 8 disks on four pegs, a panel per heuristic of A* (blind,
the pattern databases of the 4 smallest and of the 4 largest disks, and the
larger of two such sums), each with its value on the state against the
moves that remain; at the end, the states that A* expands with each
heuristic and the bytes of A* and of the sorted DDD-A*.

<img src="docs/images/rubik.gif" width="760"
     alt="Rubik's cube solved by IDA* with pattern databases">

A scramble of Rubik's cube of 12 moves, a panel per heuristic of IDA*
(the corners alone, and with two sets of 4 or 6 edges): the iterations
bound by bound with the nodes generated, then the cube turning along the
optimal solution with the heuristic of each panel on the cube after each
move against the moves left (the gold tick), and at the end the totals and
the tables stored as residues modulo 3 or as the least of 4 entries.

The animations play once and stop on their last frame; clicking one opens it
alone, which plays it again.

## The search problem

We are concerned with finding a path of minimum cost from the initial state to
a goal state, in a graph with nonnegative edge costs, when h is admissible (it
never overestimates the cost of reaching a goal). For the searches that do not
reopen the closed nodes we also assume that h is consistent, i.e.,
$h(u) \leq c(u, v) + h(v)$ for each edge $(u, v)$. Under these conditions the
searches of the library return an optimal path (cf. [[2]](#ref-2) for HDA* and
[[3]](#ref-3) for Safe PBNF). Without consistency the sequential A* is still
exact, since it reopens a closed node reached through a cheaper path; the
parallel searches, however, may pay several re-expansions for the same node.

All the algorithms are templates over the problem, a type satisfying the
concept `Domain` of `include/PBeFS/astar/Domain.h`, which gives `state_type`
and an arithmetic `cost_type` together with the methods `initial_state()`,
`is_goal( s )`, `heuristic( s )`, `hash( s )` and
`for_each_successor( s , h_s , f )`. The latter calls `f( t , c , h_t )` for
each successor t of s. Note that h(s) is passed in, and hence h(t) can be
computed incrementally when the heuristic allows it (as the Manhattan distance
of the sliding-tile puzzle does). Since all calls are resolved at compile time,
no virtual function is paid in the inner loop, which is one of the design
choices of the fast implementation of Burns et al. [[4]](#ref-4).

An algorithm that needs more than a `Domain` asks for a refinement of the
concept. `FeatureDomain` describes a state as a set of propositions (as Zobrist
hashing requires). In turn, `IncrementalFeatureDomain` gives the features that
a move changes, from which the Zobrist hash of a successor is computed from
that of its parent, and `AbstractFeatureDomain` adds a projection of the
features, for Abstract Zobrist hashing [[5]](#ref-5). `AbstractStateDomain` and
`NBlockDomain` give an abstraction of the state space (for AHDA* and PBNF
[[3]](#ref-3)), `PairwiseDomain` a heuristic between any two states (for PA*SE
[[6]](#ref-6)), and `PerfectHashDomain` an injective map of the states to the
integers. For the searches by edges [[121]](#ref-121), `EdgeDomain` gives the
actions of a state, which cost nothing to list, and evaluates the edge of one
action at a time, which may cost much (a collision check, a simulation). Also,
`HeterogeneousEdgeDomain` separates the cheap edges from the expensive ones
[[122]](#ref-122), and `LazyEdgeDomain` gives the successor of an action and a
lower bound on the cost of its edge before the edge is evaluated
[[124]](#ref-124).

As examples, the library provides several domains. Among them, the sliding-tile
puzzle of any size with the Manhattan distance (`SlidingTile.h`) satisfies all
of the concepts above, while `Grid.h` is pathfinding with 4 or 8 moves on a
grid with cell costs, read from a Moving AI map [[15]](#ref-15) or generated at
random. This header also reads the boards of Burns et al. [[3]](#ref-3), whose
moves to a corner may cut a blocked cell and whose costs are either unit or
life costs (leaving a cell of the row $y$ costs $y$). For the latter the
heuristic is the exact cost of a path on the board without blocked cells, with
the moves to a corner costing as the straight ones when there are 8 moves. We
derive it in closed form in `Grid.h`, and it is therefore consistent.

`SequenceAlignment.h` is the optimal alignment of several protein sequences (up
to 10 by default) as a shortest path in the $n$-dimensional lattice of the
positions [[41]](#ref-41), [[42]](#ref-42). Its cost is the sum of pairs of
$17 - S$ over the PAM250 scores $S$ [[44]](#ref-44), with 25 for a residue
against a gap and 0 for two gaps, which amounts to maximizing the score with a
linear gap penalty of 16.5. For any linear gap penalty $P$, the costs are
instead $2(17 - S)$ and $17 + 2P$, whose minimum is the maximum of the score
with the penalty $P$ (e.g., the penalty 8 of [[5]](#ref-5) and
[[43]](#ref-43)). Its heuristic is that of the optimal pairwise alignments of
the suffixes, computed once by dynamic programming; its features are the
positions in each sequence, and its abstraction, for both Abstract Zobrist
hashing and AHDA*, cuts the lattice into boxes of $b^n$ points, which keeps the
moves inside a box on one worker. The lattice is a levelled graph (a move
raises $\sum_i p_i$), and `HyperplaneDistribution` of `Distribution.h`, for any
`LevelDomain`, is the hyperplane work distribution of Kobayashi et al.
[[43]](#ref-43). It gives the planes $\sum_i p_i = c$, or slabs of thickness
$d$ of them, to the workers in turn, modulo their number; hence, the successors
of the states of a worker go to about $n/d$ workers, and fewer states are
reopened (`thickness()` is their rule for $d$). Random instances as those of
[[5]](#ref-5), with 4 to 9 sequences of about $5000/n$ residues, come from
`SequenceAlignment::random_sequences()`.

Also, `ExplicitGraph.h` holds a weighted graph given by its arcs, which serves
for the route-finding problem on the map of Romania of Russell and Norvig
[[13]](#ref-13). The header `RobotNav2D.h` is the navigation of a square robot
by long straight motions, each checked for collisions cell by cell, on Moving
AI maps scaled up. This is the domain on which the searches by edges were
compared [[122]](#ref-122), [[123]](#ref-123), and its maps and pairs of points
are in `data/robot-nav-2d`, under the license of the code of those experiments.

Furthermore, the bidirectional searches need a `BidirectionalDomain`, which
adds the goal state, `for_each_predecessor( s , h_s , f )` along the edges
reversed and a backward heuristic, estimating the cost from the initial state.
They take the least cost of an edge from a `MinCostDomain`. The sliding-tile
puzzles, the grids and the explicit graphs satisfy both concepts, and also
`PredecessorDomain` (the predecessors without the backward heuristic, which
LPA* needs): the predecessors of a tile board are its successors, those of a
grid cell its free neighbors at the cost of leaving them, and those of a graph
node its arcs reversed, kept apart. Finally, `DynamicGraph.h` holds a directed
graph whose arc costs, blocked nodes and goals change, with the gridworlds of
the experiments of Koenig, Likhachev and Furcy [[54]](#ref-54) and their
changes. `Grid` and `DynamicGraph` tell each change of the cost of an edge,
with the cost before and after it, to the observers of their subject, as
Ramalingam and Reps [[144]](#ref-144) report insertions and deletions as
changes from and to $\infty$, and keep no record of them; the `EventLog` of a
search keeps them for it, coalesced per edge between two changes of a goal.

## The algorithms

The sequential search (`astar( d )` in `AStar.h`) is A* with the goal test at
the expansion and a node reopened when a cheaper path to it is found. Ties on f
are broken in favor of the larger g, which on domains with many states in the
last f layer usually reaches the goal much earlier. Optionally
(`SearchOptions::goal_at_generation`, off by default), the search keeps the
cheapest goal generated so far and stops as soon as no entry of OPEN has a
smaller f. With an admissible heuristic this is still optimal, and when a goal
is generated from a node of f below the optimum (as with the blind heuristic)
it expands no node of the last f layer at all.

Next to it, `idastar( d )` (`IDAStar.h`) is the iterative-deepening A* of Korf
[[7]](#ref-7), a depth-first search bounded by f and repeated with a growing
bound. It keeps only the current path, and hence solves the problems whose
CLOSED would not fit in memory, such as the 24-puzzle, at the price of
expanding again the states reached by more than one path. Between the two,
`ddd_astar( d )` (`DDDAStar.h`) keeps OPEN and CLOSED in files on the disk, in
buckets of equal g and h split by the hash of the state, which it expands by
increasing f and then g, removing the duplicates of each file in memory against
the closed files of the same h. This is the External A* of Edelkamp, Jabbar and
Schrödl [[39]](#ref-39) with the hash-based delayed duplicate detection of Korf
[[40]](#ref-40). Its memory is that of the largest file of a bucket instead of
that of all the states, at the price of the time of the disk, and it needs
integer costs, a consistent heuristic and states that are trivially copyable.
`SortedDDDAStar.h` keeps the same buckets in memory and detects the duplicates
by sorting rather than by hashing, since in a memory of two levels a sort costs
a few sequential passes where a hash table costs a random access per node
[[203]](#ref-203). The children of a bucket are appended, as the perfect hash
of their state and their operator, to the buckets they belong to; a bucket,
when chosen, is radix sorted, rid of its copies in one scan and of the states
of CLOSED by looking up its hashes in only three closed buckets of the same h,
those of g - 2, g - 1 and g. This holds when the edges cost 1 and have their
opposites, which with a consistent heuristic puts the copies of a state at
most 2 apart in g (only 0 or 2 on a bipartite graph, such as the boards of the
sliding-tile puzzles), and the domain declares it (the concept
`SortedDDDDomain`, with the static member `unit_undirected`). CLOSED is a list
of sorted runs per bucket in the code of Elias and Fano [[204]](#ref-204),
3.2 to 3.6 bytes per state on the larger instances of Korf, and the path is
traced back by looking up the neighbours of each state in the bucket of one
less g, with no parent recorded. Among the buckets of the least f the search takes the one of
largest g, which goes down towards the goal in the last layer as the A* that
breaks ties by the largest g, merging the runs of a bucket taken again as a
binary counter; in the layers below the last it expands exactly the states of
A*. With more than one worker the bucket is sorted in parallel and each worker
takes a range of hashes.

Two baselines complete the sequential side: `breadth_first( d )`
(`BreadthFirst.h`), which ignores costs and heuristic and returns a path of
fewest edges, optimal only when the edges cost the same, and
`cost_bounded_dfs( d , bound )`, the single iteration of IDA* with a given
bound, whose path, if any, has no node of $f$ above the bound but need not be
optimal. Finally, the batch weighted A* of Agostinelli et al. [[126]](#ref-126)
(`BatchAStar.h`) takes the $K$ best nodes of OPEN at each cycle and orders the
nodes by $g + w h$. When the domain provides it (the concept
`BatchHeuristicDomain`), it computes the heuristic of the new successors of a
cycle in one call, `heuristic_batch()`, as a learned heuristic on an
accelerator wants. A goal does not stop the search before each node of smaller
$f$ has been expanded; thus, with $w = 1$ the path is optimal for any $K$, and
with $K = 1$ the search is A* with the heuristic $w h$. With
`SearchOptions::batch_heuristic`, A* and HDA* call `heuristic_batch()` too,
once per expansion on its new successors, and expand the nodes that they
expand when the states are evaluated one at a time.

For the graphs whose expansions are expensive, both A* and the batch A* take an
upper bound $U$ and a tolerance (`SearchOptions::upper_bound`, `tie_gap_abs`
and `tie_gap_rel`): with $B$ the least of $U$ and of the best goal found so far,
the search expands every node of $f \le B + \epsilon$, drops only those beyond,
and returns a path only if it is cheaper than $U$ (`Status::bound_held`
otherwise). With `SearchOptions::bound_mode` set to `BoundMode::prove`, $U$
is instead the cost of a path that the caller holds: A*, the batch A*, HDA*
and the farm prune every node of $f \ge U$, the successors of $g \ge U$
before their heuristic is computed, and return either a path cheaper than
$U$, optimal, or `Status::bound_optimal`, the proof that no path is cheaper
than $U$, without the last layer of $f = U$. A domain may also give a
canonical order of its states, by which the path returned does not depend on the order of the expansions, the candidate
dominators of a state, a budget on the successors of an expansion, and the
index of the worker that expands a state; the batch A* then runs the expansions
of a batch on the threads of an executor of the caller, with the result of the
sequential search whatever their number. HDA* and the master-worker farm take
the same tolerance, the canonical order, the budget and the index of the
worker, and their exhaustive search returns the canonical path whatever the
schedule of the workers. The optimal best-first searches can also be chosen by
name (`run_astar_scheme( astar_scheme( "hda" ) , domain , options )`), with a
table of the additions that each one takes, so that a caller asking a search
for one it does not take gets an exception rather than a silent default
([manual](https://dmeoli.github.io/PBeFS/manual/chapters/02-best-first.html#sec-2-16)).

We now list the parallel searches, each with the reference for its correctness
and its typical behavior.

- `SPAStar` (`SPAStar.h`) is the Simple Parallel A* of Algorithm 2 of
  [[1]](#ref-1), in which the workers share one OPEN and one CLOSED list,
  protected by locks. It is the baseline of the survey, and it is not expected
  to scale beyond a few threads, since each expansion goes through the shared
  lists.
- `MultiAStar` (`MultiAStar.h`) is a portfolio: each worker runs A* on its own,
  with the ties broken in a different order, and the first one to end gives the
  path. It needs $p$ times the memory of A*, and it pays only when the
  expansions of the last $f$ layer depend much on the ties.
- `MQAStar` (`MQAStar.h`) is SPA* with a relaxed OPEN list, the MultiQueue of
  [[37]](#ref-37) from ADS: $2p$ queues under a lock each, a node being pushed
  into one drawn at random and popped from the better of two. Hence, the
  workers rarely wait for one another, at the price of expanding nodes a little
  out of the order of f, and the search ends when a counter of the nodes in
  OPEN or being expanded falls to 0. With `stickiness` a worker keeps its two
  queues for that many operations, as in [[231]](#ref-231), and with
  `pending_batch` it gathers the decrements of the counter (both 1 by
  default).
- `HDAStar` (`HDAStar.h`) is Hash Distributed A* [[2]](#ref-2): a distribution
  function assigns each state to a worker, which keeps OPEN and CLOSED for the
  states it owns and receives, packed in batches, those generated by the
  others. The search ends when no worker has a node with f smaller than the
  incumbent and no batch is traveling. The distribution is a template
  parameter (`Distribution.h`), and among the distributions are those compared
  by Jinnai and Fukunaga [[5]](#ref-5), i.e., Zobrist hashing (HDA*[Z]),
  Abstract Zobrist hashing (AZHDA*), Zobrist hashing of an abstract state
  (AHDA* [[3]](#ref-3)) and the perfect hash modulo the number of workers
  (HDA*[P], the "bad" case of [[3]](#ref-3)), and it also provides the hash of
  the closed list and, as the baseline without duplicate detection across
  workers, a random assignment. Also the channels are a template parameter.
  With `LockedChannelsOf` (inboxes under a lock, which the receiver waits for)
  and the option `sync_send` (each node pushed singly when it is generated) the
  search is PRA*, the Parallel Retracting A* of Evett et al. [[127]](#ref-127)
  without its retraction, and with the abstract distribution it is APRA*; these
  are the synchronous forms that Burns et al. [[3]](#ref-3) compare with the
  asynchronous one. With the option `outsource`, a worker whose next node is at
  least that much better than the next node of another worker lends it to that
  worker, which expands it at once while the node stays in the CLOSED list of
  its owner. When the workers outnumber the cores, a worker whose receiver has
  a full channel expands nothing until the receiver has drained it
  (`OutboxHold`, also in HD-LPA*, TDS, HDGBFS and HDMOA*), and one that has
  sent a node better than its next one, or whose next node is worse than that
  of a worker that has not run lately, pushes its outboxes and yields the
  processor to that worker, so that the expansions above the optimum stay
  bounded. With `idle_sleep` (`--idle sleep` of `AStarBench`), a worker with
  nothing to expand sleeps on an event count once its backoff stops
  spinning, until a batch is pushed to it or the search ends, instead of
  yielding the processor at each turn.
- The distributions of `AutoDistribution.h` are built from the structure of a
  `FeatureDomain`, as Jinnai and Fukunaga do for planning [[5]](#ref-5),
  [[141]](#ref-141), [[138]](#ref-138). A `FeatureModel` expands a sample of
  the instance by A*, up to a given number of expansions or to the goal (in
  which case it holds the states of f < f* that any distribution has to
  expand). It takes the groups of the features from a `FeatureGroupDomain` or
  infers them from the moves, and weighs each edge of the transition graph of a
  group (its DTG) both by the ground operators that realize it and by the moves
  of the sample that cross it. On this model, GAZHDA* cuts each DTG in two
  balanced halves. GRAZHDA* cuts it where the sparsity (the product of the
  sizes of the two sides over the weight of the edges cut) is largest, with the
  weights of [[5]](#ref-5) or, as a variant of ours, with those of the sample
  (the expanded states on each side and the moves across). This cut is searched
  by enumeration up to 20 nodes and by the passes of Fiduccia and Mattheyses
  [[142]](#ref-142) above, and it gives the two halves of the 15-puzzle and the
  two lines against three of the 24-puzzle reported in [[5]](#ref-5). FAZHDA*
  ignores the groups that the moves change most often. DAHDA* keeps the groups
  chosen by the greedy abstraction of Zhou and Hansen [[139]](#ref-139) until
  they hold a fraction of the features, and ignores the others, as the AHDA* of
  [[3]](#ref-3) does with a bound on the abstract states, and OZHDA* chooses
  the Zobrist table in such a way that the most frequent operators leave the
  owner unchanged. Since the key of Zobrist hashing is a linear map over GF(2)
  of the vector of the features, a move keeps its owner when its change vector
  is in the kernel of that map, and all these distributions are choices of a
  subspace of that kernel. KZHDA* chooses it directly. It inserts the change
  vectors of the most frequent operators of the sample into a basis by Gaussian
  elimination, as many as give the largest estimated efficiency, and draws the
  table uniformly among those that vanish on it. Over the tables that vanish on
  a subspace, the expected communication overhead among $p = 2^b$ workers is
  $(1 - 1/p)$ times the fraction of the moves whose change vector is outside
  it, and the expected variance of the loads is $p - 1$ times the probability
  that two states of the sample fall into one class of the subspace, which
  also bounds the expected load balance; CZHDA* (`coded_kernel()`, a variant
  of ours) grows the subspace by these two quantities, computed without
  drawing a table, and then chooses the first $b$ rows of the key, which give
  the owner, one at a time by the method of conditional expectations, so that
  a linearization of the estimated efficiency is at least as good as its mean
  over the draws. Finally, `auto_distribution()`
  estimates the communication overhead, the load balance and the efficiency of
  each of them (and of those given by the caller) on the sample, and returns
  the one of largest estimated efficiency, which also tunes on the instance the
  fractions of the last three methods. `SlidingTile::tile_abstraction()` gives
  the hand-made projections of the sliding-tile puzzle compared in
  [[5]](#ref-5) and [[141]](#ref-141), and the statistics of a parallel search
  give the communication overhead, the load balance and, from the expansions of
  A*, the search overhead of [[5]](#ref-5), which `AStarBench` prints next to
  their estimates.
- `HDAStarMPI` (`HDAStarMPI.h`) is the same search with one MPI process per
  worker, a nonblocking exchange of the batches and the termination detection
  of Mattern [[11]](#ref-11) (four counters reduced with `MPI_Iallreduce`). At
  the end, the path is rebuilt state by state, each one sent by the process
  that holds it.
- `TDS` (`TDS.h`) is the Transposition-table Driven Scheduling of Romein et al.
  [[131]](#ref-131), the parallel IDA* from which HDA* takes its asynchronous
  scheme. Here the transposition table is split among the workers by the
  distribution of HDA*. Each node goes to the owner of its entry, which pushes
  it on its stack only if its state was not already pushed in the iteration
  with a $g$ not larger, and hence no subtree is searched twice in an
  iteration. Each iteration ends when the mailbox detects that no worker has
  work, the next bound being the least $f$ pruned over all the workers. The
  table keeps each state generated, as the CLOSED list of A* (there is no
  replacement of the entries). IDA*, IDPSDD and TDS take the bounds of IDA*-CR
  of Sarkar et al. [[132]](#ref-132) as an option (`DeepeningOptions` in
  `Deepening.h`). Instead of the least $f$ pruned, the next bound is then the
  largest $f$ of the first buckets of a histogram of the $f$ pruned by an
  iteration that hold a given multiple of its expansions, or the bound plus
  twice its last step when fewer nodes were pruned. With this option, the
  iteration that finds the first goal above that least $f$ is completed as a
  depth-first branch-and-bound, and the path stays optimal. Without the
  completion, its cost exceeds the optimum by at most the jump of the bound.
- `HDLPAStar` (`HDLPAStar.h`) is the incremental search of `LPAStar` run by the
  workers of HDA*, each of which owns the states that a distribution assigns to
  it and repairs them. An overconsistent expansion sends to the owner of each
  successor the lookahead $g + c$ that it offers. An underconsistent one sends
  an invalidation, which makes the owner scan the predecessors again (reading
  their $g$ in the tables of the other workers) only where it names the parent.
  The owner of the virtual goal wakes the others when its key rises. An
  episode, between two barriers, runs the underconsistent expansions in a first
  phase, in which a state raised is not lowered again (when its new parent was
  raised too), and then a monotone second phase. Without that rule two workers
  may count to infinity on a cycle that the change has cut off, while with it
  each episode ends with an optimal path whatever the interleaving (see section
  6.9 of the
  [manual](https://dmeoli.github.io/PBeFS/manual/chapters/06-bounded-suboptimal.html#sec-6-9)).
  A first search, or a restart, is only the second phase. An episode either
  repairs or restarts, by the number of the changes and a budget past which a
  repair is stopped and restarted (a prediction learned from the past repairs
  may be added). A window on the least key of all the workers, as the buckets
  of $\Delta$-stepping [[145]](#ref-145), keeps them near the order of LPA*.
  `HDDStarLite`, in the same header, is D* Lite run in the same way. In an
  outbox, the relaxations of one state are merged into the least of them as
  long as no invalidation of that state lies between them, which keeps the
  proofs of the episodes; and in the builds without `NDEBUG` the invariants of
  those proofs, the path of the parents included, are checked at every
  barrier.
- The incremental searches (`LPAStar`, `DStarLite`, `HDLPAStar`,
  `HDDStarLite`, `GAAStar`) are also observers of an observable domain
  (`Modifications.h`). `DynamicGraph< Cost , Obs >` and `Grid< Moves , Obs >`
  tell each change, through the subject of the policy `Obs` of the
  modifications of ADS, as a typed event: the cost of an edge raised or
  lowered (two types, so that a domain whose costs change in one direction
  compiles only one repair), a state blocked or freed, a goal added or
  removed, and the robot moved, the last of which D* Lite turns into its
  $k_m$. Within a batch the events are coalesced into their net effect per
  edge, state and goal, as Ramalingam and Reps [[144]](#ref-144) do, and with
  the default policy `ADS::NoObservers` the domain has no subject and the
  events no code.
- `SafePBNF` (`SafePBNF.h`) is the livelock-free Parallel Best-NBlock-First
  search of Burns et al. [[3]](#ref-3), in which an abstraction partitions the
  state space into nblocks. A worker expands for a while the nodes of an nblock
  whose duplicate detection scope (its abstract successors) is not in use by
  another worker; hence, no lock is taken on the single node, and the lock of
  the nblock graph is taken only when a worker may switch nblock, the test
  being made first on published values. Each nblock keeps its OPEN list in a
  bucket queue whose keys are stored less an offset (`OffsetOpenList`), so
  that the memory does not grow with the number of nblocks times the largest
  $f$. With the option
  `safe` false it is plain PBNF, in which a worker leaves its nblock only for a
  better free one, and which may livelock on an infinite state space.
- `PSDD`, `BFPSDD`, `IDPSDD` and `DynamicBoundedPSDD` (`PSDD.h`) acquire the
  nblocks as SafePBNF does, but by layers. PSDD is the parallel structured
  duplicate detection of Zhou and Hansen [[128]](#ref-128), whose layers are
  those of a breadth-first search, with the nodes of $f$ above a bound pruned
  as in their breadth-first heuristic search [[129]](#ref-129), and BFPSDD is
  the best-first version of Burns et al. [[3]](#ref-3), whose layer holds the
  nblocks of least $f$. In both, the goal is tested at the generation, but the
  search ends only when no node below the incumbent is left. The path is
  therefore optimal among those within the bound whatever the costs of the
  edges, not only when they are all equal. IDPSDD raises the bound of PSDD as
  IDA* does, and DynamicBoundedPSDD takes it from the cost of a weighted A*. On
  `Grid`, the nblocks are rectangles (`GridNBlocks`), squares by default, and
  hence the coarse abstraction of [[3]](#ref-3), a map cut into a given number
  of columns and rows, is available as well.
- `PASE` (`PASE.h`) is the Parallel A* for Slow Expansions of Phillips et al.
  [[6]](#ref-6), which expands in parallel only the states that the pairwise
  heuristic proves not to be reachable through a cheaper path from a state
  still in OPEN. With a weight on the heuristic it is their wPA*SE, whose cost
  is within the inflation of the test of the optimum. PA*SE may pay off only
  when an expansion costs much more than the bookkeeping, and `SlowDomain.h`
  adds a given amount of artificial work per expansion to study this regime.
- `EPASE` (`EPASE.h`) is the Edge-based Parallel A* for Slow Evaluations of
  Mukherjee, Aine and Likhachev [[121]](#ref-121) (ePA*SE, and w-ePA*SE with a
  weight), which applies the test of PA*SE to the edges. A worker evaluates one
  edge at a time, the edges of a state are evaluated in parallel, and an edge
  whose state stops being the best is not evaluated at all. Thus, EPASE
  evaluates fewer edges than PA*SE and keeps busy more workers than the
  branching factor. As in the paper, one worker selects and hands out the
  edges, waking the others one at a time. With an option it is GePA*SE
  [[122]](#ref-122), which evaluates the cheap edges of a state together and
  the expensive ones apart. With another option it is the anytime A-ePA*SE (or
  A-GePA*SE) [[123]](#ref-123), which lowers the weight after each path as ARA*
  [[48]](#ref-48) does, evaluating each edge at most once over all the
  iterations. `SlowEdgeDomain` (in `SlowDomain.h`) makes the edges of any
  domain cheap or expensive to evaluate, and some of them missing. On the 2D
  navigation of [[122]](#ref-122), with as many workers as its code, EPASE
  evaluates as many edges as that code (within the variation between two runs)
  or fewer. PASE, which applies the successors of an expansion together where
  that code applies each one as soon as its edge is evaluated, evaluates up to
  about a quarter more. That code, however, returned paths longer than the
  optimum on up to 11 of 50 instances with no weight, which the test of the end
  of PASE and EPASE avoids (cf. the page of the parallel searches).
- `PWAStar` (`PWAStar.h`) is the Parallel Weighted A* that is the baseline of
  [[121]](#ref-121) and [[124]](#ref-124), i.e., weighted A* whose workers
  evaluate the edges of one expansion at a time. Its speedup is therefore
  bounded by the branching factor, while its expansions are those of the
  sequential search.
- `MPLP` (`MPLP.h`) is the Massively Parallelized Lazy Planning of Mukherjee,
  Aine and Likhachev [[124]](#ref-124). A worker repeats a weighted A* that
  uses the cost of the edges evaluated and a lower bound for the others, while
  the other workers evaluate the edges, first those of the paths found; a path
  whose edges are all evaluated is accepted when it costs no more than any path
  found, hence within the weight of the optimum. With one worker it is the lazy
  shortest path of Dellin and Srinivasa [[125]](#ref-125).
- `FarmAStar` (`FarmAStar.h`) is a centralized parallel A* written as a farm
  with feedback, i.e., the master-worker scheme of [[1]](#ref-1): a master
  holds OPEN and CLOSED, and the workers generate the successors of the nodes
  it sends them. With the option `synchronous` it is the K-best-first search of
  Felner, Kraus and Korf [[130]](#ref-130), whose master waits for all the
  tasks of a round and inserts their successors in the order in which it sent
  them. Its expansions are then the same at each run.
- `ParallelIDAStar` (`ParallelIDAStar.h`) is the parallel IDA* below a
  frontier. A* (or uniform-cost search, or a tree of fixed depth) runs until
  OPEN holds a given number of units, as in the AIDA* of Reinefeld and Schnecke
  [[55]](#ref-55) and the A*+IDA* of Bu and Korf [[56]](#ref-56). Then the
  iterations of IDA* run below the units on the workers, each unit with its own
  threshold, and a unit whose subtree has no node of f between its last bound
  and the current one sits the iteration out. This scheme is synchronous (a
  barrier per iteration, the first goal found being optimal) or asynchronous
  (the units taken by increasing threshold with no barrier, until all the
  thresholds reach the incumbent). Its units are scheduled by work stealing or
  from a shared cursor, longest first. Also, an idle worker may take half of
  the successors not yet tried at the bottom of the stack of a busy one, as in
  the splitting of Rao and Kumar [[58]](#ref-58). Furthermore, the first levels
  below a unit may be looked up in the table of the frontier, which prunes many
  of the duplicates that IDA* expands again. With one unit and one worker it
  expands exactly the nodes of `IDAStar`, and with the depth rule and each unit
  at each bound it is the parallel IDA* of the code of Siag et al.
  [[57]](#ref-57). `ParallelIDAStarMPI` (`ParallelIDAStarMPI.h`) runs the
  synchronous scheme with one MPI process per worker. Each process builds the
  same frontier, and at each iteration the units are given to the processes by
  the longest processing time first of Graham [[66]](#ref-66) on their last
  expansions.

The shared-memory searches are templates also over the executor of ADS that
runs the workers, i.e., its pool of C++ threads
([`ADS::ThreadPool`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1ThreadPool.html),
the default),
[`ADS::OpenMPExecutor`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1OpenMPExecutor.html)
or
[`ADS::FastFlowExecutor`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1FastFlowExecutor.html).
From ADS they also take their channels, the mailbox that detects the end of
HDA* and of the distributed B&B, and the farm with feedback (on FastFlow the
farm is a farm of FastFlow, and the channels a mesh of single-producer
single-consumer queues). A caller that runs many searches may give them an
executor by `set_executor()`, which saves the start of the threads at each
search (in the B&B, also to the racers of a race and to the searches of the
incremental B&B, refusing an executor with fewer threads than the workers);
A* and batch A* also keep their CLOSED, nodes and OPEN from one search
to the next by `search()`, which saves their allocation and the zeroing of
CLOSED when the searches are short. Their options are in `ParallelOptions`: the number of workers, the size
of a batch, the number of expansions between two flushes of a partially filled
batch and the seed of the distribution.

When an optimal path costs too much to find, a weight $w \geq 1$ in the options
(`SearchOptions::weight`) makes some searches order OPEN by $f' = g + w h$ in
place of $f$, as in the weighted A* of Pohl [[46]](#ref-46). These are A*,
IDA*, SPA*, MQA*, HDA* (on threads and on MPI), SafePBNF and the farm. Their
path then costs at most $w C^\ast$, $C^\ast$ being the optimal cost, and
`Solution::bound` holds the lower bound on $C^\ast$ that the search proves
(`Weight.h`). In OPEN, the ties of $f'$ are broken in favor of the larger $g$,
and with `OpenKind::heap_low_g` (`LowGOpenList`) in favor of the smaller one,
i.e., of the smaller $f$, which on grids usually expands fewer nodes and finds
cheaper paths. In the parallel searches the incumbent $z$ prunes a node when
$w f \geq z$, the rule of wPBNF [[3]](#ref-3). The search ends when no node of
$f' < z$ is left, which keeps the bound whatever the order in which the workers
expand. With `drop_duplicates`, a closed node reached through a cheaper path is
reopened only when the saving exceeds $(w - 1)(h(u) - h(v))$, $u$ being the new
parent. With a consistent heuristic this keeps the bound in any order of
expansion while reopening fewer nodes than the weak duplicate dropping of
[[3]](#ref-3); with an inconsistent one the bound may fail (Example 6.5 of the
manual).

With `anytime`, the parallel searches go on after the first path, the incumbent
pruning by $f$ only, until they prove it optimal, as the anytime weighted HDA*
and PBNF of [[3]](#ref-3) do, and `Solution::improvements` records each path
found with its time. With a schedule of weights, `SafePBNF` is the Anytime
Restarting PBNF of [[3]](#ref-3), which lowers the weight at the end of each
iteration and orders OPEN again, as ARA* does. The sequential anytime searches
are in `AnytimeAStar.h`. Anytime Weighted A* (AWA*) of Hansen and Zhou
[[47]](#ref-47) reports with each path the least $f$ of OPEN as a lower bound.
Anytime Repairing A* (ARA*) of Likhachev, Gordon and Thrun [[48]](#ref-48) runs
weighted A* with a decreasing schedule of weights. It expands a node at most
once per iteration and keeps the nodes improved after their expansion in the
list INCONS for the next one.

All the other bounded-suboptimal searches are sequential. Thus, the optimistic
search of Thayer and Ruml [[49]](#ref-49) (`OptimisticSearch.h`) searches with
the weight $2 w - 1$ and then expands by $f$ only as much as is needed to prove
the path within $w$. Similarly, the Improved Optimistic Search of Chen et al.
[[50]](#ref-50) (`ImprovedOptimisticSearch.h`) proves or improves the first
path with an A* restarted from the root that reopens each node at most once. In
turn, the focal search $A^\ast_\epsilon$ of Pearl and Kim [[51]](#ref-51)
(`FocalSearch.h`) expands, among the nodes of $f \leq w f_{\min}$, the closest
to a goal by the distance $d$ of a `DistanceDomain` (or by $h$, or by
$g + (2w - 1) h$). Explicit Estimation Search of Thayer and Ruml
[[52]](#ref-52), in the same header, orders its focal list by an estimate of
$d$ corrected online and chooses among three lists the node to expand. Last,
the Dynamic Potential Search of Gilon, Felner and Stern [[53]](#ref-53)
(`PotentialSearch.h`) expands the node of largest $(w f_{\min} - g) / h$.

Last, `LPAStar` (`LPAStar.h`) is the Lifelong Planning A* of Koenig, Likhachev
and Furcy [[54]](#ref-54). The caller changes the costs of some edges in the
domain and reports each change with its old and new cost (`edge_changed()`, or
`take_events()` of an `EventLog`; `update( v )` when the old cost is not
known). Then `solve()` repairs the previous search instead of starting anew. A
decrease costs $O(1)$, an increase a scan of the predecessors only where the
edge was the one of the parent, and the test of the end $O(1)$ whatever the
number of goals (`Grid::cell_changed()` patches the moves around a cell whose
cost changed and records their changes). `DStarLite`, in the same header, is
the D* Lite of Koenig and Likhachev [[143]](#ref-143), i.e., LPA* on the
reversed domain from the goal to a robot that moves, whose keys grow by the
estimate of each move. `GAAStar` (`GAAStar.h`) is the Generalized Adaptive A*
of Sun, Koenig and Yeoh [[235]](#ref-235): each episode is a search of A* with
the heuristic learned by the searches before, i.e.,
$h(s) \leftarrow \max\{h(s), C - g(s)\}$ on the states expanded by a search
of cost $C$, kept consistent after a decrease of the costs by a version of
Dijkstra's algorithm on the predecessors.

The front-to-end bidirectional searches run a forward search from the initial
state and a backward one from the goal over one table of the nodes, each node
with its g in both directions. A state reached by one direction with a finite g
in the other thus lowers the incumbent by the same lookup that detects the
duplicates (the immediate solution detection of [[94]](#ref-94)). These
searches stop when the incumbent is not larger than a lower bound on the
optimal cost drawn from their open lists. The bounds, with their proofs, and
the guarantees of each search are on the page "Bidirectional search" of the
documentation. `BiBestFirst.h` expands one node at a time, the one of least
priority. It gives the bidirectional Dijkstra's algorithm, MM of Holte et al.
[[61]](#ref-61), [[81]](#ref-81), which never expands a node beyond half of the
optimal cost, MMe [[82]](#ref-82), the fractional MM of Shaham et al.
[[83]](#ref-83), which meets at a given fraction of it, BAE*
[[88]](#ref-88), [[89]](#ref-89), which adds to f the error of the heuristic of
the other direction and needs consistent heuristics, and BS* of Kwa
[[90]](#ref-90), the bidirectional A* that expands in the direction of fewer
open nodes and stops when the incumbent is not larger than the least f of
either direction. `NBS.h` is the
Near-Optimal Bidirectional Search of Chen et al. [[85]](#ref-85), which expands
both ends of a pair of least lower bound, and hence at most twice the minimum
vertex cover of the must-expand graph of Eckerle et al. [[84]](#ref-84).
`DVCBS.h` is the search of Shperberg et al. [[86]](#ref-86), which expands one
cluster of nodes of equal g of a minimum vertex cover of the dynamic
must-expand graph, computed in time linear in the clusters. Last, `GBFHS.h` is
the Generalized Breadth-First Heuristic Search of Barley et al.
[[87]](#ref-87), which raises a bound on the cost by one unit at a time and
splits it into two limits on the depths. Without heuristics, it is the
bidirectional breadth-first search (`bibfs()`).

With consistent heuristics a search does not open a node that the other
direction has closed, as in BS* [[90]](#ref-90), since each path through it is
known already. `BidirectionalOptions` holds this assumption, the least cost of
an edge, the choice of the direction (by priority, in turn, or by the size of
the open lists [[91]](#ref-91)), the fraction of fMM and of the split of GBFHS,
the eager variant of NBS and DVCBS, and the request of the largest of all the
valid bounds. `ReverseDomain` swaps the initial and the goal state of a
`BidirectionalDomain`, and A* on it is the reverse A*, while `BlindDomain`
drops both heuristics.

`ParallelBidirectional.h` runs the two directions at once on two workers of an
executor, sharing the table and the incumbent. Each worker writes only the
fields of its direction and publishes the least keys of its open list, from
which either worker computes the bound of the algorithm, and it stops both when
the incumbent reaches that bound. With f as the priority and the two rejections
of the NBA* of Pijls and Post [[92]](#ref-92) this is PNBA* of Rios and
Chaimowicz [[93]](#ref-93). With the priorities of the bidirectional Dijkstra's
algorithm, of MM and of BAE* it is the parallel version of each.

The external searches go beyond the memory. `PEMSearch.h` is the framework
PEM-BiHS of Siag et al. [[57]](#ref-57), whose open and closed lists are files
of buckets of equal g and heuristics, split by the hash of the state. In it,
the partitions of a bucket are loaded, checked for duplicates against the
closed buckets of the same heuristics and expanded by the workers of an
executor. The meetings of the two directions are found when a copy is expanded,
the delayed solution detection of Sturtevant and Chen [[94]](#ref-94). It gives
PEM-A*, the reverse PEM-rA* (on a `ReverseDomain`), PEMM and PEM-BAE*, with a
cap on the bytes on the disk. `IDDAStar.h` is A* with immediate duplicate
detection in external memory, A*-IDD of Lin and Fukunaga [[95]](#ref-95). Its
closed list is a file of records read at random, found through a table in
memory of positions packed in as few bits as they need, and written by blocks
of one partition of the states; a probe therefore reads the disk only for the
blocks of the partition of the state. It suits a solid state drive, where
DDDAStar suits sequential access.

## Greedy, width-based and other searches

When a path of least cost is not required, the greedy best-first search (GBFS)
of Doran and Michie [[96]](#ref-96), which selects the node of least h, usually
reaches a goal after a small fraction of the expansions of A*. In
`GreedySearch.h`, `GreedySearch` performs it, as well as the search ordered by
$g + w h$ for a finite weight w (the weight of `SearchOptions`, which
`GreedyOptions` makes infinite by default), whose path costs at most $w C^\ast$
when h is admissible and the closed nodes are reopened [[46]](#ref-46). As
options, it has the OPEN lists of the satisficing planners, which compose. In
the lazy evaluation of Richter and Helmert [[97]](#ref-97), a successor enters
OPEN with the heuristic of its parent and is evaluated only when selected (on a
`DeferredDomain` its heuristic is then never computed before). Several queues
may alternate in round robin, one per heuristic of a `MultiHeuristicDomain`; a
queue may break the ties of one heuristic by another, and Pareto queues order
the vectors of the heuristics [[98]](#ref-98). Also, the queues of the
preferred successors of a `PreferredDomain` are boosted whenever a heuristic
reaches a new least value [[97]](#ref-97). Further options are the type-based
exploration of Xie et al. [[99]](#ref-99), the epsilon-greedy selection of
Valenzano et al. [[100]](#ref-100), and the breaking of the remaining ties by
the order of insertion, by g or at random.

`EnforcedHillClimbing` is the local search of FF [[101]](#ref-101), a
breadth-first search from the current state for a better one, with only the
preferred successors or with them first, and a fallback on GBFS.
`IteratedSearch` runs a sequence of such searches, each bounded by the cost of
the best path found before it, all of them sharing the evaluations
(`HeuristicCache`). With `lama_phases()` it is the schedule of LAMA
[[102]](#ref-102), and in general the restarting search of Richter, Thayer and
Ruml [[103]](#ref-103). `PortfolioSearch` (`PortfolioSearch.h`) runs a list of
greedy, iterated and optimal searches of views of the same graph, each given
the cost of the best path found before it and the smaller of its own seconds
and of the time left, so that, e.g., GBFS followed by A*
in the proving mode returns a path proven optimal without the last layer of
$f = C^*$. The width-based searches of Lipovetzky and Geffner
(`WidthSearch.h`) need the features of a state: `iw()` is IW(k), the
breadth-first search that prunes the states that make no tuple of at most k
features true for the first time, and `siw()` achieves the goal features of a
`GoalFeatureDomain` one at a time with IW [[104]](#ref-104). Last, `bfws()` is
the best-first width search ordered by novelty, then by the goal features still
to achieve (or by h), then by g. Its novelty is computed for each value of
these and of the relevant features of a relaxed plan of a
`RelevantFeatureDomain` [[105]](#ref-105).

Among the parallel searches, the greedy ones (`ParallelGreedy.h`) share one
OPEN and one CLOSED list. They differ in the condition under which a worker may
take the best node of OPEN, which decides how far they stray from the
sequential GBFS. KPGBFS takes it always [[106]](#ref-106), and may expand
arbitrarily more states than GBFS [[108]](#ref-108). PUHF [[108]](#ref-108) and
PUHF2, PUHF3 and PUHF4 [[109]](#ref-109) take only the nodes that some breaking
of the ties lets GBFS expand, i.e., those of the bench transition system of
Heusner, Keller and Helmert [[112]](#ref-112). SPUHF keeps the idle workers on
a speculative search apart. OBAT [[110]](#ref-110) explores one bench at a
time, by deferring the nodes that may leave the bench. It expands at most
$N + k |p|$ states with k workers, N being the states that GBFS expands with
some breaking of the ties and p its path. Each of them may also separate the
generation of the successors from their evaluation, which any idle worker does
[[111]](#ref-111), and may run in synchronous rounds in one thread, which makes
its counts replicable. On random graphs and on the 8-puzzle, whose bench
transition system they compute, the tests check that the constrained searches
expand only its states and that OBAT keeps the order and the bound above.
`HDGBFS` is GBFS on the hash distribution of HDA* [[107]](#ref-107).

Last, the library has the searches that the parallel ones build on or are
compared with. Partial Expansion A* [[42]](#ref-42), [[113]](#ref-113) puts in
OPEN only the successors whose f does not exceed the stored value of their
parent. This parent goes back to OPEN with the least f of the others, but those
already stored with a g not larger (which could only be generated again as
duplicates). Enhanced Partial Expansion A* [[114]](#ref-114) generates only
those successors, on the operator selection function of a
`PartialExpansionDomain` (`PartialExpansion.h`, satisfied by `SlidingTile` and
by `Grid` with 4 and 8 moves and weighted cells). On the 15-puzzle it stores
and generates about half of the nodes of A*. `FringeSearch` [[115]](#ref-115)
keeps the frontier of IDA* between its iterations, `RBFS` is the linear-space
best-first search of Korf [[116]](#ref-116), and `BeamSearch` keeps the best B
nodes of each layer of a breadth-first search [[117]](#ref-117).
`RealTimeSearch` is LRTA* [[118]](#ref-118) and, with a lookahead of more than
one expansion, LSS-LRTA* [[119]](#ref-119), which interleave a bounded search
with the moves of an agent and learn the heuristic. `HPAStar` (`HPAStar.h`) is
the hierarchical pathfinding of Botea, Müller and Schaeffer [[120]](#ref-120)
on the grids, which searches a graph of the entrances between clusters of cells
and refines its path within the clusters.

These searches have been checked against those of HOG2 [[165]](#ref-165) on
counts that do not depend on the machine (the cost of the path, the expansions,
the generated nodes and the trials of LSS-LRTA* up to convergence), on
instances of Korf and on random grids of 4 and 8 moves. Here A* and LSS-LRTA*
agree with HOG2 up to the breaking of the ties. PEA* selects no more nodes on
the grids, and as many on the 15-puzzle but on one instance, where it selects
more. Our EPEA* runs also on the grids of 8 moves, where the one of HOG2 stops
on an assertion. Fringe Search, RBFS and HPA* could not be compared, since
those of HOG2 do not build in its current tree.

## Multi-objective search

A `MultiObjectiveDomain` (`MultiObjective.h`) is a domain whose edges cost a
vector of $K \geq 2$ components, with a heuristic vector consistent in each
component. Its searches return a `ParetoSolution`, i.e., one path for each
vector of the Pareto front of the paths from the start to a goal, in
lexicographic order. `MOAStar` (`MOAStar.h`) is the framework of Ren et al.
[[182]](#ref-182), in which the labels (the paths) are extracted by the
lexicographic order of f and checked, with the first component dropped, against
the frontier of the paths expanded at their state and against the solutions
[[185]](#ref-185). With the minimum of the second components it is BOA* of
Hernández et al. [[181]](#ref-181), whose checks take constant time. With a
balanced tree (the AVL tree of ADS) it is EMOA* [[182]](#ref-182), whose check
for three objectives takes logarithmic time, and with an array it is LTMOA*
[[183]](#ref-183). Furthermore, the option `lazy` drops the checks at the
generation, which gives LazyLTMOA*, and the option `order` permutes the
objectives of the lexicographic order. For integer costs, OPEN is a heap or
`MOBucketQueue`, a bucket for each value of $f_1$ as in [[184]](#ref-184).
`NAMOAStarDR` is NAMOA* [[180]](#ref-180) with the dimensionality reduction of
Pulido, Mandow and Pérez de la Cruz [[185]](#ref-185), which also checks each
new label against the labels of its state in OPEN and removes those it
dominates.

Two parallel searches are in `ParallelMOAStar.h`. `MOAStarPar` is the parallel
MOA* of Ahmadi et al. [[184]](#ref-184), whose workers search on different
orders of the objectives. They share upper bounds that compare fewer and fewer
components, down to one, as the solutions of the other workers advance. It
takes any of the three frontiers (LTMOA*-par with the array, BOA* on the two
orders for two objectives) and up to $K!$ workers, the cyclic orders first.
`HDMOAStar` is our hash-distributed search, in which each worker owns the
states of a hash, as in HDA*, and keeps the frontiers of its states with the
full vectors, in a Fenwick tree of truncated frontiers over layers of $f_1$
[[189]](#ref-189) (the indexed pruning of [[187]](#ref-187)); each solution is
sent to the others. Since the workers do not extract the labels in one global
order, it is a label-correcting search, which ends with the Pareto front when
no worker has work and no message travels. The proofs of all these searches are
on the page "Multi-objective search" of the documentation.

The domains are `MultiObjectiveGraph` (`MultiObjectiveGraph.h`) and
`MultiObjectiveGrid` (`MultiObjectiveGrid.h`). Here `MultiObjectiveGraph` is a
graph given by its arcs, whose heuristic is the ideal point, i.e., the distance
to the target by each objective taken apart. It is built by
`read_dimacs_objectives` from the road graphs of DIMACS [[64]](#ref-64), the
distances and the times (`tools/bench/fetch_dimacs.sh <dir> NY --times`
downloads both). From the graph are computed the further objectives of the
papers: the number of arcs [[188]](#ref-188), the degree of the arcs
[[182]](#ref-182) [[184]](#ref-184) and a random integer in [1, 100]
[[183]](#ref-183). `MultiObjectiveGrid` holds the grids of [[182]](#ref-182),
whose moves cost random integers. Both are run by `tools/MOABench`, e.g.,
`MOABench --graph USA-road-d.NY.gr,USA-road-t.NY.gr --extra degree --queries
pairs.txt --algo par --threads 3 --header`, and prints the size of the front
and the counters of each run.

## Symbolic search

The symbolic searches (`symbolic.h`, which needs the library `PBeFS::Symbolic`
and hence Sylvan [[194]](#ref-194)) store sets of states instead of single
states, each set a Binary Decision Diagram (BDD) [[163]](#ref-163) of its
characteristic function. They expand a set at once by a relational product with
the transition relation, as in symbolic model checking [[190]](#ref-190). A
`SymbolicDomain` (`SymbolicDomain.h`) gives the variables of a state, each with
a finite range, the initial values, the goal as partial assignments, and the
operators. Each operator has a cost, a precondition and effects (possibly
conditional) that set a variable to a constant (as in SAS+ [[133]](#ref-133))
or to the value of another variable (which describes the moves of the
permutation puzzles in a few effects). Optionally, the domain gives a heuristic
as a sum of terms on few variables, toward the goal and toward the start.

`SymbolicModel` (`SymbolicModel.h`) compiles the domain into the relations of
the operators, merged by cost into partitions up to a number of nodes as in the
symbolic planners [[193]](#ref-193), and into the sets of the states of each
value of the heuristic. Its method `strengthen()` raises the heuristic to the
largest of itself and of the symbolic pattern databases of given patterns of
variables [[196]](#ref-196). These databases may be seeded by a perimeter
around the targets, as the perimeter abstractions of Felner and Ofek
[[199]](#ref-199) and of SymBA* [[198]](#ref-198). They may also be added when
no operator writes two patterns, or chosen during a bidirectional blind search
from the perimeter of each direction, as SymBA* does; `consistent()` checks
each of them. As for the order of the variables, it is that of the domain, a
given one, or one found by a local search on the spans of the operators
(`SymbolicLayout`).

`SymbolicSearch` (`SymbolicSearch.h`) is BDDA* [[191]](#ref-191),
[[192]](#ref-192) with buckets of g and h, or, with `list`, the List BDDA* of
[[193]](#ref-193), which splits a set by h only when it is expanded. With h = 0
it is Dijkstra's algorithm on sets [[196]](#ref-196), and with unit costs
(`symbolic_bfs()`) the breadth-first search. It runs forward by images,
backward by preimages, or bidirectionally. In the last case it stops on the
bound of the explicit bidirectional searches. At each step it chooses the
direction whose next image is estimated cheaper, as the symbolic planners do
[[193]](#ref-193) (by counts of nodes here, not by times). Also, `top_k()`
gives the k cheapest plans, states repeated, forward or bidirectionally as in
symk [[195]](#ref-195). Moreover, `symbolic_reachable()` gives by layers all
the states reachable from the start or from the goals; in all cases, the path
of a solution is rebuilt from the sets expanded. Furthermore, the images of the
partitions of a set are computed one after the other, as tasks of the
work-stealing scheduler [Lace](https://github.com/trolando/lace) of Sylvan,
which balances them, or on the workers of an executor of ADS. Each relational
product is parallel inside Sylvan. Since the diagrams are canonical, the costs,
the paths and the counters (sets expanded, products, nodes) do not depend on
the workers.

Its domains are the sliding-tile puzzle and the pancakes (`SymbolicPuzzles.h`,
with the Manhattan distance and the gap heuristic) and any SAS+ task, with
axioms too (`SymbolicSAS.h`). AStarBench runs them with `--algo sym-bfs`,
`sym-dijkstra` or `sym-bdda` on the tiles and the pancakes (with
`--symstats 1`, the counters of the search go to stderr). The encodings, the
proofs of BDDA* and of the bidirectional stopping rule, the choice of Sylvan
over CUDD [[197]](#ref-197) and the limits of the implementation are in the
page "Symbolic search" of the theory (`docs/theory/symbolic-search.md`).

## Branch-and-bound

With the same machinery, PBeFS runs a best-first search with an incumbent,
i.e., a Branch-and-Bound (B&B), on a problem satisfying the concept
`BranchAndBound` of `BranchAndBound.h`. Such a problem gives a copyable
`node_type`, a `sense` (minimization or maximization), the root node, and two
methods: `evaluate( n )` returns the bound of the node n, whether it is
infeasible and possibly a feasible value, while `branch( n , sink )` gives the
children of n, each with a bound that is cheap to compute. Alternatively,
`make_worker( i )` gives each worker a separate evaluator (e.g., with a copy of
a model and of a solver). Such an evaluator may also take the incumbent value
by `cutoff( z )` before each evaluation (e.g., to stop a relaxation that cannot
improve it). Note that a B&B tree has no duplicates; hence, there is no closed
list. A node is evaluated only when it is extracted, which pays off when the
bound is "expensive" (say, a Linear Program). It is pruned when it is
generated, when it is extracted and after its evaluation. Nodes can be
extracted best-first, depth-first, breadth-first, by an estimate of the
problem, or by plunging (a dive into the best child, then best-first). A search
ends when no open node can improve the incumbent beyond an absolute or relative
tolerance, usually well before the queue is empty. It reports the bound and the
gap also when a node or time limit stops it. An evaluation may also fail
without an exception (the flag `error` of its outcome, with a code), and then
every search stops and returns the incumbent with the status `aborted` and the
first failure, the node and the code. On request, the `Solution` also
holds the leaves of the tree explored. A search can start from any set of nodes
instead of the root, which allows one to reoptimize after a change of the data
that leaves the branching valid, or to resume a search stopped by a limit.
`IncrementalBranchAndBound` makes this reoptimization incremental, in the
manner of LPA* [[54]](#ref-54): it keeps the leaves of its searches with their
bounds, kinds and feasible values, the caller tells each change of its data as
a typed modification of `BBModifications.h` (a region restricted or enlarged,
an objective changed with an optional correction of the bounds, bounds
forgotten, the incumbent invalidated or revalued, the nodes updated), each
carrying a test of the nodes it may concern, and before the next search each
leaf is repaired by the rule of each event that concerns it, so that only the
subtrees whose bound is no longer known to be prunable are searched again, by
any of the schemes below, with the repair split among the workers. The value
and the bound are those of a search from the root of the changed problem
(theorem 13.27 of the manual), which the tests check on sequences of random
changes of the knapsack, the clique and the flowshop, and
`BranchAndBoundBench --changes` counts the nodes evaluated against a search
from the root and against the reoptimization of the whole tree by hand.

The search is sequential (`branch_and_bound( p , options )`), or parallel in
one of the following schemes, the first three on the three runtimes:

- a queue shared by the workers, as in SPA* (`SharedBranchAndBound`);
- a queue per worker, with the children sent to their owners as in HDA*
  (`DistributedBranchAndBound`);
- master-worker on a farm with feedback (`FarmBranchAndBound`);
- one MPI process per worker (`MPIBranchAndBoundSearch`, whose nodes travel as
  bytes);
- synchronous rounds (`DeterministicBranchAndBound`), whose outcome depends
  neither on the timing of the workers nor on their number, as in the
  deterministic mode of FiberSCIP [[18]](#ref-18), and hence the experiments of
  a paper can be repeated exactly (with `share_deterministic` they also call
  `share( n )` on the nodes that change worker, and are then repeated exactly
  for a given number of workers);
- the SelfSplit of Fischetti, Monaci and Salvagnin [[19]](#ref-19)
  (`SelfSplitBranchAndBound`), whose workers search apart, without exchanging
  anything, the subtrees of a first sampling of the tree. The sampling ends
  with a dive to a leaf, so that the workers start from an incumbent. Then the
  outcome depends only on the number of the workers. If they share their
  incumbent, they prune more at the price of that determinism;
- work stealing [[20]](#ref-20) (`StealingBranchAndBound`), whose workers keep
  the children they generate and take about half of the queue of another worker
  [[36]](#ref-36) only when theirs is empty. Each worker thus stays in its part
  of the tree, which pays when moving the evaluator of a worker to a distant
  node is costly; with `steal_group` a thief tries first the workers of its
  group, e.g., of its socket;
- the MultiQueue of ADS (`MultiQueueBranchAndBound`), the queue of MQA*, whose
  workers share the open nodes with no lock common to all of them, at the price
  of a relaxed order of extraction, with the `stickiness` and the
  `pending_batch` of MQA*.

The shared queue is the baseline of these schemes, the order closest to the
sequential one, and not a scheme to scale: with nodes evaluated in
microseconds its lock makes the workers wait for one another.

The searches that need no external library can also be chosen by a value, or by
its name read from a file of parameters (`parallel_branch_and_bound( p ,
bb_scheme( "selfsplit" ) , options )`). Hence, a program built on the library
gets each new scheme with no change. In the taxonomy of Gendron and Crainic
[[16]](#ref-16), all of them build one tree in parallel (their type 2),
asynchronously but for the rounds. They have a single pool of open nodes (the
shared queue, the MultiQueue, the farm and the rounds) or a pool per worker
(the distributed queues, the work stealing, the SelfSplit and MPI). In their
terms, the parallelism inside a node (their type 1) is left to the evaluation
of the problem. The search of several trees at once (their type 3) is provided
only at the start, by the racing ramp-up below. SafePBNF and PA*SE have no
counterpart, since they exist to handle duplicates and re-expansions, which a
tree does not have; for the same reason, the owner of a node only balances the
load.

A problem may also give the children of a node one at a time, by a cursor, and
then a depth-first search builds only those it visits (with `prune_level`, the
children coming by their estimates, a child pruned ends its siblings), as does
the sequential search with `lazy_children`, which keeps in its queue only the
next child of each node branched and evaluates the same nodes. A problem may
also give the child k of a node without its evaluation, and then a
node can be rebuilt from the path of its choices. On these rest the depth-first
searches of the skeletons of Archibald et al. [[67]](#ref-67) [[68]](#ref-68)
(`SkeletonBranchAndBound`). Their workers share the work in one of four ways:
by spawning as tasks the children of the nodes above a depth, by spawning the
children left on their stack after a budget of backtracks, by letting an idle
worker steal from the stack of a busy one, or by taking the nodes of a depth in
a fixed order of discrepancy, which makes the runtimes repeatable. With
`adaptive_granularity` the budget and the spawn depth follow the measured time
of an evaluation, so that a task takes about `adaptive_task_ms`. A task is a
node or, with `indexed`, the path that leads to it, a few bytes whatever the
node. Each search may seek an optimal value, decide whether a value within a
target exists (stopping at the first one), or enumerate the tree, counting its
feasible nodes; all the schemes run in the three modes.

When moving the evaluator of a worker from a node to another costs (e.g., an
evaluator that keeps the changes along the path from the root), the searches
count the move cost between the nodes that each worker evaluates one after the
other, i.e., the length of the path between them in the tree or the sum of the
costs of its edges if the problem gives `move_cost( n )`, computed in a
number of steps logarithmic in the depth by the jumps of the skew-binary
random-access lists of Myers [[205]](#ref-205), and with the selection by
locality a worker extracts, among the open nodes whose bound is within a
window of the least one, the closest to its last node, the selection being
still best-first when the window is 0 and, by default, not applied to a queue
under a lock, where looking at the candidates would make the other workers
wait. In the affinity scheme
(`AffinityBranchAndBound`) each worker keeps the children within the window
in a small queue of its own, dives only into a child within it, and hands the
others to a pool shared by all, from which it takes a node when the pool holds
a better one; it keeps the locality
of the work stealing and the order of the shared queue. The pool is a
MultiQueue of ADS, with no lock common to all the workers, or with
`locked_pool` (and with a feed or `on_bound`) a queue under one lock. An
evaluator that evaluates the children as soon as it generates them gives their
feasible values with them, which the incumbent takes at once rather than at
their
extraction; a caller still working on the root may hand its children to a
search that is already running through a feed (`BBFeed`), and give the bound
of the root, which it keeps tightening, as a bound shared by every node.

Before any of the schemes, several settings may race on the root, sharing their
incumbents. The search goes on from the tree of the one with the best bound, as
in the racing ramp-up of the Ubiquity Generator [[69]](#ref-69). Any of them
may run in segments that write a checkpoint of their open nodes, from which a
run stopped at any time is resumed with any scheme and any number of workers
(`checkpointed_branch_and_bound()`). Over MPI, besides the distributed search,
the processes may be organized as a master, hubs and workers, as in ALPS
[[70]](#ref-70) (`MPIHubBranchAndBoundSearch`): each worker searches its
subtrees and receives work only when its hub pairs it with a donor, by the
quantity and by the quality (the mean bound of its best nodes) of the work of
the cluster. For the trees whose nodes of a depth have the same number of
children, as those of the permutation problems, the work may be an interval of
leaves in a mixed radix, an idle worker taking the second half of the interval
of another one, as in the Integer-Vector-Matrix of Mezmaz et al. and Gmys et
al. [[71]](#ref-71) [[72]](#ref-72) (`IntervalBranchAndBound`). Each node is
evaluated by one worker only, and with the optimum given the nodes evaluated do
not depend on the steals.

The examples of the layer, besides the knapsack, are the following: the trees
of the Unbalanced Tree Search of Olivier et al. [[73]](#ref-73) (`UTS.h`, with
the trees T1 to T3 of the benchmark); the maximum clique by the bound of a
greedy coloring on bitsets, as in the algorithms of Tomita and Kameda and of
San Segundo et al. [[74]](#ref-74) [[75]](#ref-75), with the three initial
numberings of the vertices of the study of Prosser [[206]](#ref-206) and the
numbering by independent sets of CliSAT [[215]](#ref-215), the Re-NUMBER of the
coloring of MCS [[207]](#ref-207), the bounds of a pruned set by the
infra-chromatic triplets [[211]](#ref-211) [[212]](#ref-212) and by the partial
maximum satisfiability reasoning of IncMaxCLQ, MoMC and CliSAT
[[213]](#ref-213) [[214]](#ref-214) [[215]](#ref-215), an initial clique by a
local search, and a reader of the graphs of the DIMACS challenges
(`MaxClique.h`); the maximum common induced subgraph by the label classes of
McSplit [[76]](#ref-76) (`MaxCommonSubgraph.h`); the subgraph isomorphism by
forward checking (`SubgraphIsomorphism.h`); the quadratic assignment by the
bound of Gilmore and Lawler [[77]](#ref-77), with a reader of QAPLIB
[[78]](#ref-78) (`QAP.h`); and the permutation flowshop by the one-machine and
two-machine bounds of Lageweg, Lenstra and Rinnooy Kan [[79]](#ref-79), with
the branching of the head, of the tail, alternated or chosen at each node by
the rules of Gmys et al. [[208]](#ref-208), and the instances of Taillard
[[80]](#ref-80) generated from their seeds with their proven optima
(`Flowshop.h`). The design is discussed in
[docs/branch-and-bound.md](docs/branch-and-bound.md). Tests check the variants
on the 0-1 knapsack against the dynamic program, and the domains against
references outside the library (e.g., the size of the trees of UTS by a plain
recursion, the cliques by the algorithm of Bron and Kerbosch and the common
subgraphs by the cliques of the modular product of the graphs).

## Observing a search

A*, IDA*, SPA*, HDA*, SafePBNF, PA*SE, the farm and the sequential, shared and
distributed B&B take an observer as their last template parameter
(`SearchObserver.h`), given to the search by `set_observer()` as the executor
is by `set_executor()`, and call its hooks at the events of the search, each
with the index of the worker: the expansion of a state with its g, h and key,
its generation from its parent, a duplicate, a push in OPEN or a pop from it
with the size of that OPEN, the nodes handed to another worker, the threshold
of an iteration of IDA*, a new incumbent, and for the B&B the evaluation, the
branching and the pruning of a node. The default `NullObserver` has empty
inline hooks, which compile to nothing, so that a search without an observer
costs what it did before them. `TraceRecorder` (`TraceRecorder.h`) is an
observer that records the events in a buffer per worker, so that it takes no
lock, with a cap on the events, a mask of their kinds and a sampling period,
and writes them as JSON lines, the time of an event being its index among those
of its worker and the states being written by an id (e.g., their hash), so that
a trace does not depend on the type of the states and the trace of a sequential
search is the same at every run; `tools/TraceSearch` records it for a search
chosen on the 8-puzzle (h1 or h2), the 15-puzzle (Manhattan or the tables
5-5-5), a random grid, the n queens, Rubik's cube (with the tables of Korf) or
the knapsack, writing as themselves the states that are a word (the boards of
the puzzles, the cells of the grid) and closing the trace with a line that
gives the result, the path, the counters and the instance, e.g.,
`TraceSearch --domain 15puzzle --algo hda --threads 4 --cap 100000 --out
hda.jsonl`.

## The data structures

All the data structures of the searches are those of ADS. OPEN is either a
4-ary heap
([`ADS::DaryHeap`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1DaryHeap.html)),
for any cost type, or a two-level bucket queue
([`ADS::BucketQueue`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1BucketQueue.html),
on f first, then on g) for integer costs, whose cells hold the index of the
node in the arena, 8 bytes, instead of the pointer, 16 (`IndexBucketOpenList`).
The latter is reported in [[4]](#ref-4) to be somewhat faster than a heap on
the sliding-tile puzzles.
Neither supports decrease-key, and an entry made stale by a cheaper path is
skipped when it surfaces. CLOSED (`NodeTable.h`) is an open-addressing hash
table
([`ADS::PointerTable`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1PointerTable.html))
that stores (part of) the hash of a state next to its node, which spares most
probes the comparison of the states, and spreads the slots by Fibonacci
hashing. By default a slot takes 8 bytes, the high 32 bits of the hash and the
index of the node in the arena (`IndexNodeTable`), and the slots come from
blocks of zeros
([`ADS::ZeroPageAllocator`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1ZeroPageAllocator.html))
that the table never writes when it grows, so that only the pages it touches
are faulted in; the slots of 16 bytes, the whole hash and the pointer, remain
as `ClosedSlots::wide`. Nodes are allocated from an arena
([`ADS::Arena`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1Arena.html))
on transparent huge pages, where available. On a domain whose operators can be
undone (`ReversibleDomain`, i.e., the sliding-tile puzzles, the grids and the
pancakes), a node keeps the code of the operator that generated it instead of
the pointer to its parent (`CompactNode`), and the path is rebuilt from the
goal backward, each parent being the predecessor of a state by its operator,
found again in CLOSED; the messages of HDA* then carry the operator instead of
the pointer. A domain may also declare the type in which the nodes store g and
h (`stored_cost_type`, 2 bytes on the sliding-tile puzzles, the pancakes,
TopSpin, the Towers of Hanoi and the Rubik's cube), the arithmetic and OPEN
staying in its cost type, and a finite cost that does not fit throws (an
infinite h, a dead end, is never stored); the key of a
state for the distribution of HDA* is computed again at each expansion
instead of being kept in the node (`NodeKey`). On the 15-puzzle a node thus
takes 16 bytes instead of 32 with the pointer, and a message of HDA* 16 instead
of 40. The layout with the pointers stays available (`NodeLayout::wide`, and
the option `--layout wide` of `AStarBench`), and so does the one with the
costs in the cost type and the key (`NodeLayout::compact_full`, `--layout
full`, 24 bytes per node and message on the 15-puzzle), with the same
expansions, so that the three can be compared. In the sequential search the slots of the successors are
also prefetched before being probed, since on large instances most probes are
cache misses (the parallel searches do the same with the batches they receive
and with the successors they keep), and the bucket queue prefetches at each
pop the node of the next entry, whose test of staleness would otherwise miss
the cache too. The counter `bytes` of a solution is the memory of the nodes, of
CLOSED and of OPEN at its largest, which `bytes_nodes`, `bytes_closed` and
`bytes_open` give apart (the last three columns of `AStarBench`), and
`sent_bytes` that of the messages of HDA*.

When ADS is built with [Boost](https://www.boost.org/), the table stays that of
ADS (`ADS_POINTERTABLE_BOOST=0`), since `boost::unordered_flat_set` cannot be
prefetched and is slower on the large searches; the
[`ADS::FlatHashTable`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1FlatHashTable.html)
of the searches with external memory, instead, follows Boost
(`boost::unordered_flat_map`), which is faster there. From ADS come as well the
queues inside the other searches. Thus, the free list of SafePBNF and the OPEN
of PA*SE are B+-trees
([`ADS::BTreeMap`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1BTreeMap.html)),
which give both the least key and the scan in order that their tests of
interference need. In the B&B, the queue is a pair of indexed heaps on the same
nodes
([`ADS::IndexedHeapPair`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1IndexedHeapPair.html)),
one by the key of the selection and one by the bound, which the test of
termination needs. Each search returns a `Solution` holding the status (solved,
unsolvable, or stopped at the node limit or at the time limit,
`SearchOptions::time_limit`, or by a flag that another thread sets through
`set_stop()`), the cost, the path and the counters of the search. For the
parallel ones, these include the load balance and the communication overhead
of [[2]](#ref-2).

The structures of A* can be replaced at compile time, with the same interface
(`Structures.h`), by those of the standard library (`std::deque`,
`std::unordered_map` and `std::priority_queue`) or of Boost
(`boost::object_pool`, `boost::unordered_flat_map` and
`boost::heap::d_ary_heap`). In this case the searches do not change, and
neither does the order of their expansions, but for the ties of f and g in
OPEN, which the sets break differently. Neither the standard library nor Boost
has a bucket queue, and hence with them both OPEN lists are a heap. With the
structures of ADS the domains on a graph take their adjacency from ADS too.
Thus, the grids take it from
[`ADS::GridGraph`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1GridGraph.html),
which computes the moves from a cell and their costs from a vector of the costs
of the cells (a move paying the cell it leaves, as in the domain). The explicit
graphs take it from
[`ADS::ArrayGraph`](https://dmeoli.github.io/ADS/doxygen/classADS_1_1ArrayGraph.html),
built from the arcs before the first expansion. With the other two sets, the
moves of a grid are computed from its map, since neither the standard library
nor Boost has a graph of a grid with blocked cells and diagonal moves (a graph
in compressed rows of a map of 20000 by 20000 cells would take tens of GB).
Also, the arcs of an explicit graph are kept in a list per node or in the
`compressed_sparse_row_graph` of Boost. The standard library and Boost are
there to measure the searches against them (`tools/bench/structures.sh`), and
the B&B does not depend on the set.

Since the searches do not change with the set, the sets can also be compared on
counts that do not depend on the load of the machine. For each run,
`structures.sh` gives the peak resident memory and, with `GRIND=1`, the counts
of the cache simulator of Valgrind, which `structures.py --counts` sums over
the instances; the times, measured by the same script on a machine at rest, are
not given here. The first table below gives the memory per stored node on the
largest instances that we ran, i.e., the 100 instances of Korf [[7]](#ref-7),
three random grids of 10000 by 10000 cells with 4 and with 8 moves (35% of the
cells blocked), and the last three scenarios of the map `Berlin_0_512` of
Moving AI [[15]](#ref-15) (512 by 512 cells, 8 moves). For each set, "counter"
is the counter `bytes` of the solutions and "RSS" the peak resident memory of
the processes (from `/usr/bin/time`), both summed over the instances and
divided by the stored nodes. Note that RSS also includes the program, the
instance and, on the grids, the map (with ADS, its `GridGraph`), which weigh on
the small searches of `Berlin_0_512`. Also, with std the counter is an estimate
(a node of a list per entry and a pointer per bucket of `std::unordered_map`),
while with ADS and Boost it is the memory allocated.

| problem | search | counter ADS | std | Boost | RSS ADS | std | Boost |
|---|---|--:|--:|--:|--:|--:|--:|
| 15-puzzle, Korf | A* | 47.0 | 83.3 | 75.3 | 50.8 | 93.4 | 100.1 |
| 15-puzzle, Korf | HDA*, 8 threads | 49.4 | 83.6 | 71.0 | 52.0 | 94.2 | 87.6 |
| grid 10000, 4 moves | A* | 35.2 | 74.9 | 64.2 | 59.1 | 97.2 | 101.5 |
| grid 10000, 8 moves | A* | 44.1 | 84.0 | 67.4 | 62.6 | 102.9 | 92.9 |
| `Berlin_0_512` | A* | 62.9 | 94.0 | 87.2 | 175.8 | 214.9 | 214.9 |

The second table gives the instructions (Ir) and the misses of the data cache
at the first and at the last level (D1 and LL, reads and writes together) per
expansion of A*. These are simulated by cachegrind (Valgrind 3.22) for a core
of AMD Zen 4, with 32 KB and 8 ways at the first level, 32 MB and 16 ways at
the last and lines of 64 bytes; thus, they are not the counts of a real
processor, since the simulator models neither its prefetchers nor its TLB. As
the simulation is about an order of magnitude slower than the program, the
instances are smaller: the 10 instances of Korf that A* solves in about $10^5$
expansions, three random grids of 2000 by 2000 cells, and the hardest scenario
of `Berlin_0_512`. From the counts of each run, `structures.py` subtracts those
of a run whose start is its goal (on the same map, or from the goal of the
15-puzzle), i.e., the start of the process, the reading of the instance and the
construction of the domain and of the empty structures. OPEN is the bucket
queue on integer costs, which std and Boost replace by their heap, and the heap
otherwise.

| problem | OPEN | Ir ADS | std | Boost | D1 ADS | std | Boost | LL ADS | std | Boost |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 15-puzzle, Korf | buckets | 828 | 2227 | 1294 | 5.91 | 27.9 | 11.0 | 1.91 | 2.86 | 3.29 |
| 15-puzzle, Korf | heap | 1356 | 2190 | 1285 | 6.90 | 27.9 | 11.0 | 1.90 | 2.86 | 3.29 |
| grid 2000, 4 moves | buckets | 956 | 1426 | 946 | 4.79 | 15.2 | 6.33 | 0.84 | 1.26 | 1.34 |
| grid 2000, 8 moves | heap | 1625 | 1849 | 1463 | 9.13 | 22.8 | 13.2 | 0.99 | 1.91 | 2.18 |
| `Berlin_0_512` | heap | 3107 | 2793 | 2521 | 14.9 | 34.0 | 19.9 | 1.21 | 1.86 | 1.39 |

On the 15-puzzle, ADS stores a node in about 47 bytes, against 75 with Boost
and 83 with std. Its counter is close to its RSS, since its arena and its table
touch only the pages they fill. On the grids of 10000 cells a side the ratio is
about the same (35 to 44 bytes against 64 to 84), and HDA* keeps it on the
15-puzzle. On the instance 88 of Korf, the hardest, the peak RSS of A* is 22.9
GiB with ADS, 38.7 GiB with std and 50.2 GiB with Boost, whose RSS exceeds its
counter by a third. HDA* ran out of the 64 GiB of address space given to each
run on the instances 17 and 49 with all three sets and on 82 with ADS, and with
std it did not solve 88 within the 2 hours given to a run. This is presumably
because its search overhead depends on how its threads are scheduled on a
loaded machine: e.g., on the instance 66 it expanded 546, 251 and 97 million
nodes with ADS, std and Boost, against 72 million of A*. Hence, its row is on
the 96 instances that it solved with the three sets. Also, on searches of fewer
than about $10^5$ nodes the counter of ADS exceeded those of the others, since
its arena counted its chunks of $2^{16}$ nodes whole (e.g., 173 bytes per node
against 91 with std on the last three scenarios of `den520d`, of about 14000
nodes each), whereas since the next release it counts the nodes allocated;
the pages that the arena does not touch are not resident, and RSS is the same
as with std.

In the second table, ADS has the fewest misses on all the rows: at the first
level, from 1.3 to 1.9 times fewer than Boost and from 2.3 to 4.7 times fewer
than std, and at the last level from 13% (on `Berlin_0_512`, against Boost) to
2.2 times fewer. With the bucket queue on the 15-puzzle it also executes 36%
fewer instructions than Boost. It is fair to remark, however, that ADS does not
execute fewer instructions everywhere. Its 4-ary heap executes about 6% more
than that of Boost on the 15-puzzle. Also, A* with ADS executes about as many
instructions as with Boost on the grids with 4 moves, but 11% (random grids) to
23% (`Berlin_0_512`) more on those with 8 moves (on `Berlin_0_512` even 11%
more than with std); we have not broken this difference down by structure.
Finally, the expansions differ between the sets only by the ties of OPEN. They
are the same on the grids with 8 moves and on the maps, and the totals of A* on
the 100 instances of Korf differ by less than 0.4%, although on a single
instance they may differ by up to 9% (e.g., 81.7 to 89.4 million on the
instance 17). Instead, those of HDA* change from run to run with all the sets,
since its order of expansion depends on the arrival of its messages. All the
programs were built by g++ 13.3 in Release (`-O3`), with Boost 1.83 and ADS at
`PBEFS_ADS_COMMIT`, and run on Linux on an AMD EPYC 9654 (the counts of
cachegrind being those of its model of the caches, not of this processor).

## Pattern databases

`PatternDatabase.h` gives the sliding-tile puzzles the additive pattern
databases of Korf and Felner [[22]](#ref-22) and of Felner, Korf and Hanan
[[23]](#ref-23) in place of the Manhattan distance. A table holds, for each
placement of the tiles of a pattern (ranked as a k-permutation of the cells),
its distance from the goal in an abstraction that keeps only the tiles of the
pattern. Here the blank is either ignored, in which case the table is
consistent, or kept in the abstraction, the goal having the blank in its cell,
and minimized over the cells of the blank, which gives a stronger but
inconsistent table, as in [[22]](#ref-22) and [[23]](#ref-23). Each table is built by
a breadth-first search by layers on the workers of any runtime. `AdditivePDB`
sums the tables of a partition of the tiles and takes the maximum with the
reflection about the main diagonal, and `SlidingTilePDB` is `SlidingTile` with
that heuristic, on which any search of the library runs unchanged:

```cpp
#include "PBeFS/PBeFS.h"
using namespace PBeFS_di_unipi_it;

PDBOptions o;
o.blank = BlankRule::minimized;
o.cache = "pdb-cache";                  // built once, then loaded
const AdditivePDB< 4 , 4 > pdb( partition_15_7_8() ,
                                FifteenPuzzle::korf_goal() , o );
const SlidingTilePDB< 4 , 4 > d( FifteenPuzzle::parse( "14 13 15 7 11 12 "
                                 "9 5 6 0 2 1 4 8 10 3" ) , pdb );
const auto s = AStar< SlidingTilePDB< 4 , 4 > >( d ).solve();  // cost 57
```

The entries are stored in a byte, in 4 bits as the excess over the Manhattan
distance of the tiles of the pattern (the default), modulo 3 in 1.6 bits
[[25]](#ref-25) or in 1 bit [[27]](#ref-27) (the heuristic of a successor then
follows from that of its parent), by the least excess of groups of consecutive
ranks (the max-compression of [[24]](#ref-24)), or by rank and select over the
nonzero excesses; all of them are in the packed arrays and in the rank and
select of ADS. All tables are saved to files with a versioned header and a
checksum, and a cache directory keeps them. For the theory (the admissibility
of the sum and of the reflection, the consistency, the recovery of the exact
value from the residues), see the page "Pattern databases" of the
documentation.

The following table gives the nodes expanded by A* on the 100 instances of Korf
(`tools/bench/pdb.sh`), which do not depend on the machine; all the costs found
are the optimal ones. In each row, the column "heuristic" gives the Manhattan
distance or a partition of the 15 tiles into patterns (5-5-5 is three patterns
of 5 tiles), with the reflection unless "no reflection" is written. After
"max-compressed by k", the entries are max-compressed over groups of k ranks.
Then "blank" is the rule of the blank, and "entries" the encoding of an entry
(4 bits or 1 bit of the excess, or "min" for the least excess of a group).
Last, "memory" is the size of the tables, "expanded" the sum of the expansions
over the 100 instances, and "ratio" the expansions with the Manhattan distance
over those of the row.

| heuristic | blank | entries | memory | expanded | ratio |
|---|---|---|---|---|---|
| Manhattan | | | | 1557138490 | 1 |
| 5-5-5, max-compressed by 16 | ignored | min | 49 KB | 681766045 | 2.3 |
| 5-5-5, no reflection | ignored | 1 bit | 197 KB | 369972440 | 4.2 |
| 5-5-5 | ignored | 4 bits | 786 KB | 263234565 | 5.9 |
| 6-6-3 | ignored | 4 bits | 5.8 MB | 167667391 | 9.3 |
| 7-8, no reflection | ignored | 1 bit | 72 MB | 137386424 | 11.3 |
| 7-8, max-compressed by 8 | ignored | min | 36 MB | 119574805 | 13.0 |
| 7-8 | ignored | 4 bits | 288 MB | 43587167 | 35.7 |
| 5-5-5 | minimized | 4 bits | 786 KB | 16554795 | 94.1 |
| 7-8 | minimized | 4 bits | 288 MB | 684051 | 2276 |

The rule of the blank weighs more than the size of the patterns. With the blank
minimized, the partition 7-8 expands about 6800 nodes per instance, i.e., 64
times fewer than with the blank ignored, at the price of 1625 reexpansions over
the 100 instances. The encodings in 1 bit and modulo 3,
however, need the blank ignored and no reflection. Nevertheless, the default of
`PDBOptions` is the blank ignored, which each encoding accepts and which keeps
the heuristic consistent; hence, the sequential A* never expands a node twice;
the blank minimized is chosen as in the example above.

Also, the tables of the 24-puzzle (6-6-6-6, 255 MB in 4 bits) are built and
looked up as well. `SlidingTile` packs the boards of more than 16 cells, 5 bits
per cell, into an integer of 128 bits (`Word128`). Then
`SlidingTilePDB< 5 , 5 >` with IDA* is then the search of Korf and Felner
[[22]](#ref-22) on that puzzle: with the blank minimized and the reflection,
IDA* generates on the problems 1, 3, 4 and 5 of Table 2 of [[23]](#ref-23)
(lines 7, 9, 10 and 11 of `data/24-puzzle/instances50.txt`, of optimal costs
95, 97, 98 and 100) exactly the 2031102635, 21148144928, 10991471966 and
2899007625 nodes of that table. However, the 50 instances of
`data/24-puzzle/instances50.txt` are beyond the reach of a benchmark, since
with the blank ignored IDA* solves only one of them within $10^9$ expansions
(cost 82, with $6.5 \cdot 10^8$ expansions). `tools/bench/pdb.sh` therefore
solves the 50 instances of `PDBBench --walk 150`, i.e., the ends of random
walks of 150 moves of the blank from the goal (the $i$-th seeded by $i$), with
at most $10^{10}$ expansions each. Of them, 49 are solved, with optimal costs
from 50 to 84 and $4.7 \cdot 10^{10}$ expansions in all (the median being $3.5
\cdot 10^7$), while instance 36 exceeds the limit. In the following table these 49 instances
are grouped by their optimal cost ("optimal cost"). For each group one has the
number of its instances ("instances") and the least, the mean and the largest
number of nodes that IDA* expands on one of them.

| optimal cost | instances | least expanded | mean expanded | most expanded |
|---|---|---|---|---|
| 50-60 | 3 | $3.9 \cdot 10^5$ | $7.5 \cdot 10^5$ | $1.3 \cdot 10^6$ |
| 62-66 | 12 | $2.6 \cdot 10^5$ | $1.3 \cdot 10^7$ | $7.2 \cdot 10^7$ |
| 68-70 | 9 | $3.3 \cdot 10^6$ | $4.0 \cdot 10^7$ | $2.2 \cdot 10^8$ |
| 72-74 | 11 | $2.8 \cdot 10^6$ | $4.9 \cdot 10^8$ | $2.2 \cdot 10^9$ |
| 76-78 | 9 | $2.1 \cdot 10^8$ | $2.9 \cdot 10^9$ | $9.5 \cdot 10^9$ |
| 80-84 | 5 | $2.3 \cdot 10^8$ | $3.1 \cdot 10^9$ | $5.5 \cdot 10^9$ |

Thus, the mean grows by about one order of magnitude every 6 moves of the
optimal cost up to 78. Within a group of costs, however, the expansions of two
instances may differ by up to 3 orders of magnitude.

### Cost partitionings over abstractions

`CostPartitioning.h` sums the tables of several abstractions that share moves,
by splitting the cost of each move among them (a cost partitioning, after Katz
and Domshlak [[225]](#ref-225)). It serves any Domain whose abstractions are
explicit transition systems with labelled transitions (the concept
`LabelledSpace`): `ExplicitAbstraction` from a list of transitions,
`TileAbstraction` for the patterns of the sliding-tile puzzles (with the blank
ignored or included), and `projection()` for any Domain described by variables
and operators (the concept `FactoredDomain` of `FactoredDomain.h`, with
optional mutexes, spans and names). `saturated_partition()` is the saturated
cost partitioning of an order [[223]](#ref-223), with `greedy_order()` and
`random_order()`; `goal_distances()` and `saturated_costs()` also take
negative costs, and `CostPartitionStore` keeps the tables of many orders,
appended while searches read it (`add_order()`, which also takes the orders of
general cost partitionings computed elsewhere [[224]](#ref-224), in integers
or in reals with a scale), and gives their maximum, which
`CostPartitionDomain` puts into A*, IDA* or HDA* as any heuristic.
`ProjectionMaps` maps a state to all the projections with one reading of its
values, and outlives their transitions; `DiverseOrders` keeps only the orders
that raise the value of the store on some sample state, which
`random_walk_state()` draws by seeded random walks over any Domain
[[233]](#ref-233), and `diversify()` searches such orders by hill climbing
(`hill_climb_order()`) within budgets of orders, candidates, seconds and bytes
[[223]](#ref-223); `interesting_patterns()` gives the interesting patterns of a
`FactoredDomain` [[234]](#ref-234) from a causal graph and goal variables
given by the caller; `scaled_cost()` gives
the integral costs of a problem with real ones. `PDBBench --cp max | scp` compares the maximum and the saturated cost
partitioning of the patterns of `--heur` on the 15-puzzle.
`CartesianAbstraction.h` refines the Cartesian abstractions of any
`FactoredDomain` by counterexamples [[201]](#ref-201), towards a goal given as
a Cartesian set of states (a partial assignment, or disjunctions of values of
one variable), within budgets of states, transitions, bytes and time, and
exports them as `ExplicitAbstraction`s for the store; `additive_cartesian()`
refines one per goal under saturated cost partitioning [[202]](#ref-202).
`DeadEndStore` keeps the dead ends that any heuristic proves (an abstraction,
a table), and `DeadEndPruningDomain` does not generate them, keeping the
successor pruning, the operators, the deferred evaluation and the stored
cost type of the domain it wraps (so that the stubborn sets of planning and the dead ends work together,
`--deadends 1` of `AStarBench`). The proofs are in section 5.17 of the
manual.

### The permutation puzzles and their pattern databases

`PermutationPDB.h` builds the pattern databases of any permutation puzzle,
i.e., a puzzle whose moves permute groups of objects among their positions and
possibly turn them (the concept `PermutationDomain`). Here the abstract state
of a pattern is the positions and the orientations of its objects, ranked by
one of the rankings of `Permutation.h` (lexicographic by population counts,
lexicographic by the binary tree of Bonet [[62]](#ref-62), or the linear-time
ranking of Myrvold and Ruskey [[34]](#ref-34)). Its table, of 4 or 8 bits per
entry, is built by `abstract_distances()` (`AbstractionPDB.h`), the algorithm
of Dial [[65]](#ref-65) by layers on the table itself, in parallel on any
runtime. This function serves any abstraction whose states are ranked and whose
edges have small integer costs. `PermutationHeuristic` takes the maximum (or
the sum) of several tables, and `PDBDomain` gives any Domain that heuristic
besides the one it has. A table may also store, in place of each distance, the
least distance of each group of $C$ consecutive ranks (the parameter `C` of
`AbstractionTable`), which is the compression by division of Felner et al.
[[24]](#ref-24) and keeps the maximum of the tables admissible but not
consistent, or the distances modulo 3 in 1.6 bits each (`Mod3Table`), after
Breyer and Korf [[25]](#ref-25). The residues need every move of cost 1 with
its inverse among the moves, so that the distances of two neighbors of the
abstract space differ by at most one; the value of a table at a successor then
follows from its value at the parent and from the residue of the successor, and
only the value of the start is found by a descent to a goal. Since the maximum
of several tables cannot be followed in this way (the table that attains it may
change), `RelativePDBDomain` keeps the value of each table in the state, one
byte per table, and a search with it, IDA*, A* or HDA* alike, expands and
generates exactly the nodes it does with the tables of the distances.

As permutation puzzles, the library has the pancakes of Dweighter
[[63]](#ref-63) and their burned variant (`Pancake.h`), with the gap heuristic
of Helmert [[60]](#ref-60) and its weakened GAP-x of Holte et al.
[[61]](#ref-61), TopSpin (`TopSpin.h`), with the breakpoints, as in
[[30]](#ref-30), and Rubik's cube (`RubiksCube.h`). On the cube, the moves are
those of the cubie model of Kociemba, with the pruning of the redundant pairs
of moves of Korf [[59]](#ref-59) (`TreeOperatorDomain`, which `IDAStar` and
`ParallelIDAStar` use). As heuristic, the cube takes his three tables, the
corners and two sets of six edges, the second looked up in the table of the
first at the conjugate of the state by the half turn about the axis of L and
R, as Breyer and Korf [[25]](#ref-25) do; a `PermutationLookup` looks up a
table at the conjugate by any symmetry of a permutation puzzle, and the six
rotations of `RubiksCube::symmetries()` give, from one table of 8 edges, those
of the 8 edges off each face (`PDBBench --lookups 6`). Here the tests check the size of his search
tree at each depth, and the size, largest value and mean of each table, against
his paper, and `data/rubik` holds his ten instances; `PDBBench --puzzle rubik`
counts the nodes of IDA* on them, or of each of its iterations, with the
corners and two sets of up to eight edges stored by any of the tables above,
and `--algo pida` those of the parallel IDA* with the units and the load
balance of each iteration (`--exact 1` making them those of IDA*).
Furthermore, the Towers of Hanoi with four pegs (`TowersOfHanoi.h`) take the
additive tables of ranges of disks of Felner, Korf and Hanan [[23]](#ref-23) on
the same construction. In `data/hanoi` are the 20 instances of 20 disks of Siag
et al. [[57]](#ref-57). The sliding-tile puzzles keep the tables of
`PatternDatabase.h`, since their encodings relative to the Manhattan distance
and their blank minimized need the structure of the puzzle. Finally,
`DimacsGraph.h` reads the road graphs of the 9th DIMACS Implementation
Challenge [[64]](#ref-64) into an `ExplicitGraph`, with the consistent
heuristic of the great-circle distance scaled by the least ratio of the length
of an arc to that of its ends; `data/dimacs` holds a small synthetic graph in
their format, and `tools/bench/fetch_dimacs.sh` downloads the real ones.

## Classical planning

`Planning.h` makes a domain of a classical planning task in the SAS+ formalism
of Bäckström and Nebel [[133]](#ref-133). The task is read by `SASTask.h` from
the file `output.sas` that the translator of Fast Downward [[134]](#ref-134)
writes, i.e., the version 3 of the format, without axioms and conditional
effects, which are refused with an exception. Any search and any work
distribution of the library thus runs on the planning tasks as on the other
problems. A state packs the values of the variables into an array of W words of
64 bits (`Planning< W >`), each variable in a field of the bits its range needs
and none across two words. Successors are enumerated by a decision tree over
the variables, as the successor generator of Fast Downward does, and the costs
are those of the operators, or 1 for a task without metric. The successors may
also come without their heuristic (the domain is a `DeferredOperatorDomain`),
and A* then computes it only for the states that it has not stored yet, or,
as the lazy A* of Tolpin et al. [[216]](#ref-216) (`lazy_heuristic`), only
for those that it selects. With `stubborn_sets`, the successors of a state are
only those of the applicable operators of a strong stubborn set of it
[[218]](#ref-218), [[219]](#ref-219), computed from the facts as Röger et al.
do [[220]](#ref-220), which every optimal search keeps optimal; the pruning is
given up if, after the first 1000 states, it has removed at most 20% of the
applicable operators. They are the pruning object of the domain, which is a
`PruningDomain`: the generic interface by which the searches ask any domain
for the operators to expand in a state, the switch-off inside the object.
With `symmetries`, the states are the canonical ones of
their orbits under the structural symmetries of the task [[228]](#ref-228),
given or found by bliss [[230]](#ref-230), computed greedily as Pochter et
al. do [[226]](#ref-226), and the plan of the real task is rebuilt by the
trace-forward of Domshlak et al. [[227]](#ref-227); this orbit space search
is optimal, also with the stubborn sets [[229]](#ref-229). With `blocks`,
given or found by `find_object_blocks()` from the names of the values, the
states are canonical under the exchanges of interchangeable objects (the
balls of gripper, say) as well, exactly, by the canonical form of trees of
Aho, Hopcroft and Ullman [[232]](#ref-232) when the objects referenced by
the variables of the objects form a forest.

Its heuristics, in `SASHeuristics.h`, are of two kinds, and the admissible ones
are the following:

- the $h^{\max}$ of Bonet and Geffner [[135]](#ref-135);
- the landmark-cut heuristic of Helmert and Domshlak [[136]](#ref-136), with
  the tie breaking of Lauer and Fickert [[217]](#ref-217);
- a pattern database of a projection of the task onto a set of variables (by
  default the goal variables and then their parents in the causal graph, as
  long as the abstract space has at most $2^{16}$ states), computed once by a
  Dijkstra search backward from the abstract goal [[137]](#ref-137);
- the merge-and-shrink abstraction of Helmert, Haslum, Hoffmann and Nissim
  [[140]](#ref-140), merged linearly in the order of the causal graph and of
  the goal and shrunk by greedy bisimulation to at most 1000 states (the
  setting of the experiments of [[5]](#ref-5));
- the Cartesian abstractions refined by counterexamples of Seipp and Helmert
  [[200]](#ref-200), [[201]](#ref-201), a single one of the task or the sum of
  those of the goal facts under saturated cost partitioning [[202]](#ref-202),
  both within 1000 abstract states by default;
- the blind heuristic.

The others, which are not admissible, are $h^{\rm add}$, $h^{\rm FF}$
[[101]](#ref-101) and the number of unsatisfied goals.

Also, the task is an `IncrementalFeatureDomain`, whose features are the facts
$v = d$ of its STRIPS view, as in the HDA* for planning of Kishimoto, Fukunaga
and Botea [[2]](#ref-2). A move changes only the facts of the variables that
its operator sets. For the features, the abstraction is that of FAZHDA*
[[138]](#ref-138): the 30% of the variables changed by most operators are left
out. The values of each other variable are split in two by the greedy bisection
of its domain transition graph. In SafePBNF, the nblocks, which are also the
abstract states of AHDA*, are the states of the projection chosen by the greedy
abstraction of structured duplicate detection of Zhou and Hansen
[[139]](#ref-139), with at most 10000 nodes. Its abstract graph is taken
undirected, since SafePBNF counts the successors of an nblock among its
predecessors. Finally, an operator $o'$ is an inverse of $o$ if it sets back
each variable that $o$ changes to the value that $o$ requires before and its
preconditions hold after $o$, i.e., $o'(o(s)) = s$. Of the operators with an
inverse, the first 255 are given an operator code, and a state generated by one
of them does not generate its parent (`OperatorDomain`).

`data/planning` holds 28 small tasks of the International Planning Competitions
(gripper, blocks, logistics00 and driverlog), whose list, `optimal.txt`, gives
the cost of an optimal plan of each. They were written by `tools/pddl2sas.py`
from the PDDL files of the collection of Fast Downward. In them, the actions
are grounded by relaxed reachability, and the atoms are grouped into variables
by the invariants "at most one atom of the group holds", which are proved on
the ground actions. With
`--domain planning --file <output.sas> --heur <heuristic>`, `AStarBench` solves
a task with any search of the library, the state in 2 or 16 words, and with
`--sym on | blocks | all` on the orbits of the generators of bliss, of the
blocks of `find_object_blocks()` or of both.

## Building and using the library

The library needs a C++20 compiler, [CMake](https://cmake.org/) 3.21 or [GNU
make](https://www.gnu.org/software/make/), and ADS, whose headers CMake finds
by `find_package(ADS)` (with `ADS_ROOT` as a hint) or else downloads at the
commit `PBEFS_ADS_COMMIT`, and which the makefiles take from `ADSSDR`. OpenMP,
MPI and FastFlow are optional, and each of them is used if it is found.
FastFlow is header-only. CMake looks for it in `FASTFLOW_ROOT` (`/opt/fastflow`
by default) and on the include path, and if it is not there it downloads the
commit `PBEFS_FASTFLOW_COMMIT` (unless `PBEFS_FETCH_FASTFLOW` is `OFF`). The
makefiles take its headers from `FF_ROOT` (`/opt/fastflow` by default on Linux
and macOS, none on Windows). With CMake one has

```sh
git clone https://github.com/dmeoli/PBeFS.git
cmake -S PBeFS -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build
cmake --install build --prefix <prefix>
```

where the following options apply.

- `PBEFS_WITH_OPENMP`, `PBEFS_WITH_MPI` and `PBEFS_WITH_FASTFLOW` (all `ON` by
  default) can exclude a runtime.
- `PBEFS_STRUCTURES` chooses the data structures of A*: `ads` (the default),
  `std`, or `boost`, which needs Boost 1.81 or later. Each set is a build of
  its own, in a directory of its own (e.g., `cmake -S PBeFS -B build-std
  -DCMAKE_BUILD_TYPE=Release -DPBEFS_STRUCTURES=std`). The makefiles take the
  set from `PBeFSSTRUCT` (e.g., `make PBeFSSTRUCT=boost`, and empty or `ads`
  for ADS), after a `make clean` whenever it changes, since make does not
  rebuild the objects when only the set changes.
- `PBEFS_WITH_HIGHWAY` (`ON` by default) lets an ADS downloaded by CMake
  prefetch through [Google Highway](https://github.com/google/highway) if it is
  found, without which a prefetch does nothing; the makefiles take Highway,
  [hwloc](https://www.open-mpi.org/projects/hwloc/) and Boost wherever a
  program of `extlib/ads-backends.cpp` builds.
- `PBEFS_WITH_SYLVAN` (`ON`) builds the library `PBeFS::Symbolic` of the
  symbolic searches if Sylvan is found by `find_package(sylvan)` or, unless
  `PBEFS_FETCH_SYLVAN` is `OFF`, downloaded at the commit
  `PBEFS_SYLVAN_COMMIT`, which needs CMake 3.23; the makefiles take it
  installed in `SYLVAN_ROOT`.
- `PBEFS_WITH_BLISS` (`ON`) compiles into the library
  [bliss](https://users.aalto.fi/~tjunttil/bliss/) 0.77, which finds the
  symmetries of the planning tasks, from its sources in `BLISS_ROOT` or else
  downloaded and checked against `PBEFS_BLISS_SHA256`; without it,
  `find_symmetries()` throws and the symmetries are given by hand. The
  makefiles compile it if its sources are in `BLISS_ROOT`.
- `PBEFS_BUILD_TESTS`, `PBEFS_BUILD_EXAMPLES` and `PBEFS_BUILD_TOOLS` (`ON`
  only when PBeFS is the top-level project) build the tests, the examples and
  the benchmark.
- `BUILD_SHARED_LIBS` (`ON` when PBeFS is the top-level project, else that of
  the parent project) builds the libraries shared, and `OFF` static. The
  installed programs and libraries find the libraries of PBeFS by a run-time
  path relative to their own directory (on Windows the DLLs are next to the
  programs), so that no `LD_LIBRARY_PATH` is needed.
- `PBEFS_BUILD_MODULE` (`OFF` by default) builds the C++20 module `pbefs`, the
  target `PBeFS::PBeFS_module`, which exports each name of the headers but
  those of the namespaces `detail`; a program can then write `import pbefs;` in
  place of the `#include` of the headers. Note that the searches on MPI and the
  symbolic ones are exported only if the module is built with MPI and with
  Sylvan. This module needs CMake 3.28, the Ninja generator or a Visual Studio
  one, and Clang 16 with `clang-scan-deps` or GCC 15, without which the option
  is turned off with a warning. Its interface, `src/PBeFS.cppm`, is written by
  `cmake/pbefs_module_exports.py` from the AST of the headers.

In `CMakePresets.json`, the presets give the options of the compiler for the
tests and the tools. Thus, `--preset gnu` gives the warnings of g++ and
clang++, and `--preset msvc` those of MSVC with `/bigobj`, without which the
tester does not compile with MSVC (e.g.,
`cmake --preset msvc -S PBeFS -B build`). They set `PBEFS_CXX_OPTIONS`, which
may also be given directly. A CMake project then uses the library with

```cmake
find_package(PBeFS REQUIRED)
target_link_libraries(myTarget PRIVATE PBeFS::PBeFS)
```

adding `PBeFS::OpenMP`, `PBeFS::MPI` or `PBeFS::FastFlow` for the corresponding
runtime, and `PBeFS::Symbolic` for the symbolic searches. These are the
components of the package, each present if the library was built with its
runtime and the runtime is found again by the project that uses it. Hence,
`find_package(PBeFS REQUIRED COMPONENTS OpenMP)` fails without OpenMP, while
`find_package(PBeFS)` finds the package with no `PBeFS::OpenMP`. Without CMake,
`pkg-config --cflags --libs pbefs` gives only the flags of the library.
Furthermore, the packages of vcpkg, conda-forge, Homebrew, Debian and Ubuntu
(`libpbefs-dev`), Conan, Spack, Nix, the AUR, MSYS2, xmake and Meson WrapDB
install the same files from the recipes of [packaging](packaging/README.md),
each on the package of ADS of its channel. The README there lists the runtimes
of each package. Without installing anything, a CMake project can also take
PBeFS at configure time, with FetchContent (CMake 3.24 or later),

```cmake
include(FetchContent)
FetchContent_Declare(PBeFS
    URL https://github.com/dmeoli/PBeFS/releases/download/v0.1.0/PBeFS-0.1.0.tar.gz
    FIND_PACKAGE_ARGS 0.1)               # an installed PBeFS, if there is one
FetchContent_MakeAvailable(PBeFS)
target_link_libraries(<target> PRIVATE PBeFS::PBeFS)
```

or with [CPM.cmake](https://github.com/cpm-cmake/CPM.cmake),

```cmake
CPMAddPackage("gh:dmeoli/PBeFS@0.1.0")
target_link_libraries(<target> PRIVATE PBeFS::PBeFS)
```

and as a subproject PBeFS builds neither its tests nor its examples nor its
tools. With Meson, one takes it from WrapDB by `meson wrap install pbefs` and
`dependency('pbefs')`, in C++20.

Since the searches are templates over the `Domain`, they are in the headers,
and the library (`src`) holds only what does not depend on it, i.e., the grid
maps and the measures of a search. Without CMake, the makefile of a program
that uses the library needs only to include one of the three makefiles in the
root. The first, `makefile`, builds the objects and exports them together with
the include directive and the list of the headers, and the second,
`makefile-c`, adds the external libraries of the runtimes (the threads, OpenMP
and FastFlow). The third, `makefile-inc`, gives instead the library already
built, which `make -f makefile-lib` builds and
`make -f makefile-lib install PREFIX=<prefix>` installs: the shared
`lib/libPBeFS.so` (`.dylib` on macOS), which the programs find at run time in
`lib` without `LD_LIBRARY_PATH`, or with `PBeFSSTATIC=1` the static
`lib/libPBeFS.a`, the default on Windows, where a DLL is found only next to the
program or on the `PATH`. `CC` chooses the compiler (`CC=g++` or
`CC=clang++`). For the external libraries, the places and
the switches of OpenMP are those of `extlib/makefile-default-paths-linux`, or
of `-macos` and `-win` with `PBeFSPLATFORM=macos` or `win`, unless they are
given on the command line or in `extlib/makefile-paths`, which git ignores.
They are FastFlow in `FF_ROOT`, ADS in `ADSSDR`, Boost in `BOOST_ROOT`, Highway
in `HWY_ROOT`, hwloc in `HWLOC_ROOT` and the OpenMP runtime of LLVM in
`OMP_ROOT`. The switches of OpenMP in `OMP_SW` and `OMP_LIB` are those of Apple
clang on macOS, where the g++ of Homebrew takes
`OMP_SW=-fopenmp OMP_LIB=-fopenmp`. In `examples`, `test` and `tools` a
makefile builds the corresponding programs, and in `test` the targets `check`
and `check_mpi` also run the tests. In the root, `make`, `make test`,
`make test_mpi` and `make install` do the same for the repository. Both CMake
and the makefiles are tested on Linux, macOS and Windows (with MSYS2, and CMake
also with MSVC), with g++ and with clang++; on Windows, FastFlow, which relies
on POSIX, and MPI are left out.

As an example, a minimal program that solves the instance 1 of Korf
[[7]](#ref-7) sequentially, and then with HDA* and Abstract Zobrist hashing on
8 threads, reads

```cpp
#include "PBeFS/PBeFS.h"
using namespace PBeFS_di_unipi_it;

int main( void )
{
 const FifteenPuzzle d( FifteenPuzzle::parse(
                         "14 13 15 7 11 12 9 5 6 0 2 1 4 8 10 3" ) );
 const auto s = astar( d );
 ParallelOptions o;
 o.threads = 8;
 const AbstractZobristDistribution< FifteenPuzzle > az( d );
 const auto p = HDAStar< FifteenPuzzle , decltype( az ) >( d , az , o )
                 .solve();
 return( ( s.cost == 57 ) && ( p.cost == 57 ) ? 0 : 1 );
 }
```

The documentation is at
[dmeoli.github.io/PBeFS](https://dmeoli.github.io/PBeFS/), a site of
[Sphinx](https://www.sphinx-doc.org/) with the theme of [Read the
Docs](https://sphinx-rtd-theme.readthedocs.io/) (light or dark). It is made of
the sections of this README, of the pages of the theory in `docs/theory` (A*
with its invariants and the cost of its operations, the parallel A* searches,
branch-and-bound and its parallel schemes, with what each one guarantees), and
of the reference of the classes and of the functions that
[Breathe](https://breathe.readthedocs.io/) renders from the comments of the
headers (through [Doxygen](https://www.doxygen.nl/)). In the reference,
arranged by layer, by group of headers (the searches, the domains, the
runtimes, and so on), by header and by class, the page of each search gives its
pseudocode. To build the site locally, with Doxygen installed, one runs `pip
install -r docs/requirements.txt` and then `python3 docs/pages.py &&
sphinx-build -b html docs build-docs/html`.

## The examples and the benchmark

The programs in `examples` are, for the most part, the search problems of
chapter 3 of Russell and Norvig [[13]](#ref-13), each one with its `Domain` in
a header of `include/PBeFS/astar` (e.g., `NQueens.h` or `Romania.h`), which the
benchmark shares. `8Puzzle` solves the instance of figure 3.28 of the book, or
an instance at a given distance from the goal, with the number of misplaced
tiles (h1), the Manhattan distance (h2) or the sequence score of Nilsson
[[8]](#ref-8), which is not admissible; with `-t` it repeats the comparison of
h1 and h2 of figure 3.29 (nodes generated and effective branching factor).
`15Puzzle` solves an instance of Korf, sequentially or with HDA*
(`-t <threads>`), `RouteFinding` finds a road between two cities of the map of
Romania of the book, and `FindPath` finds a path on a weighted grid, random or
read from a Moving AI map, and draws it. `VacuumWorld` is the vacuum world of
section 3.2.1 on a row of n cells, and `NQueens` places n queens with the
incremental formulation of the same section, checking the placement apart from
the search. The last three come from the exercises of the book.
`MissionariesCannibals` carries m missionaries and c cannibals over a river
with a boat of b seats (exercise 3.9), `WaterJugs` measures a quantity of water
with jugs (exercise 3.6(d)), and `TravelingSalesman` solves the traveling
salesperson problem with the minimum spanning tree heuristic (exercise 3.30),
checking the tour against the dynamic program of Held and Karp [[14]](#ref-14).
Each run with a known answer (e.g., the 26 moves of figure 3.28, the 418 km
from Arad to Bucharest and the 11 crossings of the missionaries) is also a test
of `ctest`, labeled `example`.

In `tools`, `AStarBench` runs any search, runtime and distribution of the
library, and prints a line of CSV per run with the cost, the counters, the
time, the evaluations of the heuristic (or of the edges) and the iterations.
Its domains are the following:

- the 100 instances of Korf (`data/15-puzzle/korf100.txt`), the 8-puzzle and
  the 24-puzzle;
- the grids, with unit or weighted cells;
- the boards of Burns et al. (`--domain board`), with `--origin` telling
  whether the row 0 of the start and of the goal is the last line of the board,
  as in the files of the authors, or the first one, as in those of later
  generators;
- multiple sequence alignment (`--domain msa`), from a file or random, with
  another substitution matrix by `--matrix`, a gap penalty by `--gap`, and the
  hyperplanes by `--dist HWD`;
- the other problems of the examples, sized by `--size` (e.g., the number of
  queens, or of the cities of a random instance or of a file, with the
  Euclidean or the Manhattan distance of `--metric`);
- the 2D navigation (`--domain nav2d`);
- the gridworlds of `DynamicGraph.h`, a Moving AI map whose cells `--scale`
  multiplies (`tools/bench/fetch_movingai.sh` downloads the maps), or a random
  geometric digraph (`--rgraph`), changed by `--change`, `--flips`,
  `--square` or by `--changes` changes near the path or far from it
  (`--where`) for `--episodes` episodes, with the start fixed or with a robot
  that walks (`--domain lpaworld`); each line, one per episode, carries the
  counters of the incremental searches and the critical path, and is checked
  against A* from scratch, for A* and HDA* from scratch, LPA*, HD-LPA*, D*
  Lite, HD-D* Lite and GAA* (`--algo gaa`), and for LPA* and D* Lite with the
  policy and the ties of HD-LPA* (`--algo lpa-same`, `dstarlite-same`), which
  `tools/bench/dynamic.sh` runs and `dynamic_tables.py` sums up; `--inline`
  makes each episode of HD-LPA* start on one thread;
- any domain with its edges made slow (`--edges`);
- the permutation puzzles, the Towers of Hanoi and the road graphs (e.g.,
  `--domain hanoi --file data/hanoi/toh20.txt --pdb 8+12 --algo pida --threads
  8 --table 6`, or `--domain rubik --file data/rubik/korf10.txt --pdb korf
  --cache pdb`).

Also, the greedy and the other searches of the section on them have their
options there, e.g., `--algo gbfs --eval lazy --queues best:0,pref:0 --boost
1000` for the first phase of LAMA, or `--algo pgbfs --rule obat --sge 1`.
`BranchAndBoundBench` does the same for each scheme of the branch-and-bound, on
random 0-1 knapsacks or those of the files of Pisinger, by the bound of Dantzig
or the $U_2$ of Martello and Toth [[210]](#ref-210), in the binary tree or in the
tree of the subsets by their next item
(`include/PBeFS/bnb/Knapsack.h`), with `--dominance 1` discarding in the
sequential search the nodes dominated as in the algorithm of Pisinger
[[221]](#ref-221) (the same items fixed, a weight not smaller and a profit not
larger than another node), on the traveling
salesperson problem (the tree of the partial tours, bounded by the minimum
spanning tree) and on the domains of the layer (the trees of UTS, the DIMACS
graphs in `data/dimacs`, the instances of QAPLIB in `data/qaplib`, those of
Taillard and random subgraph problems). `AStarBenchMPI` and
`BranchAndBoundBenchMPI` are their MPI counterparts, to be started with
`mpirun`. If the environment variable `PBEFS_PIN` is set, the i-th worker is
pinned to the i-th CPU of the affinity mask of the process (as given, e.g., by
`numactl --physcpubind` or `taskset`). On machines with several sockets this is
usually needed for the timings to be repeatable. With `--executor once` both
benchmarks start the threads of `--threads` once, before the first run, lend
them to every parallel search (`set_executor()`), and print the time of that
start on stderr, so that the column `seconds` no longer holds it; with
`--stickiness` and `--pending` they set the options of the MultiQueue
searches, and `BranchAndBoundBench` with `--locked-pool` and `--steal-group`
those of the pool of the affinity and of the victims of the work stealing.

Also, `tools/bench/structures.sh` runs sequential A*, and HDA* and SPA* on 1 to
16 threads, of three builds, one per set of data structures, on instances of
growing size (the 15-puzzle in bands of the instances of Korf, random grids of
growing side and, if given, maps of Moving AI). Then
`tools/bench/structures.py` makes the tables of the comparison, and with
`--counts` that of the counts that do not depend on the load (cf. "The data
structures"). In both campaigns (`campaign.sh` and `structures.sh`) each run is
a separate process, pinned with its workers to given cores of one NUMA node and
with its memory on that node. Each run that the tables compare is made twice,
in two processes. Hence, the gap between the two (the A/A noise, which
`tables.py` and `structures.py` report with each table) measures how far two
timings can differ because of the machine only. A campaign holds a lock on each
of its cores, and a second one started on the same cores waits for it;
`tools/bench/launch.sh` starts a campaign detached, saving its PID. The timings
are meant to be taken on a machine at rest. A virtual machine whose memory is
given and taken back while it runs (such as a VM of Hyper-V with dynamic
memory, which may stay at about 2.4 GB for hours and swap on any large
instance) gives timings that are not comparable with each other, and is not to
be used for them.

The directory `experiments` holds, one folder per paper, what produced the
tables of a paper: the plans of the runs as launched, the runners, the
outputs, the scripts of the tables and a short README with the build and the
machine of each table (`experiments/hdlpa` for the paper on HD-LPA*).

The directory `data` holds the instances of the benchmark, each set with its
origin and license in the header of its files or in a file `NOTICE` beside
them. Besides the 100 instances of Korf, it has three of them (`korf_1`,
`korf_12`, `korf_55`) in the format of Burns et al., which gives the cell of
each tile. From the code of HDA* of Jinnai and Fukunaga [[5]](#ref-5) and its
benchmark set come the 50 instances of the 24-puzzle of that code
(`instances50.txt`) and the 100 of the set (`instances100.txt`, eight of which
are also in `fromkorf8.txt`). That set also gives four boards of Burns et al.
and one of its random boards of $500 \times 500$ cells, each free with
probability 0.7 (`data/grid`). From it come also ten of its instances of 40
random cities of the unit square (`data/tsp`), of which `--size` takes the
first $n$. `data/msa` holds the sequences of BAliBASE 3.0 [[45]](#ref-45) of
the same set and of the code of HDA*, and the 15 instances of BAliBASE 3.0 of
the experiments of [[43]](#ref-43) and of [[5]](#ref-5). However, the larger
boards of that set ($1000 \times 1000$ to $5000 \times 5000$ cells) are left
out. They are made by its generator `grid-gen/grid_gen.cc`, which draws each
cell free with the given probability and the start and the goal in the first
and in the last third of each side, and the boards it writes are read as they
are by `AStarBench --domain board --origin top`.

## Scaling with the number of cores

We are concerned here with how each parallel search of the library scales with
the number of cores on one and the same problem, for each problem of the
examples. These runs are those of table F of `tools/bench/campaign.sh`, and the
tables below are written from its output by `tools/bench/tables.py`. Each
problem is taken at a size where the sequential search takes about 1 to 10 s on
one core. For the 15-puzzle these are the instances 1, 10 and 14 of Korf, and
for pathfinding three random grids of $5000 \times 5000$ cells (25% of them
blocked, the others costing 1 to 5) with 4 and with 8 moves. Also, the vacuum
world has 22 cells and three starting cells, and the queens are 28, 29 and 31.
The missionaries and the cannibals are 65535 each (with boats of 100 and 200
seats), the jugs are four, of 193 to 211 units, and the salesperson visits
three sets of 32 random cities. However, the 8-puzzle (the instance of figure
3.28 of the book and one of the hardest) and the road from Arad to Bucharest
cannot grow, and they are solved in microseconds to milliseconds. Hence, on
them the tables mostly measure the cost of starting and stopping the workers.
For the branch-and-bound, the instances are three strongly correlated knapsacks
of Pisinger with 90 items, which are usually the hardest for the bound of
Dantzig, and three traveling salesperson problems of 24 cities, on the tree of
the partial tours bounded by the minimum spanning tree.

A search is run with the options that its `Domain` supports. HDA* takes each
work distribution that the `Domain` gives (Z, AZ, A, P, H and R in the notation
of Jinnai and Fukunaga; the abstractions of AZ and A are given only by the
sliding-tile puzzles, the grids and the vacuum world) on the threads, OpenMP
and FastFlow. SPA* and SafePBNF (the latter where the `Domain` has nblocks) run
on the threads and on OpenMP. The farm of FastFlow has a master and one worker
less than the cores, and HDA* over MPI has one process per core, with each
distribution but R (which needs a generator per worker). In turn, the
branch-and-bound runs each of its schemes on each runtime, its farm and its
search over MPI. PA*SE pays only when the expansions are slow (cf. the table of
slow expansions); thus, it is run with HDA*, SPA* and the farm on smaller
instances whose expansions carry the artificial work of `SlowDomain`. Each run
is made twice, as in any campaign (cf. the section above), and the cost it
finds is checked against the one of the sequential search. A difference is
written to `F-mismatch.csv` and marked in the tables.

The timings were taken on MACHINE (CPU, memory, compiler and flags), on the
cores CORES of the NUMA node NODE, with the memory bound to that node, the
workers pinned one per core (`PBEFS_PIN`) and no other job on the machine. Here
the time of a run is the wall-clock time of `solve()`, i.e., from the creation
of the workers to the solution, the tracing of its path included. It does not
include the start of the process, the reading or the generation of the
instance, the construction of the `Domain` and of the tables of the
distribution, nor the release of the memory of the search. In each table, a row
is a search (the algorithm, the distribution of HDA* in brackets and the
runtime, i.e., thread, openmp, fastflow or mpi), and a column is the number of
cores given to it. A cell is the median over the instances of the speedup over
the sequential search on 1 core, i.e., A* with the OPEN list on buckets or the
branch-and-bound with the best-first selection, the time of a run being the
median of its two repetitions; the smallest and the largest speedup over the
instances follow in parentheses. A cell is empty when some run did not solve
its instance (e.g., HDA*[R] beyond its limit of nodes), and `!` marks a cell
with a run whose cost differs from the sequential one. The A/A noise under each
table is the median and the largest relative gap between the two repetitions of
a run.

RESULTS: the tables of `tables.py` (section "Scaling on the problems of the
examples"), one per problem, followed by the comment table by table, i.e.,
which search scales best on which problem and by how much (as a range), where
the ranking changes with the number of cores, and the exceptions.

## Testing

The tester `test/test.cpp` checks each search against references that do not
come from the library, i.e., a breadth-first search of the whole state space of
the 8-puzzle, the optimal costs of the 100 instances of Korf [[7]](#ref-7),
Dijkstra's algorithm on random grids and on the boards, the dynamic program on
the whole lattice of an alignment, the one of Held and Karp on the cities, and
the distances on the map of Romania. Also, the Pareto fronts of small graphs
and grids are checked against the enumeration of their simple paths
(`test/moa.cpp`), and the symbolic searches against the explicit searches of
the library on the same instances. For each solution it checks both the cost
and the path, which must start at the initial state, end at a goal and be made
of edges of the `Domain` whose costs add up to the one reported. Its cases (the
sequential A*, then each parallel search on each runtime with 1 to 8 workers,
and HDA* over MPI with 1, 2 and 4 processes) are listed in `test/tests.txt`,
which both CMake and the makefiles read. Furthermore, the case `registry`
checks that the list and the cases of the tester are the same. `ctest` runs
them together with the examples of known answer.

The CI runs them on the systems and with the compilers of the section on
building, with CMake and with the makefiles. It runs them once more under
AddressSanitizer with UndefinedBehaviorSanitizer and under ThreadSanitizer,
which checks the synchronization of the searches in shared memory. With each of
the other sets of data structures of A* it runs them in Release and under
AddressSanitizer with UndefinedBehaviorSanitizer (with the preconditions of ADS
checked for its set), and on the three systems it builds `packaging/test`
against the installed package. The line coverage of the tests is on Coveralls.

## Citing

If PBeFS is useful in a publication, one can cite it as

```bibtex
@software{PBeFS,
  author = {Meoli, Donato},
  title  = {{PBeFS}: Parallel Best-First Search},
  url    = {https://github.com/dmeoli/PBeFS},
  year   = {2026}
}
```

## Code style

The code follows the style of the repository
[code-style](https://github.com/dmeoli/code-style), i.e., its `.clang-format`
with what its `format.py` adds to it (e.g., `return( x );` and a space before
each comma), which clang-format has no option for, in its variant `spaces`,
which `.code-format` chooses: the indentation and the continuations by spaces
only, and a space after a cast (`( void ) x`). On a pull request, the
continuous integration checks the lines that the request changes, and posts as
suggestions on them the changes that put them in the style. With that
repository cloned in `~/code-style`,

```sh
~/code-style/code-format --since origin/main FILE...
```

does the same before a commit (clang-format 22 is needed, e.g.,
`pip install clang-format==22.1.5`).

## License

This software is released under the [GNU Lesser General Public License version
3.0](https://opensource.org/licenses/lgpl-3.0.html) (see the file
[LICENSE](LICENSE)). Its sequential version was first written for the course of
Knowledge Engineering of prof. [Floriana
Esposito](https://www.uniba.it/it/docenti/esposito-floriana) at the University
of Bari, and the parallel ones for the course of Parallel and Distributed
Systems of prof. [Marco
Danelutto](https://www.unipi.it/en/about-us/organisation/people/marco-danelutto-4278-en/)
and prof. [Massimo
Torquati](https://www.unipi.it/en/about-us/organisation/people/massimo-torquati-78079-en/)
at the University of Pisa.

## References

<a id="ref-1"></a>[1] A. Fukunaga, A. Botea, Y. Jinnai and A. Kishimoto, [*A Survey of Parallel A\**](https://arxiv.org/abs/1708.05296), arXiv:1708.05296, 2017.

<a id="ref-2"></a>[2] A. Kishimoto, A. Fukunaga and A. Botea, [*Evaluation of a simple, scalable, parallel best-first search strategy*](https://doi.org/10.1016/j.artint.2012.10.007), Artificial Intelligence 195, 222-248, 2013.

<a id="ref-3"></a>[3] E. Burns, S. Lemons, W. Ruml and R. Zhou, [*Best-first heuristic search for multicore machines*](https://doi.org/10.1613/jair.3094), Journal of Artificial Intelligence Research 39, 689-743, 2010.

<a id="ref-4"></a>[4] E. Burns, M. Hatem, M. J. Leighton and W. Ruml, [*Implementing fast heuristic search code*](https://doi.org/10.1609/socs.v3i1.18245), Proceedings of the Symposium on Combinatorial Search (SoCS) 3, 25-32, 2012.

<a id="ref-5"></a>[5] Y. Jinnai and A. Fukunaga, [*On hash-based work distribution methods for parallel best-first search*](https://doi.org/10.1613/jair.5225), Journal of Artificial Intelligence Research 60, 491-548, 2017.

<a id="ref-6"></a>[6] M. Phillips, M. Likhachev and S. Koenig, [*PA\*SE: Parallel A\* for slow expansions*](https://doi.org/10.1609/icaps.v24i1.13652), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 24, 208-216, 2014.

<a id="ref-7"></a>[7] R. E. Korf, [*Depth-first iterative-deepening: an optimal admissible tree search*](https://doi.org/10.1016/0004-3702(85)90084-0), Artificial Intelligence 27, 97-109, 1985.

<a id="ref-8"></a>[8] N. J. Nilsson, *Principles of Artificial Intelligence*, Tioga, 1980; reprinted by [Springer, 1982](https://doi.org/10.1007/978-3-662-09438-9).

<a id="ref-9"></a>[9] P. E. Hart, N. J. Nilsson and B. Raphael, [*A formal basis for the heuristic determination of minimum cost paths*](https://doi.org/10.1109/TSSC.1968.300136), IEEE Transactions on Systems Science and Cybernetics 4(2), 100-107, 1968.

<a id="ref-10"></a>[10] S. Edelkamp and S. Schroedl, [*Heuristic Search: Theory and Applications*](https://doi.org/10.1016/C2009-0-16511-X), Morgan Kaufmann, 2012.

<a id="ref-11"></a>[11] F. Mattern, [*Algorithms for distributed termination detection*](https://doi.org/10.1007/BF01782776), Distributed Computing 2(3), 161-175, 1987.

<a id="ref-12"></a>[12] M. Aldinucci, M. Danelutto, P. Kilpatrick and M. Torquati, [*FastFlow: high-level and efficient streaming on multicore*](https://doi.org/10.1002/9781119332015.ch13), in Programming Multi-core and Many-core Computing Systems, Wiley, 261-280, 2017.

<a id="ref-13"></a>[13] S. Russell and P. Norvig, [*Artificial Intelligence: A Modern Approach*](https://aima.cs.berkeley.edu/), 3rd edition, Prentice Hall, 2010.

<a id="ref-14"></a>[14] M. Held and R. M. Karp, [*A dynamic programming approach to sequencing problems*](https://doi.org/10.1137/0110015), Journal of the Society for Industrial and Applied Mathematics 10(1), 196-210, 1962.

<a id="ref-15"></a>[15] N. R. Sturtevant, [*Benchmarks for grid-based pathfinding*](https://doi.org/10.1109/TCIAIG.2012.2197681), IEEE Transactions on Computational Intelligence and AI in Games 4(2), 144-148, 2012.

<a id="ref-16"></a>[16] B. Gendron and T. G. Crainic, [*Parallel branch-and-bound algorithms: survey and synthesis*](https://doi.org/10.1287/opre.42.6.1042), Operations Research 42(6), 1042-1066, 1994.

<a id="ref-17"></a>[17] D. S. Nau, V. Kumar and L. Kanal, [*General branch and bound, and its relation to A\* and AO\**](https://doi.org/10.1016/0004-3702(84)90004-3), Artificial Intelligence 23(1), 29-58, 1984.

<a id="ref-18"></a>[18] Y. Shinano, S. Heinz, S. Vigerske and M. Winkler, [*FiberSCIP: a shared memory parallelization of SCIP*](https://doi.org/10.1287/ijoc.2017.0762), INFORMS Journal on Computing 30(1), 11-30, 2018.

<a id="ref-19"></a>[19] M. Fischetti, M. Monaci and D. Salvagnin, [*Self-splitting of workload in parallel computation*](https://doi.org/10.1007/978-3-319-07046-9_28), Integration of AI and OR Techniques in Constraint Programming (CPAIOR 2014), Lecture Notes in Computer Science 8451, 394-404, 2014.

<a id="ref-20"></a>[20] R. D. Blumofe and C. E. Leiserson, [*Scheduling multithreaded computations by work stealing*](https://doi.org/10.1145/324133.324234), Journal of the ACM 46(5), 720-748, 1999.

<a id="ref-21"></a>[21] J. C. Culberson and J. Schaeffer, [*Pattern databases*](https://doi.org/10.1111/0824-7935.00065), Computational Intelligence 14(3), 318-334, 1998.

<a id="ref-22"></a>[22] R. E. Korf and A. Felner, [*Disjoint pattern database heuristics*](https://doi.org/10.1016/S0004-3702(01)00092-3), Artificial Intelligence 134(1-2), 9-22, 2002.

<a id="ref-23"></a>[23] A. Felner, R. E. Korf and S. Hanan, [*Additive pattern database heuristics*](https://doi.org/10.1613/jair.1480), Journal of Artificial Intelligence Research 22, 279-318, 2004.

<a id="ref-24"></a>[24] A. Felner, R. E. Korf, R. Meshulam and R. C. Holte, [*Compressed pattern databases*](https://doi.org/10.1613/jair.2241), Journal of Artificial Intelligence Research 30, 213-247, 2007.

<a id="ref-25"></a>[25] T. Breyer and R. E. Korf, [*1.6-bit pattern databases*](https://doi.org/10.1609/aaai.v24i1.7558), Proceedings of the AAAI Conference on Artificial Intelligence 24, 39-44, 2010.

<a id="ref-26"></a>[26] R. E. Korf, [*Minimizing disk I/O in two-bit breadth-first search*](https://mlanthology.org/aaai/2008/korf2008aaai-minimizing), Proceedings of the AAAI Conference on Artificial Intelligence 23, 317-324, 2008.

<a id="ref-27"></a>[27] R. Clausecker and A. Reinefeld, [*Zero-aware pattern databases with 1-bit compression for sliding tile puzzles*](https://doi.org/10.1609/socs.v10i1.18500), Proceedings of the Symposium on Combinatorial Search (SoCS) 10, 35-43, 2019.

<a id="ref-28"></a>[28] F. Yang, J. Culberson, R. Holte, U. Zahavi and A. Felner, [*A general theory of additive state space abstractions*](https://doi.org/10.1613/jair.2486), Journal of Artificial Intelligence Research 32, 631-662, 2008.

<a id="ref-29"></a>[29] U. Zahavi, A. Felner, R. C. Holte and J. Schaeffer, [*Duality in permutation state spaces and the dual search algorithm*](https://doi.org/10.1016/j.artint.2007.10.019), Artificial Intelligence 172(4-5), 514-540, 2008.

<a id="ref-30"></a>[30] R. C. Holte, A. Felner, J. Newton, R. Meshulam and D. Furcy, [*Maximizing over multiple pattern databases speeds up heuristic search*](https://doi.org/10.1016/j.artint.2006.09.002), Artificial Intelligence 170(16-17), 1123-1136, 2006.

<a id="ref-31"></a>[31] A. Felner, U. Zahavi, R. Holte, J. Schaeffer, N. Sturtevant and Z. Zhang, [*Inconsistent heuristics in theory and practice*](https://doi.org/10.1016/j.artint.2011.02.001), Artificial Intelligence 175(9-10), 1570-1603, 2011.

<a id="ref-32"></a>[32] T. Nagahashi and D. Takahashi, [*Construction of large zero-aware pattern databases for sliding puzzles on distributed memory machines*](https://doi.org/10.1007/978-3-031-97000-9_17), Computational Science and Its Applications (ICCSA 2025), Lecture Notes in Computer Science, 272-284, 2025.

<a id="ref-33"></a>[33] M. Samadi, M. Siabani, A. Felner and R. Holte, [*Compressing pattern databases with learning*](https://doi.org/10.3233/978-1-58603-891-5-495), Proceedings of the European Conference on Artificial Intelligence (ECAI 2008), Frontiers in Artificial Intelligence and Applications 178, 2008.

<a id="ref-34"></a>[34] W. Myrvold and F. Ruskey, [*Ranking and unranking permutations in linear time*](https://doi.org/10.1016/S0020-0190(01)00141-7), Information Processing Letters 79(6), 281-284, 2001.

<a id="ref-35"></a>[35] E. W. Dijkstra and C. S. Scholten, [*Termination detection for diffusing computations*](https://doi.org/10.1016/0020-0190(80)90021-6), Information Processing Letters 11(1), 1-4, 1980.

<a id="ref-36"></a>[36] D. Hendler and N. Shavit, [*Non-blocking steal-half work queues*](https://doi.org/10.1145/571825.571876), Proceedings of the ACM Symposium on Principles of Distributed Computing (PODC), 280-289, 2002.

<a id="ref-37"></a>[37] H. Rihani, P. Sanders and R. Dementiev, [*MultiQueues: simple relaxed concurrent priority queues*](https://doi.org/10.1145/2755573.2755616), Proceedings of the ACM Symposium on Parallelism in Algorithms and Architectures (SPAA), 80-82, 2015.

<a id="ref-38"></a>[38] A. Postnikova, N. Koval, G. Nadiradze and D. Alistarh, [*Multi-queues can be state-of-the-art priority schedulers*](https://doi.org/10.1145/3503221.3508432), Proceedings of the ACM SIGPLAN Symposium on Principles and Practice of Parallel Programming (PPoPP), 353-367, 2022.

<a id="ref-39"></a>[39] S. Edelkamp, S. Jabbar and S. Schrödl, [*External A\**](https://doi.org/10.1007/978-3-540-30221-6_18), KI 2004: Advances in Artificial Intelligence, Lecture Notes in Computer Science 3238, 226-240, 2004.

<a id="ref-40"></a>[40] R. E. Korf, [*Linear-time disk-based implicit graph search*](https://doi.org/10.1145/1455248.1455250), Journal of the ACM 55(6), 26:1-26:40, 2008.

<a id="ref-41"></a>[41] T. Ikeda and H. Imai, [*Enhanced A\* algorithms for multiple alignments: optimal alignments for several sequences and k-opt approximate alignments for large cases*](https://doi.org/10.1016/S0304-3975(98)00093-0), Theoretical Computer Science 210(2), 341-374, 1999.

<a id="ref-42"></a>[42] T. Yoshizumi, T. Miura and T. Ishida, [*A\* with partial expansion for large branching factor problems*](https://mlanthology.org/aaai/2000/yoshizumi2000aaai-partial), Proceedings of the AAAI Conference on Artificial Intelligence 17, 923-929, 2000.

<a id="ref-43"></a>[43] Y. Kobayashi, A. Kishimoto and O. Watanabe, [*Evaluations of Hash Distributed A\* in optimal sequence alignment*](https://doi.org/10.5591/978-1-57735-516-8/IJCAI11-105), Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI) 22, 584-589, 2011.

<a id="ref-44"></a>[44] M. O. Dayhoff, R. M. Schwartz and B. C. Orcutt, *A model of evolutionary change in proteins*, Atlas of Protein Sequence and Structure 5, supplement 3, 345-352, 1978.

<a id="ref-45"></a>[45] J. D. Thompson, P. Koehl, R. Ripp and O. Poch, [*BAliBASE 3.0: latest developments of the multiple sequence alignment benchmark*](https://doi.org/10.1002/prot.20527), Proteins 61(1), 127-136, 2005.

<a id="ref-46"></a>[46] I. Pohl, [*Heuristic search viewed as path finding in a graph*](https://doi.org/10.1016/0004-3702(70)90007-X), Artificial Intelligence 1(3-4), 193-204, 1970.

<a id="ref-47"></a>[47] E. A. Hansen and R. Zhou, [*Anytime heuristic search*](https://doi.org/10.1613/jair.2096), Journal of Artificial Intelligence Research 28, 267-297, 2007.

<a id="ref-48"></a>[48] M. Likhachev, G. Gordon and S. Thrun, [*ARA\*: Anytime A\* with provable bounds on sub-optimality*](https://papers.nips.cc/paper/2003/file/ee8fe9093fbbb687bef15a38facc44d2-Paper.pdf), Advances in Neural Information Processing Systems (NIPS) 16, 767-774, 2003.

<a id="ref-49"></a>[49] J. T. Thayer and W. Ruml, [*Faster than weighted A\*: an optimistic approach to bounded suboptimal search*](https://www.cs.unh.edu/~ruml/papers/optimistic-icaps-08.pdf), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 18, 355-362, 2008.

<a id="ref-50"></a>[50] J. Chen, N. R. Sturtevant, W. Doyle and W. Ruml, [*Revisiting suboptimal search*](https://doi.org/10.1609/socs.v10i1.18498), Proceedings of the Symposium on Combinatorial Search (SoCS) 10, 18-25, 2019.

<a id="ref-51"></a>[51] J. Pearl and J. H. Kim, [*Studies in semi-admissible heuristics*](https://doi.org/10.1109/TPAMI.1982.4767270), IEEE Transactions on Pattern Analysis and Machine Intelligence 4(4), 392-399, 1982.

<a id="ref-52"></a>[52] J. T. Thayer and W. Ruml, [*Bounded suboptimal search: a direct approach using inadmissible estimates*](https://doi.org/10.5591/978-1-57735-516-8/IJCAI11-119), Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI) 22, 674-679, 2011.

<a id="ref-53"></a>[53] D. Gilon, A. Felner and R. Stern, [*Dynamic potential search: a new bounded suboptimal search algorithm*](https://doi.org/10.1609/socs.v7i1.18392), Proceedings of the Symposium on Combinatorial Search (SoCS) 7, 36-44, 2016.

<a id="ref-54"></a>[54] S. Koenig, M. Likhachev and D. Furcy, [*Lifelong Planning A\**](https://doi.org/10.1016/j.artint.2003.12.001), Artificial Intelligence 155(1-2), 93-146, 2004.

<a id="ref-55"></a>[55] A. Reinefeld and V. Schnecke, *AIDA\*: asynchronous parallel IDA\**, Proceedings of the Biennial Conference of the Canadian Society for Computational Studies of Intelligence (AI 94), 295-302, 1994.

<a id="ref-56"></a>[56] Z. Bu and R. E. Korf, [*A\*+IDA\*: a simple hybrid search algorithm*](https://doi.org/10.24963/ijcai.2019/168), Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI) 28, 1206-1212, 2019.

<a id="ref-57"></a>[57] L. Siag, S. S. Shperberg, A. Felner and N. R. Sturtevant, [*On parallel external-memory bidirectional search*](https://doi.org/10.3233/FAIA240991), Proceedings of the European Conference on Artificial Intelligence (ECAI 2024), Frontiers in Artificial Intelligence and Applications 392, 4190-4197, 2024.

<a id="ref-58"></a>[58] V. N. Rao and V. Kumar, [*Parallel depth first search. Part I. Implementation*](https://doi.org/10.1007/BF01389000), International Journal of Parallel Programming 16(6), 479-499, 1987.

<a id="ref-59"></a>[59] R. E. Korf, [*Finding optimal solutions to Rubik's Cube using pattern databases*](https://cdn.aaai.org/AAAI/1997/AAAI97-109.pdf), Proceedings of the AAAI Conference on Artificial Intelligence 14, 700-705, 1997.

<a id="ref-60"></a>[60] M. Helmert, [*Landmark heuristics for the pancake problem*](https://doi.org/10.1609/socs.v1i1.18176), Proceedings of the Symposium on Combinatorial Search (SoCS) 1, 109-110, 2010.

<a id="ref-61"></a>[61] R. C. Holte, A. Felner, G. Sharon and N. R. Sturtevant, [*Bidirectional search that is guaranteed to meet in the middle*](https://doi.org/10.1609/aaai.v30i1.10436), Proceedings of the AAAI Conference on Artificial Intelligence 30, 2016.

<a id="ref-62"></a>[62] B. Bonet, *Efficient algorithms to rank and unrank permutations in lexicographic order*, AAAI Workshop on Search in Artificial Intelligence and Robotics, Technical Report WS-08-10, 18-23, 2008.

<a id="ref-63"></a>[63] H. Dweighter, [*Problem E2569*](https://doi.org/10.2307/2318260), in *Elementary Problems: E2564-E2569*, The American Mathematical Monthly 82(10), 1009, 1975.

<a id="ref-64"></a>[64] C. Demetrescu, A. V. Goldberg and D. S. Johnson (editors), [*The Shortest Path Problem: Ninth DIMACS Implementation Challenge*](https://doi.org/10.1090/dimacs/074), DIMACS Series in Discrete Mathematics and Theoretical Computer Science 74, AMS, 2009.

<a id="ref-65"></a>[65] R. B. Dial, [*Algorithm 360: shortest-path forest with topological ordering*](https://doi.org/10.1145/363269.363610), Communications of the ACM 12(11), 632-633, 1969.

<a id="ref-66"></a>[66] R. L. Graham, [*Bounds on multiprocessing timing anomalies*](https://doi.org/10.1137/0117039), SIAM Journal on Applied Mathematics 17(2), 416-429, 1969.

<a id="ref-67"></a>[67] B. Archibald, P. Maier, R. Stewart and P. Trinder, [*Replicable parallel branch and bound search*](https://doi.org/10.1016/j.jpdc.2017.10.010), Journal of Parallel and Distributed Computing 113, 92-114, 2018.

<a id="ref-68"></a>[68] B. Archibald, P. Maier, R. Stewart and P. Trinder, [*YewPar: skeletons for exact combinatorial search*](https://doi.org/10.1145/3332466.3374537), Proceedings of the ACM SIGPLAN Symposium on Principles and Practice of Parallel Programming (PPoPP) 25, 292-307, 2020.

<a id="ref-69"></a>[69] Y. Shinano, T. Achterberg, T. Berthold, S. Heinz, T. Koch and M. Winkler, [*Solving open MIP instances with ParaSCIP on supercomputers using up to 80,000 cores*](https://doi.org/10.1109/IPDPS.2016.56), Proceedings of the IEEE International Parallel and Distributed Processing Symposium (IPDPS) 30, 770-779, 2016.

<a id="ref-70"></a>[70] Y. Xu, T. K. Ralphs, L. Ladányi and M. J. Saltzman, [*ALPS: a framework for implementing parallel tree search algorithms*](https://doi.org/10.1007/0-387-23529-9_21), The Next Wave in Computing, Optimization, and Decision Technologies, 319-334, Springer, 2005.

<a id="ref-71"></a>[71] M. Mezmaz, R. Leroy, N. Melab and D. Tuyttens, [*A multi-core parallel branch-and-bound algorithm using factorial number system*](https://doi.org/10.1109/IPDPS.2014.124), Proceedings of the IEEE International Parallel and Distributed Processing Symposium (IPDPS) 28, 1203-1212, 2014.

<a id="ref-72"></a>[72] J. Gmys, R. Leroy, M. Mezmaz, N. Melab and D. Tuyttens, [*Work stealing with private integer-vector-matrix data structure for multi-core branch-and-bound algorithms*](https://doi.org/10.1002/cpe.3771), Concurrency and Computation: Practice and Experience 28(18), 4463-4484, 2016.

<a id="ref-73"></a>[73] S. Olivier, J. Huan, J. Liu, J. Prins, J. Dinan, P. Sadayappan and C.-W. Tseng, [*UTS: an unbalanced tree search benchmark*](https://doi.org/10.1007/978-3-540-72521-3_18), Languages and Compilers for Parallel Computing (LCPC) 19, Lecture Notes in Computer Science 4382, 235-250, 2007.

<a id="ref-74"></a>[74] E. Tomita and T. Kameda, [*An efficient branch-and-bound algorithm for finding a maximum clique with computational experiments*](https://doi.org/10.1007/s10898-006-9039-7), Journal of Global Optimization 37(1), 95-111, 2007.

<a id="ref-75"></a>[75] P. San Segundo, D. Rodríguez-Losada and A. Jiménez, [*An exact bit-parallel algorithm for the maximum clique problem*](https://doi.org/10.1016/j.cor.2010.07.019), Computers & Operations Research 38(2), 571-581, 2011.

<a id="ref-76"></a>[76] C. McCreesh, P. Prosser and J. Trimble, [*A partitioning algorithm for maximum common subgraph problems*](https://doi.org/10.24963/ijcai.2017/99), Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI) 26, 712-719, 2017.

<a id="ref-77"></a>[77] P. C. Gilmore, [*Optimal and suboptimal algorithms for the quadratic assignment problem*](https://doi.org/10.1137/0110022), Journal of the Society for Industrial and Applied Mathematics 10(2), 305-313, 1962.

<a id="ref-78"></a>[78] R. E. Burkard, S. E. Karisch and F. Rendl, [*QAPLIB - a quadratic assignment problem library*](https://doi.org/10.1023/A:1008293323270), Journal of Global Optimization 10(4), 391-403, 1997.

<a id="ref-79"></a>[79] B. J. Lageweg, J. K. Lenstra and A. H. G. Rinnooy Kan, [*A general bounding scheme for the permutation flow-shop problem*](https://doi.org/10.1287/opre.26.1.53), Operations Research 26(1), 53-67, 1978.

<a id="ref-80"></a>[80] E. Taillard, [*Benchmarks for basic scheduling problems*](https://doi.org/10.1016/0377-2217(93)90182-M), European Journal of Operational Research 64(2), 278-285, 1993.

<a id="ref-81"></a>[81] R. C. Holte, A. Felner, G. Sharon, N. R. Sturtevant and J. Chen, [*MM: A bidirectional search algorithm that is guaranteed to meet in the middle*](https://doi.org/10.1016/j.artint.2017.05.004), Artificial Intelligence 252, 232-266, 2017.

<a id="ref-82"></a>[82] G. Sharon, R. C. Holte, A. Felner and N. R. Sturtevant, [*Extended abstract: an improved priority function for bidirectional heuristic search*](https://doi.org/10.1609/socs.v7i1.18399), Proceedings of the Symposium on Combinatorial Search (SoCS) 7, 139-140, 2016.

<a id="ref-83"></a>[83] E. Shaham, A. Felner, J. Chen and N. R. Sturtevant, [*The minimal set of states that must be expanded in a front-to-end bidirectional search*](https://doi.org/10.1609/socs.v8i1.18426), Proceedings of the Symposium on Combinatorial Search (SoCS) 8, 82-90, 2017.

<a id="ref-84"></a>[84] J. Eckerle, J. Chen, N. R. Sturtevant, S. Zilles and R. C. Holte, [*Sufficient conditions for node expansion in bidirectional heuristic search*](https://doi.org/10.1609/icaps.v27i1.13825), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 27, 79-87, 2017.

<a id="ref-85"></a>[85] J. Chen, R. C. Holte, S. Zilles and N. R. Sturtevant, [*Front-to-end bidirectional heuristic search with near-optimal node expansions*](https://doi.org/10.24963/ijcai.2017/69), Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI), 489-495, 2017.

<a id="ref-86"></a>[86] S. S. Shperberg, A. Felner, N. R. Sturtevant, S. E. Shimony and A. Hayoun, [*Enriching non-parametric bidirectional search algorithms*](https://doi.org/10.1609/aaai.v33i01.33012379), Proceedings of the AAAI Conference on Artificial Intelligence 33, 2379-2386, 2019.

<a id="ref-87"></a>[87] M. Barley, P. Riddle, C. Linares López, S. Dobson and I. Pohl, [*GBFHS: A generalized breadth-first heuristic search algorithm*](https://doi.org/10.1609/socs.v9i1.18452), Proceedings of the Symposium on Combinatorial Search (SoCS) 9, 28-36, 2018.

<a id="ref-88"></a>[88] S. K. Sadhukhan, *Bidirectional heuristic search based on error estimate*, CSI Journal of Computing 2(1-2), S1, 2013.

<a id="ref-89"></a>[89] V. Alcázar, P. J. Riddle and M. Barley, [*A unifying view on individual bounds and heuristic inaccuracies in bidirectional search*](https://doi.org/10.1609/aaai.v34i03.5611), Proceedings of the AAAI Conference on Artificial Intelligence 34, 2327-2334, 2020.

<a id="ref-90"></a>[90] J. B. H. Kwa, [*BS\*: An admissible bidirectional staged heuristic search algorithm*](https://doi.org/10.1016/0004-3702(89)90069-6), Artificial Intelligence 38(1), 95-109, 1989.

<a id="ref-91"></a>[91] I. Pohl, *Bi-directional search*, Machine Intelligence 6, 127-140, 1971.

<a id="ref-92"></a>[92] W. Pijls and H. Post, [*A new bidirectional search algorithm with shortened postprocessing*](https://doi.org/10.1016/j.ejor.2008.09.032), European Journal of Operational Research 198(2), 363-369, 2009.

<a id="ref-93"></a>[93] L. H. O. Rios and L. Chaimowicz, *PNBA\*: A parallel bidirectional heuristic search algorithm*, Proceedings of the Encontro Nacional de Inteligência Artificial (ENIA) 8, 2011.

<a id="ref-94"></a>[94] N. R. Sturtevant and J. Chen, [*External memory bidirectional search*](https://www.ijcai.org/Abstract/16/102), Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI), 676-682, 2016.

<a id="ref-95"></a>[95] S. Lin and A. Fukunaga, [*Revisiting immediate duplicate detection in external memory search*](https://doi.org/10.1609/aaai.v32i1.11526), Proceedings of the AAAI Conference on Artificial Intelligence 32, 2018.

<a id="ref-96"></a>[96] J. E. Doran and D. Michie, [*Experiments with the Graph Traverser program*](https://doi.org/10.1098/rspa.1966.0205), Proceedings of the Royal Society A 294, 235-259, 1966.

<a id="ref-97"></a>[97] S. Richter and M. Helmert, [*Preferred operators and deferred evaluation in satisficing planning*](https://doi.org/10.1609/icaps.v19i1.13345), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 19, 273-280, 2009.

<a id="ref-98"></a>[98] G. Röger and M. Helmert, [*The more, the merrier: combining heuristic estimators for satisficing planning*](https://doi.org/10.1609/icaps.v20i1.13435), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 20, 246-249, 2010.

<a id="ref-99"></a>[99] F. Xie, M. Müller, R. Holte and T. Imai, [*Type-based exploration with multiple search queues for satisficing planning*](https://doi.org/10.1609/aaai.v28i1.9036), Proceedings of the AAAI Conference on Artificial Intelligence 28, 2014.

<a id="ref-100"></a>[100] R. A. Valenzano, N. R. Sturtevant, J. Schaeffer and F. Xie, [*A comparison of knowledge-based GBFS enhancements and knowledge-free exploration*](https://doi.org/10.1609/icaps.v24i1.13681), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 24, 375-379, 2014.

<a id="ref-101"></a>[101] J. Hoffmann and B. Nebel, [*The FF planning system: fast plan generation through heuristic search*](https://doi.org/10.1613/jair.855), Journal of Artificial Intelligence Research 14, 253-302, 2001.

<a id="ref-102"></a>[102] S. Richter and M. Westphal, [*The LAMA planner: guiding cost-based anytime planning with landmarks*](https://doi.org/10.1613/jair.2972), Journal of Artificial Intelligence Research 39, 127-177, 2010.

<a id="ref-103"></a>[103] S. Richter, J. T. Thayer and W. Ruml, [*The joy of forgetting: faster anytime search via restarting*](https://doi.org/10.1609/icaps.v20i1.13412), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 20, 137-144, 2010.

<a id="ref-104"></a>[104] N. Lipovetzky and H. Geffner, [*Width and serialization of classical planning problems*](https://doi.org/10.3233/978-1-61499-098-7-540), Proceedings of the European Conference on Artificial Intelligence (ECAI 2012), Frontiers in Artificial Intelligence and Applications 242, 540-545, 2012.

<a id="ref-105"></a>[105] N. Lipovetzky and H. Geffner, [*Best-first width search: exploration and exploitation in classical planning*](https://doi.org/10.1609/aaai.v31i1.11027), Proceedings of the AAAI Conference on Artificial Intelligence 31, 2017.

<a id="ref-106"></a>[106] V. Vidal, L. Bordeaux and Y. Hamadi, [*Adaptive K-parallel best-first search: a simple but efficient algorithm for multi-core domain-independent planning*](https://doi.org/10.1609/socs.v1i1.18165), Proceedings of the Symposium on Combinatorial Search (SoCS) 1, 100-107, 2010.

<a id="ref-107"></a>[107] R. Kuroiwa and A. Fukunaga, [*On the pathological search behavior of distributed greedy best-first search*](https://doi.org/10.1609/icaps.v29i1.3485), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 29, 255-263, 2019.

<a id="ref-108"></a>[108] R. Kuroiwa and A. Fukunaga, [*Analyzing and avoiding pathological behavior in parallel best-first search*](https://doi.org/10.1609/icaps.v30i1.6659), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 30, 175-183, 2020.

<a id="ref-109"></a>[109] T. Shimoda and A. Fukunaga, [*Improved exploration of the bench transition system in parallel greedy best first search*](https://doi.org/10.1609/socs.v16i1.27285), Proceedings of the Symposium on Combinatorial Search (SoCS) 16, 74-82, 2023.

<a id="ref-110"></a>[110] T. Shimoda and A. Fukunaga, [*Parallel greedy best-first search with a bound on expansions relative to sequential search*](https://doi.org/10.1609/aaai.v39i25.34869), Proceedings of the AAAI Conference on Artificial Intelligence 39, 26668-26677, 2025.

<a id="ref-111"></a>[111] T. Shimoda and A. Fukunaga, [*Decoupling generation and evaluation for parallel greedy best-first search*](https://arxiv.org/abs/2408.05682), arXiv:2408.05682, 2024.

<a id="ref-112"></a>[112] M. Heusner, T. Keller and M. Helmert, [*Understanding the search behaviour of greedy best-first search*](https://doi.org/10.1609/socs.v8i1.18425), Proceedings of the Symposium on Combinatorial Search (SoCS) 8, 47-55, 2017.

<a id="ref-113"></a>[113] A. Felner, M. Goldenberg, G. Sharon, R. Stern, T. Beja, N. R. Sturtevant, J. Schaeffer and R. C. Holte, [*Partial-expansion A\* with selective node generation*](https://doi.org/10.1609/aaai.v26i1.8137), Proceedings of the AAAI Conference on Artificial Intelligence 26, 471-477, 2012.

<a id="ref-114"></a>[114] M. Goldenberg, A. Felner, R. Stern, G. Sharon, N. Sturtevant, R. C. Holte and J. Schaeffer, [*Enhanced partial expansion A\**](https://doi.org/10.1613/jair.4171), Journal of Artificial Intelligence Research 50, 141-187, 2014.

<a id="ref-115"></a>[115] Y. Björnsson, M. Enzenberger, R. C. Holte and J. Schaeffer, *Fringe search: beating A\* at pathfinding on game maps*, Proceedings of the IEEE Symposium on Computational Intelligence and Games (CIG 2005), 125-132, 2005.

<a id="ref-116"></a>[116] R. E. Korf, [*Linear-space best-first search*](https://doi.org/10.1016/0004-3702(93)90045-D), Artificial Intelligence 62(1), 41-78, 1993.

<a id="ref-117"></a>[117] R. Zhou and E. A. Hansen, *Beam-stack search: integrating backtracking with beam search*, Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 15, 90-98, 2005.

<a id="ref-118"></a>[118] R. E. Korf, [*Real-time heuristic search*](https://doi.org/10.1016/0004-3702(90)90054-4), Artificial Intelligence 42(2-3), 189-211, 1990.

<a id="ref-119"></a>[119] S. Koenig and X. Sun, [*Comparing real-time and incremental heuristic search for real-time situated agents*](https://doi.org/10.1007/s10458-008-9061-x), Autonomous Agents and Multi-Agent Systems 18(3), 313-341, 2009.

<a id="ref-120"></a>[120] A. Botea, M. Müller and J. Schaeffer, *Near optimal hierarchical path-finding*, Journal of Game Development 1(1), 7-28, 2004.

<a id="ref-121"></a>[121] S. Mukherjee, S. Aine and M. Likhachev, [*ePA\*SE: Edge-based parallel A\* for slow evaluations*](https://doi.org/10.1609/socs.v15i1.21761), Proceedings of the International Symposium on Combinatorial Search (SoCS) 15, 136-144, 2022.

<a id="ref-122"></a>[122] S. Mukherjee and M. Likhachev, [*GePA\*SE: Generalized edge-based parallel A\* for slow evaluations*](https://doi.org/10.1609/socs.v16i1.27295), Proceedings of the International Symposium on Combinatorial Search (SoCS) 16, 153-157, 2023.

<a id="ref-123"></a>[123] H. Yang, S. Mukherjee and M. Likhachev, [*A-ePA\*SE: Anytime edge-based parallel A\* for slow evaluations*](https://doi.org/10.1609/socs.v16i1.27297), Proceedings of the International Symposium on Combinatorial Search (SoCS) 16, 163-167, 2023.

<a id="ref-124"></a>[124] S. Mukherjee, S. Aine and M. Likhachev, [*MPLP: Massively parallelized lazy planning*](https://doi.org/10.1109/LRA.2022.3157544), IEEE Robotics and Automation Letters 7(3), 6067-6074, 2022.

<a id="ref-125"></a>[125] C. M. Dellin and S. S. Srinivasa, [*A unifying formalism for shortest path problems with expensive edge evaluations via lazy best-first search over paths with edge selectors*](https://doi.org/10.1609/icaps.v26i1.13788), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 26, 459-467, 2016.

<a id="ref-126"></a>[126] F. Agostinelli, S. McAleer, A. Shmakov and P. Baldi, [*Solving the Rubik's cube with deep reinforcement learning and search*](https://doi.org/10.1038/s42256-019-0070-z), Nature Machine Intelligence 1, 356-363, 2019.

<a id="ref-127"></a>[127] M. Evett, J. Hendler, A. Mahanti and D. Nau, [*PRA\*: massively parallel heuristic search*](https://doi.org/10.1006/jpdc.1995.1036), Journal of Parallel and Distributed Computing 25(2), 133-143, 1995.

<a id="ref-128"></a>[128] R. Zhou and E. A. Hansen, [*Parallel structured duplicate detection*](https://mlanthology.org/aaai/2007/zhou2007aaai-parallel), Proceedings of the AAAI Conference on Artificial Intelligence 22, 1217-1223, 2007.

<a id="ref-129"></a>[129] R. Zhou and E. A. Hansen, [*Breadth-first heuristic search*](https://doi.org/10.1016/j.artint.2005.12.002), Artificial Intelligence 170(4-5), 385-408, 2006.

<a id="ref-130"></a>[130] A. Felner, S. Kraus and R. E. Korf, [*KBFS: K-best-first search*](https://doi.org/10.1023/A:1024452529781), Annals of Mathematics and Artificial Intelligence 39(1-2), 19-39, 2003.

<a id="ref-131"></a>[131] J. W. Romein, A. Plaat, H. E. Bal and J. Schaeffer, [*Transposition table driven work scheduling in distributed search*](https://mlanthology.org/aaai/1999/romein1999aaai-transposition), Proceedings of the AAAI Conference on Artificial Intelligence 16, 725-731, 1999.

<a id="ref-132"></a>[132] U. K. Sarkar, P. P. Chakrabarti, S. Ghose and S. C. De Sarkar, [*Reducing reexpansions in iterative-deepening search by controlling cutoff bounds*](https://doi.org/10.1016/0004-3702(91)90100-X), Artificial Intelligence 50(2), 207-221, 1991.

<a id="ref-133"></a>[133] C. Bäckström and B. Nebel, [*Complexity results for SAS+ planning*](https://doi.org/10.1111/j.1467-8640.1995.tb00052.x), Computational Intelligence 11(4), 625-655, 1995.

<a id="ref-134"></a>[134] M. Helmert, [*The Fast Downward planning system*](https://doi.org/10.1613/jair.1705), Journal of Artificial Intelligence Research 26, 191-246, 2006.

<a id="ref-135"></a>[135] B. Bonet and H. Geffner, [*Planning as heuristic search*](https://doi.org/10.1016/S0004-3702(01)00108-4), Artificial Intelligence 129(1-2), 5-33, 2001.

<a id="ref-136"></a>[136] M. Helmert and C. Domshlak, [*Landmarks, critical paths and abstractions: what's the difference anyway?*](https://doi.org/10.1609/icaps.v19i1.13370), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 19, 162-169, 2009.

<a id="ref-137"></a>[137] S. Edelkamp, *Planning with pattern databases*, Proceedings of the European Conference on Planning (ECP), 13-24, 2001.

<a id="ref-138"></a>[138] Y. Jinnai and A. Fukunaga, [*Automated creation of efficient work distribution functions for parallel best-first search*](https://doi.org/10.1609/icaps.v26i1.13747), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 26, 184-192, 2016.

<a id="ref-139"></a>[139] R. Zhou and E. A. Hansen, [*Domain-independent structured duplicate detection*](https://cdn.aaai.org/AAAI/2006/AAAI06-170.pdf), Proceedings of the AAAI Conference on Artificial Intelligence 21, 1082-1087, 2006.

<a id="ref-140"></a>[140] M. Helmert, P. Haslum, J. Hoffmann and R. Nissim, [*Merge-and-shrink abstraction: a method for generating lower bounds in factored state spaces*](https://doi.org/10.1145/2559951), Journal of the ACM 61(3), 16:1-16:63, 2014.

<a id="ref-141"></a>[141] Y. Jinnai and A. Fukunaga, [*Abstract Zobrist hashing: an efficient work distribution method for parallel best-first search*](https://doi.org/10.1609/aaai.v30i1.10065), Proceedings of the AAAI Conference on Artificial Intelligence 30, 717-723, 2016.

<a id="ref-142"></a>[142] C. M. Fiduccia and R. M. Mattheyses, [*A linear-time heuristic for improving network partitions*](https://doi.org/10.1109/DAC.1982.1585498), Proceedings of the 19th Design Automation Conference, 175-181, 1982.

<a id="ref-143"></a>[143] S. Koenig and M. Likhachev, [*D\* Lite*](https://aaai.org/papers/00476-aaai02-072-d-lite/), Proceedings of the AAAI Conference on Artificial Intelligence (AAAI) 18, 476-483, 2002; and [*Fast replanning for navigation in unknown terrain*](https://doi.org/10.1109/TRO.2004.838026), IEEE Transactions on Robotics 21(3), 354-363, 2005.

<a id="ref-144"></a>[144] G. Ramalingam and T. Reps, [*An incremental algorithm for a generalization of the shortest-path problem*](https://doi.org/10.1006/jagm.1996.0046), Journal of Algorithms 21(2), 267-305, 1996.

<a id="ref-145"></a>[145] U. Meyer and P. Sanders, [*Δ-stepping: a parallelizable shortest path algorithm*](https://doi.org/10.1016/S0196-6774(03)00076-2), Journal of Algorithms 49(1), 114-152, 2003.

<a id="ref-146"></a>[146] A. H. Land and A. G. Doig, [*An automatic method of solving discrete programming problems*](https://doi.org/10.2307/1910129), Econometrica 28(3), 497-520, 1960.

<a id="ref-147"></a>[147] G. B. Dantzig, [*Discrete-variable extremum problems*](https://doi.org/10.1287/opre.5.2.266), Operations Research 5(2), 266-288, 1957.

<a id="ref-148"></a>[148] D. Pisinger, [*Where are the hard knapsack problems?*](https://doi.org/10.1016/j.cor.2004.03.002), Computers & Operations Research 32(9), 2271-2284, 2005.

<a id="ref-149"></a>[149] T.-H. Lai and S. Sahni, [*Anomalies in parallel branch-and-bound algorithms*](https://doi.org/10.1145/358080.358103), Communications of the ACM 27(6), 594-602, 1984.

<a id="ref-150"></a>[150] W. W. Johnson and W. E. Story, [*Notes on the "15" Puzzle*](https://doi.org/10.2307/2369492), American Journal of Mathematics 2(4), 397-404, 1879.

<a id="ref-151"></a>[151] D. Lemire, [*Fast random integer generation in an interval*](https://doi.org/10.1145/3230636), ACM Transactions on Modeling and Computer Simulation 29(1), 1-12, 2019.

<a id="ref-152"></a>[152] A. L. Zobrist, *A new hashing method with application for game playing*, Technical Report 88, Computer Sciences Department, University of Wisconsin, 1970; reprinted in [ICGA Journal 13(2), 69-73, 1990](https://doi.org/10.3233/ICG-1990-13203).

<a id="ref-153"></a>[153] V. Kumar, K. Ramesh and V. N. Rao, [*Parallel best-first search of state-space graphs: a summary of results*](https://cdn.aaai.org/AAAI/1988/AAAI88-022.pdf), Proceedings of the AAAI Conference on Artificial Intelligence 7, 122-127, 1988.

<a id="ref-154"></a>[154] R. M. Karp and Y. Zhang, [*Randomized parallel algorithms for backtrack search and branch-and-bound computation*](https://doi.org/10.1145/174130.174145), Journal of the ACM 40(3), 765-789, 1993.

<a id="ref-155"></a>[155] K. B. Irani and Y. Shih, *Parallel A\* and AO\* algorithms: an optimality criterion and performance evaluation*, Proceedings of the International Conference on Parallel Processing (ICPP), 274-277, 1986.

<a id="ref-156"></a>[156] R. E. Korf and P. Schultze, [*Large-scale parallel breadth-first search*](https://cdn.aaai.org/AAAI/2005/AAAI05-219.pdf), Proceedings of the AAAI Conference on Artificial Intelligence 20, 1380-1385, 2005.

<a id="ref-157"></a>[157] D. E. Knuth, [*The Art of Computer Programming, Volume 3: Sorting and Searching*](https://www-cs-faculty.stanford.edu/~knuth/taocp.html), 2nd edition, Addison-Wesley, 1998.

<a id="ref-158"></a>[158] D. B. Johnson, [*Priority queues with update and finding minimum spanning trees*](https://doi.org/10.1016/0020-0190(75)90001-0), Information Processing Letters 4(3), 53-57, 1975.

<a id="ref-159"></a>[159] D. R. Hanson, [*Fast allocation and deallocation of memory based on object lifetimes*](https://doi.org/10.1002/spe.4380200104), Software: Practice and Experience 20(1), 5-12, 1990.

<a id="ref-160"></a>[160] R. K. Ahuja, K. Mehlhorn, J. B. Orlin and R. E. Tarjan, [*Faster algorithms for the shortest path problem*](https://doi.org/10.1145/77600.77615), Journal of the ACM 37(2), 213-223, 1990.

<a id="ref-161"></a>[161] A. Reinefeld and T. A. Marsland, [*Enhanced iterative-deepening search*](https://doi.org/10.1109/34.297950), IEEE Transactions on Pattern Analysis and Machine Intelligence 16(7), 701-710, 1994.

<a id="ref-162"></a>[162] T. Miura and T. Ishida, [*Stochastic node caching for memory-bounded search*](https://doi.org/10.1002/(SICI)1520-684X(199902)30:2<57::AID-SCJ7>3.0.CO;2-N), Systems and Computers in Japan 30(2), 57-65, 1999.

<a id="ref-163"></a>[163] R. E. Bryant, [*Graph-based algorithms for Boolean function manipulation*](https://doi.org/10.1109/TC.1986.1676819), IEEE Transactions on Computers C-35(8), 677-691, 1986.

<a id="ref-164"></a>[164] Y. Jinnai, *Introduction to heuristic search* (in Japanese), lecture notes, 175 pages, version of 9 December 2023, available from <https://jinnaiyuu.github.io/>.

<a id="ref-165"></a>[165] N. R. Sturtevant, [*HOG2: Hierarchical Open Graph*](https://github.com/MovingAILab/hog2), software, Moving AI Lab, University of Denver.

<a id="ref-166"></a>[166] E. L. Lawler, [*The quadratic assignment problem*](https://doi.org/10.1287/mnsc.9.4.586), Management Science 9(4), 586-599, 1963.

<a id="ref-167"></a>[167] A. Felner, U. Zahavi, J. Schaeffer and R. C. Holte, *Dual lookups in pattern databases*, Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI) 19, 103-108, 2005.

<a id="ref-168"></a>[168] R. Nissim, J. Hoffmann and M. Helmert, *Computing perfect heuristics in polynomial time: on bisimulation and merge-and-shrink abstraction in optimal planning*, Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI) 22, 1983-1990, 2011.

<a id="ref-169"></a>[169] A. R. Karlin, M. S. Manasse, L. Rudolph and D. D. Sleator, [*Competitive snoopy caching*](https://doi.org/10.1007/BF01762111), Algorithmica 3(1-4), 79-119, 1988.

<a id="ref-170"></a>[170] N. J. Higham, [*Accuracy and Stability of Numerical Algorithms*](https://doi.org/10.1137/1.9780898718027), 2nd edition, SIAM, 2002.

<a id="ref-171"></a>[171] B. T. Lowerre, *The HARPY speech recognition system*, PhD thesis, Carnegie Mellon University, 1976.

<a id="ref-172"></a>[172] H. Kociemba, [*kociemba.org/cube.htm*](https://kociemba.org/cube.htm), web pages on the two-phase algorithm for Rubik's cube and its cubie model, consulted in November 2026.

<a id="ref-173"></a>[173] E. Keyder and H. Geffner, [*Heuristics for planning with action costs revisited*](https://doi.org/10.3233/978-1-58603-891-5-588), Proceedings of the European Conference on Artificial Intelligence (ECAI), Frontiers in Artificial Intelligence and Applications 178, 588-592, 2008.

<a id="ref-174"></a>[174] D. S. Johnson and M. A. Trick (editors), [*Cliques, Coloring, and Satisfiability: Second DIMACS Implementation Challenge*](https://doi.org/10.1090/dimacs/026), DIMACS Series in Discrete Mathematics and Theoretical Computer Science 26, American Mathematical Society, 1996.

<a id="ref-175"></a>[175] C. Bron and J. Kerbosch, [*Algorithm 457: finding all cliques of an undirected graph*](https://doi.org/10.1145/362342.362367), Communications of the ACM 16(9), 575-577, 1973.

<a id="ref-176"></a>[176] T. C. Koopmans and M. Beckmann, [*Assignment problems and the location of economic activities*](https://doi.org/10.2307/1907742), Econometrica 25(1), 53-76, 1957.

<a id="ref-177"></a>[177] H. W. Kuhn, [*The Hungarian method for the assignment problem*](https://doi.org/10.1002/nav.3800020109), Naval Research Logistics Quarterly 2(1-2), 83-97, 1955.

<a id="ref-178"></a>[178] S. M. Johnson, [*Optimal two- and three-stage production schedules with setup times included*](https://doi.org/10.1002/nav.3800010110), Naval Research Logistics Quarterly 1(1), 61-68, 1954.

<a id="ref-179"></a>[179] National Institute of Standards and Technology, [*Secure Hash Standard (SHS)*](https://doi.org/10.6028/NIST.FIPS.180-4), Federal Information Processing Standards Publication 180-4, 2015.

<a id="ref-180"></a>[180] L. Mandow and J. L. Pérez de la Cruz, [*Multiobjective A\* search with consistent heuristics*](https://doi.org/10.1145/1754399.1754400), Journal of the ACM 57(5), 1-25, 2010.

<a id="ref-181"></a>[181] C. Hernández, W. Yeoh, J. A. Baier, H. Zhang, L. Suazo, S. Koenig and O. Salzman, [*Simple and efficient bi-objective search algorithms via fast dominance checks*](https://doi.org/10.1016/j.artint.2022.103807), Artificial Intelligence 314, 103807, 2023.

<a id="ref-182"></a>[182] Z. Ren, R. Zhan, S. Rathinam, M. Likhachev and H. Choset, [*Enhanced multi-objective A\* using balanced binary search trees*](https://doi.org/10.1609/socs.v15i1.21764), Proceedings of the International Symposium on Combinatorial Search (SoCS) 15, 162-170, 2022.

<a id="ref-183"></a>[183] C. Hernández, W. Yeoh, J. A. Baier, A. Felner, O. Salzman, H. Zhang, S.-H. Chan and S. Koenig, [*Multi-objective search via lazy and efficient dominance checks*](https://doi.org/10.24963/ijcai.2023/850), Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI) 32, 7223-7230, 2023.

<a id="ref-184"></a>[184] S. Ahmadi, N. R. Sturtevant, A. Raith, D. Harabor and M. Jalili, [*Parallelizing multi-objective A\* search*](https://doi.org/10.1609/icaps.v35i1.36109), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 35, 131-139, 2025.

<a id="ref-185"></a>[185] F.-J. Pulido, L. Mandow and J. L. Pérez de la Cruz, [*Dimensionality reduction in multiobjective shortest path search*](https://doi.org/10.1016/j.cor.2015.05.007), Computers & Operations Research 64, 60-70, 2015.

<a id="ref-186"></a>[186] P. Sanders and L. Mandow, [*Parallel label-setting multi-objective shortest path search*](https://doi.org/10.1109/IPDPS.2013.89), Proceedings of the IEEE International Symposium on Parallel and Distributed Processing (IPDPS) 27, 215-224, 2013.

<a id="ref-187"></a>[187] X. Xu, N. Zhang, L. Qian, X. Liu, J. Wu and H. Tang, [*Asynchronous parallel search for exact multi-objective shortest paths with versioned frontier snapshots and indexed dominance pruning*](https://arxiv.org/abs/2609.11944), arXiv:2609.11944, 2026.

<a id="ref-188"></a>[188] P. Maristany de las Casas, L. Kraus, A. Sedeño-Noda and R. Borndörfer, [*Targeted multiobjective Dijkstra algorithm*](https://doi.org/10.1002/net.22174), Networks 82(3), 277-298, 2023.

<a id="ref-189"></a>[189] P. M. Fenwick, [*A new data structure for cumulative frequency tables*](https://doi.org/10.1002/spe.4380240306), Software: Practice and Experience 24(3), 327-336, 1994.

<a id="ref-190"></a>[190] J. R. Burch, E. M. Clarke, K. L. McMillan, D. L. Dill and L. J. Hwang, [*Symbolic model checking: 10^20 states and beyond*](https://doi.org/10.1016/0890-5401(92)90017-A), Information and Computation 98(2), 142-170, 1992.

<a id="ref-191"></a>[191] S. Edelkamp and F. Reffel, [*OBDDs in heuristic search*](https://doi.org/10.1007/BFb0095430), KI-98: Advances in Artificial Intelligence, Lecture Notes in Computer Science 1504, 81-92, 1998.

<a id="ref-192"></a>[192] R. M. Jensen, M. M. Veloso and R. E. Bryant, [*State-set branching: Leveraging BDDs for heuristic search*](https://doi.org/10.1016/j.artint.2007.05.009), Artificial Intelligence 172(2-3), 103-139, 2008.

<a id="ref-193"></a>[193] Á. Torralba, V. Alcázar, P. Kissmann and S. Edelkamp, [*Efficient symbolic search for cost-optimal planning*](https://doi.org/10.1016/j.artint.2016.10.001), Artificial Intelligence 242, 52-79, 2017.

<a id="ref-194"></a>[194] T. van Dijk and J. van de Pol, [*Sylvan: multi-core framework for decision diagrams*](https://doi.org/10.1007/s10009-016-0433-2), International Journal on Software Tools for Technology Transfer 19(6), 675-696, 2017.

<a id="ref-195"></a>[195] D. Speck, R. Mattmüller and B. Nebel, [*Symbolic top-k planning*](https://doi.org/10.1609/aaai.v34i06.6552), Proceedings of the AAAI Conference on Artificial Intelligence 34, 9967-9974, 2020.

<a id="ref-196"></a>[196] S. Edelkamp and P. Kissmann, [*Optimal symbolic planning with action costs and preferences*](https://www.ijcai.org/Proceedings/09/Papers/282.pdf), Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI), 1690-1695, 2009.

<a id="ref-197"></a>[197] F. Somenzi, [*CUDD: CU Decision Diagram package, release 3.0.0*](https://github.com/cuddorg/cudd), University of Colorado at Boulder, 2015.

<a id="ref-198"></a>[198] Á. Torralba, V. Alcázar, D. Borrajo, P. Kissmann and S. Edelkamp, [*SymBA\*: A symbolic bidirectional A\* planner*](https://people.cs.aau.dk/~alto/papers/Planner-SymBA14.pdf), The 2014 International Planning Competition: Description of Planners, 105-109, 2014.

<a id="ref-199"></a>[199] A. Felner and N. Ofek, [*Combining perimeter search and pattern database abstractions*](https://doi.org/10.1007/978-3-540-73580-9_14), Abstraction, Reformulation, and Approximation (SARA), Lecture Notes in Computer Science 4612, 155-168, 2007.

<a id="ref-200"></a>[200] J. Seipp and M. Helmert, [*Counterexample-guided Cartesian abstraction refinement*](https://doi.org/10.1609/icaps.v23i1.13605), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 23, 347-351, 2013.

<a id="ref-201"></a>[201] J. Seipp and M. Helmert, [*Counterexample-guided Cartesian abstraction refinement for classical planning*](https://doi.org/10.1613/jair.1.11217), Journal of Artificial Intelligence Research 62, 535-577, 2018.

<a id="ref-202"></a>[202] J. Seipp and M. Helmert, [*Diverse and additive Cartesian abstraction heuristics*](https://doi.org/10.1609/icaps.v24i1.13639), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 24, 289-297, 2014.

<a id="ref-203"></a>[203] P. Ferragina, [*Pearls of Algorithm Engineering*](https://doi.org/10.1017/9781009128933), Cambridge University Press, 2023.

<a id="ref-204"></a>[204] P. Elias, [*Efficient storage and retrieval by content and address of static files*](https://doi.org/10.1145/321812.321820), Journal of the ACM 21(2), 246-260, 1974.

<a id="ref-205"></a>[205] E. W. Myers, [*An applicative random-access stack*](https://doi.org/10.1016/0020-0190(83)90106-0), Information Processing Letters 17(5), 241-248, 1983.

<a id="ref-206"></a>[206] P. Prosser, [*Exact algorithms for maximum clique: a computational study*](https://doi.org/10.3390/a5040545), Algorithms 5(4), 545-587, 2012.

<a id="ref-207"></a>[207] E. Tomita, Y. Sutani, T. Higashi, S. Takahashi and M. Wakatsuki, [*A simple and faster branch-and-bound algorithm for finding a maximum clique with computational experiments*](https://doi.org/10.1587/transinf.E96.D.1286), IEICE Transactions on Information and Systems E96-D(6), 1286-1298, 2013.

<a id="ref-208"></a>[208] J. Gmys, M. Mezmaz, N. Melab and D. Tuyttens, [*A computationally efficient branch-and-bound algorithm for the permutation flow-shop scheduling problem*](https://doi.org/10.1016/j.ejor.2020.01.039), European Journal of Operational Research 284(3), 814-833, 2020.

<a id="ref-209"></a>[209] J. Gmys, [*Exactly solving hard permutation flowshop scheduling problems on peta-scale GPU-accelerated supercomputers*](https://doi.org/10.1287/ijoc.2022.1193), INFORMS Journal on Computing 34(5), 2502-2522, 2022.

<a id="ref-210"></a>[210] S. Martello and P. Toth, [*An upper bound for the zero-one knapsack problem and a branch and bound algorithm*](https://doi.org/10.1016/0377-2217(77)90024-8), European Journal of Operational Research 1(3), 169-175, 1977.

<a id="ref-211"></a>[211] P. San Segundo, A. Nikolaev, M. Batsyn and P. M. Pardalos, [*Improved infra-chromatic bound for exact maximum clique search*](https://doi.org/10.15388/Informatica.2016.95), Informatica 27(2), 463-487, 2016.

<a id="ref-212"></a>[212] P. San Segundo, A. Nikolaev and M. Batsyn, [*Infra-chromatic bound for exact maximum clique search*](https://doi.org/10.1016/j.cor.2015.06.009), Computers & Operations Research 64, 293-303, 2015.

<a id="ref-213"></a>[213] C.-M. Li, Z. Fang and K. Xu, [*Combining MaxSAT reasoning and incremental upper bound for the maximum clique problem*](https://doi.org/10.1109/ICTAI.2013.143), Proceedings of the IEEE International Conference on Tools with Artificial Intelligence (ICTAI) 25, 939-946, 2013.

<a id="ref-214"></a>[214] C.-M. Li, H. Jiang and F. Manyà, [*On minimization of the number of branches in branch-and-bound algorithms for the maximum clique problem*](https://doi.org/10.1016/j.cor.2017.02.017), Computers & Operations Research 84, 1-15, 2017.

<a id="ref-215"></a>[215] P. San Segundo, F. Furini, D. Álvarez and P. M. Pardalos, [*CliSAT: a new exact algorithm for hard maximum clique problems*](https://doi.org/10.1016/j.ejor.2022.10.028), European Journal of Operational Research 307(3), 1008-1025, 2023.

<a id="ref-216"></a>[216] D. Tolpin, T. Beja, S. E. Shimony, A. Felner and E. Karpas, [*Towards rational deployment of multiple heuristics in A\**](https://www.ijcai.org/Abstract/13/106), Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI) 23, 674-680, 2013.

<a id="ref-217"></a>[217] P. Lauer and M. Fickert, [*Beating LM-cut with LM-cut: quick cutting and practical tie breaking for the precondition choice function*](https://icaps20subpages.icaps-conference.org/wp-content/uploads/2020/10/proceedings-2.pdf#page=13), Proceedings of the Workshop on Heuristics and Search for Domain-Independent Planning (HSDIP) 12, 9-15, 2020.

<a id="ref-218"></a>[218] Y. Alkhazraji, M. Wehrle, R. Mattmüller and M. Helmert, [*A stubborn set algorithm for optimal planning*](https://doi.org/10.3233/978-1-61499-098-7-891), Proceedings of the European Conference on Artificial Intelligence (ECAI) 20, 891-892, 2012.

<a id="ref-219"></a>[219] M. Wehrle and M. Helmert, [*Efficient stubborn sets: generalized algorithms and selection strategies*](https://doi.org/10.1609/icaps.v24i1.13638), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 24, 323-331, 2014.

<a id="ref-220"></a>[220] G. Röger, M. Helmert, J. Seipp and S. Sievers, [*An atom-centric perspective on stubborn sets*](https://doi.org/10.1609/socs.v11i1.18535), Proceedings of the Symposium on Combinatorial Search (SoCS) 11, 57-65, 2020.

<a id="ref-221"></a>[221] D. Pisinger, [*A minimal algorithm for the 0-1 knapsack problem*](https://doi.org/10.1287/opre.45.5.758), Operations Research 45(5), 758-767, 1997.

<a id="ref-222"></a>[222] T. Ibaraki, [*The power of dominance relations in branch-and-bound algorithms*](https://doi.org/10.1145/322003.322010), Journal of the ACM 24(2), 264-279, 1977.

<a id="ref-223"></a>[223] J. Seipp, T. Keller and M. Helmert, [*Saturated cost partitioning for optimal classical planning*](https://doi.org/10.1613/jair.1.11673), Journal of Artificial Intelligence Research 67, 129-167, 2020.

<a id="ref-224"></a>[224] F. Pommerening, M. Helmert, G. Röger and J. Seipp, [*From non-negative to general operator cost partitioning*](https://doi.org/10.1609/aaai.v29i1.9668), Proceedings of the AAAI Conference on Artificial Intelligence 29, 3335-3341, 2015.

<a id="ref-225"></a>[225] M. Katz and C. Domshlak, [*Optimal admissible composition of abstraction heuristics*](https://doi.org/10.1016/j.artint.2010.04.021), Artificial Intelligence 174(12-13), 767-798, 2010.

<a id="ref-226"></a>[226] N. Pochter, A. Zohar and J. S. Rosenschein, [*Exploiting problem symmetries in state-based planners*](https://doi.org/10.1609/aaai.v25i1.8014), Proceedings of the AAAI Conference on Artificial Intelligence 25, 1004-1009, 2011.

<a id="ref-227"></a>[227] C. Domshlak, M. Katz and A. Shleyfman, [*Enhanced symmetry breaking in cost-optimal planning as forward search*](https://doi.org/10.1609/icaps.v22i1.13531), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 22, 343-347, 2012.

<a id="ref-228"></a>[228] A. Shleyfman, M. Katz, M. Helmert, S. Sievers and M. Wehrle, [*Heuristics and symmetries in classical planning*](https://doi.org/10.1609/aaai.v29i1.9649), Proceedings of the AAAI Conference on Artificial Intelligence 29, 3371-3377, 2015.

<a id="ref-229"></a>[229] M. Wehrle, M. Helmert, A. Shleyfman and M. Katz, [*Integrating partial order reduction and symmetry elimination for cost-optimal classical planning*](https://www.ijcai.org/Abstract/15/244), Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI) 24, 1712-1718, 2015.

<a id="ref-230"></a>[230] T. Junttila and P. Kaski, [*Engineering an efficient canonical labeling tool for large and sparse graphs*](https://doi.org/10.1137/1.9781611972870.13), Proceedings of the Workshop on Algorithm Engineering and Experiments (ALENEX), 135-149, 2007.

<a id="ref-231"></a>[231] M. Williams, P. Sanders and R. Dementiev, [*Engineering MultiQueues: fast relaxed concurrent priority queues*](https://doi.org/10.4230/LIPIcs.ESA.2021.81), Proceedings of the 29th Annual European Symposium on Algorithms (ESA), LIPIcs 204, 81:1-81:17, 2021.

<a id="ref-232"></a>[232] A. V. Aho, J. E. Hopcroft and J. D. Ullman, *The Design and Analysis of Computer Algorithms*, Addison-Wesley, 1974.

<a id="ref-233"></a>[233] P. Haslum, A. Botea, M. Helmert, B. Bonet and S. Koenig, [*Domain-independent construction of pattern database heuristics for cost-optimal planning*](https://mlanthology.org/aaai/2007/haslum2007aaai-domain), Proceedings of the AAAI Conference on Artificial Intelligence 22, 1007-1012, 2007.

<a id="ref-234"></a>[234] F. Pommerening, G. Röger and M. Helmert, [*Getting the most out of pattern databases for classical planning*](https://www.ijcai.org/proceedings/2013/347), Proceedings of the International Joint Conference on Artificial Intelligence (IJCAI) 23, 2357-2363, 2013.

<a id="ref-235"></a>[235] X. Sun, S. Koenig and W. Yeoh, [*Generalized Adaptive A\**](https://doi.org/10.65109/bksv3913), Proceedings of the International Conference on Autonomous Agents and Multiagent Systems (AAMAS) 7, 469-476, 2008.
