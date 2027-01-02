# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- SearchStats::frozen, the first expansions of a state in an episode of
  HDLPAStar that are underconsistent, of a first key at most B + k_m at
  the end of the episode, and whose state ends it with g not above that of
  its start, i.e., the raises undone that phase 1 makes below a state whose
  lowering is frozen, which LPA* never makes; and matched, excess_beyond,
  excess_reexpanded and excess_lowered, which with aborted_work and frozen
  split the expansions of an episode exactly, each expansion in one class
  by a fixed order: a repair stopped, a first key above B + k_m, a
  reexpansion other than the lowering after a raise kept, a raise undone,
  a first overconsistent expansion whose state ends with g not below that
  of its start, and the expansions that LPA* makes too (matched). With one
  worker and a repair within its budget every expansion is matched and
  matched equals the expansions of LPAStar; with more, the count of LPAStar
  depends on the interleaving and needs its run. No expansion changes.
  AStarBench --domain lpaworld prints the five after the column inlined
  (campaign.py still reads the lines without them), and the test hdlpa
  checks the partition in every episode, that frozen is 0 with one worker
  and with restarts only, matched against LPAStar with one worker, and the
  split on the count to infinity of Example 6.23

- HDLPAOptions::inline_work: each episode of HDLPAStar starts on the
  thread that calls solve(), which applies the changes of all the workers
  and expands up to inline_work states, the eligible one of least key in U
  over the workers, with every message applied at once by its receiver; an
  episode with no state left eligible ends there with no thread, barrier or
  message, and otherwise the workers go on at the stage that the first
  barrier would have chosen. 0 (off) by default. The counter inlined of
  SearchStats gives the expansions of this start, which expanded_by leaves
  out, and max_raises() and the audit count the raises of phase 1 from the
  handover; AStarBench --domain lpaworld takes --inline and prints the
  column inlined, adding it to the critical path. The manual proves that
  the episode ends as before (Lemma 6.32), and the test hdlpa-thread runs
  0, 16 and all the expansions inline against A* and hands the count to
  infinity of Example 6.23 over after its first raise

- LPAStar and DStarLite take, as a third argument of the constructor, the
  IncrementalOptions of HDLPAStar, which move to LPAStar.h with the
  policy (detail::incremental_reopt) and the key in U and the eligibility
  of Ties::deep (detail::lpa_queue_key() and lpa_eligible()), which both
  searches call: before each solve() but the first the search restarts
  when the policy says so, a repair that expands more than beta times the
  mean of the searches from scratch is stopped at that expansion and
  restarted, and Ties::deep orders the overconsistent states as A*; the
  counters restarts, aborts, aborted_work, heads and head_place are those
  of HDLPAStar. Without them, or with Policy::repair and Ties::lpa, LPAStar
  repairs as before. The rules of the workers (freeze and Freeze, window,
  coalesce, audit) are fields of HDLPAOptions. AStarBench --domain
  lpaworld runs the two searches with the options of hdlpa as --algo
  lpa-same and dstarlite-same, which dynamic.sh adds to the competitors;
  the test lpa checks the expansions of Policy::repair with Ties::lpa
  equal to those of LPA*, the restarts with Ties::deep within 1.05 times
  A*, the repairs over budget and D* Lite with a robot that walks

- SearchStats::aborted_work, beyond, heads and head_place, which split the
  work of an episode of HDLPAStar: the expansions of the repair stopped by
  its budget (0 if none), those whose first key, when expanded, exceeds
  B + k_m with the B of the end of the episode (0 with one worker), the
  changes that matter and the mean of the buckets of their heads between
  the start (0) and the goal (7); no expansion changes. AStarBench --domain
  lpaworld prints them after the column aborted, and the test hdlpa checks
  that beyond is 0 with one worker and that aborted_work is 0 exactly when
  aborts is

- projection() and causal_graph() (CostPartitioning.h) on a
  ConditionalFactoredDomain, which projection() refused: at an abstract
  state a conditional effect on the pattern is false, sure or open (a fact
  of its condition outside the pattern and outside the precondition), the
  effects on a variable are taken in their order, the unconditional ones
  first and the last that holds counting, and the operator has a
  transition to each abstract state of the product of the values that they
  leave, so that a move of the domain is always one of its transitions and
  an operator may have several from one abstract state; the saturated
  costs, the maximum over all the transitions of a label, and the cost
  partitionings need no change. The condition variables of an effect are
  precondition arcs of the causal graph, and so give the interesting
  patterns that join them to the variable of the effect. The concept
  ConditionalFactoredDomain states the order of the effects; the Cartesian
  abstractions still refuse such a domain. The case cond-projection checks
  a task of lamps with h* = 7 by hand, and on it and on 300 random tasks
  every projection against a reference written apart, every move among
  its transitions, and the saturated cost partitionings of 4 orders
  admissible and consistent against h*; section 5.17 of the manual
  (Proposition 5.30) proves it

- GAAStar (GAAStar.h), the Generalized Adaptive A* of Sun, Koenig and Yeoh
  (AAMAS 2008): each solve() is a search of AStar, kept with its structures,
  from the initial state that the Domain has then, with the heuristic
  learned by the searches before, h( s ) <- max{ h( s ) , C - g( s ) } on
  the states expanded by a search of cost C, recorded by its observer; a
  decrease of a cost and a goal added, told by edge_changed(),
  goal_changed(), take_events() or the typed modifications of an
  observable Domain, are repaired before the next search by the
  consistency procedure of the paper (a Dijkstra on the predecessors by h,
  over the states that have learned a value only), while the rises, the
  goals removed and the moves of the start need nothing, so that h stays
  consistent and admissible (Theorem 1 of the paper); ADS::mod::Rebuilt and
  restart() forget what was learned. SearchStats::relaxes counts the h
  lowered by the procedure. AStarBench runs it as --algo gaa of --domain
  lpaworld, with the start fixed or the robot, and tools/bench/dynamic.sh
  next to the other incremental searches. The test lpa checks it against
  A* from scratch on the gridworlds of figures 8 and 9 of Koenig, Likhachev
  and Furcy (fewer expansions than A*), on 600 random digraphs whose arcs
  and goals change and on a robot that walks, the heuristic learned
  consistent on every arc after each episode, and the 8-puzzle with no
  change; section 6.8 of the manual describes it and argues its
  consistency

- searches< E ... > (Factory.h), the list of the searches that
  search_by_name(), run_by_name() and search_names() take for a Domain,
  as their new template parameter (domain_searches, all of them, by
  default), so that a program compiles only the searches it names: the
  entries AStarEntry, BreadthFirstEntry, IDAStarEntry, RBFSEntry,
  FringeEntry, HDAStarEntry, SPAStarEntry, MQAStarEntry, SafePBNFEntry
  and TDSEntry are no longer in the namespace detail. TraceSearch and
  PDBBench compile their searches once per Domain, in the units
  TraceSearchPart.cpp and PDBBenchPart.cpp over the lists
  TraceSearchDomains.h and PDBBenchDomains.h, as AStarBench does. The
  case factory-list of the tester; section 1.6 of
  the manual

- `CITATION.cff`, with which GitHub shows how to cite the repository
  (APA and BibTeX); its `version` and `date-released` are those of the
  last release [see the release in `packaging/README.md`]

- diversify() (CostPartitioning.h), the diverse orders of the saturated
  cost partitionings of the abstractions of a store, already built, under
  a cost function (Seipp, Keller and Helmert, JAIR 2020): for each state
  drawn, the greedy order at its abstract states improved by
  hill_climb_order(), whose neighbours swap two positions, the first
  better one taken and the costs left by the positions before the swap
  carried along the scan; the first order is that of the initial state,
  then the order of each further state is added only if it raises the
  value of the store at one of the samples (DiverseOrders), drawn once by
  a callable from the value of the first order (e.g., random_walk_state()).
  DiverseOrdersOptions bounds the samples (1000), the orders kept, the
  candidates (100), the seconds, the bytes of the tables and each climb,
  with no time limit by default, so that a seed gives the same orders;
  DiverseOrdersReport counts the orders tried and kept, the neighbours,
  the bytes and the seconds. The test diverse-orders checks the climb
  against the greedy order and the best of the 6 orders of the 8-puzzle
  3-3-2, the seeds, the budgets, the admissibility and the consistency on
  all its states, the 15-puzzle on the 100 instances of Korf and three
  abstractions of Rubik's cube on the cubes within 4 moves

- interesting_patterns() (CostPartitioning.h), the interesting patterns of
  a FactoredDomain of Pommerening, Röger and Helmert (IJCAI 2013), given
  its causal graph and its goal variables as arguments: the goal variables,
  then each pattern extended by a variable that an arc links to it, kept
  if within PatternOptions::max_states abstract states (2^20 by default)
  and max_total in all (2^24), weakly connected and with each variable
  reaching a goal variable of the pattern by precondition arcs, up to
  max_size variables (2); causal_graph() gives the precondition and effect
  arcs of the operators (CausalGraph), and an overload takes them and the
  goal from the domain. The test patterns checks a small task, the caps,
  and the 28 SAS+ tasks of the data against a reference written apart

- random_walk_state() (CostPartitioning.h), the state at the end of a
  random walk from an initial state over the successors that a callable
  lists, or over those of a Domain, each step to a successor drawn
  uniformly, the length drawn from the binomial distribution of mean
  walk_length( h0 , mean_cost ) = ceil( h0 / mean cost ) as in Haslum et
  al. (AAAI 2007); a state with no successor, or a dead end by a given
  predicate, sends the walk back to the initial state. The draws read the
  words of a 64-bit generator, so that a seed gives the same walks on every
  platform; they are the sample states of the diverse orders. The test
  random-walk checks the lengths, the seeds and the returns on a chain and
  the walks on the 8-puzzle

- SearchOptions::batch_heuristic, false by default: AStar and HDAStar on a
  BatchHeuristicDomain compute the heuristic of the new successors of an
  expansion in one call of heuristic_batch(). AStar looks the successors up
  in CLOSED first and evaluates the states not found, each once and
  without those cut by their g alone in BoundMode::prove; HDAStar does so
  on a DeferredDomain for each inbox and for the successors that a worker
  keeps, and on another Domain for the successors of an expansion before
  it sends them. With the same values of the heuristic, the expansions,
  the path and the counters are those without the option (for HDAStar,
  with one worker); the lazy A* ignores it. On a DeadEndDomain,
  heuristic_batch() gives infinite_cost() for a dead end, and
  DeadEndPruningDomain forwards heuristic_batch(), infinite on a dead end
  of its store, so that BatchAStar now uses it on such a wrapper of a
  BatchHeuristicDomain. The test batch-children checks one call per
  expansion with its new successors, and the counters against the
  per-child evaluation for AStar (also in the proving mode, with the
  exhaustive termination and with dead ends) and HDAStar on 1 and 4
  threads

- ObjectBlocks (ObjectBlocks.h), the exact canonical state of a state under
  the exchanges of interchangeable objects: an ObjectBlock holds the rows of
  variables of its objects and the reference variables whose values name
  them, and when the blocks form a forest (one reference variable per row
  at most, no cycle among the blocks) canonical() sorts the objects by the
  canonical form of trees of Aho, Hopcroft and Ullman, bottom-up, and
  gives the permutation of each block. PlanningOptions::blocks makes the
  states of Planning canonical under them, with or without the generators,
  which then descend from the canonical state of the blocks and are dropped
  if they lie in their group; the constructor checks each exchange of two
  adjacent objects by is_symmetry(), and plan() composes the permutations.
  find_object_blocks() finds the blocks of a task from the names of its
  values. AStarBench takes --sym blocks and --sym all; with --sym off and
  on the counters do not change. The test planning-blocks checks the
  exactness on all the states of gripper-01, the orbit space search on
  gripper-01 to gripper-04 and on a task like childsnack, and the
  refusals, and planning-thread HDA* on the orbits of the blocks

- SearchOptions::time_limit, the seconds after which a search stops with
  the new Status::time_limit (0, the default, for no limit), and
  set_stop( const std::atomic< bool > * ) on every search, a flag by which
  another thread stops it with the same status, as BBOptions::time_limit
  and BranchAndBoundSearch::set_stop() for the branch-and-bound. The
  searches test their limits through detail::SearchBudget, which takes the
  place of the tests of the node limit written in each search, reads the
  clock and the flag once every 256 tests (in each worker of a parallel
  search) and with no time limit and no flag is the test of the node limit
  alone, so that the counters do not change. MOSearchOptions takes
  time_limit as well. PortfolioStep::seconds bounds the time of a step,
  the new last argument of the constructor of PortfolioSearch that of all
  the steps, and a step that ends at its time limit is followed by the next
  one as one that ends at its node limit; IteratedOptions::time_limit bounds
  the phases of an IteratedSearch together. The test time-limit checks
  every scheme of AStarScheme, the greedy, IDA* and bidirectional searches,
  the iterated search and the portfolio on a grid that none can finish in
  0.05 s, the stop flag set by another thread, and the counters with no
  limit reached

- PortfolioSearch (PortfolioSearch.h), a list of PortfolioStep, each a
  search of a view of the same graph given the cost U of the best path
  found by the steps before it: greedy_step() of a GreedySearch, whose
  bound is lowered to U, iterated_step() of an IteratedSearch, and
  scheme_step() of a scheme of AStarScheme in BoundMode::prove with
  upper_bound lowered to U, optimal with the weight 1. solve() keeps the
  cheapest path and stops at the first step that proves it optimal (by
  Status::bound_optimal, or an optimal step that returns a path or
  unsolvable), summing the counters, and outcomes() gives the status, the
  cost and the counters of each step. IteratedOptions::bound gives an
  IteratedSearch the cost of a path known before its first phase
  (infinite by default), and add_counters() sums the counters of the
  searches of IteratedSearch and PortfolioSearch. The test portfolio
  checks GBFS and weighted A* followed by astar, batch, hda and farm, a
  deferred view, an iterated step, a known U, the node limit and the
  refusals

- ExactCheapHeuristicDomain, a Domain whose cheap_estimate( s ) gives the
  cheap heuristic in a CheapEstimate with a flag exact, true when the value
  is heuristic_or_dead( s ) itself; the lazy A* of AStar and HDAStar
  (SearchOptions::lazy_heuristic) then stores the state with that value
  and does not compute its heuristic at the selection. The free function
  cheap_estimate() gives cheap_heuristic() not exact for the other Domains,
  which are unchanged, and DeadEndPruningDomain forwards the member, exact
  and infinite on a dead end of its store. The test exact-cheap checks
  that no exact state is evaluated, the expansions of A* and HDA* and the
  forwarding

- SearchOptions::bound_mode, BoundMode::enumerate by default (the
  exhaustive termination of upper_bound, as before) or BoundMode::prove,
  in which upper_bound U is the cost of a path that the caller holds:
  AStar, BatchAStar, HDAStar and FarmAStar prune every node of
  g + h >= U (with real costs, of g + h >= U less the slack of
  cost_tolerance), the successors of g >= U before they are looked up in
  CLOSED and, on a DeferredDomain, before their heuristic is computed, and
  return either an optimal path cheaper than U or the new status
  Status::bound_optimal, with no path and the cost U; if h( s0 ) >= U
  nothing is expanded. The tie gaps are refused in this mode, AStar takes
  a weight above 1 but not the duplicate dropping, and the other three
  take the weight 1 only. AStarFeature::prove marks the schemes astar,
  batch, hda, farm and kbfs, and the others refuse the mode. The test
  bound-prove checks every scheme on grids of integer and real costs
  against Dijkstra's algorithm, and astar-scheme the new feature

- BasicParallelBBOptions::adaptive_granularity (false by default) and
  adaptive_task_ms (10 by default, taken in [0.01 , 10^4]): each worker of
  the budget skeleton sets its budget, and each worker of the
  depth-bounded one its spawn depth, from the time of an evaluation that
  it measures by BBGrain, with a clock read after its first evaluation,
  after 8 more and then every 64, so that a task takes about
  adaptive_task_ms; the counts then depend on the timing, and the other
  searches, the deterministic one included, ignore the option.
  BBStats::grain holds the largest last budget, or spawn depth. The test
  bb-grain checks that without the option nothing changes and that with
  it the grain moves toward the target on trees of slow and of fast nodes

- BasicParallelBBOptions::share_deterministic (false by default), with
  which the deterministic search calls share( n ) at its hand-offs: before
  each round, each worker shares the nodes that it produced and that go to
  another worker, and the evaluations wait at a second barrier; the
  outcome is then the same at each run with the same workers and round,
  but it may depend on them, while the default keeps it independent of the
  workers. BBQueue keeps, if given, the worker that pushed each node, which
  pop() gives back. The test bb-share checks that the calls are made only
  by the producers of the nodes that go to other workers, and that 10 runs
  are the same

- the Executor of parallel_branch_and_bound() runs also the racers of a
  race, which racing_branch_and_bound() takes as its last argument, and
  IncrementalBranchAndBound passes the Executor of set_executor() to its
  searches, so that its repairs, races and searches share one set of
  threads; an Executor with fewer threads than the workers of the scheme
  or than the settings of the race is refused with std::invalid_argument
  before any search starts, and without one nothing changes.
  BranchAndBoundBench with --executor once builds its Executor with as
  many threads as the settings of --race, if more. The test bb-executor
  lends one Executor to 100 searches and races and to 100 incremental
  solves, and checks them against searches on threads of their own

- the flag error and the code error_code of BasicEvaluation, by which an
  evaluation fails without an exception: every B&B search (the sequential
  one, the named schemes, the farm, the race, the checkpoints, the
  incremental search, MPI and the MPI hubs) stops as for an exception,
  each worker reading the stop before its next node, and returns the
  incumbent with the new status aborted of BBStatus, the first failure in
  BBSolution::error (a BBError with the node, its depth, the code and the
  worker or rank) and bound_proven() false; the first failure is that of
  the first node of the round in the deterministic search and that of the
  least rank over MPI, sent to every process. The tests bb-abort and
  bb-abort-mpi check the status, the failure, the end and that the search
  stops early, with 1 and 4 workers

- share( n ) of the evaluator of a B&B, optional, which the parallel
  searches call just before they put an open node where another worker
  may take it, so that an evaluator whose state is expensive to rebuild
  attaches to the node what the receiver needs: the shared queue, the
  distributed queues, the MultiQueue and the farm on each child that may
  go to another worker, the affinity on each node moved to the pool (with
  lazy children the parent that goes with it), the depth-bounded and the
  ordered skeletons on each task, the SelfSplit on each node of the split
  that goes to a worker other than 0; never with one worker, nor in the
  sequential, the deterministic and the MPI searches. The option
  share_depth of BasicParallelBBOptions (0, i.e., no call, by default)
  shares the frames above that depth in the stack stealing and the budget
  skeletons, and the nodes above it pushed by the work stealing, whose
  steals come later. The tests bb-share and bb-share-mpi check the calls
  and that every node evaluated by a worker other than its producer finds
  an attachment

- OrderedOpenList, a heap of the entries ordered by f, then by the larger
  g, then by the smaller key of an order of the states, given at each push,
  and order_t< D > for the keys of an OrderedDomain: on an OrderedDomain
  the OPEN lists by default of AStar (astar_open_t, rounded by
  QuantizedOpenList for real costs) and of BatchAStar (batch_open_t), and
  the automatic one of astar(), break the ties of f and g by order(), so
  that the expansions no longer follow the order of the successors; a
  Domain without order() keeps its lists, nodes and counts. The test
  exhaustive checks it on a fan of successors of the same f and g

- set_options() of AStar, BatchAStar and AStarSchemeSearch, which change
  the options of the next searches (e.g., the upper bound and the tie gaps
  of the exhaustive termination) on the structures kept by search(),
  checked as the constructors check them, with the same
  std::invalid_argument and the object left as it was if they fail;
  AStarSchemeSearch builds the Executor of batch again when the threads
  change. The test search-reuse checks that a reused object with changing
  options gives the searches of new objects

- SearchOptions::cost_tolerance, the relative tolerance of the
  comparisons of real costs, which was the constant real_cost_tolerance
  (10^-9, still its default, so that the searches are the same): the
  searches pass it to cheaper(), which takes it as a third argument, and to
  cost_slack(), through Weight, UnitWeight and TieGapLimit, which keep it,
  so that a caller who needs a path cheaper by less than 10^-9 to win gives
  0; Weight and TieGapLimit refuse a negative or NaN tolerance with
  std::invalid_argument. The test exhaustive checks that with 0 a path
  cheaper by 10^-10 wins in AStar, BatchAStar, HDAStar and the farm

- SearchOptions::goal_at_generation in the exhaustive termination of
  BatchAStar, HDAStar and FarmAStar, which lower z, and hence L and the
  budgets, when they generate a goal within L instead of when they select
  one: BatchAStar in the order of the batch, so that its search stays the
  same for every number of threads; HDAStar by a compare and swap of the
  shared incumbent that never raises it, in the worker that generates the
  goal (in its owner on a DeferredDomain); the asynchronous farm by an
  atomic z shared with the workers, which also take the budgets of their
  task down to the L they read, and the rounds of KBFS on the master, in
  the order of the tasks, so that each round stays the same search at
  every run. The goal is still recorded when it is selected, compared with
  the g of the goal recorded before. The feature generation of
  AStarFeature marks the schemes that take it (astar, batch, hda, farm,
  kbfs); Proposition 2.39 of the manual covers the goals generated, and
  the test exhaustive checks the budgets on a DAG whose goal is reached
  first by an expensive path

- AStarScheme.h, the choice of an optimal best-first search of a Domain by
  its name, the twin of BranchAndBoundScheme.h: the enumeration AStarScheme
  (astar, batch, hda, farm, kbfs, spastar, mqastar, multiastar, safepbnf,
  psdd, bfpsdd, pase, epase), astar_scheme_names, astar_scheme_name() and
  astar_scheme(), which throws std::invalid_argument with the list of the
  names for an unknown one; the enumeration AStarFeature (ordered,
  exhaustive, budget, dominance, worker, executor, reusable) and the
  constexpr astar_scheme_supports( s , f ), whose table the new test case
  astar-scheme checks against what the searches do, and
  astar_scheme_runs_on< D >( s ) for the schemes that need an NBlockDomain,
  a PairwiseDomain or an EdgeDomain; run_astar_scheme( s , domain , options
  , ex ), whose threads count the caller, and AStarSchemeSearch, which keeps
  one AStar or BatchAStar for the reusable schemes and calls their
  search(). Both throw std::invalid_argument, naming the scheme and the
  feature, when the options ask for the exhaustive termination, or an
  Executor is given, to a scheme that does not take it. Section 2.16 of the
  manual lists the schemes, the table and the searches left out, with the
  reason.

- The exhaustive termination (SearchOptions::tie_gap_abs, tie_gap_rel and
  upper_bound, Status::bound_held), the budget of a BudgetDomain and the
  goal of the smaller order among those of the same g on an OrderedDomain
  in HDAStar, each worker computing L again from the incumbent it reads;
  and in FarmAStar, asynchronous and by the rounds of KBFS, together with
  the canonical parent on the master, the index of the worker and the
  budget sent with each node. The defaults give the searches as they were.
  Proposition 2.39 of the manual proves the termination of both on any
  number of workers, and Corollary 2.40 that their exhaustive search
  returns the canonical path whatever the schedule; the rounds of KBFS stay
  the same search at each run.

- MQAStar, PSDD and BFPSDD pass the index of their worker to a
  WorkerDomain.

- AStar::search() and BatchAStar::search(): the search of solve(), with the
  same Solution and counters, on structures that the object keeps from one
  call to the next (CLOSED, the arena of the nodes, OPEN and the buffers of
  the successors), emptied with their memory by reset(), and set_domain(),
  the Domain of the next searches, of the same type; BatchAStar keeps the
  Executor set. A search of a few expansions repeated many times no longer
  allocates its structures, nor zeroes the 1024 slots of CLOSED: on a chain
  of k expansions, callgrind counts about 3.1k instructions per search
  instead of 13.9k for astar() with k = 1, and 7.7k instead of 18.8k with
  k = 4, most of the rest being the Solution. The test case search-reuse
  checks it against new objects; sections 2.3, 3.6, 3.7 and 6.7 of the
  manual describe it.

- The clear() of the OPEN lists, which keeps the memory of the queue, and of
  NodePool, which keeps its chunks, and the reset() of NodeTable and
  IndexNodeTable: from their first reset() on, the tables of ADS record the
  hashes of the nodes they insert while they are at most a sixteenth of
  their slots, and empty only those slots by the PointerTable::clear(
  hashes ) of ADS, which PBEFS_ADS_COMMIT now pins; a table that has grown is
  built again with its first slots, so that bytes_closed is that of a new
  table.

- The exhaustive termination of AStar and BatchAStar, for the graphs whose
  expansions are expensive: SearchOptions::tie_gap_abs, tie_gap_rel and
  upper_bound (0, 0 and infinity, the search as it was), with B the least of
  the upper bound U and of the best goal found so far and the tolerance
  tie_gap_abs + tie_gap_rel |B|, expand every node of f within B plus the
  tolerance, drop only the nodes beyond it (TieGapLimit), and return a path
  only if it is cheaper than U, ending otherwise with the new
  Status::bound_held and the lower bound proven. Proposition 2.36 of the
  manual proves the answers, in the new section 2.16 (the benchmark, the
  notes and the exercises of chapter 2 are now 2.17 to 2.19).

- The concepts OrderedDomain (order( s ), the parent of the smaller order
  among those of the same g, also on the owner in HDAStar, so that the
  exhaustive search returns the canonical path whatever the order of the
  expansions, Corollary 2.37), DominatingDomain (dominators( s , out ), a
  state dropped at its selection when a candidate is stored with g not
  larger, counted in SearchStats::dominated, Proposition 2.38), BudgetDomain,
  WorkerDomain and WorkerBudgetDomain (the variants of for_each_successor()
  that take a SuccessorBudget on c + h, i.e., on f - g( s ), and the
  WorkerIndex of the worker), and the overloads of for_each_child() that call
  them. AStar passes the worker 0 and the budget, BatchAStar and HDAStar the
  index of their worker, and SafePBNF, SPAStar, TDS, PASE and the parallel
  GBFS pass theirs.

- BatchAStar runs the expansions of a batch on an ADS Executor of the caller
  (set_executor(), or the last argument of batch_astar()), the caller among
  the p threads, and merges the successors in the order of the batch, a node
  changed by an earlier one of the same batch being generated again: the path,
  z and the counters are those of the sequential search for every p, and one
  executor serves any number of searches. The new case exhaustive of the
  tester checks the five additions on a layered graph of many optimal paths.

- DeadEndPruningDomain< D > forwards operator_type, pruning(),
  applicable_operators(), for_each_successor_of() and stored_cost_type of D,
  and consistent_heuristic(): on a PruningDomain such as the planning domain
  with the stubborn sets, the searches apply the pruning of D (asked on D,
  its switch-off counting each state once) and drop the dead ends of the store
  among the successors kept, on the path of the operators as on the plain
  one, and the nodes of the wrapper are those of D; heuristic_or_dead() is
  also infinite on a dead end that D proves. If D is a DeferredDomain, so is
  the wrapper (and only then), with for_each_successor_state() in both forms
  and cheap_heuristic(): the successors come without their h, those that the
  store proves dead ends dropped at the generation by its bits alone (also
  among those of the operators kept by the pruning), so that the h of D is
  computed only where the search asks for it, at the selection with the lazy
  A*. Proposition 5.33 of the manual
  proves that a strongly safe pruning stays exact with the dead ends dropped.
  The cases planning (stubborn sets and dead ends on a task with traps: the
  optimal cost, the expansions with both not above those with either, also
  with the lazy A* and a heuristic that counts its calls, called only at the
  selection) and
  cartesian (the node of the wrapper is that of D) check it, and AStarBench
  --deadends 1 runs A* of planning on it, with the dead ends of a Cartesian
  abstraction.

- The successor pruning, generic over the Domain: the concepts PruningDomain
  (operator_type, the operators of the domain's own type; pruning(), a pointer
  to the pruning object or nullptr; applicable_operators( s , v ), the
  operators applicable in s; and the successors by the operators ops alone, by
  for_each_successor_of( s , op , ops , f ) or, without the codes of the
  operators, for_each_successor_of( s , ops , f )) and SuccessorPruning
  (select( d , s , app , out ), which fills out with the operators to expand or
  returns false for all, and stats()), the view ApplicableOperators, which
  generates the applicable operators at the first get() only, so that a pruning
  that needs them and the search share one generation per expansion, the
  counters PruningStats and the switch-off PruningSwitchOff, held by the
  pruning object, with a strict mode (given up when the share pruned is below
  min_pruned, not when equal) and the states with no applicable operator left
  out of its count; for_each_child(), for_each_deferred_child() and the new
  for_each_expanded_successor() ask the pruning at each expansion, at no cost
  on another domain, so that every search that expands through them uses it,
  and the new for_each_unpruned_child() gives the forward side of the
  bidirectional searches all the edges; the wrappers of PSDD and of the
  randomized MultiAStar, the sampling of the automatic distributions, the
  lookahead of the real-time searches and IDA* on a domain without operators
  expand through them as well. Section 1.5 of the manual states the contract (a
  strongly safe pruning, which depends on the state alone) and the searches it
  is sound with, the orbit space search included (Theorem 1 of Wehrle et al.,
  IJCAI 2015); the case pruning-search checks it on a toy domain of independent
  flags, with 16-bit operators and no codes (n expansions instead of 2^n - 1,
  one generation of the applicable operators per expansion, A*, IDA* and HDA*,
  the switch-off, strict or not, and a state with no applicable operator).
- CartesianAbstraction.h: CartesianAbstraction< D >, the Cartesian
  abstraction of any FactoredDomain refined by counterexamples towards a
  CartesianGoal (a partial assignment, or a Cartesian set with disjunctions
  of values of one variable) under given costs, cp_infinity for an operator
  not used, from the initial state of D or from a CartesianSet of initial
  states (a single state by CartesianSet::of_state), with init_distance(),
  the trace following the Cartesian set of the states reached and no
  abstract state pruned; within CartesianLimits on the abstract states,
  the transitions, the bytes and the seconds; its distances, dead ends, saturated costs and
  map (CartesianMap over a shared CartesianHierarchy), and its export as an
  ExplicitAbstraction or a LabelledTransitions for CostPartitionStore and
  saturated_partition(); additive_cartesian() and goal_fact_goals(), the
  abstractions of several goals, or of several CartesianSubtask (a goal
  and its initial states), under saturated cost partitioning; the case
  cartesian of the tester, on a toy domain against the distances of all its
  states and on the whole 8-puzzle through TileFactoredView; section 5.17
  of the manual.
- DeadEndStore.h: DeadEndStore< State >, the dead ends that any heuristic
  publishes as a map and the abstract states that reach no goal, appended
  while searches read it; dead_ends() of a LabelledSpace and of a table of
  a cost partitioning; DeadEndPruningDomain< D >, which does not generate
  the states the store proves dead ends; section 5.17 of the manual.
- SearchStats::by_bound, one BoundStats per iteration (its bound, its
  expansions and generations, and in a parallel search the expansions and
  the units of each worker), filled by IDAStar at each bound and by
  ParallelIDAStar at each barrier; with the rule depth and no unit bounds
  the barrier replays the tree of the frontier, so that every iteration
  ended without a goal has the counts of IDA*, and PIDAOptions::exact_counts
  (with deterministic) makes the last one those of IDA* up to its goal.
  PIDAOptions::order (UnitOrder: lpt, or index, the default with
  deterministic), PIDAOptions::max_bound and PIDAOptions::bpmx;
  IDAOptions::bpmx, the bidirectional pathmax of Felner et al.
- PDBBench --algo pida on the tiles and on the cube, with --frontier, --rule,
  --schedule, --unit-order, --unit-bounds, --det, --exact and --bpmx; the
  mode iter on the tiles, and with pida on the cube one run up to --bound
  with a line per iteration giving its units and the load balance.
- ParallelParams::stickiness, the operations for which a worker of the
  searches on the MultiQueue of ADS (MQAStar, MultiQueueBranchAndBound and
  the pool of AffinityBranchAndBound) keeps the two queues it drew, 1 by
  default as before, and ParallelParams::pending_batch, the decrements of
  their shared counter of the pending nodes that a worker gathers before it
  applies them (PendingShare: an increase is applied at once, net of what
  the worker keeps back, and the worker applies its decrements before it
  reads the counter, which is thus never below the true count), 1 by default
  as before; the options --stickiness and --pending of AStarBench and of
  BranchAndBoundBench; the checks of mqa-*, bb-affinity-*; sections 8.6 and
  13.8 of the manual; the reference [231] (Williams, Sanders and Dementiev,
  ESA 2021).
- BasicParallelBBOptions::steal_group: the thieves of StealingBranchAndBound
  try first the other workers of their group of steal_group consecutive
  indices (a socket, with PBEFS_PIN), g - 1 attempts in the group for one
  among all, through the hook choose( i ) of the frontier; 0 by default,
  i.e., the victims drawn among all as before; the option --steal-group of
  BranchAndBoundBench; the checks of bb-affinity-*; section 13.9 of the
  manual.
- The executor of parallel_branch_and_bound() (its last argument, nullptr
  by default), lent to the search of the scheme; the option --executor once
  of AStarBench and BranchAndBoundBench, which start the threads of
  --threads once, before the first run, lend them to every parallel search
  of shared memory by set_executor(), and print the seconds of that start on
  stderr (start,<runtime>,<threads>,<seconds>), so that the column seconds
  no longer holds it (--executor search, the default, keeps a pool per
  search); the checks of bb-affinity-* and mqa-*; sections 13.10 and 13.21
  of the manual, the README.
- The blocks of runs of the campaign of tools/bench/sota, selected by
  campaign.py --blocks (all by default, none in the dry run unless named,
  none giving the plan of before): Safe PBNF of PBeFS with the nblocks of
  pbnf on the grids (nblocks); Safe PBNF of both codes and the B&B work
  stealing on 1 core (single); the strong scaling on instances of 30 s or
  more on one core, slowed knapsacks and the flowshops ta008, ta010, ta020
  for the B&B, the 24-puzzle 3 for HDA* (hard); SPA*, MQA*, PSDD, the farm,
  the OpenMP and FastFlow runtimes, HDA* with batches of 16 and 256, PA*SE
  on slowed expansions, ePA*SE and GePA*SE on nav2d, the MultiQueue B&B
  (algos); the parallel IDA* on 1 to 32 cores of the cube and A*+IDA* of
  Bu and Korf (pida); IDA* on the cubes 1 and 2 with the 8-edge tables
  stored mod 3 by PDBBench (rubik8); A* with LM-cut against Fast Downward
  on data/planning (lmcut); the placements split, interleave, nopin and
  smt at fixed cores and perf stat at the most cores (placement); the peak
  memory of A* against search on Korf 100, of kind rss (rss); the estimate
  of the hours of each block; Fast Downward in refs.txt, fetched and built
  by fetch.sh only when named and run as an external binary; campaign.py
  run --skip-counts, which leaves the runs of counts and of memory to
  campaign.py counts on another machine.
- experiments/hdlpa, the runs of the paper on HD-LPA*: the plans as
  launched, the runners, the outputs (counts only) and the scripts of its
  tables, with a README giving, table by table, the build and how the table
  is made; the section on the benchmarks of the README points to it.
- QuantizedOpenList< Base , Bits >, an OPEN list whose real keys are rounded
  to the multiples of 2^-Bits (24 by default) with g kept exact, so that the
  values of f equal but for the rounding of their sums are ties broken by the
  larger g; open_key(), the incumbent on the scale of the keys;
  astar_open_t; OpenKind::heap_qkey and the option --open qkey of
  AStarBench; the checks of the cases open and grid; section 3.5 of the
  manual. The rows astar-exact and astar-gengoal of the Moving AI maps in
  tools/bench/sota/campaign.py
- CodedKernelOptions, the variants of phase 1 of coded_kernel(), all off
  by default: the projections of the change vectors on the components of
  the features as candidates (groups), the boxes of the paths of
  consecutive features extended beyond the sample, of the side chosen on
  its frontier (ordinal), the collision probability of the frontier in the
  value (frontier), the steps past a local minimum with the best subspace
  kept (beyond) and a local search that removes or swaps the vectors added
  (local); FeatureGraph::component() and num_components(); the names CZG,
  CZO and CZT of make_distribution() and of --dist of AStarBench (not
  among those of auto_distribution()); CodedKernel::paths, block,
  start_value and value; the checks of the case distributions on an
  alignment and on a grid; the end of section 10.8 of the manual.
- BasicBBOptions::lazy_children (off by default, ignored with
  BasicBBOptions::dominance): the sequential search takes the children of a
  LazyBBEvaluator one at a time, keeping in its queue only the next child of
  each node branched, with the node and its cursor, pushed in the place
  among the ties that the eager search gives it (BBQueue::reserve() and the
  argument seq of BBQueue::push()), so that it evaluates the same nodes;
  with prune_level the children after one pruned when generated are never
  built. On the ten graphs of the DIMACS challenge of the benchmark, the
  best-first search with prune_level then builds 7 to 96 times fewer
  children and keeps 17 to 280 times fewer open nodes (on brock200_1, 1174297
  and 391377 instead of 14814784 and 9608542, for the same 391545 nodes
  evaluated); detail::bb_offer(), the test of a child shared by PROCESS and
  the lazy search; the option --lazy of BranchAndBoundBench; the checks of
  bb-domains; section 13.14 of the manual
- BasicBBOptions::lazy_children in SharedBranchAndBound,
  StealingBranchAndBound and AffinityBranchAndBound (with the exceptions of
  the sequential search, and the selection by locality in the shared queue):
  a queue holds, for each node branched, only its next child that survives,
  with the node and its cursor, and the worker that extracts the child
  takes the next one from the cursor; a steal moves about half of the
  children of the victim, each with the cursor on its siblings, and the
  affinity hands a child to the pool with its cursor, so that the frontier,
  the steal and the termination do not change. A node also takes from its
  cursor, ahead of time, the next child that survives, and it is kept only
  if there is one; otherwise the child is pushed alone and the node and its
  cursor are dropped. With 1 worker the three searches evaluate the nodes
  of the sequential search (the affinity up to its ties). On brock200_1 the
  peak resident memory falls from 3.2-3.7 GB to 0.47-0.59 GB with 1 to 16
  workers, and to 0.16-0.22 GB in the work stealing with 4 and 16, the
  nodes evaluated staying in the same range; on p_hat500-3, where about one
  child of a node survives, it falls from 0.26-0.84 GB to 0.17-0.25 GB.
  detail::bb_lazy(), bb_lazy_scan(), bb_lazy_next(), bb_lazy_emit(),
  bb_lazy_drop() and bb_lazy_process(), shared by the four searches; the
  option --time of BranchAndBoundBench (the time limit); the checks of
  bb-domains; section 13.14 of the manual
- DominatingBranchAndBound, the optional dominance of a problem of the
  branch-and-bound (dominance_key( n ), dominates( a , b ) and optionally
  dominance_state( n )), and BasicBBOptions::dominance (off by default), by
  which the sequential search keeps the states of the nodes it pushes and
  discards a child dominated by one of them and an open node strictly
  dominated by one of them, counted in BBStats::dominated, with the proof
  that it stays exact; the dominance of BasicKnapsack (the same items
  fixed, a weight not larger and a profit not smaller, compared among the
  nodes of equal weight), as in the algorithm of Pisinger (1997); the
  option --dominance of BranchAndBoundBench, whose column duplicates counts
  the nodes discarded; the case bb-dominance of the tester; section 13.25
  of the manual and the references [221] and [222].
- OffsetOpenList< Base >, an OPEN list of integer keys stored less an
  offset, lowered with the order of the pops kept, and nblock_open_t< D >,
  the default OPEN list of the nblocks of SafePBNF, PSDD, BFPSDD, IDPSDD
  and DynamicBoundedPSDD: a bucket queue of an nblock holds the layers of
  the band of f of its entries instead of all those from 0, which made the
  memory of SafePBNF grow with the product of the nblocks and of the
  largest f; sections 3.12, 11.7 and 12.1 of the manual
- HDAOptions::idle_sleep (false by default): an idle worker of HDAStar,
  passive in the mailbox, sleeps on its own ADS::EventCount once its
  backoff has stopped spinning, woken by the next batch pushed to it or by
  the end of the search, instead of yielding the processor at each turn;
  the option --idle sleep | yield of AStarBench; section 9.7 of the manual
- SearchStats::locks, the acquisitions of the lock of the nblock graph of
  SafePBNF, and SearchStats::sleeps, the sleeps of the idle workers of
  SafePBNF and HDAStar; the option --syncstats of AStarBench, which prints
  them on stderr

- PermutationLookup, a table of a PermutationHeuristic looked up at the
  conjugate of the state by a symmetry S of the puzzle: the constructor of
  PermutationHeuristic that takes the lookups checks that S
  conjugates every move into a move of the same cost and every goal into a
  goal (an automorphism of the state space, so that each lookup is the
  table of another pattern, admissible, consistent and valid with the
  residues modulo 3), lookups(), and RelativePDBDomain bounding the lookups
  by K; RubiksCube::symmetries(), the six rotations that take each face to
  the place of D, by which one table of the 8 edges off D gives those off
  each face; the parameter lookups (2 or 6) of BasicRubikPDBHeuristic; the
  options --lookups 2 | 6 and --lazy 0 | 1 of PDBBench --puzzle rubik, the
  latter counting the lookups that a maximum evaluated lazily, up to the
  first value above the bound less g, would make, and the columns lookups
  and lazy of its lines; the case rubik-symmetry of the tester; sections
  5.15, 5.16 and 5.19 of the manual
- The options ties, predictor and kappa of IncrementalOptions (HDLPAStar,
  HDDStarLite), predictor and kappa off by default and ties as said under
  Changed: Ties::deep breaks the ties of the overconsistent states toward
  the larger g and makes them eligible only below the first key of t*, so
  that phase 2 and a restart expand as A* with those ties (integer costs
  only; lemma 6.31 of the manual);
  Predictor::bucket predicts a repair with one estimate per bucket and per
  direction of the change, fitted by a normalized least-mean-squares step;
  kappa stops a repair in phase 1 when its underconsistent expansions
  exceed kappa times the prediction. SearchStats::aborts counts the
  restarts of a stopped repair, AStarBench takes --ties, --predictor and
  --kappa, and its lpaworld CSV ends with the column aborted.
- The cost partitionings over abstractions (CostPartitioning.h), for any
  Domain whose abstractions are explicit transition systems with labelled
  transitions: the concepts LabelledSpace and Abstraction,
  ExplicitAbstraction (the transitions by target, built from a list or from
  LabelledTransitions), goal_distances() under a cost function with
  general costs (Dijkstra when they are nonnegative, a label-correcting
  search with -infinity behind negative cycles otherwise),
  saturated_costs(), saturated_partition() (the saturated cost partitioning
  of an order of Seipp, Keller and Helmert, JAIR 2020), greedy_order() (the
  score h/stolen) and random_order(), CostPartitionStore (the 32-bit tables
  of many orders, append-only and readable while orders are added, with
  add_order() for orders computed elsewhere, also in reals with a scale,
  and the maximum over the orders rounded up when the costs are integral)
  and CostPartitionDomain (a PDBDomain with the store, which proves dead
  ends); a batch map for the store, which maps a state to all the
  abstractions at once, and a lookup that allocates nothing; DiverseOrders,
  which adds to a store only the orders that raise its value on some
  sample state; projection() of a FactoredDomain on a pattern, with
  optional pruning of the mutexes and of the states unreachable from the
  initial one, and its map alone (ProjectionMap, ProjectionMaps for many
  patterns with one reading of the values), which outlives the
  transitions; the concept FactoredDomain (FactoredDomain.h), with the
  optional BulkFactoredDomain, ContiguousFactoredDomain,
  MutexFactoredDomain, NamedFactoredDomain and ConditionalFactoredDomain,
  and scaled_cost() for the problems with real costs; TileAbstraction and
  TileFactoredView (PatternDatabase.h), the patterns of the sliding-tile
  puzzles with labelled moves and the puzzle as a FactoredDomain; the
  options --cp none | scp | max, --order and --orders of PDBBench and
  --blank included; the case cost-partition; section 5.17 of the manual
  (Proposition 5.27, Theorems 5.28 and 5.31, Proposition 5.29) and the
  references [223]-[225].

- The orbit space search of Planning (PlanningOptions::symmetries and
  generators, off by default): the states are the canonical ones of their
  orbits under the structural symmetries of the task given by the
  generators, each a PlanningSymmetry checked by
  PlanningBase::is_symmetry(), the canonical state being that of the greedy
  search of Pochter et al. (canonical()); the successors are canonical, the
  code of an operator is kept only when its successor is, plan() rebuilds
  the plan of the real task by the trace-forward of Domshlak et al., the
  graph of the nblocks throws, and the stubborn sets combine with it; the
  heuristic is computed on the canonical states, which need not be reachable
  from the initial state, hence merge-and-shrink then keeps the abstract
  states not reachable from the abstract initial state (the argument
  prune_unreachable of SASMergeAndShrink, true by default), which would
  otherwise be dead ends and make the search miss the optimal plans (cost 5
  instead of 4 on mystery prob03 with 50000 abstract states), and
  Proposition 16.8 of the manual gives the condition on the heuristic; the
  concept ConsistencyDomain, by which a domain says whether its heuristic is
  consistent, and the constructor Weight( domain , options ), with which
  AStar, SPAStar, MQAStar, FarmAStar, HDAStar, HDAStarMPI and SafePBNF
  reopen the duplicates instead of dropping them (drop_duplicates) when it
  is not, since the bound w C* may then fail; Planning is one, false only
  with the symmetries and a heuristic not invariant under them (all but
  blind and h^max), so that without the symmetries the duplicate dropping is
  unchanged (with LM-cut, which is not consistent, it does not keep the
  bound w C*, as the manual and Weight now say); find_symmetries(), the
  generators of the automorphisms of the problem description graph of
  Shleyfman et al. found by bliss 0.77, compiled into the library from
  BLISS_ROOT or downloaded and checked by its SHA-256 (CMake option
  PBEFS_WITH_BLISS, on by default and off in the packages built offline),
  which throws without it; the option --sym of AStarBench; the checks of the
  case planning on gripper-01 (16 expansions instead of 103 with LM-cut,
  with the generators given and with the 4 of bliss, and that
  merge-and-shrink with the symmetries finds the optimal plan of a task
  whose canonical initial state is not reachable from the initial one, and
  which heuristics are consistent on the orbits, with the duplicates
  reopened by a weighted A* with merge-and-shrink on them); the end of
  section 16.3 of the manual, the build options of the README and the
  references [226]-[230].
- SearchStats::bytes_nodes, bytes_closed and bytes_open, the bytes of the
  nodes, of the places of CLOSED and of OPEN at its largest, whose sum is
  bytes, written by AStar and HDAStar and printed by AStarBench as its last
  three columns (and in the headers of tools/bench/structures.sh and of the
  campaign of tools/bench/sota); HDAStar builds the CLOSED of each worker
  for SearchOptions::expected_nodes nodes, as AStar does; the cases
  headroom (the three counters, the growth of CLOSED and its size for
  expected_nodes, on Korf's instances and grids) and headroom-limit of the
  tester, the latter also under ulimit -v 2000000 on Linux as the test
  PBeFS.headroom-ulimit; sections 2.3 and 3.6 of the manual
- The strong stubborn sets of Planning (PlanningOptions::stubborn_sets, off
  by default): the successors of a state that is not a goal are only those
  of the applicable operators of a strong stubborn set of it, computed from
  the achievers and the dependers of the facts as Röger et al. (SoCS 2020)
  do, with the quick skip and the static order of the variables, which
  keeps every optimal search optimal and, being a function of the state,
  serves the parallel searches as well; the switch-off of the planners that
  use them (stubborn_switch_off, on by default), which gives up the pruning
  if after stubborn_after = 1000 states it has removed at most
  stubborn_min_pruned = 20% of the applicable operators, with counters
  shared by the workers; PlanningBase::stubborn() and stubborn_stats();
  the option --stubborn off | on | always of AStarBench; the checks of the
  cases planning and planning-thread; the end of section 16.3 of the manual
  and the references [218]-[220].
- EventLog< D >, the changes of the edges and of the goals of an observable
  Domain kept by one consumer: an observer attached to the subject of D,
  which consolidates them as a batch does and hands them in their order to
  the take_events() of LPAStar, DStarLite, HDLPAStar and HDDStarLite (the
  concept EventSource); domain_commutes< X , Y >, the trait of the events
  of a Domain that commute, and CommutingRuns, the key of ADS::mod::Pending
  by which the events of one key are merged only within a maximal run of
  events that commute, at the cost of a test of a mask per event; the
  checks of incremental.cpp that a batch and a log keep a change of an arc
  after the change of a goal or the move of the robot told before it, on
  random batches against a plain FIFO consolidation, with the four
  searches against A*; sections 6.8 and 6.9 of the manual
- BBObjectiveChanged::shift, a constant correction of every node
  concerned, which two changes of the whole objective merge by a sum with
  no allocation; section 13.12 of the manual
- the lazy A* of Tolpin et al. (IJCAI 2013), SearchOptions::lazy_heuristic:
  on a DeferredDomain, A* stores a new state with the larger of its cheap
  heuristic (the concept CheapHeuristicDomain, cheap_heuristic()) and of
  f of the parent less its g, marked by the field cheap of the nodes (in
  their padding), and computes the heuristic when it selects the state,
  putting it back in OPEN if its key grows, and HDA* likewise at the owner
  of each state, the successors traveling with f of the parent less their
  g; the test planning compares it with A* on four tasks and checks HDA*,
  and sections 1.5, 2.3 and 9.2 of the manual say so
- the concepts DeferredOperatorDomain (the successors without their
  heuristic, with their operators and without the move back) and
  DeadEndDomain (heuristic_or_dead()), with for_each_deferred_child() and
  heuristic_or_dead() for any Domain; Planning is both, and A* on a
  DeferredDomain computes the heuristic only for the states not yet in
  CLOSED (the counter evaluated), storing a dead end closed, with the same
  expansions, as HDA* does at the owner of each state; lazy GBFS keeps the
  operators and drops the dead ends on such a domain, and path_cost() of
  Planning no longer evaluates the states of the path; the test planning
  checks the evaluations of A* with LM-cut and of HDA*, and sections 1.5,
  2.3, 9.2 and 16.3 of the manual say so
- the heuristic `external` of a Planning domain, given by the function
  PlanningOptions::external of the values of the variables of a state, so
  that a program gives the search a heuristic of its own; the test planning
  checks that LM-cut given that way has the plan and the expansions of
  LM-cut, and section 16.3 of the manual says so
- TowersOfHanoi::predecessor(), which undoes a move, so that the Towers of
  Hanoi are a ReversibleDomain and their A* keeps compact nodes; PDBDomain
  forwards ReversibleDomain, unit_undirected, bipartite and perfect_unhash
  of its domain, so that the sorted DDD-A* searches a puzzle with its
  tables; the test hanoi checks both on 8 disks
- pbefs: Hanoi, the Towers of Hanoi with four pegs and 8, 10 or 12 disks
  with the larger of the additive pattern databases of partitions of the
  disks, frame_stewart(), the layout of astar() (compact or wide, with the
  counter bytes) and sorted_ddd(), with the expansions of each layer f and
  the bytes of CLOSED and of OPEN in its report; pbefs.hanoi draws an
  optimal solution with the heuristics of each state against the moves
  that remain, and the expansions and the memory of the searches; the
  notebook search-hanoi, the GIF hanoi in the README, the tests
  test_hanoi_searches and test_hanoi_views, and section 1.6 of the manual
- pbefs solves Rubik's cube: Cube (the states of RubiksCube, scrambles,
  random walks and moves), solve_cube() (IDA* iteration by iteration, as
  PDBBench --mode iter counts them, or PIDA* on threads workers, with the
  corners alone or with two sets of 4, 5 or 6 edges, stored in 4 or 8
  bits, as residues modulo 3 or as the least of 2 or 4 entries) and
  cube_tables() (the bytes and the histograms of the tables), the tables
  built natively at their first use and kept, also in a cache directory;
  pbefs.rubik draws the cube in three dimensions as SVG with a layer
  turning, replays the solution with the heuristic of each table on each
  cube of it against the moves left (CubeResult.path_h, by
  rubik_heuristics of the binding), and gives the charts of the iterations,
  of the encodings and of the workers of PIDA*, with the cube in three.js
  by anywidget where it is installed; RubiksCube::edge_sets( k ), the two
  sets of k edges of the tables, taken by PDBBench --edges; the notebook
  search-rubik with its day recorded for JupyterLite, the GIF rubik in the
  README, and sections 1.6 and 5.16 of the manual
- pbefs runs HDA* with any distribution of make_distribution() built on a
  sample of the search (dist = "CZ", the GF(2) code of coded_kernel(), or
  KZ, GAZ, GRAZ, FAZ, OZ, DAHDA, AHDA; sample and seed), through the same
  choice of the distribution as Z, A, H and P, Grid.owners() gives the
  owners of the cells by the same distribution on the grid of the search,
  and the stats of a result hold the communication overhead and the load
  balance of SearchStats (co, lb); hda_race_player() draws under each
  panel the nodes sent from each worker to each other one and ends on a
  frame with the expansions, CO and LB of each distribution; the notebook
  hda-distributions has CZ beside Z, A, H and P, the GIF hda-distributions
  of the README is recorded again with it, the test distributions checks
  that each cell is expanded by its owner and that the messages of the
  trace are the nodes sent; sections 1.6 and 10.8 of the manual
- BasicKnapsack::solution( n ), the items of the greedy completion of the
  node n, whose profit is its feasible value, and
  IncrementalBranchAndBound::leaves(), the leaves of the kept tree as the
  last solve() left them; the test bb-incremental checks both; sections
  13.2 and 13.12 of the manual
- branch_and_bound() of pbefs, the branch-and-bound of a 0-1 knapsack
  (Knapsack, with the classes of correlation of Pisinger) by a scheme of
  parallel_branch_and_bound() and a selection, with the selection by
  locality, its events evaluate, branch, prune and solution naming a node by
  its index in the binary tree of the decisions, and KnapsackReplanner, the
  IncrementalBranchAndBound of the library between the changes of the
  capacity and of the profits, each solve with the counters of the repair
  and the leaves of the kept tree, against scratch(); pbefs.knapsack draws
  the tree of each search (the selections side by side, the workers in
  turn, the incumbent in gold) and the repair after each change against the
  search from scratch, with buttons that change the data; the notebook
  search-knapsack, its recorded parallel runs in
  notebooks/traces/knapsack-parallel.json for the browser, where only the
  sequential search runs, the GIF knapsack-bnb in the README, the tests
  test_knapsack_schemes and test_knapsack_replanner, and section 1.6 of the
  manual
- the tools on the parameters by name: in AStarBench and
  BranchAndBoundBench the flags of the options are aliases of their
  parameters, read after the new --params <file>, and --help of
  BranchAndBoundBench lists the schemes; TraceSearch and PDBBench take by
  --algo every search of Factory.h (TraceSearch also every scheme for the
  knapsack, bb, bb-shared and bb-dist kept as aliases); section 1.6 of the
  manual
- the parameters of the searches read by their names (core/Params.h): the
  table params< O > of each options type (name, member and description,
  those of its bases included), set_param(), read_params() on a file of
  lines "name value" onto the defaults of O{} or, after a first line
  "*base.txt +", onto a base file, with "relaxed" for a file shared by
  searches of different options, and write_params(); the names normalized
  by normalize_name(); the choice of a search by its name (Factory.h):
  one list of the searches of a Domain with their names and options,
  the schemes of BranchAndBoundScheme.h for a problem, search_by_name( m ,
  name , params , k ), which passes the search, built with the observer
  type of the call, to the continuation k, the options coming from a
  ParamSource (a file and pairs name-value, e.g., the flags of a tool),
  run_by_name(), search_names() and read_search_map(), which maps a model
  to a search and its file of parameters; with_scheme(), the search of a
  scheme passed to a continuation; the test factory, and section 1.6 of
  the manual
- the concepts of a model of a search in core/SearchModel.h: SearchModel
  (the nodes, the children, the values in a sense, the evaluator of a
  worker, the seeds of the first solve), TreeModel (no duplicates),
  GraphModel (states told apart by their hash) and ObservableModel (a
  model that tells its changes through a subject of ADS); the views
  DomainModel< D > and ProblemModel< P >, which hold a reference to the
  domain or the problem and are observable when it tells its changes
  (ModelEventsOf); the test models checks that every example domain and
  problem is a model; section 1.5 of the manual
- DynamicGraph::grid( m , moves , s , cut_corners ), the gridworld of the
  cells of a map (a GridMap) with 4 or 8 moves at the costs of the moves of
  Grid and with its heuristic, and set_cell( m , x , y ), which turns a
  change of a cell of the map into the changes of the arcs it alters, so
  that an incremental search on the graph is told it as on the Grid;
  set_diagonal(), the octile distances of the positions besides the
  Manhattan ones; the test of the grids against Grid in incremental.cpp,
  and section 6.8 of the manual
- MaxClique::bound chooses, besides the greedy coloring, the bounds of a
  pruned set: the recoloring and infra-chromatic triplets of San Segundo et
  al. (infra_chromatic), the conflicts of the unit propagation of the
  partial maximum satisfiability problem of the classes as in IncMaxCLQ and
  MoMC (maxsat), and the failed literals of whole independent sets with the
  filtering of the partite nodes of CliSAT (clisat); MaxClique::Order::
  color_sort and BitGraph::by_color_sort(), the numbering by independent
  sets of CliSAT; MaxClique::start, off by default, an initial clique found
  at the evaluation of the root (a greedy clique and a local search of
  (1,2)-swaps and plateau moves, start_moves and start_seed), the feasible
  value of the root and therefore the incumbent of every search, and
  MaxClique::solution(); --clique-bound, --clique-start and --order
  color_sort of BranchAndBoundBench; the test bb-domains checks the cliques
  of the random graphs with each bound, from the initial clique too, and the
  nodes of brock200_1; section 13.20 of the manual, with Lemma 13.42 (the
  later statements of chapter 13 renumbered)
- core/ModelEvents.h, the events of a model for the searches attached to it:
  the events of an observable Domain (EdgeCostRaised, EdgeCostLowered,
  StateBlocked, StateFreed, GoalAdded, GoalRemoved, TargetMoved, with
  EdgeCostChanged and GoalChanged, before in astar/Modifications.h and
  astar/Domain.h, which include it), ending with ADS::mod::Rebuilt (the
  change of anything, which Grid::refresh() tells and after which each
  search starts from scratch, LPAStar and DStarLite by a restart() in O(1)),
  and their class for a search in the sense S, search_effects_v< E , S > of
  the bits of SearchEffect (bounds kept, bounds that may drop, incumbent
  dropped, data only, forget), declared by an event or following from its
  four effects of ADS and from the sense (Sense, before in
  bnb/BranchAndBound.h), and search_effects_of( e , s ), which reads the
  direction of an event that carries one; the events of a B&B problem
  declare their effects, role and class, and BBBatch::restricting() reads
  it; the rule by which the events are consolidated by key only where those
  of different keys commute; sections 6.8 and 13.12 of the manual
- BBModifications< Node , V >, the list of ADS of the events of a B&B
  problem, of which BBModification is the variant; BasicKnapsack< V , Obs >,
  BasicMaxClique< Obs > and BasicFlowshop< Obs > (Knapsack, MaxClique and
  Flowshop their instances with ADS::NoObservers, at no cost) hold a
  subject of ADS whose observers their setters tell, and
  IncrementalBranchAndBound is such an observer, with an on() for each
  event that never throws and restart(), the shorthand for on( Rebuilt );
  BBObjectiveChanged carries the direction of the change, which the
  knapsack and the flowshop give, so that a batch of rises of a
  minimization keeps the bounds (BBBatch::restricting()); the setters take
  a last argument returned, true by default, and build their events only
  if they return them or an observer wants them; BBRestartPolicy, the recompute policy of ADS of
  its restart from the root, which set_policy() replaces, and the choice of
  an episode of HDLPAStar as a recompute policy of ADS, with the same
  decisions as before; section 13.12 of the manual

- InterleavedExecutor and run_turns(): the workers of a search written as
  turns take turns on the calling thread, slice turns each, the same at
  every run and where no thread can be started (WebAssembly); the worker of
  HDAStar is written as turns, its flow control and its yields included,
  and the test hda-interleaved; section 1.6 of the manual
- pbefs, the Python package of python/ (nanobind, scikit-build-core, from
  pyproject.toml): A* (weighted, or Dijkstra's algorithm with the heuristic
  zero), IDA*, GBFS and HDA* on the sliding-tile puzzles (with the pattern
  databases 5-5-5 and 6-6-3 of the 15-puzzle) and on grid maps and mazes,
  with the events of their TraceRecorder as NumPy arrays and the owners of
  the cells by the distributions of HDA*, the reading and writing of the
  traces of tools/TraceSearch, the widgets of the notebooks and their
  palette; the notebooks search-8puzzle, search-grid, hda-distributions and
  search-15puzzle in notebooks/; the GraphReplanner of pbefs, which keeps
  LPA*, D* Lite, HD-LPA* and HD-D* Lite on a DynamicGraph between the
  changes of the costs of its arcs (EdgeCostRaised, EdgeCostLowered), of
  its blocked nodes, of the cells of a grid and of the place of its robot
  (or runs A* from scratch at each), with the right-hand sides of the
  repairs in the trace, pbefs.fog with the walk of a robot in the fog and
  the board where a click adds a wall, pbefs.traffic with a city whose
  traffic raises and lowers the costs of its roads, a car still or driving
  and the buttons that change the traffic, and the notebooks search-fog and
  search-traffic, the latter with a day of HD-LPA* recorded in
  notebooks/traces for the browser; the site of
  JupyterLite in lite/ with the WebAssembly wheel built by pyodide-build,
  checked in a headless Chromium by lite/verify_browser.py and built by the
  workflow of the documentation; the environment of Binder in binder/
- the tables of the pattern databases of any abstraction stored modulo 3, five
  residues in a byte (Mod3Table, on the TritArray of ADS), with the value of a
  rank found from the residues alone by a descent to a goal
  (relative_value()) and that of a neighbor from the value of the rank and the
  residue of the neighbor (relative_step()), after Breyer and Korf (AAAI
  2010), and compressed by division, each entry the least distance of a group
  of C consecutive ranks (the parameter C of AbstractionTable), after Felner,
  Korf, Meshulam and Holte (JAIR 2007), both saved in the cache of the tables;
  PermutationPDB, PermutationHeuristic and RubikPDBHeuristic (now
  BasicRubikPDBHeuristic< T >) take the table as a parameter and convert the
  tables of the distances, PermutationSpace::reversible() tells whether the
  residues apply (every move of cost 1 with its inverse), and
  RelativePDBDomain keeps the value of each table in the state, so that IDA*,
  A* and HDA* with the residues expand the same nodes as with the
  distances; PDBBench --puzzle rubik with the modes table, search and iter,
  the tables of the corners and of two sets of up to 8 edges, the encodings
  nibble, byte, mod3 and min, and the twin tables of the objects in reverse
  order; the case compressed-pdb of the tester (the pancakes, the burned
  pancakes, TopSpin and the cube, on every entry, with the same counts), and
  in the case rubik-pdb the tables of Korf modulo 3 and compressed by 2, 4
  and 8
- tools/bench/sota, the campaign that times PBeFS against the codes of the
  papers on their benchmarks: fetch.sh builds PBNF of Burns et al. and its
  fork by Jinnai and Fukunaga, Hash-Distributed-Astar of Jinnai and
  Fukunaga (with the drivers its repository lacks, and the tables of Korf
  and Felner of its 24-puzzle written by PatternTable), the A* and IDA* of
  Burns et al. (SoCS 2012) and hog2 at fixed commits, out of tree, with the
  same flags as PBeFS; instances.py writes the 15-puzzle, the 24-puzzle, the
  random grids of both papers, the alignments of sequences and the maps of
  Moving AI in the format of each code; campaign.py runs them and the
  Rubik's cube of Korf on one and two NUMA nodes, each run under numactl,
  ulimit and timeout, with the machine checked at rest before and during
  each run, the marker of a timed run, A/A repetitions, perf stat, resumption
  and its own stop, its records in the columns of AStarBench; tables.py gives
  the medians with their intervals, the ratios to PBeFS, the speedups, the
  A/A noise, the counters per expansion and the complete iterations of IDA*
  apart from the last one; the job sota of the CI builds everything and runs
  the whole plan on small instances, checking costs and determinism.
- the typed modifications of an observable Domain (Modifications.h):
  EdgeCostRaised, EdgeCostLowered, StateBlocked, StateFreed, GoalAdded,
  GoalRemoved and TargetMoved, told through the subjects of the
  modifications of ADS by DynamicGraph< Cost , Obs > and Grid< Moves , Obs >
  (ADS::NoObservers by default, with no code), coalesced within a batch into
  their net effect per edge, state and goal; LPAStar, DStarLite, HDLPAStar
  and HDDStarLite observe them, D* Lite turning the moves of the robot into
  its k_m;
- HDLPAStar merges in the outboxes the Relax messages of one state into the
  least of them, unless an Invalidate of the state lies between them (the
  CoalesceBy of the mailbox of ADS, IncrementalOptions::coalesce, the
  counter SearchStats::merged), and checks the invariants of its theorems,
  the path of the parents included, at every barrier in the builds without
  NDEBUG;
- the domain lpaworld of AStarBench runs random geometric digraphs
  (--rgraph) and --changes changes per episode near the path or far from it
  (--where), checks every episode against A* from scratch and gives the
  messages merged and the critical path; tools/bench/fetch_movingai.sh
  downloads the Moving AI maps, dynamic.sh runs the competitors on them and
  dynamic_tables.py sums up their counts;

- CZHDA*, coded_kernel() in AutoDistribution.h (the names CZ and CZ:<start>
  of make_distribution(), of AStarBench and of lpaworld with hdlpa, and CZ
  and CZ:GRAZS among the candidates of auto_distribution()): the subspace
  on which the key vanishes is grown over the change vectors of the edges of
  the sample, grouped modulo the subspace, by the exact expectation of the
  communication overhead and of the variance of the loads over the tables
  that vanish on it (linear_estimate() and LinearEstimate, with the bounds
  on the load balance that follow), and for p a power of 2 the rows of the
  key that give the owner are chosen by conditional expectations; the
  theory is in section 10.8 of the manual, kernel_table() takes the mask of
  the bits it makes vanish, KZ takes the starts GAZ and FAZ too, and
  FeatureGraph gives num_states()

- SortedDDDAStar (SortedDDDAStar.h), the A* with delayed duplicate
  detection by sorting, in memory: buckets ( g , h ) filled by appending the
  perfect hash and the operator of each child, radix sorted when chosen, the
  copies dropped in one scan and the states of CLOSED subtracted from the
  three closed buckets of the same h and g - 2 , g - 1 , g (g - 2 and g on a
  bipartite graph) where, with unit costs, opposite edges and a consistent
  heuristic, an earlier copy can be; CLOSED as sorted runs of hashes in the
  Elias-Fano code of ADS, the path traced back by looking up neighbours, the
  bucket of largest g taken first in its layer (SortedDDDOptions::dive, the
  runs of a bucket taken again merged as a binary counter), the expansions
  of each layer and the bytes of OPEN and CLOSED in a SortedDDDReport, and
  workers on ranges of hashes of a bucket sorted in parallel; the concept
  SortedDDDDomain, with the static members unit_undirected and bipartite,
  which SlidingTile (with perfect_unhash() and a perfect hash of two words
  above 20 cells) and TowersOfHanoi declare; the test cases sddd-thread,
  sddd-openmp and sddd-fastflow, the algorithm sddd of AStarBench and the mode
  layers of PDBBench, which counts the expansions below and in the last
  layer of A*, DDD-A*, PEM-A* and SortedDDDAStar
- the branch-and-bound with the moves between nodes counted and weighed: the
  trail of each node (BBTrail in BBLocality.h), the move cost between two
  nodes (the length of the path between them, or the sum of the costs of the
  edges given by the optional move_cost( n ) of the problem), counted in
  BBStats::moved with BBLocalOptions::count, and the selection by locality
  (BBLocalOptions::select, with a window abs and gap on the bound, exact
  best-first when it is 0, the move costs computed in a number of steps
  logarithmic in the depth by the jumps of the trails, the nodes looked at
  counted in BBStats::scanned, and at most BBLocalOptions::locked_scan of
  them, 1 by default, in a queue under a lock, looked at only by a worker
  that finds it free) in the sequential search, the shared queue and the
  new scheme affinity (AffinityBranchAndBound, BBScheme::affinity), whose
  workers keep the children within the window in a local queue, dive only
  into a child within it, and hand the others, and half of them to an idle
  worker, to a shared pool; the feasible
  value of a child given with it by an evaluator that evaluates the children
  at once (sink( c , e , v ) or BBChild::feasible), offered to the incumbent
  at the generation; the option shared_bound, a bound of every node read at
  each extraction; the feed BBFeed of the nodes a caller hands to a running
  search (sequential, shared, affinity, also through
  parallel_branch_and_bound()), with the bound of those still to come; the
  option ties_by_depth; the example RandomTree, a random tree
  of integer bounds with ties, and the tool BranchAndBoundCounts, which
  counts the evaluations and the moves against a textbook best-first search;
  the cases bb-local and bb-affinity-thread, -openmp and -fastflow
- BranchAndBoundBench --help, which prints the options and runs nothing,
  --algo affinity among them, and the options --locality-select,
  --locality-count, --locality-abs, --locality-gap, --locality-scan and
  --locality-locked-scan (the fields of BBLocalOptions) and --ties_by_depth,
  with the defaults of the library, so that the timings compare the
  selection by locality too

- the incremental Branch-and-Bound: IncrementalBranchAndBound keeps the
  leaves of its searches and, after a batch of typed modifications of the
  problem (BBModifications.h: BBRegionRestricted, BBRegionEnlarged,
  BBObjectiveChanged with an optional correction of the bounds,
  BBBoundsInvalidated, BBIncumbentInvalidated, BBIncumbentRevalued and
  BBNodesUpdated, each with a test of the nodes it concerns, coalesced
  within the batch by BBBatch), repairs each leaf by the rule of each event
  and searches only the subtrees it reopens, by any scheme of
  BranchAndBoundScheme.h, the repair split among the workers, or by the
  rule of the whole batch (BBRepair::per_batch); the leaves keep the
  feasible value of their evaluation (BBLeaf::value), which gives the next
  search a starting incumbent when the batch drops the incumbent, and a
  feasible leaf with no child has that value as its bound; the knapsack
  (set_capacity(), set_profit()), the clique (remove_edge(), with
  strict_children, whose last child is the clique of the node alone, so
  that the children cover all the cliques of the node, and whose nodes are
  infeasible when their vertices are no longer a clique) and the
  flowshop (set_time(), update()) tell their changes, BitGraph::random() and
  Flowshop::random() give random instances, BranchAndBoundBench --changes
  counts the nodes evaluated by the two repairs and by a search from the
  root after each batch of random changes, the cases bb-inc, bb-inc-thread,
  bb-inc-openmp and bb-inc-fastflow of the tester check every re-solve
  against a search from the root, and section 13.12 of the manual states
  the rules of the events and proves the re-solve (the later sections of
  chapter 13 renumbered)
- MaxClique numbers the vertices by decreasing degree, by decreasing degree
  and then sum of the degrees of the neighbors, or in the smallest-last order
  of least width (MaxClique::Order, BitGraph::by_degree_sum() and
  by_min_width()), and with renumber recolors by the Re-NUMBER of MCS, the
  incumbent coming from cutoff( z ) of its workers (make_worker()), so that
  the sequential depth-first search with prune_level makes the calls to
  expand of MCSa/BBMC and MCSb in the three styles of Prosser (2012);
  BranchAndBoundBench --order and --renumber, the case bb-domains checks the
  six counts of brock200_1 against the raw results of that study, and
  section 13.20 of the manual says so
- Flowshop chooses the direction of each node by the rules MaxSum and MinMin
  of Gmys et al. (2020) besides their MinBranch (dynamic), evaluates at once
  the only completion of a node with one job left, as the code of those
  authors does, and taillard_optimum() gives the proven optima of ta001 to
  ta120 (the twelve open instances excepted); BasicKnapsack has the bound U2
  of Martello and Toth (martello_toth), the tree of the subsets by their
  next item (nary), as in the knapsack of the skeletons of Archibald et al.,
  and reads the files of the instances of Pisinger (pisinger(), the items
  by decreasing ratio and the larger profit first on ties, the order of the
  knapsack of YewPar, on which the tree of the subsets then evaluates at
  most the nodes of its sequential search); BranchAndBoundBench --branch max_sum and min_min,
  --kbound and --file for the knapsack, the case bb-domains checks the rules
  against the enumeration, U2 between the optimum and the bound of Dantzig
  and the reader on a file it writes, and sections 13.2 and 13.20 of the
  manual say so

- BS* of Kwa (AIJ 1989) among the bidirectional searches of BiBestFirst
  (BiPriority::bs, bsstar(), AStarBench --algo bs): the priority f, the
  direction of fewer open nodes and the stopping rule of Pohl, on the
  screening, trimming and nipping that BiFronts already does; on the 100
  instances of Korf it expands 12141623 nodes on average, 1.2% more than
  the BS* of Chen et al. (IJCAI 2017, Table 1), and the case bidir checks
  it with the other bidirectional searches
- the symbolic searches, on sets of states represented by the binary
  decision diagrams of Sylvan, an optional dependency (found by
  find_package(sylvan) or downloaded at the commit PBEFS_SYLVAN_COMMIT,
  taken by the makefiles from SYLVAN_ROOT) built into the library
  PBeFS::Symbolic: the concept SymbolicDomain (variables with finite ranges,
  operators of assignments and copies, a partial goal, an additive heuristic
  toward the goal and toward the start), SymbolicModel, which compiles it
  into relations partitioned by cost and merged up to a number of nodes and
  into the sets of each value of the heuristic, with a check of its
  consistency on all the states, the pattern databases of given patterns,
  maxed or added, seeded or not by a perimeter around the targets, the
  conditional effects, the derived variables of the axioms, the abstractions
  chosen during a bidirectional blind search from the perimeter of each
  direction, and the order of the variables, given or searched
  (SymbolicLayout), and SymbolicSearch with the breadth-first search,
  Dijkstra's algorithm and BDDA*, forward, backward and bidirectional (the
  stopping rule of the explicit bidirectional searches, the direction chosen
  by the nodes of its next image), List BDDA* as an option, the k cheapest
  plans (top_k(), forward or bidirectional), the path rebuilt from the sets
  expanded, and the images of the partitions computed one after the other,
  as tasks of Lace or on the workers of an executor; SymbolicSlidingTile and
  SymbolicPancake with the Manhattan distance and the gap heuristic,
  SymbolicSAS for the SAS+ tasks, AStarBench --algo sym-bfs, sym-dijkstra
  and sym-bdda, the cases sym-* of the tester against the explicit searches
  on the 8-puzzle, the 15-puzzle, the pancakes, the 8-puzzle of heavy tiles
  and SAS+ tasks, on the three executors, the page "Symbolic search" of the
  theory and the chapter 18 of the manual, and Sylvan in the CI (downloaded by CMake, installed for the
  makefiles on Linux and macOS); the recipes of the packages build without
  it
- the multi-objective searches, which return the Pareto front of the paths
  to a goal of a MultiObjectiveDomain, a domain whose edges cost a vector of
  K components with a consistent heuristic vector (MultiObjective.h, with
  ParetoSolution, the dominance checks and the frontiers of the states):
  MOAStar, the framework of Ren et al. (SoCS 2022) with the frontier of
  BOA* (Hernández et al., AIJ 2023), the AVL tree of EMOA* and TOA* (Ren et
  al.) or the array of LTMOA* (Hernández et al., IJCAI 2023), lazy or not
  and in any order of the objectives, and NAMOAStarDR, NAMOA* with the
  dimensionality reduction of Pulido, Mandow and Pérez de la Cruz (C&OR
  2015), in MOAStar.h; MOAStarPar, the parallel MOA* of Ahmadi et al. (ICAPS
  2025), on up to K! orders of the objectives sharing their upper bounds,
  and HDMOAStar, a label-correcting search distributed by the hash of the
  states, whose workers advance together within a window of f_1, the labels
  still traveling counted until their owners acknowledge them, and whose
  frontiers answer the labels out of the order of f_1 in a LayerIndex (a
  Fenwick tree of truncated frontiers over layers of f_1) or, for four
  objectives and more, a BlockIndex (the minima of blocks of f_1 in a
  segment tree), in ParallelMOAStar.h, on the three executors; MOBucketQueue, the OPEN of the
  buckets of f_1 for integer costs; MOHeap and LexSet in
  the three sets of data structures (MOStructures.h)
- MultiObjectiveGraph with the ideal-point heuristic and
  read_dimacs_objectives, the road graphs of DIMACS with the distances, the
  times and the objectives of the papers computed from the graph (arcs,
  degree, average degree, random), MultiObjectiveGrid, the grids whose moves
  cost random integers, tools/MOABench, and fetch_dimacs.sh --times
- the tests moa, against the enumeration of the paths of small graphs and
  grids and the traces of the examples of the papers, and moa-thread,
  moa-openmp and moa-fastflow; the page "Multi-objective search" of the
  documentation, with the proofs of the searches, and the chapter 17 of the
  manual, with the searches, their proofs and the domains
- the observers of the searches: an observer as the last template parameter
  of AStar, IDAStar, SPAStar, HDAStar, SafePBNF, PASE, FarmAStar,
  GreedySearch, LPAStar, DStarLite, HDLPAStar, HDDStarLite, BiBestFirst
  (BS* included), NBS, DVCBS, GBFHS, ParallelBidirectional and of every
  scheme of the B&B (BranchAndBoundSearch, SharedBranchAndBound,
  DistributedBranchAndBound, AffinityBranchAndBound,
  StealingBranchAndBound, MultiQueueBranchAndBound,
  DeterministicBranchAndBound, SelfSplitBranchAndBound,
  SkeletonBranchAndBound, through parallel_branch_and_bound() too, and
  IncrementalBranchAndBound), NestedObserver for a search run inside
  another one, given by
  set_observer() and called at the expansions (with the state of the
  parent along the path of g, with_parent_state() for the nodes without
  the pointer), generations, duplicates, pushes and pops of OPEN, messages,
  thresholds, incumbents, the right-hand sides set by the repairs of the
  incremental searches, and the evaluations, branchings and prunings of the
  B&B, the two directions of a bidirectional search as the workers 0 and 1,
  with NullObserver by default (SearchObserver.h); TraceRecorder, which
  records the events in a buffer per worker with a cap, a mask and a
  sampling period and writes them as JSON lines (TraceRecorder.h);
  default_open_t and search_open_t; tools/TraceSearch, the trace of a
  search on the 8-puzzle, the 15-puzzle, a grid, the n queens, Rubik's
  cube, the Towers of Hanoi, the pancakes, TopSpin or the knapsack, closed
  by a line with the result, the path, the counters and the instance; the
  tests observer, observer-more and observer-thread, -openmp and -fastflow;
  section 1.6 of the manual
- SequenceAlignment, the optimal alignment of up to 16 protein sequences as
  a shortest path in the lattice of their positions, with the sum-of-pairs
  cost 17 - S of the PAM250 scores S (or of a matrix read by read_scores),
  the heuristic of the optimal pairwise alignments of the suffixes, the
  features of Zobrist hashing (the position in each sequence, updated by
  the move), boxes of the lattice as the abstraction of AZH and AHDA* and
  as the nblocks of PBNF, and read_fasta for the files of BAliBASE;
  a linear gap penalty in place of the gap scores, random_sequences for
  the random instances of Jinnai and Fukunaga (JAIR 2017), level() and
  max_level(); AStarBench --domain msa, --matrix, --gap and --random, the
  test msa against the dynamic program on the whole lattice and against
  Needleman and Wunsch, and in data/msa the instances of BAliBASE of the
  benchmark sets of Jinnai and the 15 of BAliBASE 3.0 of the experiments
  of Kobayashi et al. (IJCAI 2011) and of Jinnai and Fukunaga
- the concept LevelDomain and HyperplaneDistribution, the hyperplane work
  distribution of Kobayashi, Kishimoto and Watanabe (IJCAI 2011) for the
  levelled graphs, with integer and fractional thickness and their rule
  for it; AStarBench --dist HWD and --plane, and the tests of its bound on
  the workers that the successors of a worker reach and of HDA* with it
- GridBoard, the boards of Burns et al. (unit or life costs, 4 or 8 moves,
  the corners cut), read with the row 0 at the bottom or at the top, and
  Grid built from a board: GridCost::life with its heuristic, the exact
  cost on the board without blocked cells, and the cutting of the corners
  in both adjacencies; AStarBench --domain board and --origin, the test
  board against Dijkstra, and representative boards in data/grid
- SlidingTile::read_positions for the instances given by the cell of each
  tile, TravelingSalesman::read_cities for the files of cities (Euclidean
  or Manhattan distances, the first n cities), AStarBench --metric and
  --file for tsp, the 100 and the 8 instances of the 24-puzzle of the
  benchmark sets of Jinnai, korf_1, korf_12 and korf_55, ten instances of
  40 cities, and the test files
- the tests of HDA* (Z, AZ, A), SafePBNF, SPA*, MQA*, the farm and PA*SE
  run also on alignments and on boards with life costs, and a check of A*
  against the expansions that every tie-breaking makes with a consistent
  heuristic (all the states of f* < C*, none of f* > C*)
- the bounded-suboptimal searches: a weight w >= 1 in SearchOptions (the
  class Weight, with exact fractions for integer costs) orders OPEN by
  g + w h in A*, IDA*, SPA*, MQA*, HDA* (threads and MPI), SafePBNF (then
  wPBNF) and FarmAStar, which return a path of cost at most w C* with the
  lower bound on C* they prove (Solution::bound); the parallel ones prune
  by w f and stop when no node of g + w h is below the incumbent, which
  keeps the bound in any order of expansion; drop_duplicates reopens a
  closed node only when the saving exceeds (w - 1)(h(u) - h(v)), which
  keeps the bound with a consistent heuristic; anytime makes the
  parallel searches go on until the incumbent is optimal, recording each
  path in Solution::improvements; with PBNFOptions::schedule SafePBNF is
  the Anytime Restarting PBNF of Burns et al. (2010); with no weight the
  searches run with UnitWeight, the weight 1 known at compile time, and
  their instructions per expansion stay those of before (on Korf #55 with
  one worker, within 3% for A*, HDA* and SafePBNF)
- AnytimeAStar, with Anytime Weighted A* (Hansen and Zhou, 2007) and ARA*
  (Likhachev, Gordon and Thrun, 2003) with its list INCONS; the optimistic
  search (Thayer and Ruml, 2008) and the Improved Optimistic Search (Chen
  et al., 2019); FocalSearch, with the focal search A*eps (Pearl and Kim,
  1982) and Explicit Estimation Search (Thayer and Ruml, 2011);
  PotentialSearch, the Dynamic Potential Search (Gilon, Felner and Stern,
  2016); LPAStar, the Lifelong Planning A* (Koenig, Likhachev and Furcy,
  2004), which repairs its search after the caller changes some costs
- LowGOpenList, a heap whose ties of f (or of the key) go to the smaller
  g, chosen by OpenKind::heap_low_g in astar(), anytime_astar() and
  optimistic_search() and by --open lowg in AStarBench: with a weight it
  breaks the ties of g + w h by the smaller f, which on the grids of Burns
  et al. expands 1.1 to 1.5 times fewer nodes than the larger g and finds
  cheaper paths, while the larger g stays better on the 15-puzzle
- the concepts DistanceDomain and PredecessorDomain, satisfied by
  SlidingTile and Grid (and the second by ExplicitGraph), Grid::refresh(),
  which reads again the costs of the map, and the keyed push( node , g ,
  key ) of the OPEN lists
- AStarBench runs the new searches (--algo awa, ara, optimistic, ios,
  focal, dps, lpa) with --weight, --dd, --anytime, --schedule, --optimism,
  --focal and --paths, and ends each line with the weight, the bound and
  the number of paths found
- ParallelIDAStar, the parallel IDA* below a frontier of units built by A*,
  by uniform-cost search or by the tree of fixed depth, each unit with its
  own threshold so that a unit whose subtree has no node of f below the
  bound sits the iteration out; the synchronous scheme (a barrier per
  iteration, the first goal found optimal) and the asynchronous one of
  AIDA* (the units by increasing threshold, until all reach the
  incumbent), the units scheduled by work stealing or by a shared cursor,
  longest first, the splitting of the stacks of Rao and Kumar, the lookups
  of the first levels below a unit in the table of the frontier, and the
  deterministic path of the first goal in the order of the units; on the
  three executors, and ParallelIDAStarMPI on the processes of MPI; --algo
  pida of AStarBench, the section of the theory, and the tests pida-thread,
  pida-openmp, pida-fastflow and pida-mpi
- the concept TreeOperatorDomain, the moves that a tree search skips
  besides the inverse of the last one (two turns of a face of Rubik's
  cube, two moves of a disk of the Towers of Hanoi, two commuting moves of
  TopSpin), which IDAStar and ParallelIDAStar use
- Permutation.h, the lexicographic ranking of the k-permutations by
  population counts, by the binary tree of Bonet, and the ranking of
  Myrvold and Ruskey; AbstractionPDB.h, the tables of any ranked
  abstraction with integer costs, built in parallel by the algorithm of
  Dial on the table, stored in 4 or 8 bits, saved and cached;
  PermutationPDB.h, the pattern databases of the permutation puzzles with
  orientations (PermutationDomain), their maximum or sum, and PDBDomain
- the domains PancakePuzzle and BurnedPancakePuzzle with the gap heuristic
  (and GAP-x), TopSpin, RubiksCube with the three tables of Korf (1997)
  and his ten instances in data/rubik, and the Towers of Hanoi with four
  pegs, any start and goal and additive tables of ranges of disks, with the
  20 instances of Siag et al. (2024) in data/hanoi; the tests permutation,
  abstraction, pancake, topspin, rubik, rubik-pdb and hanoi, and the
  domains of AStarBench
- DimacsGraph.h, the reader of the road graphs of the 9th DIMACS Challenge
  into an ExplicitGraph (which gets set_target()) with the consistent
  heuristic of the coordinates, a synthetic sample in data/dimacs,
  tools/bench/fetch_dimacs.sh for the real graphs, --domain road of
  AStarBench, and the test dimacs
- the lazy children of the B&B: an evaluator may give children( n ), a
  cursor that gives the children one at a time, in place of or besides
  branch( n , sink ), and child( n , k ), the child k without evaluating
  n; every search takes either, and prune_level ends the children of a
  node at the first one pruned (on brock200_1, 693899 children built
  instead of 7445660, with the same 524730 nodes evaluated)
- the modes of the B&B (BBMode): decide, which seeks a value within the
  target of the options and stops at the first one, and enumerate, which
  visits the whole tree and counts its feasible nodes in BBStats::
  solutions, both in every scheme through the test of pruning
- SkeletonBranchAndBound, the depth-first B&B of the search skeletons of
  Archibald et al. (2018, 2020): depth-bounded spawning, budget spawning,
  stack stealing (one child or all of a level) and ordered tasks by
  discrepancy, with the tasks as nodes or (indexed) as the paths of their
  choices, rebuilt by child( n , k ) or by evaluating the path
  (BBStats::recomputed); the schemes depthbounded, budget, stackstealing
  and ordered of parallel_branch_and_bound()
- racing_branch_and_bound(), the racing ramp-up of the Ubiquity
  Generator: the settings of BasicParallelBBOptions::race search the root
  at once with a budget of nodes, sharing their incumbents, and the scheme
  goes on from the open leaves of the best bound; parallel_branch_and_bound()
  runs it when race is not empty
- BBCheckpoint.h: the file of a checkpoint (open nodes, incumbent and its
  node, bound of the closed region, counters), written atomically, and
  checkpointed_branch_and_bound(), which runs any search in segments,
  writing a checkpoint after each, and resumes from the file of an earlier
  run; BBOptions::keep_open_only and BBSolution::closed_bound, which keep
  only the open leaves and the bound of the others; the serialization of
  the nodes moves here from MPIBranchAndBound.h
  (SerializableBranchAndBound)
- MPIHubBranchAndBoundSearch, the B&B over MPI of a master, hubs and
  workers as in ALPS: each process searches its own subtrees a unit of
  work at a time, and the hubs pair donors and receivers by the quantity
  and by the quality (the mean bound of the elite nodes) of their work,
  the master across the clusters (BBHubParams)
- IntervalBranchAndBound, the work stealing of intervals of leaves in a
  mixed radix (the Integer-Vector-Matrix of Mezmaz et al. and Gmys et
  al.) for the trees whose nodes of a depth have the same number of
  children (RadixBranchAndBound), each node evaluated once, so that with
  the optimum given the nodes evaluated do not depend on the steals
- the example domains of the B&B: UTS (with the trees T1, T2 and T3, of
  4130071, 4117769 and 4112897 nodes), MaxClique (bitset coloring bound,
  DIMACS reader, data/dimacs/brock200_1.clq), MaxCommonSubgraph (McSplit),
  SubgraphIsomorphism (forward checking, LAD reader), QAP (Gilmore-Lawler
  bound, QAPLIB reader, 15 instances in data/qaplib) and Flowshop
  (one-machine and two-machine bounds, forward, backward, alternate and
  dynamic branching, the instances of Taillard from their seeds)
- BranchAndBoundBench: the domains uts, clique, qap, flowshop, sip and
  mcs, the algorithms of the skeletons and ivm (and hub with MPI), the
  options of the race, of the modes, of the checkpoints and of the
  domains, and the column recomputed
- the tests bb-skel, bb-ivm (on the three runtimes), bb-modes, bb-race,
  bb-checkpoint, bb-domains and bb-hub-mpi, in test/bnb.cpp
- the concepts BidirectionalDomain (the goal state, the predecessors and a
  backward heuristic), BackwardOperatorDomain and MinCostDomain (the least
  cost of an edge), satisfied by SlidingTile, Grid and ExplicitGraph, whose
  arcs are kept reversed too, and the adapters ReverseDomain, for the
  reverse searches, and BlindDomain, without heuristics;
- the front-to-end bidirectional searches over one table of the nodes of
  both directions: the bidirectional Dijkstra's algorithm, MM, MMe, fMM( p )
  and BAE* (BiBestFirst.h), NBS (NBS.h), DVCBS (DVCBS.h), GBFHS and the
  bidirectional breadth-first search (GBFHS.h), with the bounds of each one
  or the largest of all the valid ones, and the page "Bidirectional search"
  of the documentation with their proofs;
- ParallelBidirectional, the two directions on two workers of an executor,
  PNBA* and the parallel versions of the bidirectional Dijkstra's
  algorithm, MM and BAE*;
- PEMSearch, the parallel external-memory searches PEM-A*, PEM-rA*, PEMM and
  PEM-BAE* with a cap on the disk, and IDDAStar, A* with immediate
  duplicate detection on the disk (A*-IDD), with the status disk_limit;
- the searches above in AStarBench and the test cases bidir, idd,
  bidir-thread, bidir-openmp, bidir-fastflow, pem-thread, pem-openmp and
  pem-fastflow.
- GreedySearch, the greedy best-first search and the search ordered by
  g + w h (w the weight of SearchOptions, infinite by default in
  GreedyOptions), with the OPEN lists of the satisficing planners as options that
  compose (GreedyOptions): eager or lazy evaluation, queues alternated by
  priority, each on a heuristic of a MultiHeuristicDomain with its ties
  broken by another, queues of the preferred successors of a
  PreferredDomain boosted at each new least value of a heuristic,
  type-based exploration, epsilon-greedy and Pareto queues, the ties broken
  FIFO, LIFO, by g or at random, reopening, a bound on g or g + h, and
  HeuristicCache, the evaluations kept across searches;
  EnforcedHillClimbing, with the preferred successors alone or first and a
  fallback on GreedySearch; IteratedSearch, a sequence of such searches
  each bounded by the best path before it, and lama_phases(); the concepts
  MultiHeuristicDomain, PreferredDomain, DeferredDomain, GoalFeatureDomain,
  RelevantFeatureDomain and PartialExpansionDomain, satisfied by
  SlidingTile (Manhattan distance and misplaced tiles, the moves that lower
  the Manhattan distance, the tiles in their goal cells, the operator
  selection function of EPEA*) and in part by Grid
  (the moves that lower the distance, the column and the row of the goal,
  the operator selection function of EPEA* with 4 and 8 moves and weighted
  cells)
- the width-based searches of WidthSearch.h on a FeatureDomain:
  NoveltyTable, IW(k), SIW and BFWS with the novelty computed for each
  value of the goal features to achieve (or of h) and of the relevant
  features of a relaxed plan
- ParallelGreedy, the parallel greedy searches with a shared OPEN list:
  KPGBFS, PUHF, PUHF2, PUHF3, PUHF4, SPUHF and OBAT, each with or without
  the separate generation and evaluation of the successors, on the three
  executors or in synchronous rounds in one thread, and GreedyTrace, what
  a search expanded and committed; HDGBFS, GBFS on a hash distribution;
  the test pgbfs-rounds computes the bench transition system of random
  graphs and of the 8-puzzle and checks that the constrained rules expand
  only its states, that OBAT commits in an order of GBFS and leaves at most
  k states of each h in DEFERRED, and the pathologies of KPGBFS and PUHF
- PEAStar and EPEAStar (PartialExpansion.h), PEA* leaving out of the
  stored value of a node the successors already stored with a g not larger
  (PartialOptions::skip_known) and both comparing real costs up to
  cost_slack() (PartialOptions::tolerance), FringeSearch, RBFS,
  BeamSearch, RealTimeSearch (LRTA* and LSS-LRTA*) and HPAStar on the
  grids, the options of all these searches in AStarBench, the evaluations
  as a column of its CSV (SearchStats::evaluated), and the tests
  gbfs, gbfs-queues, ehc, iterated, width, classic, realtime, hpa and
  pgbfs on each executor
- the searches by edges for slow evaluations: EPASE, the edge-based PA*SE
  of Mukherjee, Aine and Likhachev (SoCS 2022), w-ePA*SE with a weight,
  GePA*SE (SoCS 2023) with generalized, which evaluates the cheap edges of
  a state together, and the anytime A-ePA*SE and A-GePA*SE (SoCS 2023) with
  SearchOptions::anytime, which lower the weight as ARA* by weight_step,
  record each path in Solution::improvements and evaluate each edge at most
  once over the iterations; one worker selects and expands, waking the
  others one at a time, or with dispatcher off every worker does all;
  PWAStar, weighted A* whose workers evaluate the edges of one expansion;
  MPLP, the lazy search of Mukherjee, Aine and Likhachev (RA-L 2022), which
  checks a path when its last edge is evaluated and repeats the search only
  after a cost has changed; the concepts EdgeDomain,
  HeterogeneousEdgeDomain and LazyEdgeDomain; SlowEdgeDomain, which makes
  the edges of any domain cheap, expensive or missing; RobotNav2D, the 2D
  navigation of their experiments, with its maps and pairs of points in
  data/robot-nav-2d; the counter iterations of SearchStats, and evaluated
  counting the edges evaluated;
  the proofs on the page of the parallel searches; --algo epase, pwa and
  mplp, --domain nav2d, --edges and --step of AStarBench, whose lines end
  with the two counters; the tests edge and edge on the three runtimes
- wPA*SE: PASE with the weight of SearchOptions on the heuristic in the
  order of OPEN (with eps raised to it), as PWAStar and MPLP take it, and
  the states of OPEN examined for a safe one as an option (candidates, 64
  by default, 0 for all); the test pase on OpenMP and FastFlow
- PSDD, BFPSDD, IDPSDD and DynamicBoundedPSDD (PSDD.h), the searches by
  parallel structured duplicate detection on the nblocks of an
  NBlockDomain: PSDD by the breadth-first layers of Zhou and Hansen (2007),
  BFPSDD by the layers of least f of Burns et al. (2010), IDPSDD with the
  bound of PSDD raised as in IDA*, and DynamicBoundedPSDD with the bound
  given by a weighted A*; the goal is tested at the generation, but the
  search ends only when no node below the incumbent is left, so that the
  path is optimal within the bound also with edges of different costs, on
  the three executors; the nblocks and their scopes are now built by
  NBlockMap, shared with SafePBNF
- the option safe of SafePBNF, false for plain PBNF, without the hot
  nblocks
- the options sync_send and outsource of HDAStar (HDAOptions) and its
  channels as a template parameter: with LockedChannelsOf, whose inboxes
  are under a lock, and synchronous sends, HDAStar is PRA* (APRA* with the
  abstract distribution), and with outsource a worker lends its next node
  to a worker whose next node is at least that much worse
- the option synchronous of FarmAStar (FarmOptions), the rounds of the
  K-best-first search of Felner, Kraus and Korf (2003), whose expansions are
  the same at every run
- TDS, the Transposition-table Driven Scheduling of Romein et al. (1999):
  a parallel IDA* whose transposition table is split among the workers by
  the distributions of HDAStar, each node sent to the owner of its entry
  and pushed on its stack only if its state was not pushed in the
  iteration with a g not larger, each iteration a computation of the
  mailbox of ADS
- MultiAStar, a portfolio of A* searches with their own ties, the first
  one to end giving the path and stopping the others
- BreadthFirst, the breadth-first search, and cost_bounded_dfs (the
  solve( bound ) of IDAStar), the single iteration of IDA*
- BatchAStar, the batch weighted A* of Agostinelli et al. (2019), which
  expands K nodes per cycle, orders by g + w h and computes the heuristic
  of the new successors of a cycle in one call of heuristic_batch() for the
  domains of the new concept BatchHeuristicDomain; optimal with w = 1 for
  every K, A* with K = 1
- the bounds of IDA*-CR of Sarkar et al. (1991) as an option of IDAStar,
  IDPSDD and TDS (DeepeningOptions and CutoffHistogram in Deepening.h): the
  next bound is the largest f of the first buckets of the binary histogram
  of the f pruned that hold growth - 1 times the expansions of the
  iteration, or the last step of the bound doubled when fewer were pruned,
  and the
  iteration of the first goal above the least f pruned before is completed
  as a branch-and-bound unless the option optimal is false, the cost then
  exceeding the optimum by at most the jump of the bound
- GridNBlocks, the nblocks of Grid as rectangles, with coarse() for a map
  cut into a number of columns and rows, the abstraction of the grids of
  Burns et al. (2010), and the option --nblock <w>x<h> or coarse:<c>x<r> of
  AStarBench
- the searches psdd, bfpsdd, idpsdd, dynpsdd, pra, kbfs, multi, tds,
  batch, bfs and dfs of AStarBench, with the options --safe, --mult, --bound,
  --weight, --sync, --recv, --lend, --growth and --optimal, and the tests
  of all of them, on the three executors for the parallel ones, SafePBNF
  also on FastFlow
- classical planning as a domain of the library: SASTask, a SAS+ task
  read from the output.sas (version 3) of the translator of Fast Downward,
  the axioms and the conditional effects refused, and its STRIPS view
  StripsTask; the heuristics h^max, h^add, h^FF (RelaxedHeuristic), LM-cut
  (LMCut) and the pattern database of a projection (SASPatternDatabase,
  the greedy pattern of the goal variables and their parents in the
  causal graph); Planning< W >, the domain with the state packed in W
  words, a decision tree of the operators as successor generator, the
  facts as features, the abstract features of FAZHDA* (the 30% of the
  variables of largest fluency left out, the others bisected by
  GreedyAFG), the nblocks of SafePBNF and AHDA* by the greedy abstraction
  of structured duplicate detection (with the threshold of DAHDA* as an
  option), and the codes of the operators with an inverse, whose children
  do not generate their parent; tools/pddl2sas.py, which writes the
  output.sas of a STRIPS task in PDDL, the 28 tasks of IPC of
  data/planning with their optimal costs, --domain planning of AStarBench,
  and the tests planning, planning-thread, planning-openmp,
  planning-fastflow and the planning tasks in the test mpi; the
  merge-and-shrink heuristic SASMergeAndShrink (linear merge by the causal
  graph and the goal, greedy bisimulation within a bound of states, 1000 by
  default), and the groups of the features and the transitions of the
  domain transition graphs of Planning
- SearchOptions::goal_at_generation, off by default: the sequential A*
  keeps the cheapest goal generated so far and stops when no entry of OPEN
  has a smaller f, still optimal with an admissible heuristic, and counts
  those goals in SearchStats::goals_generated; with the blind heuristic on
  the planning tasks it expands exactly the states closer than the optimum
- the work distributions built from the structure of a FeatureDomain
  (AutoDistribution.h): FeatureModel, a sample of the instance expanded by
  A* with the groups of the features (from the new concept
  FeatureGroupDomain, which SlidingTile satisfies, or inferred from the
  moves), the transition graph of each group weighed by the ground
  operators (from the new concept FeatureTransitionDomain, or the distinct
  operators of the sample) and by the moves of the sample, and the
  operators by frequency; on it GAZHDA*, GRAZHDA* (by the sparsity of
  Jinnai and Fukunaga, by that of the sample, or by the estimated
  efficiency, each DTG cut by enumeration up to 20 nodes and by the passes
  of Fiduccia and Mattheyses above), FAZHDA*, DAHDA* and AHDA* (the greedy
  abstraction of Zhou and Hansen stopped at a fraction of the features or
  at a number of abstract states), OZHDA* (as in the paper, or on the key
  bits of the most frequent operators), KZHDA* (the key, linear over GF(2),
  made to vanish on the change vectors of the most frequent operators by
  Gaussian elimination, Gf2Basis and kernel_table(), as many as the sample
  says), and
  auto_distribution(), which chooses among them and their fractions the
  one of largest efficiency estimated on the sample;
  TableZobristDistribution and FeatureAbstraction, Zobrist hashing on any
  table or feature projection; the hand-made projections of the
  sliding-tile puzzle (SlidingTile::tile_abstraction(), TileRegions);
  SearchStats::search_overhead() and storage_balance(); --dist GAZ to AUTO
  and tile:<regions>[:<tiles>], --sample, --cost, --so and --estimate of
  AStarBench, with the columns LBstored, SO, estCO, estLB, sparsity,
  effesti and chosen; and the test distributions, which also checks the
  groups and the transition graphs of the planning tasks and runs HDA*
  with every distribution of auto_distribution_names() on blocks-6-2 and
  with the automatic one on logistics-4-0, with 1 and 3 workers
- HDLPAStar, the incremental search of LPAStar on the workers of HDA*:
  each worker repairs the states it owns, by Relax and Invalidate messages
  with absolute values and Wake when the key of the virtual goal rises, in
  an episode of two phases separated by barriers (the first freezes the
  states raised, the second only lowers), whose end at an optimal path
  under any interleaving is proved on the page of theory; a choice
  between repair and restart from the changes, a prediction and a budget
  (IncrementalOptions); a window on the least key of all the workers, as
  the buckets of Delta-stepping, whose width adapts, so that the workers
  stay near the order of LPA*; HDDStarLite, the same on the reversed
  Domain; and max_raises(), the most underconsistent expansions of one
  state in an episode
- DStarLite, the D* Lite of Koenig and Likhachev (2002), and
  RobotDomain, the Domain reversed from a goal to a robot that moves;
  LPABuckets, the queue of the keys of LPA* on the BucketQueue of ADS with
  the ties to the least second key
- the concept EventDomain, the events EdgeCostChanged and GoalChanged and
  cost_changes_of(), DynamicGraph, a directed graph whose arcs, blocked
  nodes and goals change, with the gridworlds of the experiments of LPA*,
  Grid::cell_changed() and Grid::drain_events(), and the counters under,
  relaxes, invalidates, wakes, rescans, remote_reads, phases, restarts,
  delta and waits of SearchStats
- AStarBench runs --domain lpaworld, the gridworlds of DynamicGraph
  changed for --episodes episodes by --change or --flips, with a robot that
  moves if --robot 1, for --algo astar, hda, lpa, hdlpa, dstarlite and
  hddstarlite (--policy, --freeze and --window for the parallel ones), a
  line for each episode, also on a Moving AI map (--file, --scale) with
  squares of cells toggled (--square)

- the concept IncrementalFeatureDomain, whose for_each_feature_change( s ,
  t , f ) gives the features that the move from s to its successor t
  changes, satisfied by SlidingTile; the Zobrist and Abstract Zobrist
  distributions then give the key of a successor, the high 32 bits of its
  hash, which decide its owner (key_owner), from the key of its parent
  (successor_owners), and HDA* and HDAStarMPI keep the key in the padding
  of each node, so that they hash each successor in two lookups instead of
  15 on the 15-puzzle and the state that they expand in none: on Korf #1
  with one worker, with the exclusive or of SlidingTile below, 1369 to 1151
  instructions per expansion with Z and 1339 to 1143 with AZ
- DDDAStar, the A* with delayed duplicate detection on the disk, for the
  domains whose CLOSED would not fit in memory and whose states are
  reached by many paths: the External A* of Edelkamp, Jabbar and Schrödl
  (2004) with the hash-based detection of Korf (2008), i.e., buckets of
  equal g and h in files on the disk (RecordFile of ADS), split by the hash
  of the state, expanded by increasing f and then g, each file freed of
  its copies in a table in memory and of the states of the closed files of
  the same h, and the path traced back from the goal by the hash of the
  parent that each record carries; the concept DiskDomain (integer costs,
  trivially copyable states), DDDOptions (partitions, directory, buffers),
  --algo ddd of AStarBench, the section of the theory, and the test ddd

- the continuous integration checks, on a pull request, the lines that it
  changes in the style of the repository code-style (its variant spaces,
  which .code-format chooses, with no tabs and a space after a cast), whose
  action posts the changes that put them there as suggestions; the README
  says how to run its formatter before a commit
- MQAStar, the MultiQueue A*: SPA* with the OPEN list on the MultiQueue of
  ADS, a relaxed priority queue of 2p queues under a lock each, and the end
  of the search detected by a counter of the nodes in OPEN or being
  expanded, and with integer costs f and the complement of g packed in the
  key, so that the ties of f go to the deeper node as in AStar; AStarBench
  --algo mqa, and the tests mqa-thread and mqa-openmp
- ConcurrentClosed, the CLOSED list shared by SPAStar and MQAStar: with the
  data structures of ADS a set of pointers to the nodes in the
  ConcurrentFlatTable of ADS, read and filled with no lock, and 256 locks
  chosen by the address of a node, taken only when a state already there
  is reached with a smaller g (a duplicate takes none); with those of std
  and Boost the 256 shards of a NodeTable under a lock each that the two
  searches had before; SPAStar and MQAStar prefetch the places in CLOSED of
  all the successors of a node before looking any of them up, and MQAStar
  puts them into one queue of the MultiQueue under one lock and updates its
  counter of termination by one atomic step per expansion instead of two
- MultiQueueBranchAndBound, the parallel B&B on the MultiQueue of ADS, as
  MQAStar: the open nodes in 2p queues under a lock each, the children of
  a node pushed into one of them under one lock, and the end detected by a
  counter of the open nodes updated by one atomic step per node; the
  scheme multiqueue of parallel_branch_and_bound() (values atomic with no
  lock only), BranchAndBoundBench --algo multiqueue, and the tests
  bb-mq-thread and bb-mq-openmp
- PASE computes the hashes of the successors of a node without its lock
  and, under it, prefetches the places in CLOSED of all of them before any
  lookup, so that the lock is held for about one miss instead of one per
  successor

- the sequential A* over any Domain, i.e., an initial state, a goal
  predicate and a procedure that generates the successors of a state with
  the cost of their edges and their heuristic estimates, with the OPEN list
  on the two-level bucket queue of ADS for integer costs and on its 4-ary
  heap otherwise, the closed list in the open-addressing table of ADS with
  the hash stored next to the pointer, the nodes in its arena on huge
  pages, the slots of the successors prefetched before
  their lookups, and the generation of the parent pruned for the domains
  that give the operator of a move
- IDA*, the iterative-deepening A* of Korf (1985), for the domains whose
  CLOSED would not fit in memory: the depth-first search bounded by f and
  repeated with the least f that exceeded the bound, the parent pruned by
  its operator or by its state, and the expansions bounded by the node
  limit (IDAStar.h, idastar(), and --algo ida in AStarBench)
- the parallel searches of the survey of Fukunaga et al. (2017): SPA*, HDA*
  with the work distributions of Zobrist, abstract Zobrist, abstraction,
  perfect hashing, plain hashing and random hashing, SafePBNF, PA*SE and a
  master-worker farm with feedback, on the executors of ADS (its pool of
  C++ threads, OpenMP and FastFlow) with its channels, its mailbox that
  detects the end and its farm, and over MPI (HDAStarMPI, on the mailbox of
  the processes of ADS with the termination of Mattern)
- the domains of the sliding-tile puzzles up to the 24-puzzle (the boards
  of more than 16 cells packed, 5 bits per cell, into an integer of 128
  bits, Word128; the 50 instances of the 24-puzzle in data/24-puzzle),
  with the Manhattan and the pairwise heuristics, of the grids with 4 and 8
  moves (random maps and the
  maps of Moving AI), of explicit graphs, and a domain with artificial work
  per expansion
- the best-first search with an incumbent, i.e., branch-and-bound, of a
  problem satisfying the concept BranchAndBound (root(), evaluate( n ) and
  branch( n , sink ), possibly a worker of its own per thread): the nodes
  evaluated when they are extracted, pruned when they are generated, when
  they are extracted and after their evaluation, the selections
  best-first, depth-first, breadth-first, best-estimate and plunging, the
  end when no open node can improve the incumbent beyond an absolute or
  relative tolerance,
  minimization and maximization, an initial incumbent, a callback on each
  new one, and node and time limits; sequential (BranchAndBoundSearch) and
  parallel with a shared queue (SharedBranchAndBound) or with distributed
  queues (DistributedBranchAndBound) and master-worker on a farm with
  feedback (FarmBranchAndBound) on the executors of ADS, and with one
  MPI process per worker (MPIBranchAndBoundSearch), tested on
  the 0-1 knapsack against the dynamic program; the design is in
  docs/branch-and-bound.md
- the values of the branch-and-bound (bounds, feasible values, incumbent and
  absolute tolerance) of the value_type of the problem, double if it gives
  none: any signed type with a total order and its BBValueTraits (given for
  the arithmetic types, to be specialized for others, e.g., the rationals
  of an exact arithmetic), with BasicBBOptions, BasicParallelBBOptions,
  BasicEvaluation and BBSolution< Node , V >, of which BBOptions,
  ParallelBBOptions, Evaluation and BBSolution< Node > are the case of
  double; the incumbent shared under a lock for a type without a lock-free
  std::atomic, and the values sent by MPI as their bytes. BasicKnapsack
  rounds its bound down for an integer type, which prunes the nodes whose
  bound rounds to the incumbent (--values long in BranchAndBoundBench), and
  the case bb-values checks every scheme with integer and rational values
- the deterministic parallel branch-and-bound (DeterministicBranchAndBound),
  by synchronous rounds of the `round` best open nodes, evaluated by the
  workers against the incumbent of the start of the round and merged in
  their order, whose outcome depends neither on the timing of the workers
  nor on their number, on the three runtimes; the tests check that it is
  the same with 1 to 8 workers and at every repetition
- StealingBranchAndBound, the parallel branch-and-bound by work stealing:
  each worker keeps the children it generates in its own queue, and steals
  about half of the queue of another worker only when its own is empty, so
  that it stays in its part of the tree, on the three runtimes; its
  scheme is named stealing (BBScheme::stealing), and the tests check it as
  the shared and the distributed searches, by cutoff and by its name
- the data structures of A* chosen at compile time (PBEFS_STRUCTURES in
  CMake, PBeFSSTRUCT in the makefiles, Structures.h): those of ADS (the
  default), of the standard library or of Boost, with the same interface,
  the adjacency of the grids and of the explicit graphs included (the
  GridGraph of ADS, which gives the costs of the moves too, and the
  ArrayGraph of ADS or the graph in compressed rows of Boost); the CI runs
  the tests with each of them, and tools/bench/structures.sh with
  structures.py compares on them A*, and HDA* and SPA* by the number of
  threads, on instances of growing size
- the choice of the branch-and-bound by a value (BranchAndBoundScheme.h):
  BBScheme names the searches of the core, bb_scheme() reads it from its
  name and parallel_branch_and_bound() runs the search of the scheme, so
  that a client gets every new scheme with no change of its own
- SelfSplitBranchAndBound, the SelfSplit of Fischetti, Monaci and
  Salvagnin (2014): the tree is sampled sequentially until there are
  ParallelBBOptions::split open nodes per worker, which are then dealt to
  the workers in the order of the selection, and each worker searches its
  subtrees apart, with its own evaluator and incumbent, so that the
  outcome depends only on the split and on the number of the workers, on
  the three runtimes; the sampling ends with a dive to a leaf, whose
  incumbent the workers start from (ParallelBBOptions::split_dive), and
  with ParallelBBOptions::split_shared the workers prune also by the best
  incumbent of all of them; BranchAndBoundSearch takes the worker whose
  evaluator it uses, and prunes also by BBOptions::shared_incumbent, a
  value read from outside at each extraction
- the incumbent given to the evaluator of a worker by cutoff( z ), if it
  has one, before each evaluation and branching, in every branch-and-bound
  (in the deterministic one, the incumbent of the start of the round), so
  that a relaxation can stop as soon as it cannot improve it
- the reoptimization of a branch-and-bound: with BBOptions::keep_frontier
  the Solution holds the leaves of the tree explored (pruned, feasible,
  infeasible, or left open by a limit), and solve( seeds ) starts any of
  the searches from a given set of nodes instead of the root; over MPI each
  process keeps its own leaves and starts from its own seeds
- BBOptions::on_bound, called during the search with a bound on the
  optimum, in the sense of the bound of the Solution, each time it
  improves, read every BBOptions::bound_period evaluations of a worker (64
  by default) and once at the end, one call at a time: by the sequential
  search and by the shared, distributed and stealing ones, through the race
  and the checkpoints too; the bound covers the open nodes, those being
  evaluated, those traveling between the workers (counted by their senders
  until their owners count them, or by the slot of a thief lowered before
  it steals) and the leaves pruned, and with no on_bound the searches keep
  nothing for it; the tests of bb against the optimum of the knapsack
- SearchOptions::expected_nodes, which sizes the closed list at the start
- the examples after Russell and Norvig, whose results are tests: the
  8-puzzle (with the heuristics h1, h2 and that of Nilsson), the 15-puzzle,
  pathfinding on a weighted grid, route finding in Romania, the vacuum
  world, the n queens (with the placement checked apart from the search),
  the missionaries and cannibals, the water jugs and the traveling
  salesman with the bound of the minimum spanning tree
- the tester, with the instances of Korf, the grids and the explicit
  graphs, under AddressSanitizer, UndefinedBehaviorSanitizer and
  ThreadSanitizer in the CI
- tools/AStarBench and tools/AStarBenchMPI, one line of CSV per run, and
  tools/bench/campaign.sh and tools/bench/tables.py, the runs and the
  tables of the benchmarks
- table F of tools/bench/campaign.sh, the scaling of every parallel search
  with the number of cores on every problem of the examples, each sized so
  that the sequential search takes about 1 to 10 s: HDA* with every
  distribution the Domain gives on the threads, OpenMP and FastFlow, SPA*,
  SafePBNF, the farm and HDAStarMPI, PA*SE with slow expansions, and on
  the knapsack and on the traveling salesperson problem every scheme of
  the branch-and-bound on every runtime, its farm and its MPI search, with
  the cost of every run checked against the sequential one; tables.py
  gives for each problem the median speedup over the sequential search and
  its range over the instances, and its A/A noise.
  tools/BranchAndBoundBench and tools/BranchAndBoundBenchMPI run the
  branch-and-bound with the columns of AStarBench, and AStarBench solves
  the problems of the examples, sized by --size, and the grids with
  weighted cells
- the build with CMake (installed package found by
  find_package(PBeFS)) and with the makefiles, which adapt to the
  operating system and to the compiler (makefile-OS), take the places of
  the external libraries from extlib/makefile-default-paths-linux, -macos
  and -win unless the command line or extlib/makefile-paths give them, and
  give a client the objects (makefile, makefile-c) or the library already
  built (makefile-inc, with makefile-lib to build and install it); the
  version from the git tag; the CI builds and tests with CMake and with the
  makefiles, with g++ and clang++, on Linux, macOS and Windows (MSYS2, and
  MSVC with CMake)
- the documentation on the pages of the repository, a site of Sphinx with
  the theme of Read the Docs (and a switch to its dark version, the content
  1300 pixels wide, the sidebar fixed and scrolling on its own) written
  from the README by docs/pages.py (MyST), with the API reference that
  docs/apiref.py writes from the XML of Doxygen as a tree of layers (core,
  astar, bnb), groups of headers, headers and classes, rendered by
  Breathe; a warning of Doxygen fails the build of the site. The line
  coverage is on Coveralls, and the release workflow attaches to each
  release the source tarball PBeFS-X.Y.Z.tar.gz with its sha256
- the site of Doxygen next to that of Sphinx, in its directory doxygen:
  docs/doxygen/Doxyfile with doxygen-awesome-css 2.5.0 (MIT, in
  docs/doxygen/awesome) in its sidebar-only version, light or dark as the
  system is, the README as main page, the classes without the namespace,
  and Topics that hold the tree of the site of Sphinx (PBeFS.h, then the
  layers, their groups of headers, the headers with their classes and
  concepts), which docs/apiref.py writes into build-docs/modules.dox with
  no change to the headers; the design note goes under the layer bnb by
  the input filter docs/doxygen/markdown.py, which also sends the links of
  the Markdown files that Doxygen cannot follow to the site or to GitHub.
  The overloads in the outline of a page show the types of their
  parameters (docs/doxygen/outline-overloads.js), and custom.css puts the
  long types of the members, the titles of the groups of members and the
  entries of the outline on more lines. The pages of Sphinx link their
  headers and classes to the site of Doxygen, the headers list their
  concepts, the signatures of the dark theme are on a dark background, the
  cells of the tables wrap, the titles and the captions of the menu are
  in sentence case, and a warning of Doxygen or of Sphinx fails the build
- the pages of the theory in docs/theory, under the caption Theory of the
  site of Sphinx and in the Documentation of the layers astar, bnb and
  symbolic of the site of Doxygen, each in a group of its own: best-first
  search and A* (the notation, admissibility and consistency, the
  invariant of OPEN and the optimality, the reopening, the ties, and the
  cost of each operation on the heap, the bucket queue and the hash
  table), the parallel A* searches (the overheads, the condition of
  termination, SPA*, the farm, HDA* with its distributions and the
  counters of its end, Safe PBNF and PA*SE, and a comparison),
  branch-and-bound as best-first search (the bounds, the pruning, the
  invariant and the reported bound, the selection rules and A* as a
  special case), the parallel branch-and-bound (the anomalies, and the
  correctness, termination and determinism of each scheme), and the
  bounded-suboptimal, anytime and incremental searches, the bidirectional
  searches, the greedy searches, the multi-objective searches (in a group
  of the API reference of their own), the pattern databases and the
  symbolic search, which link the design note and cite the references of
  the README by section; the formulae are written between dollars, which
  MyST renders and docs/doxygen/markdown.py turns into those of Doxygen,
  whose site has MathJax 3, and pages.py sends the links of the pages to
  the headers to their pages of the API reference and the citations of the
  design note to the references
- the pseudocode of every search, with numbered lines and the conventions
  of the page of the theory on A*, in the comment of its header (AStar.h,
  SPAStar.h, HDAStar.h, HDAStarMPI.h, SafePBNF.h, PASE.h, FarmAStar.h,
  BranchAndBound.h, ParallelBranchAndBound.h,
  DeterministicBranchAndBound.h, SelfSplitBranchAndBound.h,
  StealingBranchAndBound.h, FarmBranchAndBound.h, MPIBranchAndBound.h),
  each with the section of the paper it follows and with why it is correct, and
  of the dynamic program of Held and Karp in TravelingSalesman.h, with its
  recurrence and its cost; the formulae of the comments of the headers, of
  the README and of the design note are in LaTeX (`\f$ \f$` in the comments,
  dollars in the Markdown), and in the site of Doxygen the mentions of the
  design note in the comments of the headers link its page
- the recipes of packaging/ for vcpkg, conda-forge, Homebrew, Debian and
  Ubuntu (libpbefs-dev, with deb.sh for the binary package and for a PPA),
  Conan Center, Spack, Nix (with flake.nix at the root), the AUR, MSYS2,
  xmake-repo and Meson WrapDB, all on the tarball of the release, with
  OpenMP where the compiler has it, MPI only where the channel lets one
  choose it, and without FastFlow, which no channel packages; bump.sh
  writes the version and the checksums of a release into all of them, and
  packaging/test is the project that each of them builds against the
  installed package; the workflow packaging.yml builds and tests the
  formula of Homebrew on macOS, the port of vcpkg and the package of MSYS2
  on Windows, the package of the AUR on Arch, the Debian package and the
  port of WrapDB, and the README gives the use with FetchContent and
  CPM.cmake
- the pkg-config file pbefs.pc, installed with the library
- tools/bench/launch.sh, which starts a campaign detached by nohup and
  setsid, with its PID (the group of its processes) saved
- the pattern databases of the sliding-tile puzzles (PatternDatabase.h):
  TilePattern ranks the placements of a pattern, PatternTable holds the
  distances of its abstraction with the blank ignored or minimized, built by
  a breadth-first search by layers in parallel on any runtime (two bits per
  state with the blank minimized), AdditivePDB sums the tables of a
  partition (7-8, 5-5-5 and 6-6-3 of the 15-puzzle, 6-6-6-6 of the
  24-puzzle) and takes the maximum with the reflection about the main
  diagonal, and SlidingTilePDB is SlidingTile with that heuristic; the
  entries in bytes, in 4 bits as the excess over the Manhattan distance,
  modulo 3 in 1.6 bits and in 1 bit (the heuristic of a successor from that
  of its parent), compressed by the least excess of groups of ranks, and by
  rank and select over the nonzero excesses, all of them on the packed
  arrays and on the rank and select of ADS; the tables saved to and loaded
  from files with a versioned header and a checksum, and kept in a cache
  directory; the tests pdb and pdb-search, tools/PDBBench and
  tools/bench/pdb.sh, and the theory in docs/theory/pattern-databases.md
- tools/bench/rubik.sh, IDA* and the parallel IDA* on the ten instances of
  Korf (1997) with his tables, each run a process pinned to its cores, with
  a cap on time and memory, after an A/A of the same runs twice, and only on
  a machine at rest; the option --pdbinfo of AStarBench prints the time to
  build or load the tables of rubik, their sizes, means and largest values,
  and the heuristic of each start
- the Cartesian abstraction heuristics of planning refined by
  counterexamples (Seipp and Helmert, ICAPS 2013 and JAIR 2018):
  SASCartesianAbstraction, whose abstract states are Cartesian sets of
  values split, along an optimal abstract plan traced on the task, on its
  first unmet precondition, deviation or unmet goal, by the variable of the
  most refined abstract domain, until the plan traced is concrete, the
  initial state a dead end or a limit on the states, the transitions or the
  time is reached, with the goal distances of a backward Dijkstra search
  and the saturated costs of the operators, and SASAdditiveCartesian, the
  sum of the abstractions of the goal facts under saturated cost
  partitioning (Seipp and Helmert, ICAPS 2014), both admissible and
  consistent; PlanningHeuristic::cegar and cegar_add, the options
  cegar_size and cegar_time of PlanningOptions, and --heur cegar | cegaradd,
  --cegarsize and --cegartime of AStarBench
- the C++20 module pbefs (src/PBeFS.cppm, the target PBeFS::PBeFS_module),
  built and installed when PBEFS_BUILD_MODULE is ON, which exports with a
  using-declaration every name that the headers declare in the namespace
  PBeFS_di_unipi_it and in those nested in it but detail, the searches on
  MPI inside the #if of ADS_WITH_MPI and the symbolic ones inside that of
  PBEFS_HAS_SYLVAN; cmake/pbefs_module_exports.py, which
  writes the interface from the AST of the headers dumped by clang for each
  set of data structures, cmake/PBeFSCheckModule.cmake, which turns the
  option off with a warning where CMake, the generator or the compiler
  cannot build the module, the test module, which imports it and solves an
  8-puzzle by A* and IDA* and a knapsack by the B&B, and the jobs of the CI
  that build it with clang++, g++ 15 and the LLVM of macOS and check that
  the interface is the one the script writes
- the compact layout of the nodes and of CLOSED of AStar and HDAStar: the
  concept ReversibleDomain (predecessor( s , op ), the state that the
  operator op turned into s), given by SlidingTile, Grid and PancakePuzzle,
  CompactNode, a node without the pointer to its parent (24 bytes instead
  of 32 on the 15-puzzle), whose path trace_back() rebuilds from the goal
  backward by the predecessors and the lookups in CLOSED, search_node_t,
  path_to(), make_node() and set_parent(), which serve both nodes;
  IndexNodeTable, CLOSED in the places of 8 bytes of the PointerTable of
  ADS (the high 32 bits of the hash and the index of the node in its
  NodePool, which gains at() and index()) on the ZeroPageAllocator of ADS,
  ClosedSlots and closed_table_t, which choose it or NodeTable, and
  NodeLayout, which astar() takes to run either layout; the counters bytes
  (the nodes, CLOSED and OPEN at its largest) and sent_bytes of
  SearchStats, the static entry_bytes() of the OPEN lists and
  open_entry_bytes(), AStarBench --layout compact | wide and the columns
  layout, bytes and sent_bytes, and the case layout of the tester, which
  checks on the 8-puzzle, the 15-puzzle, the grids, the pancakes and the
  map of Romania that both layouts give the same expansions, successors,
  duplicates and nodes, and the compact one fewer bytes

- the type in which the nodes store g and h, stored_cost_t< D >: the
  member type stored_cost_type of the Domain if it declares one, its
  cost_type otherwise; std::uint16_t on SlidingTile, PancakePuzzle,
  BurnedPancakePuzzle, TopSpin, TowersOfHanoi and RubiksCube. Node and
  CompactNode take the type of the stored costs and whether they keep the
  key as two more template parameters (by default the cost type and the
  key, as before), and declare their cost type as cost_type, in which
  their costs are read (node_cost_t), OPEN keeps its keys and the search
  does its arithmetic; store_cost(), store_g() and store_h() write a cost
  in a node and throw std::overflow_error if it does not fit. NodeKey,
  KeyedNode, KeyOf and layout_node_t; NodeLayout::compact_full and the
  option --layout full of AStarBench and PDBBench, the layout before (the
  costs in the cost type, the key in the nodes and in the messages of
  HDA*); the case node-memory; sections 3.7, 9.1, 9.2 and 9.7 of the
  manual

- IndexBucketOpenList, the bucket queue of OPEN whose cells hold the
  index of the node in its NodePool, 8 bytes, instead of the pointer, 16
  (BucketOpenList with the sets std and boost); NodePool::index_of(), the
  index of any node of the pool, O(1) for the last one allocated and by a
  binary search among the chunks otherwise; make_open(), which builds an
  OPEN list on the pool of the nodes if it takes one; section 3.3 of the
  manual

### Changed

- The default ties of HDLPAStar, Ties::automatic, are Ties::deep (toward
  the larger g) from 2 workers on, i.e., in every parallel search, and
  those of HDDStarLite are Ties::lpa at any number of workers (before,
  Ties::deep from 4 workers on in both): the new
  IncrementalOptions::deep_from gives the threshold, 0 (the default)
  taking deep_ties_from of the search (2 in LPAStar and HDLPAStar,
  IncrementalOptions::deep_never in HDDStarLite, which as deep_from keeps
  Ties::lpa at any number of workers), and deep_ties() of HDLPAStar and
  HDDStarLite tells the ties chosen; Ties::deep and a positive deep_from
  still give the deep ties to HDDStarLite. detail::lpa_deep_ties() takes
  the options and the threshold of the search; AStarBench --ties
  automatic gives lpa-same the threshold of hdlpa and dstarlite-same that
  of hddstarlite. With the start fixed the deep ties never expanded more
  than those of LPA* beyond the noise at 2 and 4 workers (geometric means
  of the ratio 0.82 and 0.93 over 32 configurations), while with the robot
  they expanded more on 10 of 30 configurations at 2 workers and on 7 at
  4, with geometric means of the ratio 1.71 and 1.54 (1.06 and 1.01 over
  the 24 configurations with at least 5 expansions per episode), mostly
  with the changes far from the path (manual, section 6.9). The test
  hdlpa-thread checks the thresholds, the overrides and 20 episodes of
  HD-LPA* on 2 workers against A*

- ADS is pinned at 666962f1 (PBEFS_ADS_COMMIT), which requires Google
  Highway: CMake takes the Highway installed, or else the release that ADS
  downloads and installs beside it (its headers taken as those of the
  system, as those of an installed one are), and PBEFS_WITH_HIGHWAY (ON)
  builds a downloaded ADS on it, OFF leaving it out with the scalar code of
  ADS. The vector kernels of ADS are compiled for the instructions that the
  flags of the compiler give (-march=native for those of the machine at
  hand), or for every set with ADS_SIMD_DISPATCH, which makefile-c passes on
  as ADS_SIMD_DISPATCH=1; extlib/ads-backends.cpp checks the operations on
  vectors and the dispatch that ADS uses. Every job of the CI that builds
  installs Highway from apt, Homebrew or MSYS2 (with MSVC, ADS downloads
  it); since GCC rejects the static functions of Highway in a module,
  PBEFS_BUILD_MODULE is turned off with a warning with GCC on an ADS with
  Highway, and the module by g++ 15 of the CI is built without it. The
  README and section A.1 of the manual say so
- the loop of BestFirstEngine::run() inlines every call of its step only
  for a Domain or a BranchAndBound problem that declares static constexpr
  bool flatten_search = true (flattens_search_v of SearchModel.h, flatten
  of DomainModel and ProblemModel), the domains that wrap another
  (ReverseDomain, BlindDomain, SlowDomain, SlowEdgeDomain, PDBDomain and
  RelativePDBDomain) having the value of the one they wrap, and for every
  type of a program compiled with PBEFS_FLATTEN_SEARCH defined, as the
  benchmarks AStarBench, BranchAndBoundBench, PDBBench and MOABench are
  with the new option PBEFS_FLATTEN_SEARCH of CMake (OFF by default; make
  FLATTEN=1 for the makefile of tools; fetch.sh of tools/bench/sota turns
  it on unless FLATTEN=0, as in the dry run of the CI, whose runner has
  too little memory for it): the counters are unchanged, the
  instructions of the benchmarks so compiled are those of before, and
  those of a search without flatten are 19 to 48% more on the 15-puzzle,
  the grids and the knapsack. The case flatten of the tester; section 2.3 of the manual

- The README is short: what the library does, the animations of the
  notebooks, the checks against the codes and the tables of the literature
  with the memory per node of the three sets of data structures, how to
  build it and use it, the links to the manual and to the API reference,
  how to cite it, the license and the works it cites. What it said in
  detail is in the manual, which gains appendix A (the build, the options,
  the CMake package, the packages, the makefiles, a first program, the
  documentation, the tests and the continuous integration, the protocol
  of the measures and the style of the code), the tables of the memory and
  of the caches of the three sets in section 3.13, the table of the random
  walks of the 24-puzzle in section 5.18, the comparison with HOG2 in
  section 4.15 and that with the code of GePA*SE in section 8.11, the scaling
  campaign of the problems of the examples in section 14.17, and the options
  of the benchmarks that it did not give. The site of the documentation
  keeps the README as its home page and its references as a page, the pages
  of the theory cite the bibliography of the manual, and bibcheck.py asks
  the README to list exactly the works it cites. The API reference puts
  IncrementalBranchAndBound.h and BBModifications.h in the group of the
  incremental searches of bnb

- CostPartitionStore stores no table whose entries are all 0 and stores
  once the tables equal to one already there for the same abstraction,
  found by a hash of the contents checked by comparison; table( k , i )
  returns a std::span, empty for a table not stored, and the new bytes()
  counts each table once, which bounds DiverseOrdersOptions::max_bytes
  and is DiverseOrdersReport::bytes. The new value_at( r , b ) and
  value( s , b ) return the value v if v <= b, and otherwise a value in
  ( b , v ], stopping at the first order whose sum exceeds b and, in an
  order of nonnegative entries, within its sum; the values without a bound
  do not change. The test cp-store checks the values, the sharing, the
  bytes and the bounded values on all the states of the 8-puzzle

- SearchOptions::expected_nodes sizes, besides the closed list of AStar and
  of the searches that already read it, the table of the states of PWAStar,
  PASE, EPASE, MPLP and FarmAStar, and the one of each worker of TDS and
  HDGBFS and of each process of HDAStarMPI, as HDAStar does;
  MOSearchOptions::expected_states that of each worker of MOAStarPar and
  HDMOAStar. With 0, the default, the tables start at 1024 slots as
  before, and the counters do not change either way. SafePBNF and PSDD (a
  table per nblock), ParallelGreedy (64 shards) and the searches on a
  concurrent table (SPAStar, MQAStar, HDLPAStar, ParallelBidirectional) do
  not read it. The test closed-sizing checks the tables built for n nodes
  (n insertions with no growth, twice with a reset() in between) and the
  same Solution and counters with 1 worker for the nodes stored, half of
  them and none expected; section 3.6 and chapters 1, 8 and 17 of the
  manual say which searches read the option.

- EPASEOptions::time_limit is SearchOptions::time_limit, inherited: in the
  anytime mode it ends the search at the end of an iteration with the best
  path, as before, and otherwise it stops the search with
  Status::time_limit (the option time of AStarBench for epase as well).
  PortfolioStep::run takes the time limit of the step and the stop flag
  after U. IDPSDD builds a PSDD for each iteration and DynamicBoundedPSDD
  one for each search, so that the time limit holds for all the iterations;
  HDLPAStar reads the stop flag at the start of solve() only, a repair
  stopped halfway leaving its structures broken; RealTimeSearch reads the
  time limit and the flag at each move, and not the node limit. The
  counters are unchanged

- A Domain whose stored_cost_type is narrower than its cost type may have an
  infinite h: AStar and HDAStar drop a successor of infinite h before building
  its node (still counted as generated), and keep closed, with h 0, the node
  of a dead end proved at its construction under deferred evaluation, which
  the new dead_end_node() tells by its flags (closed, never expanded). A dead
  initial state (infinite h) is kept closed and the search ends at once
  without a solution, with any node (with the costs in their own type it was
  expanded, or its infinite key broke the bucket queues); otherwise, with the
  costs in their own type the behavior and the counts are unchanged. The
  unused table_sum() of the case cost-partition is gone, and the parameter
  seed of run() of BranchAndBoundBench is marked used over MPI (two warnings
  of -Wextra). The case node-memory
  checks it on a line with a trap, deferred or not, A* and HDA*, against the
  costs in int.

- The strong stubborn sets of Planning are the pruning object of the domain
  (PlanningBase::StubbornSets, a SuccessorPruning, with
  PlanningBase::StubbornStats an alias of PruningStats): the searches apply
  them through the generic interface, while for_each_successor() and
  for_each_successor_state() of the domain give all the successors, read by
  path_cost() and plan(), so that the counters of stubborn_stats() are those of
  the search alone; their select() computes the set from the facts and asks the
  view of the applicable operators only to count them until the switch-off
  decides; PlanningOptions::stubborn_strict; the expansions of A* are unchanged
  (section 16.3 of the manual). Section 16.3 proves that the skip of the
  inverses keeps the pruned searches optimal also with operators of cost 0,
  which the case planning checks with A* and IDA* on a task whose plan flips a
  variable twice by inverses of cost 0.
- SASCartesianAbstraction and SASAdditiveCartesian are the instances of
  CartesianAbstraction and additive_cartesian() on the task seen as a
  FactoredDomain, with the same abstractions and the same counts of A*.
- The threshold of a unit of ParallelIDAStar starts at the largest f on the
  path from the root to it (pathmax), so that with an inconsistent heuristic
  no unit is searched below a node that IDA* cuts; with a consistent one
  nothing changes. With the rule depth and no unit bounds every unit is
  searched at every bound, those with an infinite threshold included, and
  the least f that IDA* cuts in the frontier is a candidate bound.
  ParallelIDAStarMPI starts from the same thresholds.
  With deterministic the units of an iteration are given in the order of
  the frontier (UnitOrder::index) instead of by the work of their last
  search; the path is the same, the work after the goal unit smaller.
- The pool of AffinityBranchAndBound is by default the MultiQueue of ADS,
  with 2p queues each under its own lock (one exact queue for one worker),
  instead of a queue under one lock that every worker took at each
  hand-over and at each extraction from the pool: the least bound of the
  pool is the least of the minima of its queues, read once in stickiness
  evaluations; a node popped is put back if the best local node is as good;
  the end is told by an atomic counter of the nodes in the pool or held by a
  worker, as in the MultiQueue search; lazy_children works as before. The
  pool under the lock is kept for BasicParallelBBOptions::locked_pool (the
  option --locked-pool 1 of BranchAndBoundBench), for a feed, for on_bound,
  and for values or nodes that the MultiQueue does not take. The shared
  queue is documented as the baseline of the schemes (sections 13.8 and
  13.24 of the manual, the README).
- An evaluated node of MaxClique keeps only the vertices that give its
  children (the branching set), with skip 0, and not the pruned set, which
  makes most of its coloring with the bounds of a pruned set; a node kept
  with lazy_children is thus smaller, and the counts do not change.
- campaign.py run moves to stale.csv, and so makes again, the runs of hda
  on the 24-puzzle older than the tables with the blank ignored that
  fetch.sh writes (those of before 04/12/2026 used the tables with the
  blank minimized, on which its A* finds longer paths).
- AStar and astar() with real costs order OPEN by the rounded keys of
  QuantizedOpenList by default (OpenKind::heap keeps the exact comparison),
  which changes their counts: on the 500 Moving AI problems of the campaign
  A* expands 5724728 nodes instead of 5841187, as many as HOG2 on each
  problem, with the same costs; with the goal test at the generation the
  incumbent is compared with the rounded keys
- The node of BasicKnapsack holds the items it takes as a chain of cells
  shared with its ancestors (node_type::taken, with takes( i ) and items( m
  )) in place of a vector of n bytes, so that a node costs 24 bytes and a
  pointer whatever n; serialize() writes the items taken rather than a byte
  per item, which changes the checkpoints of the knapsack.
- SafePBNF checks whether to switch nblock first without the lock of the
  graph, on the published best f of the free list, the published f of the
  interference scope and sigma_h, and takes the lock only when the worker
  may switch or has a hot nblock to set cold; a FREE wakes one sleeper,
  only when the free list was empty, and a worker that acquires an nblock
  with others left in the free list wakes the next one, instead of every
  FREE waking all the sleepers; sections 11.5 to 11.7 of the manual and
  the pseudocode of SafePBNF.h, with Propositions 11.10 and 11.17 (iii)
  proved again for the chain of wake-ups
- RubikPDBHeuristic and BasicRubikPDBHeuristic, PDBBench --puzzle rubik
  with nibble, byte and mod3, and the cube of the Python package do not
  build the table of the second set of edges when it is the image of the
  first by the half turn about the axis of L and R: the first is looked up
  at the conjugate by the half turn, with the same values and counts in
  half the memory of the edges (65378880 bytes for the tables of Korf
  instead of 86667840, 2.6 GB less with two sets of 8 edges in 4 bits);
  PDBBench with min still builds both tables, whose compressed entries
  differ
- The default of IncrementalOptions::ties (HDLPAStar, HDDStarLite) is
  Ties::automatic, i.e., Ties::deep with integer costs and 4 workers or
  more and Ties::lpa otherwise, so that the counts of those searches change
  with integer costs and 4 workers or more; AStarBench --ties takes
  automatic too
- The transition systems of SASMergeAndShrink and their goal distances are
  LabelledTransitions and goal_distances() of CostPartitioning.h, with the
  same results.
- the memory of the searches, with the same counts: with the structures
  of ADS, CLOSED (NodeTable and IndexNodeTable) built for
  SearchOptions::expected_nodes nodes has as many places as they need
  (ADS::ExactSize), slots_for( n ) = max(16, ceil(10 n / 7)) instead of the
  least power of 2 above 10 n / 7, i.e., the load 7 / 10 instead of
  anywhere from 7 / 20 to 7 / 10, and past it grows to the least power of
  2 at least 3 / 2 of its places; a table built with 1024 places, i.e.,
  with no expected_nodes, is the same as before; the cells of the bucket
  queue of OPEN lie in blocks of 2^16 that never move (ADS::BucketQueue),
  and the chunks of NodePool whose 2^16 nodes would take 2 MB or more take
  16 MB at least (a power of 2 of nodes), since the allocator of huge pages
  adds up to a huge page of address space to each such chunk, which doubled
  that of the nodes of 32 bytes and more under ulimit -v, while smaller
  nodes keep chunks of 2^16; NodePool::bytes() counts the nodes allocated,
  not their chunks, and the pool of Boost takes chunks of a fixed size. ADS
  pinned at its feature/memory-headroom e9510df8; sections 3.3, 3.6 and 3.7
  of the manual
- section 8.1 of the manual says that a parallel search started inside a
  worker of another one needs an executor of its own, and that two searches
  run at the same time in one process are better run without PBEFS_PIN
- EdgeCostRaised and EdgeCostLowered are the changes of ADS of the cost
  of an arc, ADS::mod::Raised and Lowered< ADS::mod::Cost ,
  ADS::mod::Arc< State > , Cost >, with the edge in the field h, and
  edge_change( e ) gives the EdgeCostChanged of either; BBBatch keeps the
  effects of its events, their classes for a search and their number in an
  ADS::mod::ClassSummary instead of counters of its own; sections 6.8 and
  13.12 of the manual
- Grid and DynamicGraph keep no record of their changes: the pull
  interface of the events is the EventLog of the search that takes them,
  attached to the subject of an observable Domain, so that a Domain with no
  observer pays nothing; drain_events() of Grid and DynamicGraph and the
  concept EventDomain are removed, take_events() of LPAStar and HDLPAStar
  take an EventSource, and DStarLite::take_events() and
  HDDStarLite::take_events() take the log of the Domain; the tests, the
  GraphReplanner of pbefs and AStarBench follow; sections 6.8 and 14.15 of
  the manual
- BBBatch merges the changes of the whole objective only when they carry a
  shift (or no correction), summing the shifts, and keeps apart those with
  a correction of each node, whose closures it no longer nests;
  BasicFlowshop::set_time() tells its constant correction as a shift
- LMCut runs the whole h^max search only in its first round: after a cut
  it settles again only the facts whose value decreases, from the effects
  of the cut, and chooses again the precondition of an operator only when
  the value of the operator changes; among the preconditions of largest
  h^max it chooses one in the goal zone, else one that no operator of cost
  zero adds, else the last in the sorted order (Lauer and Fickert, HSDIP
  2020) instead of the first, which takes A* from 61706 to 9025 expansions
  on depot p03 and from 500830 to 193846 on logistics-10 (those of Fast
  Downward); DDD A* in the test planning takes the pattern database, since
  LM-cut is not consistent; the queue
  is a bucket queue when the costs are small integers, and the operators
  are stored in compressed arrays; section 16.5 of the manual says so
- PDBBench takes --dist (Z or a distribution built on a sample of the
  instance, the code of GF(2) CZ among them), --sample, --cost and
  --layout for its A* and HDA*, and its line of the mode search ends with
  the distribution, the layout, the nodes sent, LB and CO (read by
  campaign.py and pdb.sh, the lines of before too); AStarBench and PDBBench
  choose the layout, HDA* in the wide layout and the distributions built
  on a sample through tools/BenchSearch.h; AStarBench --dump writes the
  worlds of lpaworld with blocked cells and their episodes, which the LPA*
  and the D* Lite of vss2sn/path_planning replay in the campaign of
  tools/bench/sota (drivers/pathplanning.cpp, against which the
  incremental searches are compared on the worlds of figure 9), whose
  worlds now check every episode against A* from scratch; the campaign has
  the code of GF(2) and the wide layout on the 24-puzzle too, and estimate
  counts the alignments and the maps of Moving AI where their instances
  are not there; sections 3.7 and 10.9 of the manual
- the campaign of tools/bench/sota measures the variants of PBeFS against
  the state of the art: the distribution of HDA* by a code of GF(2)
  (hda-CZ) on the 15-puzzle and the grids, the compact and the wide layout
  of A* and HDA*, DDD-A*, PEM-A* and the sorted DDD-A* (largest and least g)
  on the 15-puzzle, LPA*, D* Lite, HD-LPA* and HD-D* Lite against the
  searches from scratch on the worlds of Koenig et al. (the benchmarks
  lpa-fig8, lpa-fig9, lpa-robot), the bounds of MaxClique with and without
  the initial clique on 25 DIMACS graphs against CliSAT (its binary release
  only with --clisat), the B&B schemes with the selection by locality, and
  the incremental B&B against the search from the root (counts); the
  parsers of the episodes of lpaworld, of the lines of BranchAndBoundBench
  and of its batches of --changes, and of CliSAT; check compares the
  repair of the incremental B&B with the root; tables.py gives the time of
  the best reference over that of each variant, the bytes per node of the
  two layouts, the replanning against the search from scratch and the
  evaluations of the repairs over those from the root, and takes the
  largest cost of reference where a benchmark maximizes; fetch.sh builds
  BranchAndBoundBench, fetches the DIMACS graphs of the maximum clique and,
  when named, CliSAT, a file of a repository checked by its git hash
- the players of pbefs share one layout: a panel per search with its name
  above it, two lines under each panel, the bars of the comparison, the
  legend and the step, and a last frame that sums up the run in the same
  rows (gridviews._footer(), and _bar_rows() for bars split by worker),
  the bar of a search in the color of its marks in the panel;
  path_player() is drawn so too, race_player() and grid_race_player() end
  on a summary, and the labels say in words what they counted ("updated,
  not expanded" instead of "rhs set", the share sent and the load instead
  of CO and LB, the best value so far instead of the incumbent); the
  notebooks search-fog and search-traffic explain the cells updated and not
  expanded, test_players_keep_their_size checks that every frame of a
  player has the size of the first, and verify_browser.py records each GIF
  at the width of its view, so that the GIFs of the README are all recorded
  in Chromium at the scale of the views; section 1.6 of the manual
- AStar runs on BestFirstEngine of core/Engine.h, the one step of
  best-first search whose differences between the families are policies
  (Open, Closed, Eval, Children, Rule, Inc, Keep, Limits, Feed, Shared,
  Report), with the policies of a graph search of
  astar/GraphPolicies.h (GraphOpen, TableClosed, GraphEval,
  GraphChildren, GraphRule, GraphIncumbent, GraphLimits); its template
  parameters, its behavior and every counter unchanged, and the loop of
  BestFirstEngine::run() inlines every call of the step, so that the
  search executes fewer instructions than the loop it replaces with the
  bucket queue and the heap, either layout; section 2.3 of the manual
- run_workers( ex , p , f , stop ) and run_turns( ex , p , turn , stop ) of
  core/SearchUtils.h keep the first exception of a worker, call stop() so
  that the others end, and throw it again once all have returned: the
  shared-memory schemes of the B&B use them instead of a copy each, and
  HDAStar, SPAStar, MQAStar, MultiAStar, PASE, EPASE and SafePBNF now end
  and throw again the exception of an expansion instead of leaving the
  other workers waiting; the case astar-throw of the tester; section 1.6
  of the manual
- one incumbent shared by the workers of the parallel searches of both
  families: SharedIncumbent of core/Incumbent.h, whose value is read by
  one relaxed load when its type has a lock-free std::atomic and whose
  improve( v , f ) and locked( f ) update what goes with the value (the
  node of a B&B, the GoalRecord with the goal and the improvements of a
  search of a Domain) under its mutex; BBIncumbent derives from it, and
  HDAStar, SPAStar, MQAStar, SafePBNF, TDS and PSDD use it instead of a
  copy each of the atomic value, the mutex and the goal; every counter
  unchanged; sections 1.6, 8.4, 9.2 and 13.7 of the manual
- PWAStar runs its workers by run_workers( ex , p , f , stop ) too, whose
  stop ends the round of the worker 0 and of the helpers, so that an
  evaluation of an edge that throws, in the worker 0 or in a helper, ends
  the search and is thrown again instead of leaving the worker 0 waiting
  for the helper that threw; the case astar-throw checks it on PWAStar and
  EPASE; sections 1.6 and 8.9 of the manual
- the value of SharedIncumbent has a line of cache to itself, and the mutex
  and the payload start the next one, so that an improvement no longer
  writes the line that the workers read at each pruning test (a static
  assertion checks the layout); the order of the values is a template
  parameter, std::less by default; section 1.6 of the manual
- the pools of the parallel schemes in core/Pools.h: the concept WorkPool
  (push( w , k , b , x ) with the key and the bound apart, pop( w ),
  min_bound( w ), size(), empty(), drain( w , f ), leftovers( f )), the
  capability ChoosingPool, NoBound, PendingCount (the open nodes counted
  by a scheme whose pool does not tell the end), MultiQueuePool (the
  MultiQueue of ADS with the handles of the workers inside, whose entries
  are those of the MultiQueue, so that a pop moves the item once) and
  StealPool (its frontier of work stealing); MQAStar and
  MultiQueueBranchAndBound share MultiQueuePool and PendingCount instead
  of a copy each of the counter, and StealingBranchAndBound runs on
  StealPool; every counter unchanged; the cases pools-thread and
  pools-openmp of the tester; sections 1.6, 8.6, 13.8 and 13.9 of the
  manual
- one driver for each family of searches outside the best-first engine:
  deepen() of Deepening.h, the iterations of the iterative-deepening
  searches (the CutoffHistogram emptied for each bound, the
  branch-and-bound of the iteration of a goal, the next bound), which
  IDAStar, IDPSDD and TDS share instead of a loop each; LayerBuckets and
  layers() of the new Layers.h, the order of the buckets ( g , h ) and the
  loop of the layered searches, which DDDAStar and SortedDDDAStar share;
  the skeletons of SkeletonBranchAndBound count their tasks in a
  PendingCount, with its new add( k ), as the schemes on one pool;
  SearchStats::one_worker(), add_worker( w , kept ) and add_iteration(
  it ), the counters of a search by one worker, of a worker of a parallel
  search and of an iteration, which the searches use instead of a copy
  each of the sums; every counter unchanged; sections 1.6, 4.6, 4.11 and
  13.15 of the manual
- BranchAndBoundSearch runs on BestFirstEngine too, with the policies of
  a tree of bnb/TreePolicies.h (TreeConfig, TreeOpen with the dive and the
  selection by locality, TreeEval, TreeChildren with plunging, TreeRule,
  TreeIncumbent, TreeKeep, TreeLimits, TreeFeed, TreeShared, TreeReport,
  TreePolicies) and NoClosed of core/Engine.h; the engine starts from
  given nodes by run( seeds ), the leaves are taken by TreeKeep::take()
  and the incumbent is reset or revalued by TreeIncumbent::reset() and
  revalue(), the hooks of an incremental search; every counter unchanged,
  and fewer instructions than the loop it replaces; section 13.3 of the
  manual
- one outcome for the searches of both families: Outcome in core/Result.h,
  of which Status and BBStatus are aliases, with the names of both
  families (solved and optimal, unsolvable and infeasible), bound_held and
  bound_optimal of the exhaustive search, and time_limit and aborted for
  the searches of either family, ordered as proved, then resumable, then
  aborted, with proved() and resumable(); AStarBench, PDBBench and
  BranchAndBoundBench print the names of the new status_name() instead of
  indexing a table each; Sense, BBValueTraits and BBValue moved to core/Value.h, with
  ValueTraits, which reads BBValueTraits, and the concepts SearchValue and
  SignedSearchValue (= BBValue); the public names unchanged; sections 1.5
  and 13.1 of the manual
- AStar keeps on BestFirstEngine the exhaustive search with the tie gaps
  and the upper bound (BoundMode::prove), the lazy and the batch
  heuristic, the dominance, the parents of smaller order, the time limit
  and the stop flag, and its structures kept by search(): the policies of
  GraphPolicies.h hold GraphWork (the pool, CLOSED, OPEN and the buffers of
  an expansion) by reference, GraphRule the TieGapLimit, GraphIncumbent the
  best goal of the exhaustive search, GraphLimits the SearchBudget, and a
  node dropped at its selection with no expansion (pushed again by the lazy
  A*, dominated, a goal recorded) is the new Verdict::skip of the engine,
  on which no limit is tested; every counter unchanged; BranchAndBoundSearch
  keeps on TreePolicies the lazy children, the dominance, the stop flag
  and BBStatus::aborted; the parameters lazy_children, dominance,
  locked_pool, steal_group, stickiness and pending_batch, read by name
  [see Params.h], and the flags of AStarBench and BranchAndBoundBench that
  are their aliases; PendingCount::share() and SharedIncumbent::lower(),
  which MQAStar, MultiQueueBranchAndBound and HDAStar use; sections 1.5,
  2.3 and 13.3 of the manual
- campaign.py reparse reads again the raw outputs of the runs of PBeFS
  with the parsers of today and writes sota.csv again, so that a parser
  fixed after a campaign loses none of its runs
- the runs over MPI of tools/bench/sota/campaign.py and
  tools/bench/campaign.sh bind each rank to the CPU of its rank by numactl
  under mpirun --bind-to none, as the runs on threads are bound, instead of
  mpirun --cpu-set, which Open MPI 4.1 refuses (exiting at once, with no
  message) with one logical CPU per physical core, e.g. the CPUs 0,2
- tools/bench/sddd.sh takes DIVE (1, the bucket of largest g first, by
  default; 0, the bucket of least g), and the workflow Counts runs the
  sorted DDD-A* both ways on one worker and, on request, only the jobs that
  its input only names (algo-threads-dive)
- DomainSubject is ADS::mod::SubjectMember, and the coalescing of the
  events of an observable Domain within a batch of ADS is written on
  ADS::mod::coalesceByKey; BBBatch consolidates the events as they arrive
  in an ADS::mod::Pending (each run of ObjectiveChanged of every node
  merged, the events that a BoundsInvalidated of every node makes useless
  dropped when it arrives) and restricting() reads the union of their
  classes for a search in O(1); the changes of the moves of
  Grid::cell_changed() are kept in an ADS::mod::Pending too, one per move;
  the statistics of the recompute policies carry the union of the effects
  of ADS of a batch and their counts by effect (BBBatch::effects() and
  by_effect(), and those of an episode of HDLPAStar), and the policy of
  IncrementalBranchAndBound is ADS::EffectsPolicy< BBRestartPolicy > by
  default, with the same decisions; the changes told to HDLPAStar between
  two searches stay in their order, interleaved with those of the goals;
  ADS pinned at its main 3e687e1e, whose bounds of 16 bytes are published by
  a seqlock and need no libatomic; sections 6.9, 13.12 and 14.15 of the
  manual

- tools/bench/structures.sh ends each line with the peak resident memory of
  the run, takes the 100 instances of Korf (band all, or KORFIDS), Moving AI
  maps (MAPS), the repetitions (REPS), a limit per run (TLIM) and the NUMA
  node alone in place of the cores, writes the columns that AStarBench has
  gained since (layout, bytes, sent_bytes), and with GRIND=1 runs A* under
  cachegrind, also from the goal of each instance; structures.py --counts
  gives the counts that do not depend on the load (bytes per node,
  expansions, instructions and misses per expansion, less those of the runs
  from the goal), whose tables for the three sets are in the README (The
  data structures) and are quoted in the manual (section 3.13)
- AStar and HDAStar take by default the nodes of search_node_t and the
  places of 8 bytes, with a last template parameter ClosedSlots (wide for
  the layout of before); the messages of HDAStar carry the operator instead
  of the pointer to the parent on a ReversibleDomain (24 bytes instead of
  40 on the 15-puzzle), the path being rebuilt from CLOSED of all the
  workers after the search, and those of HDAStarMPI the operator instead
  of the state of the parent (24 bytes instead of 32); the successors that
  a worker of HDAStar or a process of HDAStarMPI keeps are inserted after
  the expansion, their slots prefetched as those of the nodes received;
  the BucketOpenList of ADS prefetches at each pop the node of the next
  top(); finish_solution() takes the function that rebuilds the path
- ADS is pinned at d1048058 (PBEFS_ADS_COMMIT), for the places of 8 bytes
  of PointerTable and ZeroPageAllocator and for the constructor of
  ThreadPool that joins the threads it started when one cannot start
- the open nodes of the branch-and-bound whose keys tie go the deeper first,
  and then the last pushed first, as in the textbook best-first search, in
  every queue of the searches by the bound (BasicBBOptions::ties_by_depth,
  false for the order of the pushes alone, as before)
- the searches that keep their open nodes in queues push the children of a
  node in the reverse of the order in which the evaluator gives them, so
  that among siblings of equal key the first given is the first extracted,
  as in the skeletons, the intervals and the DFBnB of the literature (before,
  the depth-first search took the last one first, i.e., the vertex of least
  color of MaxClique, against the order of its lazy children), and the
  knapsack gives first the child that takes the item, which keeps its
  searches as they were; the case bb-skel checks that the sequential
  depth-first search evaluates the nodes of the stack stealing with one
  worker, on the knapsack and on the cliques

- the libraries are shared by default: CMake sets BUILD_SHARED_LIBS to ON
  when PBeFS is the top-level project (a parent project keeps its own, and
  OFF builds them static, as the Debian package does), the installed
  programs and libraries carry the run-time path $ORIGIN/../lib
  (@loader_path on macOS), so that no LD_LIBRARY_PATH is needed, the DLLs
  are next to the programs on Windows, in the build tree too; the
  makefiles build lib/libPBeFS.so
  (.dylib on macOS), which makefile-inc gives with its run-time path, and
  PBeFSSTATIC=1, the default on Windows, the static lib/libPBeFS.a
- the library, its documentation and the manual are spelled in American
  English throughout, so the colors of a node of MaxClique are
  `MaxClique::node_type::color` (formerly `colour`)

- the tables of ADS are fixed by PBeFS, whatever the backends of ADS:
  ADS_POINTERTABLE_BOOST=0 on the library (and in pbefs.pc and the
  makefiles), so that CLOSED is the PointerTable of ADS, which is
  prefetched, and not the boost::unordered_flat_set of an ADS with Boost,
  which took 1.2 to 1.35 times as long on the A* of the 15-puzzle of 1e7
  expansions and more, 1.15 on a grid of 10000 by 10000 cells and up to 1.2
  on the pattern databases (its edge, up to 13%, is on searches of a few
  tenths of a second); an ADS downloaded by CMake takes Boost and hwloc
  where they are found (ADS_WITH_BOOST and ADS_WITH_HWLOC set to AUTO), so
  that the FlatHashTable of PEMSearch is boost::unordered_flat_map, 1 to 9%
  faster; the makefiles take Highway (HWY_ROOT), hwloc (HWLOC_ROOT) and
  Boost 1.83 (ADS_FLATHASH_BOOST=1) wherever a program of
  extlib/ads-backends.cpp builds, where they had neither the prefetch, which
  saves 5 to 9% of the time of A*, nor the placement of PBEFS_PIN
- AStarBench is compiled in several translation units: the options and the
  runs in AStarBench.h and AStarBench.cpp, the searches in
  AStarBenchSolve.h, instantiated by AStarBenchPart.cpp for one Domain of
  AStarBenchDomains.h and one of its variants (plain, with slow expansions,
  with slow edges) in each unit that CMake and the makefile compile from it,
  since one unit with every search on every Domain takes more than 64 GB to
  compile, and one with the three variants of a few Domains more than 12 GB;
  the tester likewise, in a file for each family of cases with the parts
  they share in test/test.h, since test.cpp alone took 14 GB (18 GB under
  ThreadSanitizer)
- LPAStar takes each change of a cost with its old and new value
  (edge_changed(), take_events()), a decrease in O(1) and an increase
  rescanning only where the edge was the one of the parent, as figure 7 of
  the paper, and tests the end in O(1) by indexed heaps of the goals
  instead of scanning them all at each expansion; goal_changed() and
  shift_keys() serve D* Lite, and its test runs the regimes of figures 8
  and 9 of the paper against A*; PredecessorDomain is in Domain.h
- ADS at the commit d826038 (its release 0.1.0, with the backoff of
  FastFlowLock and the fences of feedbackFarm on FastFlow), with Mailbox::rearm(), the tie policy of
  BucketQueue, IndexedDaryHeap::grow() and the clear() by epochs of
  ConcurrentFlatTable; HDLPAStar keeps the nodes of a worker in a
  SingleWriterFlatTable and the least keys of the window in a MinBoard of
  ADS, the bucket queues read their top by BucketQueue::topEntry(),
  slots_for() of the set ads is PointerTable::slotsFor(), prefetch() is
  ADS::prefetch, and PBEFS_WITH_HIGHWAY lets a downloaded ADS prefetch
  through Google Highway, its other backends and interoperations off
- ADS at the commit 4206b4a, whose ThreadPool, the default executor of the
  parallel searches, keeps its idle workers looking for work for a budget
  that follows the gaps between the tasks (from 2 ms up to 200 ms) instead
  of 2 ms; PointerTable, CLOSED of the searches, is unchanged, and so are
  the macros and the options of CMake that PBeFS sets
- a Solution carries the lower bound on the optimal cost that its search
  proves (bound, the cost itself for the optimal searches, the parallel
  IDA*, the bidirectional, external and partial-expansion searches, Fringe
  Search and RBFS among them) and the paths of
  an anytime search (improvements); Status::solved means a path optimal or
  within the bound of the weight, and an anytime search that hits the node
  limit keeps its best path
- ConcurrentClosed::update() takes the Weight whose rule decides whether a
  cheaper path reopens a node; DDDAStar throws std::invalid_argument if the
  options give a weight other than 1, as do
  ParallelIDAStar, the bidirectional searches, PEMSearch, IDDAStar, PEA*,
  EPEA*, FringeSearch and RBFS, and IDAStar if they ask for an anytime
  search
- PASE checks the safety of a state only against the states of BE of
  smaller key, as those of OPEN, the others being independent of it by
  Theorem 2 of Phillips, Likhachev and Koenig (2014), and keeps BE as an
  ordered set
- the node limit of the shared, distributed, work-stealing, MultiQueue
  and farm branch-and-bound counts the evaluations, as the sequential
  search, the rounds, the SelfSplit and the MPI search do, and no longer
  the nodes pruned when extracted, so that a node limit stops these
  searches later than before
- Grid is an OperatorDomain, so that the searches skip the move back to the
  parent on the grids, and PASE compares real costs up to cost_slack() of
  Node.h, the tolerance it shares with PEA* and Grid
- AStar, FringeSearch, PEAStar and EPEAStar take a path as cheaper only by
  more than cost_slack() (cheaper() of Node.h), so that two sums of the same
  real costs in another order no longer reopen a node: A* on a random grid
  of 60 x 60 cells with 8 moves expanded 24 of its 252 cells twice
- SlidingTile::for_each_feature_change( s , t ) finds the two cells of the
  move as the nonzero fields of s xor t, instead of the blanks of s and of
  t, and Word128 has the exclusive or: 30 instructions fewer per expansion
  of HDA* with Z on Korf #1 with one worker
- PASE with integer costs orders OPEN by f and g packed in one word and by
  the address (packed_fg, as MQAStar), instead of a tuple: the same
  expansions, and 3465 to 2864 instructions per expansion on Korf #1 with
  one worker
- SelfSplitBranchAndBound with one worker gives it the root with neither
  the sampling nor the dive, and evaluates the nodes of the sequential
  search instead of up to 98 more on the knapsacks of
  BranchAndBoundBench; the page on branch-and-bound says how the batch of
  the farm trades the messages for the nodes evaluated
- the parallel searches (SPA*, MQA*, HDA* also over MPI, SafePBNF, PA*SE
  and the farm) skip the move back to the parent in an OperatorDomain, as
  the sequential A* does, the operator kept in the node and carried by the
  messages of HDA* (a member of no size when the Domain has no operators),
  so that on Korf #1 a search no longer looks up 14 million duplicates;
  for_each_child() calls the successors in either kind of Domain, and
  SlowDomain forwards the operators of the Domain it slows down

- the makefiles include the headers of ADS as those of the system
  (-isystem), as the CMake target ADS::ADS does, so that a warning of a
  header of ADS (e.g., -Wpedantic on __int128) is not one of PBeFS

- ADS is a dependency of the library, found by find_package(ADS) or
  downloaded at a fixed commit (PBEFS_ADS_COMMIT, ADSSDR for the
  makefiles): the data structures of the searches, the executors that run
  their workers, the channels and the mailboxes between them with the
  detection of the end, in shared memory and over MPI, the farm with
  feedback, the hash functions and the placement of the workers on the
  CPUs are those of ADS, instead of being written in the library; the farms
  run on every executor, and the tester has the cases farm-thread,
  farm-openmp, bb-farm-thread and bb-farm-openmp
- the domains of the examples are headers of the library (NQueens,
  VacuumWorld, MissionariesCannibals, WaterJugs, TravelingSalesman and
  Romania in include/PBeFS/astar, the knapsack of the tests in
  include/PBeFS/bnb/Knapsack.h), so that the examples, the tests and the
  benchmarks share them; NQueens takes up to 32 queens and
  TravelingSalesman up to 32 cities (Held and Karp checks the example up
  to 20), the domains give the features of Zobrist hashing and, where the
  state fits a word, a perfect hash, VacuumWorld also the abstractions,
  the nblocks and the pairwise heuristic, and Grid and ExplicitGraph a
  perfect hash; GridMap::random draws the costs of the cells up to a given
  maximum, as FindPath does, and MissionariesCannibals no longer scans the
  crossings larger than the boat

- the license is the GNU Lesser General Public License version 3.0,
  instead of the MIT License

- the library is compiled (src/ holds what does not depend on the Domain)
  and written in C++20, instead of the single header of C++11 with linear
  searches in the OPEN and closed lists
- FastFlow is found in /opt/fastflow or on the include path, and CMake
  downloads a fixed commit when it is not there, instead of being a git
  submodule; that commit and the one of ADS follow the version of PBeFS in
  a build directory already configured, unless they were given by hand
- the library is PBeFS (Parallel Best-First Search), instead of
  AStarSearch, since it holds the branch-and-bound beside A*: the CMake
  package, the library, the directory of the headers, the include guards,
  the namespace (PBeFS_di_unipi_it) and the macros (PBEFS_*) are renamed,
  and the headers are in three layers, core/ (the helpers and the
  parameters of the parallel searches),
  astar/ (the graph searches and their domains) and bnb/ (the tree
  searches), each with its header (core.h, astar.h, bnb.h) and PBeFS.h for
  all of them; the parameters of the parallel searches (ParallelParams) are
  written once for A* and branch-and-bound
- the version is read first from the VERSION.txt of a tarball, which git
  archive fills in with the tag, and from git only in a clone whose top
  level is the source directory, so that a tarball unpacked inside another
  git repository (the build trees of vcpkg, a FetchContent of the tarball)
  does not take the tags of that repository
- the targets of the runtimes (PBeFS::OpenMP, PBeFS::MPI, PBeFS::FastFlow)
  are installed each in an import file of its own, read by the installed
  PBeFSConfig.cmake only if the runtime is found again, and are the
  components of the package: a runtime missing on the machine of the
  consumer removes only its target, and the package fails to be found
  without it only if the runtime is among its required components
- the campaigns of tools/bench run each repetition in a process of its own
  (sequential A* with buckets twice too, the A/A of its table) and hold a
  lock (flock) on each of their cores; tables.py takes the median of the
  runs of each instance in the table of sequential A* and gives its A/A,
  and structures.py the A/A of each row; AStarBench is compiled with the
  branches kept off the 32-byte boundaries (the erratum JCC of Skylake)
  where the assembler takes the option, by CMake and by the makefile
- the CI runs macOS and Windows on their latest runners, builds
  packaging/test against the installed package on Linux, macOS and
  Windows, and runs the tests of each of the other sets of data structures
  once more under AddressSanitizer and UndefinedBehaviorSanitizer, with the
  preconditions of ADS checked, on main and every night, since each set
  takes hours under the sanitizers; a night whose commit has already
  passed the CI on main runs no job but that check
- the tests cover the limit cases of every search, on every runtime and
  over MPI: an initial state that is the goal, one move, a node limit of 5,
  an unsolvable instance, more workers than states, and the parameters at
  0 or 1 for A*; an infeasible root, a root solved without branching, an
  initial incumbent better than the optimum, an absolute tolerance, a time
  limit, a node limit of 1, plunging at the two extremes, more workers
  than nodes, and the parameters at 0 or 1 for branch-and-bound
- reduce() of Distribution.h computes the multiply-high reduction by
  halves in 64-bit arithmetic, with no test of the compiler: the owners are
  the same on every compiler, where one without a 128-bit integer type or
  the intrinsic of the Microsoft compiler took h mod p
- the build has no test of the system, of the compiler or of the
  architecture: the warnings of the tests and the tools, and /bigobj of
  MSVC, come from PBEFS_CXX_OPTIONS, which the presets gnu and msvc of
  CMakePresets.json set; the tools are no longer compiled with
  -Wa,-mbranches-within-32B-boundaries; makefile-OS is removed, the
  makefiles take the default places of the libraries and the switches of
  OpenMP (OMP_SW, OMP_LIB) from extlib/makefile-default-paths-linux, or
  -macos and -win with PBeFSPLATFORM=macos or win, FastFlow when FF_ROOT
  is not empty (none on Windows), and the debug builds use -g3 alone
- the build without tags of git warns that the version is 0.0.0
  (cmake/DeriveVersion.cmake), and test/makefile compiles each source of
  the tester to its own object, in obj-test (obj-test-mpi with MPI), so
  that make -j compiles them in parallel

- the node of search_node_t< D >, i.e., of AStar and HDAStar by default,
  stores g and h in stored_cost_t< D > and has no key, which A* never
  read: 16 bytes instead of 24 on the 15-puzzle and 24 instead of 32 on
  the 24-puzzle, with the same expansions and counts; HDAStar computes
  the key of the state of a node from the state when it expands it, the
  keys of the successors following from it as before, and its messages
  carry g and h in the stored type and no key (16 bytes instead of 24 on
  the 15-puzzle), with the same owners, counts and messages;
  search_node_t< D , NodeKey::stored > keeps the key

- the default OPEN of AStar and HDAStar for integer costs (astar_open_t,
  search_open_t, and astar() with the default layout) is
  IndexBucketOpenList, the same queue with the index of the node in a cell
  of 8 bytes instead of the pointer in 16, with the same order of the
  entries and the same counts; NodePool::at() reads a node by the shift
  and the mask of the Arena of ADS instead of a division

### Fixed

- The case bb-inc-thread failed under ThreadSanitizer with a cycle in the
  order of the locks between the mutex of a run of ThreadPool and that of
  SharedIncumbent::improve, which no search has: a search holds the mutex
  of its incumbent only under that of the run, never the other way round,
  but std::mutex tells the sanitizer nothing when it ends, so that the
  mutexes of the incumbents and of the ThreadPool of successive searches,
  all on the stack of the thread of the test, were taken for one another
  when they fell at the same address. With ADS_SANITIZE_THREAD the
  destructor of SharedIncumbent tells the sanitizer that its mutex ends,
  and the case passes in 50 runs out of 50, where it failed in 50 out of
  50 with the addresses of the stack fixed; section 1.6 of the manual
  says so.
- The cases planning-thread and planning-fastflow of the tester ended in
  a segmentation fault when data/planning was missing, reading the
  optimal cost of a task in an empty list: planning_tasks() now throws if
  it cannot read optimal.txt, and planning_optimum() if the task is not
  in the list, so that the case fails with the file named.
- FarmAStar and FarmBranchAndBound on FastFlow with fewer processors than
  their threads (the workers and the master) run the farm of FastFlow in
  its blocking mode again, by the feedbackFarm() of the ADS of 666962f1,
  as the farm of PBeFS did before it moved to ADS: the nodes of FastFlow
  poll their queues without leaving the processor, so that a node that
  waited held the processor of the node it waited for until the end of
  its slice of time. The case farm-fastflow, whose FarmAStar with 8
  workers once passed the 900 s of the test under ThreadSanitizer on a
  runner of 4 processors, and whose rounds of KBFS with 8 workers took a
  minute on 4 processors, takes a few seconds; section 8.7 of the manual
  says so.
- Under ThreadSanitizer, the case farm-fastflow no longer runs out of its
  900 s: the farm of ADS of 666962f1 declares to ThreadSanitizer the
  hand-off of a node from a worker to the master, which its fences alone
  order, so that the races it had to suppress, each replayed on the
  stack, are gone. The same ADS builds with MSVC again, which needs the
  OpenMP runtime of LLVM for its tasks.
- The package of the AUR no longer depends on gcc-libs, which Arch no
  longer provides, so that makepkg refused to build it: the standard
  library of GCC is in every installation of Arch, as the package of ADS
  already assumed.
- The doc of BasicBBOptions::on_bound and section 13.1 of the manual said
  that only the sequential, shared, distributed and stealing searches call
  it: the affinity calls it as well, the race and the checkpoints call it
  with the bounds of the search they run, and the incremental search
  passes it to the search of its scheme.
- The doc of HDLPAStar and section 6.9 of the manual said that the four
  messages of HD-LPA* all carry absolute values, as if their effect did
  not depend on when they arrive: they now say that none carries a
  difference, that a Relax is merged by a minimum, whose result does not
  depend on the order nor on repetitions but whose effect depends on the
  rhs held, that an Invalidate acts only if the parent is the sender when
  it arrives, that the last Target of a goal to arrive replaces the others
  and is the last sent by the order of the channel (H5), and that a Wake
  carries nothing.
- Every parallel scheme takes its executor by the new concept
  ConcurrentExecutor, an executor whose run( p , f ) runs the p calls at
  once, so that the workers that wait for each other (the farms of
  FarmAStar and FarmBranchAndBound, the mailboxes, the barriers) never wait
  for one that has not started; ADS::TBBExecutor is one from the ADS of
  f58eda3d, whose run( p , f ) makes f( 0 ) on the caller and each other
  call on a thread of its own outside the arena, while before it ran the p
  calls as a parallel loop in an arena that may have fewer threads. The
  tests bnb and parallel check it on an ADS built with ADS_WITH_TBB;
  sections 1.6, 8.7 and 13.8 of the manual say so.
- A callback of the Domain, of the problem or of the observer that throws
  in a worker makes solve() throw it again once every worker has returned
  in every parallel search: TDS, HDGBFS, the parallel GBFS, MPLP, PSDD,
  ParallelBidirectional and the parallel multi-objective searches left the
  other workers waiting, and HD-LPA* left them at a barrier, which now ends
  the episode; TDS and HDGBFS hash the states they receive after the poll
  of the mailbox instead of inside its handler, and FarmAStar frees the
  tasks still out at the workers, which it leaked (section 1.6).
- Grid::cell_changed() and Grid::refresh() refuse a cost below the smallest
  of the map when the Grid was built, which made the heuristic overestimate
  in silence (std::invalid_argument; section 6.8).
- PASE with integer costs throws std::overflow_error, in every build, at
  the first state whose key b g + a h is not below 2^32, which was
  otherwise cut to its low 32 bits when packed, so that OPEN and BE lost
  the order of f' that the safety test scans assume and the search did
  not end (section 8.8).
- MOBucketQueue lowers its least f_1 at a push below it (e.g., with an
  inconsistent heuristic), where the difference wrapped around and the ring
  doubled without end (section 17.3).
- manual: Lemma 13.41 states that the children of the clique leave out the
  clique of their parent, so that (A1) holds with strict_children only, and
  otherwise in the weaker form that a search from the root tolerates.
- manual: Theorem 13.6, and the statements that rest on it, hold for every
  status but aborted, whose bound covers only the nodes the search still
  held (BBSolution::bound_proven()).
- FocalSearch checks with the contracts of ADS that the distance of a
  DistanceDomain is not negative, which the bound of EES assumes
  (section 6.6).
- IDAStar, DDDAStar and FringeSearch with integer costs drop a successor
  whose h is infinite_cost(), a dead end, whose g + h overflowed: IDA*
  descended into it, DDD-A* threw that the heuristic is not consistent and
  the fringe search expanded it (sections 4.4, 4.6 and 4.10).
- inverse_leads_back( d , s ) tests a Domain for the hypothesis of the skip
  of the parent, that the inverse of the operator of each successor leads
  back to s, which the concept OperatorDomain cannot check (section 1.5).
- BBFeed::pending() marks the feed ready and wakes a search that waits, as
  push() does, so that the search reads the bound at once (section 13.24);
  the 54 bare [[no_unique_address]] of the headers are
  ADS_NO_UNIQUE_ADDRESS, which takes effect under the ABI of MSVC too.
- BBRegionEnlarged and BBObjectiveChanged state that their callables run
  at the next search, after the later changes of the batch, and so must read
  only values captured when the event is built (section 13.12).
- B&B with prune_level: with ADS_CONTRACTS at least 1, a child cut after
  the first pruned one that its own bound would not prune throws
  ADS::contract_violation, since the children do not come by their
  estimates and the search may miss its optimum (section 13.14).
- `TravelingSalesman` refuses a row that has not n entries, which the
  heuristic read past, and a matrix that is not symmetric or has a negative
  or NaN distance, on which the heuristic is not admissible
  (std::invalid_argument; section 14.7).
- `goal_distances()` with negative costs gives minus infinity to a state put in
  the queue more than N times, instead of one lowered more than N times,
  which may happen with no negative cycle (one lowering per successor in a
  pass) and gave minus infinity to states of finite distance, hence weaker
  saturated cost partitionings (section 5.17).
- manual: section 13.20 proves that the order of Johnson restricted to the
  jobs left solves the two-machine bound with its start times and tails, by
  the rule of Mitten for the time lags (added to the bibliography); section
  4.4 gives the node of 16 bytes and the place of 8 of now (sections 3.6
  and 3.7); Table 3.1, and the table of the README, say that they were
  measured with the nodes of 32 bytes and the places of 16 of before;
  section 3.6 reconciles the speed of the places of Boost on the benchmark
  of the dictionaries of ADS with their slowdown on the large searches.
- manual: Lemma 1.8 and Proposition 2.16 need no equal cost of the inverse
  operator, only that it leads back to the parent (Exercise 1.3 rewritten);
  Theorem 2.29 (i) is on the costs of the phases, not of the paths returned;
  section 6.2 says that the integer weight may be rounded up by a relative
  1e-9; section 7.3 that the bounds 4 and 5 are not dominated by the bound
  of the pairs of NBS; Corollary 11.15 takes the least f over the nodes in
  expansion too; Lemma 10.18 gives the probability 1 - 2^-64; Lemma 16.7
  restricts the preconditions of o to the variables that o does not change;
  section 16.6 bounds the merge-and-shrink product by max(N, |D_v|).
- BasicKnapsack::set_capacity(): with martello_toth, the bound of a node
  of an enlarged capacity is its fractional bound in the new capacity,
  since U2 may rise by more than the extra capacity times the ratio of the
  first free item (a free item of weight and profit 10 in the residual
  capacity 9 has U2 0, and 10 with one unit more), and a leaf could stay
  closed below the new optimum (manual, section 13.12).
- manual: section 13.12 states how IncrementalBranchAndBound treats the
  leaves that the dominance discarded, kept with their own bound and tested
  by it alone at the repair, and a test runs the incremental knapsack with
  the dominance against the optimum.
- B&B: every search, and IncrementalBranchAndBound, refuses a negative
  abs_gap or rel_gap when it is built (std::invalid_argument), which the
  proofs of the tolerances assume (manual, section 13.4); the tie gaps of
  the best-first searches were already checked by TieGapLimit.
- SASTask::read() and PlanningBase refuse an operator with two effects on
  one variable (std::invalid_argument): the state took the last one and
  the STRIPS view both, and the pattern databases and the Cartesian
  abstractions could then overestimate (manual, section 16.1, Lemma 16.3).
- packed_fg() and the key of MQAStar check, with the contracts of ADS,
  that g and h are not negative and that g + h (the key of the weight in
  MQAStar) and g fit in their 32 bits: a key that overflowed its half gave
  a wrong f, with no warning, to MQA* and PA*SE (manual, section 8.6).
- AStar refuses a negative heuristic at the initial state, and
  ExplicitGraph a negative value of set_heuristic() and
  set_backward_heuristic() (std::invalid_argument); with the contracts of
  ADS every h of a successor is checked against 0. A successor of an
  infinite h given with an integer cost type is generated and not stored,
  as on the narrow nodes, instead of being pushed with the key g + h,
  which overflowed (manual, section 2.3).
- SymbolicModel::consistent() also checks that every state reached from
  which a target is reachable lies in a set H_k of the heuristic: a table
  that marked a goal as a dead end passed the check, and BDDA* then
  reported the task unsolvable; Lemma 18.3 states the third condition
  (manual, section 18.4).
- manual: Proposition 4.27 bounds the expansions of IDA*-CR by
  E_K + E_{K-1} r / ( r - 1 ), the last iteration being free to stop at
  its first goal, and E_K r / ( r - 1 ) only if also E_K >= r E_{K-1};
  it holds with bpmx off, which may count a node among both the expanded
  and the pruned ones (section 4.4).
- BBBatch: a BBBoundsInvalidated that affects the node of the incumbent
  drops it, as BBRegionRestricted and BBObjectiveChanged do, and the event
  states its hypothesis, X' = X and v' = v where affects( n ) is false: a
  caller that forgot a subtree because it did not know what changed there
  kept a stale incumbent, which could prune the new optimum; a
  BBIncumbentRevalued after it keeps the incumbent when only the
  relaxation changed (manual, section 13.12, Proposition 13.25).
- IDAStar and ParallelIDAStar refuse bpmx (std::invalid_argument) on a
  Domain that does not declare every edge to have its opposite of the same
  cost: on a directed graph the lift h( u ) <- h( v ) - c( u , v ) is not
  a lower bound, and IDA* returned a path of cost 51 where C* is 11. A
  Domain says so by its static member undirected (or unit_undirected), or
  by is_undirected() at run time, as ExplicitGraph does when no arc was
  added directed; the pancakes, TopSpin, Rubik's cube and the wrappers of
  the pattern databases declare it (manual, section 4.4).
- SymbolicModel did not check the layers of the derived variables of a
  SymbolicAxiomDomain: a negative layer, or an axiom that read a derived
  variable of a higher layer, or of its own at the default value, gave
  sets of the derived variables computed before the sets they read. It
  now throws std::invalid_argument for them. The case sym-sas checks
  it; section 18.3 of the manual
- with Ties::deep, the second component of the key in U of an
  overconsistent state of LPAStar and of the workers of HDLPAStar was
  m + 2h + 1, which falls below the stored one when a move of the robot of
  D* Lite leaves the first component unchanged (k_m rises by as much as h
  falls), so that U kept such a state behind the overconsistent states of
  equal first component and smaller g queued after the move, against the
  order "larger g first"; it is now 2 k_1 - m + 1, i.e., m + 2 (h + k_m) + 1,
  the same order with no move and unchanged while k_1 is, so that the key
  stored in U stays at most the current one. The eligibility, which depends
  on k_1 only, and the costs found do not change; the expansions of HD-D*
  Lite with 4 workers or more after a move may. The test lpa checks the key
  across a move

- with real costs, the test of lpa_below(), which takes as below the key
  [B + k_m; B] of t* also a key of first component above B + k_m within
  cost_slack() and of second component below B, is not monotone in the
  lexicographic order of U, and LPAStar and the workers of HDLPAStar
  stopped at the first state of U that was not below, so that a state of
  that band below only by the slack could stay in U behind one that was
  not, and phase 2 of HDLPAStar then expanded it underconsistent (the cost
  stayed within the slack); both now set aside the states of the band that
  are not below until the least that is, or the end of the band, and put
  them back in U. Integer costs, and a top of U above the band, cost
  nothing more. HDLPAOptions::audit again checks that phase 2 expands no
  underconsistent state, and (Q) at each barrier with the slack;
  sections 6.8 and 6.9 of the manual say so, and the cases lpa and hdlpa
  build the band with costs one ulp apart, the second with 1 to 4 workers

- the column seconds of the episodes of lpaworld in AStarBench timed
  HDLPAStar and HDDStarLite from the start of their solve(), which applies
  the changes of the episode, and LPAStar, DStarLite and GAAStar from the
  start of theirs, after they had applied each change when the batch of
  the episode delivered it; the tool now times every search from the close
  of that batch to the end of its solve, and its help and section 6.10
  of the manual say so

- a negative move_cost( n ) of a B&B problem made the height of a trail
  lower than that of its parent, and the lower bound |h(a) - h(b)| on the
  move cost, by which the searches that weigh the moves skip a
  candidate, no longer held, so that they could skip the nearest node
  (only the choice among the candidates was affected, not the result);
  bb_trail() now throws std::invalid_argument on a negative (or NaN)
  cost, the concept BranchAndBound and section 13.24 of the manual state
  that the costs are nonnegative, and the case bb-local checks the throw

- HDLPAStar skipped phase 1 after a batch whose only change of note made
  a goal of a state left underconsistent with g = B by the previous
  episode, and phase 2 then expanded that goal underconsistent, against
  Theorem 6.26 of the manual (the raise was harmless: its successors got
  keys above the end of the search, and B did not rise); a goal added
  underconsistent now makes the episode run phase 1, which raises it.
  With more than one worker, phase 1 also expanded an overconsistent goal
  whose rhs, above the B of the start of the phase, became the least of
  its worker after a rise of B, while it puts aside the other states of
  that kind; it now puts aside that goal too. HDLPAOptions::audit checks
  both rules after each phase, Algorithm 6.11, the proof of Theorem 6.26
  and the ties of A* in section 6.9 of the manual say so, and the cases
  hdlpa build both episodes

- the bidirectional searches accepted an epsilon of BidirectionalOptions
  above the least cost of an edge, with which the bound
  g_F + g_B + epsilon is not a lower bound and the cost returned may be
  wrong: BiFronts, on which the in-memory searches rest, and
  ParallelBidirectional now throw std::invalid_argument for an epsilon
  above min_edge_cost() of a MinCostDomain, and with ADS_CONTRACTS at
  least 1 BiFronts checks the cost of every edge against epsilon (a
  precondition of ADS, on the expansion, for any Domain). The case bidir
  checks it; section 7.1 of the manual

- saturated_partition(), hill_climb_order() and diversify()
  (CostPartitioning.h) accepted negative costs, under which the saturated
  cost partitioning is not proven admissible (Theorem 5.28 of the manual
  needs costs >= 0): they now throw std::invalid_argument. The case
  cost-partition checks it; section 5.17 of the manual

- the searches of the B&B accepted rel_gap above 1, with which the
  threshold of pruning of a positive incumbent falls when the incumbent
  rises and the invariant of the search (Lemma 13.4 of the manual) fails:
  each of them, and IncrementalBranchAndBound, now throws
  std::invalid_argument when it is built with such options. The case bb
  checks it; section 13.4 of the manual

- PermutationHeuristic summed its tables when additive, without checking
  that they may be summed. An additive heuristic now checks the condition
  of Proposition 5.20 of the manual on the moves of the Domain, whatever
  the positions of the objects, and throws std::invalid_argument otherwise:
  the patterns of its tables are disjoint, and no move moves the objects of
  two groups that hold a pattern, or two positions of a group that holds
  two patterns. The case pancake checks it; section 5.15 of the manual

- BBBatch merged two consecutive BBObjectiveChanged of every node into an
  event with the correction of the first one: a change with a shift and a
  correction followed by one with neither left the leaves the first
  correction, although the second change has no bound, so that a leaf of
  the kept tree could stay closed with a bound that is no longer valid. The
  merge is now valid for the composition (Proposition 13.26 of the
  manual): the shift is the sum of the two when both have one, otherwise
  the correction of a node is the sum of the two values that the events
  give it, none if either gives none. The case bb-inc checks both orders;
  section 13.12 of the manual

- the export of a `CartesianAbstraction` (`explicit_abstraction()`,
  `labelled_transitions()`) has the self-loops of the operators that also
  move between distinct abstract states: without them, the saturated cost
  of an operator whose moves all go away from the goal was below 0 instead
  of 0, the costs left to the next abstractions of a saturated cost
  partitioning over the export were above the costs, and the heuristic was
  not admissible (e.g., 4 for 3 on the task of x in [ 0 , 3 ), y in
  [ 0 , 2 ), goal x = 2, y = 1, operators x 0 -> 1, x 1 -> 2 and x = 0,
  y = 1); the test `cartesian` checks that task and the admissibility on
  500 random small tasks
- with more than one worker and Freeze::raised_parent (the default), a
  worker of HDLPAStar stored the mark of a raise after the write of
  infinity to g, so that a worker that loaded that infinity did not see
  the mark, and a Relax sent before the raise could lower a state through
  the raised parent again in phase 1; the bound on the raises of a state
  in phase 1 (one more than its predecessors, Theorem 6.26 of the manual)
  was then not guaranteed. The mark is now stored before the release of
  infinity, which a load acquires with it, and the bound holds. The manual
  states the acquire and the release in (H6) and proves the bound with the
  stale Relax messages; Algorithm 6.11 and the doc of HDLPAStar have the
  message Target of the code to the owner of t* and the states that phase
  1 puts aside with more than one worker; the cases hdlpa check that the
  episodes with one worker, where frozen is 0, do raise states

- the pseudocode of SortedDDDAStar (the doc of the header and Algorithm 4.8
  of the manual) tested a goal only at its generation, with g + 1 = f,
  while the code also tests the start and each state taken from its
  bucket, which a goal whose parent has h = 0 (e.g., with h = 0
  everywhere) needs; the pseudocode has this test at line 9, the proof of
  Theorem 4.19 uses it, and the cases sddd solve a start that is a goal and
  the path s0 - a - t with h = 0

- the loop of BestFirstEngine::run() was compiled with every call of its
  step inlined (the attribute flatten), the code of the model included,
  once per instantiation of the loop, so that a model whose code is large
  (a branch-and-bound that solves an LP at each node, an A* with a
  heuristic of many abstractions, instantiated for each scheme and each
  type of state) exhausted the memory of the compiler, as did the tests,
  the tools and the sanitizers of the CI, which instantiate the loop for
  many domains; the loop is now compiled with the choices of the compiler
  unless the model asks for flatten [see Changed]. BBBatch::apply() visits
  the events by one operator() per event instead of a generic lambda with
  a branch per event

- the build with MSVC 14.44 (Visual Studio 2022): PBEFS_ADS_COMMIT pins
  the head of the main of ADS, whose headers that version compiles

- the case closed-sizing of the tester failed with the std structures
  under the sanitizers (job Linux structures std sanitizers of the CI):
  PA*SE broke the ties of f' and g in OPEN and BE by the address of the
  node, and the blocks of the std::deque of NodePool lie wherever the heap
  puts them, so that even with one worker the counters depended on the
  initial size of CLOSED; the ties now go by the order of creation of the
  node, which PA*SE numbers in its key, so that the search with one worker
  is the same on every layout (with the ADS structures, whose pool hands
  out the nodes of a chunk of 2^16 by increasing address, the order is
  unchanged within the first chunk)

- DDDAStar, PEMSearch and IDDAStar wrote to their files the padding of
  their records as the memory left it (Valgrind reported a write of
  uninitialised bytes in the case planning of the tester), the results
  unchanged: the records are zeroed byte by byte before their fields are
  set, in the storage from which they are written (in the buffer of the
  writer by RecordWriter::emplace() of ADS, which PBEFS_ADS_COMMIT now
  pins), so that their padding goes to the files as 0 (a
  value-initialization sets the fields, but GCC leaves the padding, and a
  copy field by field does not carry it)

- the case planning of the tester failed under UndefinedBehaviorSanitizer
  (job Linux address of the CI), depending on what the stack held: bliss
  0.77 does not initialize the bool refine_equal_to_first of its graphs
  before it refines the initial partition, where
  split_neighbourhood_of_cell() and split_neighbourhood_of_unit_cell() copy
  it, the copy deciding nothing there; test/ubsan.supp suppresses these two
  loads alone, as test/lsan.supp does for FastFlow

- the case bb-abort of the tester failed now and then with 4 workers
  (affinity on FastFlow, once on the CI): it asked every search to
  evaluate fewer nodes than the sequential search without failures, but
  the other workers go on until the failing one has returned from
  evaluate( n ) and set the stop, and a stall of that worker lets them
  evaluate the rest of the tree (a stall of 50 ms in the failing
  evaluation takes stealing, depthbounded, stackstealing, ordered and
  affinity past that count); the count is checked with 1 worker only

- the job Linux g++ makefiles of the CI lost its runner in the build: g++
  takes 8.5 GB for BranchAndBoundBench, 7.4 for MOABench and 6.3 for
  PDBBench, 24 GB at once with -j 4 on a runner of 16; the job builds them
  one at a time (and BranchAndBoundBenchMPI before the MPI tools), then
  the rest with -j 3 as the jobs of CMake
- the jobs macOS g++ and macOS g++ makefiles of the CI ran out of their 6
  hours: the g++ of Homebrew takes more than 5 hours to build every target;
  they build the library, the tests and the examples (and no MPI test),
  the tools being built by the other compilers
- the jobs Linux structures of the CI ran out of their 6 hours: the build
  and the tests, then the build under ASan and UBSan with -j 1 and its
  tests, together took from 4.7 to 5.7 hours and now more; the sanitizers
  run in a job of their own for each set of structures
- the job Linux address of the CI ran out of its 6 hours, 5.3 of them in
  the build of the tester one unit at a time under ASan and UBSan; the
  sanitizers build with the line tables alone (-g1), which take about 30%
  less time and memory than the full debug information and are enough for
  their reports, and so do the jobs Linux structures
- the jobs Linux structures sanitizers of the CI were shut down while
  compiling test/search.cpp, which under ASan, UBSan and the contracts of
  ADS took more than the 16 GB of the runner (the case flatten inlined the
  throw of every contract, which the ADS pinned now keeps out of line, and
  the unit still took 11.6 GB with it): the sequential cases of the tester
  are split from search.cpp into flatten.cpp, layout.cpp, memory.cpp,
  idastar.cpp and ddd.cpp, none above 4.5 GB, and the sanitizers of these
  jobs compile at -O1, which takes 45% less time in the compiler
- the job Linux address of the CI was cancelled at the 6 hours of a job,
  since its build of one unit at a time took 5 h 15 min under ASan and
  UBSan at -O2: it compiles at -O1, as the jobs Linux structures sanitizers
- HDLPAStar checked the budget of a repair (beta times the mean of the
  restarts) only when a worker flushed its outboxes, every flush_period
  expansions, so that a repair whose workers each expanded fewer states
  was never stopped: with 4 workers and the ties deep, the repairs of the
  test hdlpa went over a budget of beta = 0.01 and none restarted (0 of 20
  on clang++). The workers now check it also every beta Ŝ / p expansions
  when that is fewer, the flushes unchanged; section 6.9 of the manual
  says so
- the test planning asked a Cartesian abstraction with a time limit of
  1 ns to stay at 1 state, which fails where the steady clock ticks every
  microsecond (macOS) and the first check reads no time elapsed; it now
  asks fewer states than without the limit, and no larger h on the initial
  state
- the module pbefs did not load with g++ 15 (recursive lazy load of
  std::__tree_barrier) since share_deterministic: the deterministic search
  named std::barrier<>, a specialization that g++ instantiates in the
  module; its second barrier now has a completion of its own
- with the structures std and boost, the tests open, exhaustive and
  search-reuse asserted what only the structures of ADS give: the ties of
  f and g of OffsetOpenList across a move of its offset and those of a
  Domain without order() (the bucket queue of ADS is LIFO among them, the
  heaps of std and boost break them in their own order), and the bytes of
  CLOSED; with the other sets they check the order of f and g, the path
  and the slots. Section 3.12 of the manual says which guarantees are of
  the set
- BasicKnapsack::set_capacity() raised, by the extra capacity times the
  ratio of the first free item, also the bound of a node that did not fit
  in the old capacity, which is the bound of an ancestor (e.g., of a child
  pruned before its evaluation) and may be below the profit of the node:
  after such an enlargement the incremental B&B could keep the leaf closed
  and end below the optimum with a proven bound, in every scheme. The
  bound of such a node is now unknown, and its leaf is searched again; the
  test bb-inc checks a sequence of batches that ended below the
  optimum, and bb-executor the optimum of the deterministic incremental
  B&B again
- the test astar-scheme compared the subproblems per expansion with and
  without the budget also on 4 threads, where the states expanded, whose
  successors are not as many, depend on the schedule (it failed under
  the coverage flags on hda): there it checks that the budget leaves
  successors unsolved, and the ratio on 1 thread only
- clang++ with OpenMP rejected the lambdas that capture a structured
  binding, in the goal distances of CostPartitioning.h, in the frontier
  of ParallelIDAStar, in the tie of the parents of HDAStar and in the test
  exhaustive: the loops name the members of the pair, and the lambdas
  capture a reference to the node or to the member; the searches are
  unchanged
- the test search did not compile with the structures std and boost,
  whose NodePool has no index_of(), nor on macOS, where std::uint64_t is
  not std::size_t: the check of index_of() is in a template, discarded
  for the pools without it, and std::max takes std::size_t
- the asynchronous FarmAStar could send a worker a node whose expansion
  was still out at another one, when a cheaper path reopened it meanwhile,
  so that a Domain with data per state needed a lock of its own: the
  master now puts such a node aside until its task comes back. The
  contract of WorkerDomain states which searches never expand a state in
  two workers at once (AStar, BatchAStar, FarmAStar, and HDAStar without
  outsource and with one owner per state), and the test exhaustive checks
  it on a domain that counts the overlapping expansions
- the exhaustive AStar with goal_at_generation compared a goal with the
  g of the node of the best goal after writing the cheaper g into that
  node, so that a cheaper path to the goal already recorded (e.g., to a
  single goal state) never lowered z, and L stayed at the cost of the first
  goal generated (1.5 to 15 times the expansions on graphs whose goal is
  reached first by an expensive path); z is now kept apart from the node,
  in AStar and in BatchAStar, whose z a goal reopened by a cheaper path did
  not lower either
- GCC 13 warned on BranchAndBoundCounts at -O3 (-Wstringop-overflow in the
  children of BBEagerCursor, -Wuninitialized in the move of a task out of
  the pool of SkeletonBranchAndBound): bb_children reserves the children at
  the first one, and the pool emplaces the task in the optional it returns;
  the searches are unchanged
- Section 13.20 of the manual gave 21 vertices (the optimum) to the
  initial clique of MaxClique::start on brock200_1, which has 19; the
  counts from it were right
- the bound MaxClique::Bound::clisat, whose SATCOL stopped at the first
  independent set of the branching set with a literal that does not fail,
  was above the bound maxsat at the same node and incumbent on 11% to 22%
  of the nodes of the trees of ten DIMACS graphs, and its searches
  evaluated up to 7 times more nodes; on a node that is not partite the
  SATCOL and the failed literals of single vertices are now both applied,
  and the one that leaves the fewer colors in the branching set is kept,
  so that the bound is never above that of maxsat; the check of
  bb-domains on the trees of random graphs and the counts of brock200_1;
  section 13.20 of the manual
- HDLPAStar and HDDStarLite with more than one worker: when a change
  raised a goal whose parents of finite g were all frozen, B stayed
  infinite through phase 1, which expanded every overconsistent state of U
  beyond the cost of the episode (up to twice a restart on Berlin_0_512
  with the ties of A*); phase 1 now puts aside, until phase 2, the
  overconsistent states not eligible with the B of its start
- Grid::cell_changed() told the changes of the moves around the cell
  before it patched the adjacency that the searches read, so that an LPA*
  or a D* Lite attached to a Grid< M , ADS::Dynamic<> > and told a change
  outside a batch repaired on the old costs and gave a wrong path; the
  moves are now patched first, and DynamicGraph::set_goal() and
  set_start() update the goals and the start before they tell the change,
  every event of the models being told after its change; the checks of
  incremental.cpp with LPA*, D* Lite, HD-LPA* and HD-D* Lite attached to
  grids of 4 and 8 moves changed cell by cell against A*; section 6.8 of
  the manual
- the coalescing of a batch of an observable Domain (Modifications.h) and
  the events of DynamicGraph::drain_events() moved a change of an edge told
  after a change of a goal or a move of the target before it (by merging it
  into the first change of the edge, or by handing all the edges before
  all the goals), against the order that HDLPAStar needs; the events of
  one edge are now merged only within a run of events that commute, the
  runs kept in their order; section 6.8 of the manual
- DynamicGraph told the change of each arc as the change of its edge, so
  that a batch merged the changes of two parallel arcs (from one tail to
  one head) into one, losing the rise of the cheaper one and giving LPA*
  a wrong path; the arcs of one edge are now told as one, of the least of
  their costs; the check of incremental.cpp on random digraphs changed in
  batches
- section 13.12 of the manual said that a restriction and an enlargement
  of the region do not commute: under the rules of BBBatch they do, and
  the pairs that do not are a change of the objective with an enlargement,
  two enlargements, a revaluation of the incumbent with a restriction, a
  change of the objective, an invalidation or another revaluation, and an
  update of the nodes with any event that reads them

- tools/bench/sota: the tables of the 24-puzzle that drivers/korf24pdb
  writes for hda are built with the blank ignored, as those of Korf and
  Felner, and not minimized: the A* of hda does not reopen the closed
  states, and with the tables minimized, which are not consistent, it
  found longer paths (83 instead of 81 on the instance 1 of jinnai100);
  drivers/pdbcheck24 checks the tables through the heuristic of hda after
  fetch.sh writes them (which builds again those of before), and the
  campaign runs PBeFS also with these tables (astar-ignored), the
  heuristic of hda; the rows of hda on the 24-puzzle of the campaigns of
  before are not valid; tables.py takes as the cost of an instance the
  least of its sequential runs, not the last one read, so that a reference
  code that stops above the optimum no longer marks as wrong the runs that
  reach it
- AffinityBranchAndBound takes a node of the local queue only if one is
  still within the window when the queue is scanned: the window was read
  twice, the second time with the incumbent that another worker may have
  lowered meanwhile, and with no node left in it the worker read past the
  end of its queue (a heap-buffer-overflow under ASan, trails leaked and,
  in the release builds, a crash in the release of a trail in about one
  run of bb-affinity-thread in 300); the test of the affinity asks for
  some moves whenever the nodes evaluated outnumber the workers

- the tables of the pattern databases whose workers cannot be started
  (e.g., under a limit of the address space that their stacks exceed) end
  with the exception of std::thread in the caller, where the pool of ADS
  destroyed its threads joinable and the process ended in std::terminate
  ("terminate called without an active exception", the cases pdb-search
  and rubik-pdb under ulimit -v); the case pdb-failure, and the case
  abstraction for abstract_distances(), make the pool or a worker of the
  construction fail on a test executor (FailingPool) and check the
  std::bad_alloc in the caller and the table built again after it

- HDAStar, HDLPAStar, TDS, HDGBFS and HDMOAStar no longer run away when
  their workers outnumber the cores: on the bounded channels of the mailbox
  a receiver that does not run lets its channel fill, and the sender piled
  up in its outbox all the nodes it generated for it, behind those refused,
  while expanding farther and farther above the optimum (with 2 workers on
  1 core HDA*[Z] exhausted 4 GB on Korf #42, whose A* expands 48448
  nodes); a worker whose outboxes hold more than a push never refused
  leaves there now expands nothing, and polls, until a flush empties them
  (OutboxHold, in SearchUtils.h); a worker of HDAStar that sends a node
  better than its next one pushes it at once and yields the processor until
  the receiver has run (the 24-puzzle walk of cost 36, whose A* expands 37
  nodes, took up to 610000 expansions), and every flush_period expansions
  it yields while a worker of smaller published f has not run, all of which
  changes only the order of the expansions; the case oversub-* runs them on
  one core shared in slices, which a worker also gives away at a turn of
  its loop without an expansion or a send (never after an idle time, which
  slow structures or a loaded machine reach between two expansions), and
  test_hda the 15-puzzle with more workers
  than cores
- the pattern tables of the sliding-tile puzzles with the blank minimized
  start their breadth-first search from the goal state with the blank in
  its cell, as in Korf and Felner (AIJ 2002) and Felner, Korf and Hanan
  (JAIR 2004), and no longer from the goal placement with the blank in any
  cell, which gave smaller (still admissible) tables: on 10^6 random
  states of the 15-puzzle the mean of the partition 5-5-5 rises from 39.93
  to 41.69 without the reflection (41.71 by a search written apart from
  the library), and IDA* with the tables 6-6-6-6 generates on the problems
  1, 3, 4 and 5 of Table 2 of Felner, Korf and Hanan exactly their counts;
  a pattern of all the tiles but one leaves unreached the
  placements of no solvable state, which get their Manhattan distance, and
  the version of the files of the tables is 2, so that the tables cached
  before are built again
- the comments of IDAStar (which refuses an anytime search only with a
  weight other than 1), of SymbolicModel::strengthen_from() (whose greedy
  choice of the pattern by size is not the one of SymBA*), of
  ParetoSolution (Status::unsolvable for an empty front) and of UTS (the
  root of a binomial tree has the floor of b0 children) say what the code
  does
- in MPIHubBranchAndBoundSearch a receiver that a hub passes to the master
  is always released at its hub, by the donor of another cluster that
  serves it or by the master when no hub has work for it, a hub asked to
  serve it with no worker above need_work telling the master, which counts
  that hub as empty until its next report and tries the next one, whereas
  before such a hub answered nothing and the receiver stayed out of both
  balances of its cluster, as did every receiver served by another cluster
- bb_read_checkpoint() checks before each read that the bytes left hold
  what it reads, and the number of the open nodes against the bytes left,
  and throws on a truncated or corrupted checkpoint instead of reading past
  the end of the file, a problem being able to give deserialize( in , end )
  (as BasicKnapsack does) so that the bytes of its nodes are checked too
- Grid::cell_changed() records each move at the cost that
  for_each_successor() gives it, so that on a GridBoard, whose diagonals may
  cut a blocked cell, and with the life costs, whose moves cost the row of
  the cell left, its events are those of the moves searched, and not those
  of a grid without corner cutting and with the costs of the cells, which
  LPA*, HD-LPA* and D* Lite repaired on a GridBoard
- LPAStar and HDLPAStar with real costs expand also a state whose first
  key exceeds that of the goal by no more than cost_slack() and whose
  second key is below (lpa_below()), since the rounding of the sums of the
  costs gives such keys, with the octile distance of a grid with 8 moves,
  to states of a cheapest path, which were left inconsistent and made the
  parents from the goal a cycle on grids of unit costs; the documentation
  says that their costs have to be positive, which the life costs of the
  grids are not
- the parallel branch-and-bound stops all its workers when an evaluation
  (evaluate( n ), branch( n , sink ) or child( n , k ) of the problem)
  throws, and throws the first exception again: the shared queue, the
  MultiQueue and the distributed queues kept the other workers waiting
  forever for the end, as did the searches over MPI with the other
  processes, which now throw std::runtime_error, the SelfSplit and the
  racing ramp-up let the other workers finish their subtrees, and the farm
  lost the tasks out at its workers; the cases bb-throw-* of the tester
  check every scheme, the farm, the race, the intervals and the two
  searches over MPI on every runtime
- the synchronous rounds of FarmAStar (KBFS) on FastFlow, whose master read
  the successors of the tasks of a round through the pointers it kept, which
  on arm64 could give those of the previous use of a task, and expanded a
  few nodes more or fewer than A* with one worker: the farm of ADS at the
  commit d826038 orders the memory between the master and the workers
- PASE returns a goal only if, besides being safe, no state of OPEN or BE
  has g + eps h smaller than its g: with several goals, the safety of a goal
  bounds its g by the cost of a cheapest path to that goal, not by the
  optimum, and on 50 instances of the 2D navigation with 5 workers and no
  weight PA*SE returned on 8 of them paths up to 4.1% longer than the
  optimum
- PASE and EPASE expand no state whose g + eps h is not smaller than the
  least g of a goal in OPEN, which the workers expanded while that goal
  waited for the test above, and EPASE evaluates no edge of such a state of
  BE (the option prune, on by default)
- the sequential branch-and-bound ends as optimal, and not at the node
  limit, when its last evaluation reaches the limit with no open node
  left or with none that can improve, the emptiness of the queue and the
  test of the bounds coming before the limits
- the construction of a pattern table accepts a largest distance of 254,
  which a byte codes, instead of refusing it before scanning the layer
  254, which could add nothing
- IDAStar counts the root among the states it holds, so that stored is 1,
  and not 0, when the initial state is a goal
- TilePattern refuses a pattern of all the W H - 1 tiles, whose table
  could not be built (with all the tiles the blank is fixed and only the
  placements of one parity are reachable, so that PatternTable stopped
  with "a placement is not reached"); the constructor says why
- the test of HDA* runs the 15-puzzle only with a core for each worker:
  with more workers than cores, a worker without a core may hold the path
  to the goal while the others expand above the optimum, and one run with
  8 workers on Windows expanded 36980409 nodes on Korf #55, which one
  worker solves in 151996, and went past the 900 seconds of the test
- PASE and EPASE do not count the states that the prune skips among the
  candidates examined, and do not check a state against the pruned states
  of OPEN, so that the workers cannot all wait when the first candidates of
  OPEN are pruned and BE is empty
- DynamicBoundedPSDD runs its inner searches without the weight, which
  the bound of the outer search already accounts for
- GreedySearch and BeamSearch return as cost the least of the g of the goal
  and the cost of the path they trace, which path_cost() computes without
  the heuristic on a DeferredDomain, so that the evaluations the domain
  counts are those of the search
- RacingBranchAndBound lets a racer that ends without a limit replace a
  winner stopped by the time limit, as one stopped by the node limit, and
  compares the bounds of the racers stopped by either limit
- FeatureModel stores once a state that the sample expands again
- the temporary files of the pattern databases have a name of their own
  in each process, besides each thread, so that two processes that share
  the cache do not write the same file
- pddl2sas.py skips the deletes of atoms that never hold, accepts a static
  goal true in the initial state, and stops with a message on an
  unreachable goal and on two goals in one variable
- every other search that reopens or updates a node through a cheaper path
  (the parallel A*s through Weight::improves(), the anytime, optimistic,
  potential, focal and batch searches, beam, greedy and width-based
  search, PA*SE, ePA*SE, PwA*, MPLP, PSDD, TDS, the parallel IDA*, the
  real-time search, A*-IDD, the INCONS of Safe PBNF and the bidirectional
  searches) takes it as cheaper as A* does, by more than cost_slack() [see
  cheaper()], so that the rounding of real costs reopens no node; the test
  hda-thread checks HDA* and SPA* with one worker on the three random maps
  of 60 x 60 cells with 8 moves; any finite cost is cheaper than an infinite
  one, which the bidirectional searches keep for a state not yet reached in
  a direction
- PASE locks its shared data with a mutex, as EPASE does, whatever the
  Executor: with the test-and-set lock of OpenMP on the runtime of LLVM and
  more workers than cores, the case pase-openmp took up to more than 60
  seconds, where it takes less than 1 second with the runtime of GCC


[Unreleased]: https://github.com/dmeoli/PBeFS/commits/main
