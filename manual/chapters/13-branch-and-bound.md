# 13. Branch-and-bound and its parallel schemes {#ch-13}

[Source: [`include/PBeFS/bnb/BranchAndBound.h`][BranchAndBound.h] (the concept,
the options, the solution, the queue and the sequential search),
[`include/PBeFS/bnb/ParallelBranchAndBound.h`][ParallelBranchAndBound.h] (the
shared incumbent, the shared and the distributed queues),
[`MultiQueueBranchAndBound.h`][MultiQueueBranchAndBound.h],
[`FarmBranchAndBound.h`][FarmBranchAndBound.h],
[`DeterministicBranchAndBound.h`][DeterministicBranchAndBound.h],
[`StealingBranchAndBound.h`][StealingBranchAndBound.h],
[`SelfSplitBranchAndBound.h`][SelfSplitBranchAndBound.h],
[`MPIBranchAndBound.h`][MPIBranchAndBound.h],
[`BranchAndBoundScheme.h`][BranchAndBoundScheme.h],
[`SkeletonBranchAndBound.h`][SkeletonBranchAndBound.h],
[`RacingBranchAndBound.h`][RacingBranchAndBound.h],
[`BBCheckpoint.h`][BBCheckpoint.h],
[`MPIHubBranchAndBound.h`][MPIHubBranchAndBound.h],
[`IntervalBranchAndBound.h`][IntervalBranchAndBound.h],
[`BBModifications.h`][BBModifications.h],
[`IncrementalBranchAndBound.h`][IncrementalBranchAndBound.h],
[`Knapsack.h`][Knapsack.h], [`MaxClique.h`][MaxClique.h],
[`MaxCommonSubgraph.h`][MaxCommonSubgraph.h],
[`SubgraphIsomorphism.h`][SubgraphIsomorphism.h], [`QAP.h`][QAP.h],
[`Flowshop.h`][Flowshop.h] and [`UTS.h`][UTS.h] of the same directory;
[`tools/BranchAndBoundBench.cpp`][BranchAndBoundBench.cpp];
[`test/test.cpp`][test.cpp], [`test/bb.cpp`][bb.cpp],
[`test/bnb.cpp`][bnb.cpp] and [`test/incbnb.cpp`][incbnb.cpp]]

We are concerned in this chapter with the minimization of a function
$v$ over a finite (but possibly "huge") set $X$, i.e., with finding

$$
z^* = \min \{ \, v(x) : x \in X \, \} ,
$$

when $X$ can be partitioned recursively into smaller sets, each of which comes
with a lower bound on the values that it contains (a maximization is the
minimization of $-v$, and the library treats it in this way internally). The
method is branch-and-bound (B&B), introduced by Land and
Doig [[146]](Z-bibliography.md#ref-146) for discrete programming, of which
A$^*$ is a special case [[17]](Z-bibliography.md#ref-17): the subsets are the
nodes of a tree, the bound of a node plays the part of $f = g + h$, and the
best value found so far (the *incumbent*) prunes the nodes that cannot improve
on it. The layer of the library that implements B&B shares with the graph
searches of the previous chapters the executors of the workers
([§1.6](01-introduction.md#sec-1-6)), their placement on the cores and the
detection of the termination; however, it does not use the node table and the
OPEN lists of A$^*$, which are specialized for integer costs and for the
duplicates of a graph.

The structure of the chapter is as follows: in [§13.1](#sec-13-1) we give the
concept `BranchAndBound` and the types around it, and in [§13.2](#sec-13-2) the
notions of node, bound, estimate and pruning, on the 0-1 knapsack that serves
as the running example. We then give the sequential search
in [§13.3](#sec-13-3) and its correctness in [§13.4](#sec-13-4), together with
the bound it reports when it stops early, while [§13.5](#sec-13-5) gives the
rules by which it selects the next node (depth-first B&B among them), the queue
that implements them and the cost of the search. In [§13.6](#sec-13-6) we show
A$^*$ as a special case, and in [§13.7](#sec-13-7) we state what a parallel B&B
has to guarantee, with the shared incumbent, the dive and the limits common to
all the schemes. The eight parallel schemes of the library follow, each with
its pseudocode, the invariant that makes its result optimal, the proof that its
detection of the end is sound and that the end comes, and its engineering.
Those with one pool of open nodes (the shared queue, the MultiQueue, the farm
and the deterministic rounds) are in [§13.8](#sec-13-8), and those with one
pool per worker (the distributed queues, their version over MPI, the work
stealing and the SelfSplit) in [§13.9](#sec-13-9). Then [§13.10](#sec-13-10)
compares the schemes and shows how a program chooses one by its
name; [§13.11](#sec-13-11) treats the reoptimization from the leaves of a
previous search, [§13.12](#sec-13-12) its incremental version, in which typed
modifications of the problem decide leaf by leaf which subtrees are searched
again, and [§13.13](#sec-13-13) the interface that a B&B solver built on a
modeling system would use. The next sections extend the
core: [§13.14](#sec-13-14) gives the children built one at a time and the modes
that decide or enumerate instead of optimizing, [§13.15](#sec-13-15) the
depth-first search skeletons, [§13.16](#sec-13-16) the racing ramp-up
and [§13.17](#sec-13-17) the checkpoints. Also, [§13.18](#sec-13-18) gives the
master, hubs and workers over MPI and [§13.19](#sec-13-19) the work stealing of
intervals of leaves, while the example problems that exercise them are
in [§13.20](#sec-13-20) (the maximum clique, the maximum common subgraph, the
subgraph isomorphism, the quadratic assignment, the permutation flowshop and
the unbalanced tree search). Finally, [§13.21](#sec-13-21)
to [§13.23](#sec-13-23) give the benchmark, the notes and the exercises of the
chapter. The notation is that of [Chapter 1](01-introduction.md#ch-1), and the
conventions of the pseudocode are those of [§1.4](01-introduction.md#sec-1-4);
in the pseudocode, as in the headers, $\beta(n)$ is the bound of the node $n$,
$z$ the incumbent value, Q a queue of open nodes and $p$ the number of workers.

## 13.1 The problem and its interface {#sec-13-1}

A problem is given to the B&B layer as a type `P` that satisfies the
concept `BranchAndBound` ([`BranchAndBound.h:423`][BranchAndBound.h:423]),
i.e., that provides

* the copyable type `node_type` of its nodes, a copy of a node being a node
  of its own, which can be evaluated and branched with the original left as
  it was (the dive of the SelfSplit does so, [§13.9](#sec-13-9));
* the constant `sense`, `Sense::minimize` or `Sense::maximize`;
* the method `root()`, which gives the node of the whole set $X$;
* optionally, the type `value_type` of its values, `double` if it gives
  none;
* either the methods `evaluate( n )` and `branch( n , sink )` of a
  `BBEvaluator` ([`BranchAndBound.h:366`][BranchAndBound.h:366]), which have to
  be safe to call concurrently in a parallel search, or the method
  `make_worker( i )`, which returns the `BBEvaluator` of the worker $i$.

In the header the concept reads as follows (the concepts `BBValue` and
`BBEvaluator` are described below):

```cpp
--8<-- "snippets/branch-and-bound-sig-concept.cpp"
```

The method `evaluate( n )` computes a bound of the node, possibly storing in
`n` what the branching needs (say, the fractional solution of a relaxation),
and returns a `BasicEvaluation< V >` made of the bound, a flag for an
infeasible node and an optional feasible value, of which `n` is the solution
(since the next release, also a flag and a code for an evaluation that failed,
which stops the search, [§13.7](#sec-13-7)).
In turn, `branch( n , sink )` calls `sink( c , e )` for each child `c` of the
evaluated node `n`, where `e` is a bound of `c` that is "cheap" to compute
(typically the bound of `n`, or the infinity of the sense of `P`, which means
the same thing). The search uses it to order the child, and it may prune the
child by it before its evaluation. An evaluator given by `make_worker( i )` is
meant for the problems whose evaluation keeps a state (e.g., a model and a
solver of the relaxation that are modified at each node): each worker then has
a copy of that state, and `P` is only read. In place of (or besides) `branch( n
, sink )`, an evaluator may give the children one at a time, and the child $k$
of a node without its evaluation ([§13.14](#sec-13-14)). Such an evaluator may
also give `cutoff( z )`, which the searches call before each `evaluate` and
`branch` with the incumbent value $z$ (in the sense of `P`, and infinite if
there is none or if the mode of [§13.14](#sec-13-14) is not the optimization).
With it, e.g., the relaxation of a node can stop as soon as it is proven not to
improve $z$, and the node is then returned as infeasible. Note that a worker
should take $z$ from here rather than from a value it shares with the others.
For instance, the deterministic search of [§13.8](#sec-13-8) passes the
incumbent of the start of its round, and an evaluation against a value that the
other workers change meanwhile would make its outcome depend on their timing.
Since the next release, an evaluator may also give `share( n )`, which the
parallel searches call just before they hand the open node `n` to another
worker, so that an evaluator whose state is expensive to rebuild attaches to
`n` what the receiver needs ([§13.24](#sec-13-24)).

Four refinements of the concept are tested by the searches that use them: a
`HashedBranchAndBound` gives `hash( n )`, by which the distributed searches
send a node to its owner. Also, an `EstimatingBranchAndBound` gives `estimate(
n )`, an estimate of the best feasible value under `n` by which the
best-estimate selection orders the nodes, and a `DominatingBranchAndBound`
(since the next release) gives `dominance_key( n )` and `dominates( a , b )`,
by which the sequential search discards the nodes dominated by others
([§13.25](#sec-13-25)). Finally, the search over MPI needs an
`MPIBranchAndBound` ([`MPIBranchAndBound.h:109`][MPIBranchAndBound.h:109]),
i.e., trivially copyable values and, unless its nodes are trivially copyable
too, the methods `serialize( n , out )` and `deserialize( in )`, which write a
node to bytes and read it back.

The values (the bounds, the feasible values, the incumbent and the absolute
tolerance) are of the type `V = bb_value_t< P >`, which has to satisfy the
concept `BBValue`, i.e., `SignedSearchValue` of [`Value.h`][Value.h]: a
copyable, totally ordered type (the concept `SearchValue`, which the costs of
A* satisfy too), constructible from an `int`, with negation and subtraction.
In addition, the traits class `BBValueTraits< V >`, which the searches of
both families read as `ValueTraits< V >`, gives the infinity of the type
(that of a floating point type, the largest value of an integer one) and the
value of a solution with no feasible value (a quiet NaN, or the infinity); it
also gives the size of the tolerance of a gap, and decides whether a bound is
"close enough" to the least open bound to dive into it. Its primary template
serves the signed arithmetic types, and a caller with another type (e.g., the
rationals of an exact arithmetic) specializes it, as the test `bb-values` does
with a type `Rational`. An integer type pays off whenever the values of the
solutions are integer, since one can then round the bound of a node
(cf. [§13.2](#sec-13-2)).

Options are given as a `BasicBBOptions< V >`
([`BranchAndBound.h:570`][BranchAndBound.h:570]), whose fields and defaults are

```cpp
--8<-- "snippets/branch-and-bound-sig-options.cpp"
```

i.e.,

* `selection`, the order of extraction of the open nodes
  ([§13.5](#sec-13-5)), best-first by default;
* `abs_gap` and `rel_gap`, the absolute and relative tolerances
  $\tau_a$ and $\tau_r$ on the gap (both 0 by default);
* `plunge_gap`, the fraction $\gamma$ of the dive of the plunging
  selection (0.5 by default);
* `incumbent`, a known feasible value, if any;
* `shared_incumbent`, a function that the search reads at each
  extraction and prunes by when it is better than the incumbent of
  the search (e.g., the incumbent of other searches running at the
  same time);
* `node_limit` (the nodes evaluated, by all the workers together in a
  parallel search, [§13.7](#sec-13-7); 0 for none) and `time_limit`
  (seconds, 0 for none);
* `keep_frontier`, which requests the leaves of the tree explored
  ([§13.11](#sec-13-11)), and `keep_open_only`, which keeps only those
  left open by a limit ([§13.17](#sec-13-17));
* `mode` and `target`, what the search looks for: an optimal value (the
  default), a value within the target, or the count of the feasible nodes
  ([§13.14](#sec-13-14));
* `prune_level`, which states that the children come by their estimates,
  the best first ([§13.14](#sec-13-14));
* `lazy_children` (since the next release), which makes the sequential
  search, the shared queue, the work stealing and the affinity take the
  children of a lazy evaluator one at a time (ignored with `dominance`,
  [§13.14](#sec-13-14));
* `dominance`, which discards the nodes dominated by others in the
  sequential search of a `DominatingBranchAndBound` (since the next
  release, off by default, [§13.25](#sec-13-25));
* `on_incumbent`, a function called with each new incumbent value;
* `on_bound`, a function called with a bound on the optimum each time it
  improves, read every `bound_period` evaluations of a worker and once at
  the end, by the sequential search and by the shared, distributed,
  stealing and affinity ones; the race and the checkpoints call it with the
  bounds of the search they run, lowered by the leaves they closed, the
  incremental search passes it to the search of its scheme, and the
  deterministic, self-split, MultiQueue, skeleton, interval, farm and MPI
  searches do not call it.

The parallel searches take a `BasicParallelBBOptions< V >`
([`ParallelBranchAndBound.h:159`][ParallelBranchAndBound.h:159]), which adds
the parameters of the parallel searches of the library, i.e., the number of
workers `threads`, the nodes `batch` of a message, the evaluations
`flush_period` between two flushes of the outboxes and the `seed` of the random
owners. By default the batches have 16 nodes and are flushed at each
evaluation, since an evaluation is usually "expensive". It also adds the
parameters `round`, `split`, `split_dive` and `split_shared` of two of the
schemes ([§13.8](#sec-13-8) and [§13.9](#sec-13-9)), `share_deterministic`
(since the next release, [§13.24](#sec-13-24)), those of the skeletons
([§13.15](#sec-13-15)) and those of the racing ramp-up ([§13.16](#sec-13-16)).

Each search returns a `BBSolution< Node , V >`
([`BranchAndBound.h:791`][BranchAndBound.h:791]), which holds the status
(`optimal` within the tolerance, `infeasible`, `node_limit`, `time_limit` or,
since the next release, `aborted` by a failed evaluation, with the failure in
`error`, [§13.7](#sec-13-7)), the incumbent node, its value, a bound on the
optimum and the gap between the two, valid whatever the status but
`aborted` ([Theorem 13.6](#thm-13-6); `bound_proven()` tells which). It also
holds the
counters of `BBStats`: the nodes evaluated, branched, generated, found
infeasible and pruned at each of the three tests of [§13.3](#sec-13-3), those
discarded as dominated (`dominated`, [§13.25](#sec-13-25)), the
improvements of the incumbent, the nodes and messages sent, the largest queue,
the time and the evaluations of each worker. Two of these counters, the
feasible values found (`solutions`) and the evaluations made only to rebuild a
node (`recomputed`), are described in [§13.14](#sec-13-14)
and [§13.15](#sec-13-15). Furthermore, it holds the least bound of the leaves
that are not open (`closed_bound`, [§13.17](#sec-13-17)) and, with
`keep_frontier`, the leaves of the tree explored as `BBLeaf` records, each with
its node, its bound, its depth and the reason why it is a leaf (`open`,
`pruned`, `feasible` or `infeasible`). A maximization problem is solved by
negating its values on the way in and on the way out (`detail::bb_signed()`);
hence, the code, the pseudocode and the proofs below only minimize.

## 13.2 Nodes, bounds and the incumbent {#sec-13-2}

A *node* $n$ stands for a subset $X(n) \subseteq X$, the root for the
whole $X$, and *branching* $n$ gives children $n_1, \ldots, n_k$ whose
subsets cover $X(n)$ (usually they partition it). The *evaluation* of
$n$ gives a bound $\beta'(n)$ with

$$
\beta'(n) \le \min \{ \, v(x) : x \in X(n) \, \} ,
$$

e.g., the optimal value of a relaxation of the problem restricted to $X(n)$. It
may also give two optional facts: that $X(n)$ is empty (the node is
*infeasible*), or a feasible value $v(x)$ for some $x \in X(n)$ (e.g., when the
solution of the relaxation is feasible, or by a heuristic). We call *incumbent*
the best feasible value $z$ found so far ($+\infty$ if none is known and none
is given at the start), and *incumbent node*, if any, a node of value $z$.

Since a child is a subset of its parent, the bound of the parent is also a
bound of the child. For each open node the library keeps the bound

$$
\beta(m) = \max \{ \, \beta(n), \; e(m) \, \}
$$

for the child $m$ of $n$, where $e(m)$ is the estimate given by `branch()`
(e.g., the bound obtained by fixing one variable in the solution of the
relaxation of the parent). After the evaluation of $m$ it replaces $\beta(m)$
by $\max \{ \beta(m), \beta'(m) \}$; thus, the evaluation, which is usually
"expensive", is postponed until the node is extracted; furthermore, the bound
never decreases along a path of the tree; the second property is the rule that
the literature of A$^*$ calls *pathmax* (cf. [§13.6](#sec-13-6)).

A node is *pruned*, i.e., discarded together with its subtree, when it is
infeasible or when its bound cannot improve the incumbent by more than the
tolerance, i.e., when

$$
\beta(n) \ge z - \max \{ \tau_a , \; \tau_r |z| \} ,
$$

with an absolute tolerance $\tau_a \ge 0$ and a relative one $\tau_r \ge 0$
(`abs_gap` and `rel_gap`). When $z = +\infty$, the node is pruned only if
$\beta(n) = +\infty$, and we write $\theta(z) = z - \max \{ \tau_a, \tau_r |z|
\}$ for the threshold, and PRUNABLE($\beta$) for the test $\beta \ge
\theta(z)$. With $\tau_a = \tau_r = 0$ the test is $\beta(n) \ge z$, since a
subtree whose bound equals $z$ cannot hold a better value. In the library the
test is the function `detail::bb_prunable()`, i.e., lines 30 to 32 of Algorithm
13.3 below, where the tolerance $\max \{ \tau_a, \tau_r |z| \}$ is computed by
`BBValueTraits::tolerance()` and is rounded down to $\max \{ \tau_a, \lfloor
\tau_r |z| \rfloor \}$ for an integer type of values.

When the values of the solutions are integer, $\lceil \beta(n) \rceil$ is a
bound too, and the test applied to it prunes each node with $\beta(n) > z - 1$,
i.e., those that could improve $z$ by a fraction only (for an integer $z$ and
zero tolerances, $\lceil \beta \rceil \ge z$ if and only if $\beta > z - 1$).
With doubles the same nodes are branched, unless one gives an absolute
tolerance just below 1 (which may be somewhat harder to get right). In the
library the rounding is made by the problem, and it is tied to the type of the
values. A problem whose `value_type` is an integer type returns integer bounds,
rounded toward the inside (down for a maximization, up for a minimization),
and the test above then prunes a node whose rounded bound equals the incumbent.
The test `bb-values` checks that, summed over its knapsacks, the integer bounds
evaluate no more nodes than the double ones.

### The running example: the 0-1 knapsack

The problem of the tests and of the benchmark is the 0-1 knapsack
`BasicKnapsack< V >` of [`Knapsack.h`][Knapsack.h], a maximization: given $n$
items of profit $p_j > 0$ and weight $w_j > 0$ and a capacity $C$, one has to
find $x \in \{0, 1\}^n$ maximizing $\sum_j p_j x_j$ subject to $\sum_j w_j x_j
\le C$. Its items are sorted by decreasing ratio $p_j / w_j$, and a node fixes
the first $k$ of them (the field `k`, with the weight and the profit of those
taken, and the items taken, as a chain of cells shared with the ancestors of
the node, one cell per item taken; since the next release, in place of a
vector of $n$ bytes per node). Its evaluation is the bound of the fractional
relaxation of Dantzig [[147]](Z-bibliography.md#ref-147), in which the free
items are taken greedily in the order of the ratio while they fit, and the
first one that does not fit (the *critical* item) is taken in the fraction
that fills the capacity. As feasible value, the node gives that of the greedy
integer completion, which skips the items that do not fit and goes on with
the next ones. In pseudocode, with $u$ a node that fixes the items $0,
\ldots, k - 1$, $W(u)$ and $P(u)$ the weight and the profit of the items
that it takes, and the items numbered from 0, the evaluation is the
following (`evaluate()` and `greedy()` in [`Knapsack.h`][Knapsack.h]).

**Algorithm 13.1** (The evaluation of a node of the knapsack).

```text
 1  function EVALUATE(u)               ▷ u fixes the items 0, …, k − 1
 2     if W(u) > C then return infeasible
 3     r ← C − W(u);  b ← P(u);  j ← k
 4     while j < n and w_j ≤ r do r ← r − w_j;  b ← b + p_j;  j ← j + 1
 5     if j < n then b ← b + p_j · r / w_j        ▷ j: the critical item
 6     if the values are integer then b ← floor(b)
 7     return the bound b and the feasible value GREEDY(u)
 8  function GREEDY(u)                 ▷ the greedy integer completion
 9     r ← C − W(u);  v ← P(u)
10     for j = k, …, n − 1 do
11        if w_j ≤ r then r ← r − w_j;  v ← v + p_j
12     return v
```

Note that both functions take $O(n - k)$ time, i.e., $O(n)$ per evaluation.

<a id="lem-13-1"></a>**Lemma 13.1** (The bound of Dantzig). Let a
node fix the items $0, \ldots, k-1$, with residual capacity $r \ge 0$
and profit $P$ of the items taken. Then the value $b$ computed by
Algorithm 13.1 is at least the profit of each completion of the node
that fits, and the greedy value is the profit of one of them; hence,
$v \le z^*(n) \le b$, where $z^*(n)$ is the best profit in $X(n)$.

*Proof.* We first remark that the best completion is at most $P$ plus the
optimum of the Linear Program $\max \{ \sum_{j \ge k} p_j y_j : \sum_{j \ge k}
w_j y_j \le r, \; 0 \le y \le 1 \}$. Let $y$ be an optimal solution of the
Linear Program, and suppose that $y_i < 1$ and $y_j > 0$ for some $i < j$. We
take $i$ the least such index and $j$ the largest one. Move the weight $\delta
= \min \{ (1 - y_i) w_i, \; y_j w_j \} > 0$ from $j$ to $i$, i.e., raise $y_i$
by $\delta / w_i$ and lower $y_j$ by $\delta / w_j$: the solution stays
feasible, and it stays optimal, since its value changes by $\delta (p_i / w_i -
p_j / w_j) \ge 0$ (as $p_i / w_i \ge p_j / w_j$). Each exchange either fills
$y_i$, which raises the least index, or empties $y_j$, which lowers the largest
one. Hence, at most $n - k$ exchanges give an optimal solution in which the
items before some index $c$ are taken whole, the item $c$ in a fraction and the
items after it not at all. Its weight is $r$ unless all the free items are
taken whole, since otherwise raising $y_c$ would increase the value ($p_c >
0$). These two properties define the greedy fractional solution, whose value is
$b - P$ (line 4 of Algorithm 13.1 takes the items $k, k+1, \ldots$ while they
fit, and line 5 the critical item $j$ in the fraction that fills the residual
capacity left by them). Finally, the greedy integer completion fits by
construction; hence, its profit $v$ is the value of a point of $X(n)$.
$\square$

A node whose weight exceeds the capacity is infeasible. The branching fixes the
item $k$: the child that takes it is given first, only if it fits, and the
child that leaves it out last. With ties, a depth-first search therefore goes
on with the item taken, as the greedy order does. Both children get as
estimate the infinity of the maximization, i.e., the bound of their parent,
unless with `explicit_children` they get their bound (or the same infinity if
they are infeasible). Also, the item is then taken even when it does not fit,
which gives children that are found infeasible at their evaluation (the tests
use this to produce infeasible leaves). With an integer `V` the bound is
rounded down, which is still a bound since the profits are integer. Each node
also has a hash (of `k`, the weight and the profit, mixed by SplitMix64), an
estimate (its greedy value), the two methods of `MPIBranchAndBound`, and the
dominance of [§13.25](#sec-13-25) (a node dominates another that fixes as many
items with a weight not smaller and a profit not larger).
Furthermore, `optimum()` computes the optimal value by the dynamic program on
the capacity, in $O(n C)$ time, and the tests check each search against it,
and `solution( n )` gives the items of the greedy completion of the node $n$
(those taken by $n$ and then each item that still fits), whose profit is the
feasible value of $n$, i.e., the items of the incumbent when $n$ is its node. The
function `random()` draws an instance of one of the classes of
Pisinger [[148]](Z-bibliography.md#ref-148), i.e., uncorrelated ($p_j$ uniform
in $[1, R]$), weakly correlated ($p_j$ uniform in $[w_j - R/10, w_j + R/10]$,
at least 1) and strongly correlated ($p_j = w_j + R/10$), with $w_j$ uniform in
$[1, R]$ and the capacity half of the total weight, and `pisinger( file , h
)` reads the instance $h$ of a file of the instances of Pisinger (`knapPI_<type>_<n>_<R>.csv`,
whose optimum it also gives), with the items sorted by decreasing ratio and the
larger profit first on ties. On the instances of the classes 11 to 16 (the
spanner and other "hard" classes, many of whose items share a ratio) the order
within the ties changes the tree: with the file order on ties, the tree of the
subsets below takes 44458 evaluations on `knapPI_11_50_1000_40`, with the
larger profit first 7516, as many as the knapsack of the skeletons of Archibald
et al. [[67]](Z-bibliography.md#ref-67), which orders its items so. With
`martello_toth`, the bound is the $U_2$ of
Martello and Toth [[210]](Z-bibliography.md#ref-210): with $c$ the critical item
and $\bar{r}$ the capacity left by the items before it, it is the larger of
$P + \bar{r} \, p_{c+1} / w_{c+1}$ (the item $c$ left out, the next one in the
fraction that fills $\bar{r}$) and $P + p_c - (w_c - \bar{r}) \, p_{c-1} /
w_{c-1}$ (the item $c$ taken, the item before it giving back what is missing),
$P$ being the profit of the node and of the items before $c$; each term bounds
the values of one of the two subproblems, and both are at most the bound of
Dantzig. With `nary`, a node has instead a child for each free item $i$ that
fits, which takes $i$ and leaves out the free items before it, with its own
bound as estimate; this is the tree of the subsets by their next item, which
the skeletons of Archibald et al. [[67]](Z-bibliography.md#ref-67) search, and
in which a chain of items left out is a single edge (each subset is still the
node of exactly one path, so that (A1) holds). The branching of the binary tree
is the
following (`branch()` in [`Knapsack.h`][Knapsack.h]), where `sink` is the
function of [§13.1](#sec-13-1) and $\infty$ is the infinity of the
maximization, i.e., an estimate that leaves the child with the bound of its
parent ([§13.2](#sec-13-2)).

**Algorithm 13.2** (The branching of a node of the knapsack).

```text
1  procedure BRANCH(u, sink)
2     if k = n then return                       ▷ every item is fixed
3     c ← u with the item k left out, and k + 1 items fixed
4     if explicit_children or W(u) + w_k ≤ C then
5        t ← c with the item k taken:  W(t) ← W(u) + w_k;  P(t) ← P(u) + p_k
6        sink(t, the bound of t if explicit_children and t fits, else ∞)
7     sink(c, the bound of c if explicit_children, else ∞)
```

The example of the chapter has the four items of [Figure 13.1](#fig-13-1) and
the capacity $C = 9$. Its optimum is 15 (the items 1 and 3, numbered from 1 in
the figures), while the greedy completion of the root takes the items 1 and 2
and gives 12. The root bound is $5 + 7 + 10 \cdot 3 / 7 = 16.29$ (to two
decimals, as in all the figures), and a node is named by the decisions it
fixes, e.g., 10 for "item 1 taken, item 2 left out".

![Figure 13.1. The tree that the best-first B&B explores on the
example (a maximization): under each node its bound $\beta$ (its
inherited bound for 1100, which is never evaluated) and the value $v$
of its greedy completion, and above it the order of the evaluations.
Violet nodes are evaluated; the node 10 is the node of the optimum,
which its bound prunes, the rust node is pruned without evaluation,
and the nodes 111 and 1101, marked $w = 13 > C$, are not generated,
since their item
does not fit.](../figures/branch-and-bound-tree.svg){#fig-13-1}

## 13.3 The sequential search {#sec-13-3}

The sequential search `BranchAndBoundSearch`
([`BranchAndBound.h:2369`][BranchAndBound.h:2369], or the function
`branch_and_bound( p , options )`, whose declarations, without their bodies,
are

```cpp
[[nodiscard]] BBSolution< typename P::node_type , bb_value_t< P > >
branch_and_bound( const P & problem ,
                  const BasicBBOptions< bb_value_t< P > > & o = {} );
[[nodiscard]] BBSolution< typename P::node_type , bb_value_t< P > >
branch_and_bound( const P & problem ,
                  std::vector<
                    BBLeaf< typename P::node_type , bb_value_t< P > > > seeds ,
                  const BasicBBOptions< bb_value_t< P > > & o = {} );
```

for a model `P` of `BranchAndBound`) keeps the open nodes in a queue Q, ordered
by the key of the selection ([§13.5](#sec-13-5)), and, with the plunging
selection, a node $d$ of the dive, which is extracted next. Its pseudocode,
which is that of the Doxygen comment of [`BranchAndBound.h`][BranchAndBound.h],
is the following, where $R$ is the set of the nodes it starts from (the root,
unless the caller gives others, [§13.11](#sec-13-11)).

**Algorithm 13.3** (Sequential branch-and-bound).

```text
 1  procedure B&B(R)          ▷ the nodes to start from, {root} by default
 2     z ← the given incumbent, or ∞;  Q ← R;  d ← nil  ▷ d: the dive
 3     while Q ≠ ∅ or d ≠ nil do
 4        βmin ← the least bound of Q and of d
 5        if a limit is reached and not PRUNABLE(βmin) then break
 6        if PRUNABLE(βmin) then the nodes of Q and d are leaves;  break
 7        n ← d if d ≠ nil, else the first node of Q, removed;  d ← nil
 8        K ← PROCESS(n)
 9        if the selection is plunging and K ≠ ∅ then
10           k ← the node of K of least bound
11           βmin ← min(the least bound of Q, β(k))
12           if z = ∞ or β(k) ≤ βmin + γ (z − βmin) then d ← k, from K
13        push the nodes of K in Q, the last given first
14     the nodes left in Q and d are leaves             ▷ open by a limit
15     return z, its node, and the bound min(z, least bound of the leaves)
16  procedure PROCESS(n)
17     if PRUNABLE(β(n)) then n is a leaf (pruned);  return ∅
18     cutoff(z);  (β', infeasible, v) ← evaluate(n)
19     if infeasible then n is a leaf (infeasible);  return ∅
20     β(n) ← max(β(n), β')
21     if v is given and v < z then z ← v;  n is the node of z
22     if PRUNABLE(β(n)) then n is a leaf (pruned or feasible);  return ∅
23     K ← ∅;  cutoff(z)
24     for each child m of n, with its estimate e, given by branch(n) do
25        β(m) ← max(β(n), e)
26        if PRUNABLE(β(m)) then m is a leaf (pruned)
27        else K ← K ∪ {m}
28     if n has no child then n is a leaf
29     return K
30  procedure PRUNABLE(β)
31     if z = ∞ then return β = ∞
32     return β ≥ z − max(τ_a, τ_r |z|)
```

Thus, a node is tested three times ([Figure 13.2](#fig-13-2)): (i) when it is
extracted (line 17), against an incumbent that may have improved since its
generation, (ii) after its evaluation (line 22), against the bound it has just
obtained, and (iii) when it is generated (line 26), against its inherited
bound. A node that survives the second test is branched also when it has a
feasible value, since its subtree may hold better values than the one found.
Line 6 is the termination test: as soon as the least bound of the open nodes
cannot improve $z$, neither can any of the open nodes, and all of them would be
pruned at their extraction. All the searches of the library but the MultiQueue,
which does not know the least bound of its queues ([§13.8](#sec-13-8)), use
this test, and they also end when Q is empty or a limit is reached. As in the
pseudocode, the emptiness of line 3 and the termination test come before the
limits of line 5. Hence, a search whose last evaluation reaches the node limit
with no open node left, or with none that can improve $z$, ends as optimal.
With best-first the test at line 6 often (but not always) ends the search while
Q still holds "many" nodes, i.e., those generated before the incumbent was
found and never extracted since.

![Figure 13.2. The procedure PROCESS of Algorithm 13.3: the three
tests of pruning (i), (ii) and (iii), at lines 17, 22 and 26, and the
leaves that each one makes. With $z = +\infty$ a test prunes only a
bound $+\infty$.](../figures/branch-and-bound-process.svg){#fig-13-2}

The procedure PROCESS is `detail::bb_process()`
([`BranchAndBound.h:1811`][BranchAndBound.h:1811]), which all the searches of
the library share, each with the incumbent it sees (a function `inc()` that
returns $z$ in the minimization) and with the function `improve` by which it
offers a feasible value. The children that survive line 26 go to a function
`push` of the caller, which puts them in its queue or in its messages. The
leaves go to a record of the worker, `detail::BBFrontier`
([`BranchAndBound.h:1395`][BranchAndBound.h:1395]), which keeps the least bound
`low` of the leaves that lower the bound of the search and, only with
`keep_frontier`, the leaves themselves.

**Algorithm 13.4** (The record of the leaves of a worker).

```text
1  procedure LEAF(n, β, kind, lowers)          ▷ a leaf n of bound β
2     if lowers then low ← min(low, β)
3     if keep_frontier then append (n, β, depth(n), kind) to the leaves
4  procedure LEAVES(Q, kind)                   ▷ all the nodes of a queue
5     low ← min(low, the least bound of Q)
6     if keep_frontier then append each node of Q with its bound and depth
7     Q ← ∅
8  procedure MERGE(L')                         ▷ the record of another worker
9     low ← min(low, low of L');  append the leaves of L'
```

In PROCESS, an infeasible leaf (line 19) and a node with no children (line 28)
are recorded with `lowers` false: the former has no element, and the latter is
solved (cf. Assumption (A3) of [§13.4](#sec-13-4)), since its value has been
offered to $z$ at line 21. The leaves of the three tests are of the kind
`pruned` (or `feasible` at line 22, when the node gave a feasible value), and
those left by a limit (line 14) of the kind `open`. A child pruned at line 26
is copied into the record only with `keep_frontier`; otherwise only its bound
enters `low`.

[Figure 13.3](#fig-13-3) traces Algorithm 13.3 on the example, where the greedy
completion of the root gives $z = 12$ at once. Then the search goes down the
right branch, whose nodes inherit the bound $16.29$ (the ties among equal keys
are broken in favor of the last node pushed; cf. [§13.5](#sec-13-5)), and below
it the node 110, whose bound $13.71$ is still above $z = 12$, is branched. The
node 10 gives the optimum 15 and is pruned by its bound, and the node 0 is
pruned after its evaluation. Finally, the open node 1100, whose inherited bound
is $13.71 \le 15$, ends the search at line 6 without being evaluated, after six
evaluations in all.

![Figure 13.3. The steps of Algorithm 13.3 on the example, one row
per evaluation: the node extracted, the outcome of PROCESS, the queue
after the step with the nodes pushed by it in rust (each with its bound;
the first node of the queue is on the left), and the incumbent. In this
maximization, the test of pruning reads
$\beta \le z$.](../figures/branch-and-bound-steps.svg){#fig-13-3}

### The step on the engine

Algorithm 13.3 is not written in `BranchAndBoundSearch` itself: the search is
the `BestFirstEngine` of [`Engine.h`][Engine.h], whose step is the one that
A$^*$ runs ([§2.3](02-best-first.md#sec-2-3)), with the policies of a tree of
[`TreePolicies.h`][TreePolicies.h], built in place in `solve()` from a
`TreeConfig` (the problem, the options, the observer, the worker, the feed,
the clock and the stop flag), so that nothing survives a solve and `solve()`
is reentrant; `TreeTypes` names the types that the policies share (the
evaluator, the cursor of the children, the parent of a lazy node and the
lazy node itself). `TreeOpen` holds Q and the node $d$ of the dive, and
selects by the selection of the options or by locality
([§13.24](#sec-13-24)); with the lazy children of [§13.14](#sec-13-14) it
holds the lazy nodes too, each a parent whose next child is taken when it is
selected. `TreeEval` is PROCESS (it raises the bound of the selected node to
the shared one and calls `detail::bb_process()`, or takes the next child of a
lazy node), and discards the nodes dominated by one already evaluated
([§13.25](#sec-13-25)); `TreeChildren` gives the children that survive to Q,
and the best one to $d$ with plunging (lines 9 to 13); `TreeRule` is PRUNABLE;
`TreeIncumbent` holds $z$, its node and the cut, which the incumbent shared
by other searches may lower; `TreeKeep` is the record of Algorithm 13.4;
`TreeLimits` tests the node limit, the time and the stop flag of `set_stop()`
before the selection (line 5), the last ending the search as `aborted`;
and `TreeFeed`, `TreeShared` and `TreeReport` are the nodes handed over while
the search runs ([§13.24](#sec-13-24)), the values shared with other searches
and the periodic report of `on_bound`. The step calls them in the order of
lines 3 to 13, and `NoClosed` stands for the closed list that a tree does not
need. The search starts from $R$ by the call `run( seeds )` of the engine,
which gives each node to `TreeOpen::seed()`, and the leaves it keeps are
taken by `TreeKeep::take()`; with `TreeIncumbent::reset()` and `revalue()`,
these are the hooks by which an incremental search ([§13.12](#sec-13-12)) may
keep a tree between two solves, and a search that does not call them does
not compile them. The engine evaluates the same nodes in the same order as the
loop it replaces, and every counter is unchanged.

## 13.4 Correctness and the reported bound {#sec-13-4}

We now prove that Algorithm 13.3 returns a value within the tolerance of the
optimum when no limit stops it, and that the bound it reports is a bound on the
optimum whatever the status but `aborted`. We need four assumptions on the
problem, which the
concept cannot check:

* (A1) the children of a node cover its subset:
  $X(n) \subseteq X(n_1) \cup \cdots \cup X(n_k)$;
* (A2) the bound of an evaluation, the estimate of a child and the
  bound given with each node of $R$ are lower bounds:
  $\beta'(n) \le v(x)$ for every $x \in X(n)$, $e(m) \le v(x)$ for
  every $x \in X(m)$, and likewise for the nodes of $R$ (the root starts
  with $-\infty$);
* (A3) a node has no child only if it is solved, i.e., if its subset is
  empty or its evaluation gives a feasible value $v$ with
  $v \le v(x)$ for every $x \in X(n)$;
* (A4) every chain of branchings is finite, e.g., because the subsets
  shrink strictly and $X$ is finite.

As we now show, the knapsack satisfies them; in its case $X(u)$ is the set of
the $x \in \{0, 1\}^n$ that agree with the node $u$ on the items $0, \ldots,
k - 1$ and fit in the capacity.

<a id="lem-13-2"></a>**Lemma 13.2** (The knapsack satisfies the
assumptions). With or without `explicit_children`, and with values of a
floating point or of an integer type, the knapsack of Algorithms 13.1
and 13.2 satisfies (A1) to (A4), the bounds being read in the
minimization of the negated profits.

*Proof.* (A1) Let $x \in X(u)$ with $k < n$. If $x_k = 0$, then $x \in X(c)$,
and if $x_k = 1$, then $W(u) + w_k \le \sum_j w_j x_j \le C$, and hence the
child $t$ is generated at lines 4 to 6 of Algorithm 13.2 and $x \in X(t)$. (A2) If
$W(u) > C$, then $X(u) = \emptyset$ and the node is reported infeasible.
Otherwise, the bound of Algorithm 13.1 is at least the profit of each $x \in
X(u)$ by [Lemma 13.1](#lem-13-1), and so is its floor for an integer type,
since the profits are integer. The estimate $\infty$ of a child is a "trivial"
bound, and with `explicit_children` the estimate is the bound of the child, or
$\infty$ if it does not fit. (A3) BRANCH gives no child only when $k = n$, and
then $X(u)$ holds at most the vector of the node, and if it fits its profit is
$P(u)$, the greedy value of line 7 of Algorithm 13.1, while if it does not fit
the node is infeasible. (A4) Each child fixes one item more than its parent;
therefore, a chain of branchings has at most $n$ steps. $\square$

We also need the threshold to behave well when $z$ improves.

<a id="lem-13-3"></a>**Lemma 13.3** (The threshold is monotone). If
$\tau_r \le 1$, the threshold $\theta(z) = z - \max \{ \tau_a,
\tau_r |z| \}$ is nondecreasing in $z$, and so is its version for an
integer type, $z - \max \{ \tau_a, \lfloor \tau_r |z| \rfloor \}$.

*Proof.* One has $\theta(z) = \min \{ z - \tau_a, \; z - \tau_r |z| \}$, the
minimum of two functions of $z$, of which the first is increasing and the
second has slope $1 - \tau_r \ge 0$ for $z > 0$ and $1 + \tau_r$ for $z < 0$;
hence, both are nondecreasing, and so is their minimum. For the integer
version, a unit increase of $z$ changes $\lfloor \tau_r |z| \rfloor$ by at most
$\lceil \tau_r \rceil \le 1$, and therefore $z - \lfloor \tau_r |z| \rfloor$
does not decrease and the same argument applies. $\square$

The condition $\tau_r \le 1$ is rather natural, since with a "large" relative
tolerance (above 1) the threshold of a positive incumbent falls when the
incumbent rises, which one hardly wants (a relative gap of more than 100%
accepts any value of the same sign); every search checks it when it is built,
and throws `std::invalid_argument` otherwise (since the next release; before,
it was not checked). The same holds for $\tau_a, \tau_r \ge 0$, which the
lemmas of this section assume as well: with a negative tolerance a node whose
bound equals the incumbent is not pruned. We call
*open*, at a given moment of Algorithm 13.3, the nodes of Q and the node $d$ of
the dive.

<a id="lem-13-4"></a>**Lemma 13.4** (The invariant). Under (A1) to
(A3) and with $\tau_r \le 1$, at the start of each iteration of the
loop at line 3 every $x \in X(R)$ with $v(x) < \theta(z)$ belongs to
$X(n)$ for some open node $n$, where $X(R)$ is the union of the subsets
of the nodes of $R$.

*Proof.* We proceed by induction on the iterations. At the start the open nodes
are those of $R$, and the claim holds. Assume it at the start of an iteration,
which either breaks (and then there is no next iteration) or removes a node $n$
from the open ones at line 7 and processes it. First, $z$ can only decrease
(line 21), and then so does $\theta(z)$ by [Lemma 13.3](#lem-13-3); hence, the
set of the $x$ to be covered can only shrink. Second, the elements of $X(n)$
below the threshold are covered again after PROCESS, in each of its four
outcomes. If $n$ is pruned at line 17 or 22, then $\beta(n) \ge \theta(z)$;
since $\beta(n)$ is the maximum of $\beta'(n)$ and of bounds of supersets of
$X(n)$, it is a bound of $X(n)$ by (A2); hence, no element of $X(n)$ is below
the threshold. If $n$ is infeasible (line 19), $X(n)$ is empty. If $n$ has no
child, each $x \in X(n)$ has $v(x) \ge v \ge z \ge \theta(z)$ by (A3), where
$v$ is its feasible value, offered at line 21. Otherwise, by (A1), each $x \in
X(n)$ is in the subset of a child $m$, which is either pruned at line 26 (and
then $v(x) \ge \beta(m) \ge \theta(z)$ by (A2)) or put in Q or in $d$ at lines
12 and 13. $\square$

<a id="thm-13-5"></a>**Theorem 13.5** (Correctness and finiteness).
Under (A1) to (A4) and with $\tau_r \le 1$, Algorithm 13.3 performs a
finite number of iterations. If no limit stops it, then either
$z < +\infty$ and

$$
z - z^*_R \le \max \{ \tau_a, \; \tau_r |z| \} ,
$$

where $z^*_R = \min \{ v(x) : x \in X(R) \}$, or $z = +\infty$ and
$X(R)$ is empty (when no initial incumbent is given).

*Proof.* We note that each iteration that does not break removes one node from
the open ones and adds only children of it; hence, each node of the trees below
the nodes of $R$ is processed at most once for each node of $R$ above it. The
set $R$ is finite, and by (A4) and by König's lemma so are these trees, since
each node has finitely many children (`branch()` returns); hence, so is the
number of iterations. If no limit stops the search, it ends at line 3 with no
open node, or at line 6 with each open node of bound at least $\theta(z)$. In
both cases [Lemma 13.4](#lem-13-4) shows that no $x \in X(R)$ has $v(x) <
\theta(z)$, i.e., $z^*_R \ge \theta(z)$, which is the claim. If $z = +\infty$,
then $\theta(z) = +\infty$ in the sense of the test at line 31, and no $x$
exists. $\square$

Note that with an initial incumbent value below the optimum the search ends
with that value and no node (the test `bb` checks this case). In any case, the
value $z$ of [Theorem 13.5](#thm-13-5) is a value found or given, and the
inequality bounds it from above. When a limit stops the search, or when the
tolerances are positive, the leaves give a bound on the optimum, which is the
bound of `BBSolution`. The *leaves* of a search are the nodes it does not
branch, i.e., those pruned at the three tests, the infeasible ones, those with
no child, and those left open by a limit (lines 6 and 14). Algorithm 13.4
records the least bound `low` of those that lower the bound (all but the
infeasible ones and those with no child), but it keeps the leaves themselves
only with `keep_frontier`.

<a id="thm-13-6"></a>**Theorem 13.6** (The reported bound). Under (A1)
to (A3), whatever the status of the search but `aborted`,

$$
z^*_R \ge L = \min \{ \, z, \; \min \{ \beta(l) : l
\text{ a leaf that lowers the bound} \} \, \} ,
$$

and therefore the gap $z - L$ reported by `BBSolution` bounds
$z - z^*_R$.

*Proof.* If $X(R)$ is empty there is nothing to prove. Otherwise, we let $x^*$
be optimal over $X(R)$. By (A1), the subsets of the leaves cover $X(R)$ (a
search that is `aborted` reports only the nodes it still held when it
stopped, without the node whose evaluation failed, so that its leaves need not
cover $X(R)$); the
argument is that of [Lemma 13.4](#lem-13-4) with no threshold, since each node
of the tree is either branched (and then covered by its children) or a leaf,
the nodes still open when the search ends being leaves of kind `open`. Let $l$
be a leaf with $x^* \in X(l)$; it is not infeasible, since $X(l) \ne
\emptyset$. If it has no child, then $z^*_R = v(x^*) \ge v \ge z \ge L$ by
(A3), where $v$ is its feasible value, offered to the incumbent; otherwise it
lowers the bound, and $\beta(l) \le v(x^*)$ by (A2), so that again $z^*_R \ge
L$. $\square$

The leaf that has no child is excluded from $L$ because its subtree is the
node, whose value is offered to $z$, and the infeasible leaf because its bound
is $+\infty$. It is worth noting that the bound $\beta(l)$ of a leaf pruned at
its generation or at its extraction is an inherited one, which is usually (and
possibly quite) weaker than the bound its evaluation would give. Therefore, the
reported bound is valid but not necessarily the best one available, although it
is exact (equal to $z$) when the search ends with zero tolerances and no limit,
since then each leaf has $\beta(l) \ge z$. We remark that the theorem is stated
for Algorithm 13.3, which prunes by its incumbent $z$, whereas with
`shared_incumbent` the search prunes by the least $c$ of $z$ and of the values
read (which are not offered to $z$). In this case the same proof gives only
$z^*_R \ge \min \{ L, c \}$: a leaf with no child whose value is not better
than $c$ is in neither $z$ nor $L$ (this is why the bound of Exercise 13.2 is
at most the optimum). On the example the bound is $\max \{ 15, 14.14, 13.71, 15
\} = 15$ in the maximization, and the gap is 0.

## 13.5 The selection rules {#sec-13-5}

Since [Lemma 13.4](#lem-13-4) holds whatever the order in which the open
nodes are extracted, the order is a policy, the `Selection` of the
options ([`BranchAndBound.h:160`][BranchAndBound.h:160]): it decides how many
nodes are evaluated and how much memory the queue takes, while the value
returned is within the tolerance anyway. In the queue we order the nodes by a
key, i.e., the bound with best-first and plunging, minus the depth with
depth-first, the depth with breadth-first, and the estimate of the problem
with best-estimate (the bound, if the problem gives no estimate). Among
equal keys the deeper node comes first and then the last pushed, except with
breadth-first, where the first pushed does ([§13.24](#sec-13-24)); since the
children of a node are pushed in the reverse of the order of the problem, among
siblings of equal key the first given comes first (the last given with
breadth-first). [Figure 13.4](#fig-13-4) shows the five rules on
the example.

![Figure 13.4. The five selections on the example: in each tree
the number is the order of evaluation, the node 10 of the first tree is the
node of the optimum, a rust node is pruned without evaluation and a node
without a number is not generated. In the plunging tree the thick violet
edges are the
dive
from the root to 110; its child 1100 is not dived into, since its bound
13.71 is farther than $\gamma = 0.5$ of the gap from the least open
bound.](../figures/branch-and-bound-selection.svg){#fig-13-4}

### Best-first

With best-first the node of least bound is extracted first; when the
bound of a node does not depend on the order of the search, best-first
evaluates the fewest nodes, in the following sense.

<a id="prop-13-7"></a>**Proposition 13.7** (Best-first evaluates the
necessary nodes, and "few" others). Assume (A1) to (A4), zero tolerances,
no limit, no initial incumbent below $z^*$, and that the evaluation of
a node depends only on the node (no `cutoff`). We call a node *critical*
if its inherited bound and the evaluated bounds of all its ancestors
(taken as $+\infty$ for an infeasible one) are less than $z^*$. Then (i)
each selection evaluates each critical node, and (ii) best-first
evaluates only nodes whose inherited bound is at most $z^*$.

*Proof.* (i) We argue by induction along the path from the root, which is
open at the start. A critical node $m$ that is open is never pruned
at line 6, 17 or 26, since its bound is less than $z^* \le z$. Since the
search ends with no open node of bound below $z$ ([Theorem
13.5](#thm-13-5)), $m$ is extracted and evaluated. If $m$ has a critical
child, its evaluated bound is less than $z^*$ by the definition, and it
is not pruned at line 22. It is therefore branched, and its critical
children, whose inherited bounds are less than $z^* \le z$, survive line
26 and are open. (ii) While $z > z^*$, some open node $m$ holds an
optimal $x^*$ ([Lemma 13.4](#lem-13-4), since $v(x^*) = z^* < z$ and the
tolerance is 0), and $\beta(m) \le z^*$ by (A2); best-first extracts a
node of least bound, which is therefore at most $z^*$. Once $z = z^*$, a
node extracted with $\beta \ge z^*$ is pruned at line 17 before its
evaluation. $\square$

Hence, the nodes evaluated by best-first are the critical ones plus some
of those whose bound equals $z^*$, and how many of the latter there are
depends on the ties (the test `bb` checks the optimum of each selection,
not the number of the evaluations). This result is the counterpart of the
optimality of A$^*$ among the algorithms that use the same heuristic
([Chapter 2](02-best-first.md#ch-2)). It fails in two ways that are common
in practice: with `cutoff` the evaluation of a node depends on the
incumbent, and with a relaxation solved by a warm start from the previous
node it depends on the order. Its price is the memory, since each open node
whose bound is below the incumbent of the moment stays in the queue until it
is extracted; hence, the queue may grow to a "large" part of the tree before
an incumbent is found.

### Depth-first branch-and-bound

With depth-first the deepest node is extracted first, which typically
finds feasible values early and keeps the queue "small". This is the
depth-first B&B (DFBnB) of the literature of heuristic search, i.e., a
depth-first search that prunes each node whose bound is not less than
the best value found so far. It is an *anytime* algorithm, since an
incumbent is available (through `on_incumbent`) long before the search
ends. Since the children of a node have the same depth, and PROCESS
pushes them in the reverse of the order in which the problem gives them
(line 13 of Algorithm 13.3), the child that a problem gives first to the
sink is the first one extracted, as in the skeletons and the intervals,
which take the children one at a time ([§13.15](#sec-13-15)
and [§13.19](#sec-13-19)), and as in the DFBnB of the literature. Thus, a
problem that wants its children tried by increasing bound, as DFBnB with
sorted successors does, gives them by increasing bound (the knapsack gives
first the child that takes the item, which is the child of the greedy
order, and the lazy children of the maximum clique come by nonincreasing
estimate). The version
of DFBnB on the graph of a `Domain`, without a queue, is given in [Chapter
4](04-memory-bounded.md#ch-4). Here, instead, the search works
on any `BranchAndBound` problem, e.g., on the tree of the partial tours
of the traveling salesperson problem that the benchmark uses
([§13.21](#sec-13-21)). There the first complete tour is reached after
one evaluation per level of the tree, and from then on the search prunes the
partial tours whose bound is not less than its cost.

<a id="prop-13-8"></a>**Proposition 13.8** (The memory of depth-first).
With the depth-first selection, started from the root only, Q never
holds more than $(b - 1) D + 1$ nodes, where $b$ is the largest number
of children of a node and $D$ the depth of the tree.

*Proof.* We show that, at the start of each iteration, the nodes of Q
at each depth $\delta \ge 1$ are children of one node, and that Q holds
at most $b - 1$ of them at each depth but its deepest one, where it
holds at most $b$. This holds at the start, when only the root is in Q, and
an iteration extracts a node $n$ of the deepest level $\delta$ of Q, which
leaves at most $b - 1$ nodes at depth $\delta$, all siblings of $n$.
It pushes at most $b$ children of $n$ at depth $\delta + 1$, where Q
had no node. The levels above $\delta$ are unchanged, and each of them
lost one node (the ancestor of $n$ at that depth) when it was the
deepest; hence, each holds at most $b - 1$ nodes. Summing over the
depths $1, \ldots, D$, one has $(b - 1)(D - 1) + b = (b - 1) D + 1$.
$\square$

Depth-first pays in the evaluations: it may evaluate "many" nodes that
best-first would prune, i.e., those whose bound lies between $z^*$ and
the incumbent of the moment (the depth-first tree of [Figure
13.4](#fig-13-4) evaluates 1100, which best-first prunes unevaluated).

### Breadth-first, best-estimate and plunging

*Breadth-first* extracts the shallowest node (the oldest among those
of the same depth), which is rarely the right choice for a B&B whose
feasible values come only from the leaves (on the example it is the
worst of the five, with eight evaluations), but it gives the nodes of a
level together, which one may want in some applications. *Best-estimate*
extracts the node of least estimate of the best feasible value in its
subtree, which the problem gives by `estimate( n )` (for the knapsack, its
greedy value). It aims at finding a "good" incumbent early, while the bound
still drives the pruning and the termination test.

*Plunging* is the usual compromise: the best child of the node just
branched is extracted next (a *dive*) as long as its bound is within
the fraction $\gamma$ (`plunge_gap`) of the gap from the least open
bound $\underline{\beta}$, i.e., while

$$
\beta(k) \le \underline{\beta} + \gamma \, (z - \underline{\beta}) ,
$$

and always while there is no incumbent; when the dive stops, the search
goes back to best-first (lines 9 to 12 of Algorithm 13.3). With $\gamma
= 0$ a dive continues only into a child whose bound equals the least
open bound. With $\gamma = 1$ it continues into each child that is not
pruned; the search is then depth-first in the order of the bound of the
children and best-first among the nodes left behind (the test `bb` runs
both extremes). One can expect a dive to be "cheap" when the evaluator
keeps the state of the last node, e.g., when a relaxation is solved again
from the basis of its parent. In the code
([`TreePolicies.h:457`][TreePolicies.h:457]) the child $k$ of line 10 is
the first given by the problem among the children of least bound. The test
of line 12 is
`BBValueTraits::within()`, which computes the right-hand side in the type of
the values for a floating point type and in `long double` (which cannot
overflow) for an integer one. The test is false when $\underline{\beta}$ is
not finite (e.g., $-\infty$ for a node given back with an unknown bound,
cf. [§13.11](#sec-13-11)), and then no dive is taken while an incumbent
exists.

### The queue

The open nodes are kept in a `BBQueue`
([`BranchAndBound.h:857`][BranchAndBound.h:857]), whose nodes are in an array
of slots (each holding a node with its bound and its depth) with a free list.
We use a free list since a node is destroyed when it is branched: in A$^*$ a
node stays in CLOSED, while here no structure refers to a node after its
processing. The order is a pair of indexed 4-ary heaps on the indices of the
slots, taken from the default data structures of the library ([Chapter
3](03-data-structures.md#ch-3)), one by the key of the selection (with the
number of the push to break the ties) and one by the bound. With the second
heap one can read the least open bound in $O(1)$, which the termination test at
line 6 and the reported bound need when the key is not the bound. Each change,
the pop included, is made on both heaps at the places of the index, and the
heaps grow by doubling with the slots. [Figure 13.5](#fig-13-5) shows a pop
with the depth-first selection.

![Figure 13.5. The queue of the open nodes before and after a pop
with the depth-first selection (the key is minus the depth, the ties
broken by the last push). Here the pop returns the node d of the slot 4, the
top of the heap by key, removes the index 4 from both heaps at its
places, and puts the slot on the free list, where the next push will
take it; the least bound, at the top of the other heap, is still 4.
The 4-ary heaps hold here at most four indices, i.e., a root and its
children.](../figures/branch-and-bound-queue.svg){#fig-13-5}

A push takes a free slot (or a new one), stores the node and pushes its
index in both heaps, with the key paired with the number of the push
(complemented unless the order is first in, first out); a pop takes the
index of least key out of both heaps and frees its slot. In pseudocode,
with $H_K$ the heap of the keys and $H_B$ that of the bounds, both on the
indices of the slots, and $s$ the number of the pushes so far, one has the
following.

**Algorithm 13.5** (The queue of the open nodes).

```text
 1  procedure PUSH(n, β, δ, key)          ▷ a node, its bound, depth, key
 2     i ← a slot of the free list, removed, or a new slot
 3     if i is beyond the capacity c of the heaps then
 4        rebuild both heaps with capacity 2i + 16, inserting their indices
 5     s ← s + 1;  slot[i] ← (n, β, δ)
 6     insert i in H_K with the key (key, s) if breadth-first, else (key, −s)
 7     insert i in H_B with the key β
 8  function POP()
 9     i ← the top of H_K;  remove i from H_K and from H_B
10     put i on the free list;  return the content of slot[i], emptied
11  function BESTBOUND()
12     return the key of the top of H_B, or ∞ if the queue is empty
```

Here we write $-s$ for the complement of $s$ in 64 bits, which orders the
pushes in the opposite way, and we have the following costs.

<a id="prop-13-9"></a>**Proposition 13.9** (The queue). Let $N$ be the
number of the open nodes and $M$ the largest number of open nodes at
any time. Then (i) the pairs (key, $\pm s$) are distinct, and therefore
POP returns a well-defined node, the least key first and, among equal keys,
the last pushed (the first pushed with breadth-first). Also, (ii) BESTBOUND
and the first node take $O(1)$ time, POP takes $O(\log N)$ time, and
PUSH takes $O(\log N)$ time but for the rebuilding of line 4, whose
total cost over a sequence of pushes is $O(M \log M)$, i.e., $O(\log M)$
amortized per push when at least $M$ pushes are made. Finally, (iii) the
queue uses $O(M)$ memory, besides the nodes themselves.

*Proof.* (i) Each push takes a new value of $s$, and the order on the
pairs is lexicographic. (ii) In a 4-ary heap of $N$ elements, an
insertion moves an element up at most $\lceil \log_4 N \rceil$ levels
with one comparison per level. The removal of an element whose
position is known (the heaps are indexed by the slots) moves the last
element up or down along one path of at most $\lceil \log_4 N \rceil$
levels with at most 4 comparisons per level. A push makes one insertion
in each heap and a pop one removal in each, and the free list is a
stack, and the top of a heap is its first element. The rebuilding of line 4
happens when the index $i$ reaches the capacity $c$, and sets it to
$2i + 16 > 2c$; hence, the capacities are at least doubled. Since
$i < M + 1$ (a slot is new only when all the slots hold nodes), the
rebuildings insert at most $M$ indices each, with capacities
$c_1 < c_2 < \cdots$ at least doubling up to $O(M)$, i.e.,
$O(\sum_t c_t \log M) = O(M \log M)$ in all. (iii) The slots are at most
$M + 1$, and the heaps have capacity $O(M)$. $\square$

The move of one node per push and per pop is not counted, and neither is
the destruction of the node of a slot. These costs are usually negligible
when the evaluation solves a relaxation, which is the case the layer is meant
for; they matter only for problems whose bound costs about as much as a "few"
comparisons. The knapsack of the tests is one of these, and it is therefore
a test of the overheads of the schemes rather than of their intended use.
Also, one could keep the bounds in a heap with lazy deletion, in which the
indices popped by key stay until they reach its top. This saves the second
walk of a pop; however, the least bound must then skip the stale entries,
while the indexed pair keeps the bound of each index exact.

We can now bound the cost of a complete sequential search in terms of the
work of the problem. In the following, we assume that an *evaluation* costs at
most $T_e$ time and a branching, i.e., a call of `branch()`, at most $T_b$
time besides the calls of `sink`.

<a id="prop-13-10"></a>**Proposition 13.10** (The cost of the sequential
search). Let Algorithm 13.3 process $E$ nodes (line 8), generate $G$
children, and let $M$ be the largest number of its open nodes. Then it
makes at most $E$ evaluations and $E$ branchings, and takes
$O(E (T_e + T_b + \log M) + G \log M)$ time besides the leaves
recorded at its end (lines 6 and 14, $O(M)$ time) and the calls of
`shared_incumbent` and of the clock (one per iteration). It uses $O(M)$
memory for the open nodes, plus the leaves kept with `keep_frontier`.

*Proof.* We note that each iteration of the loop at line 3 that does not
break extracts one node (line 7), by POP in $O(\log M)$ time
(Proposition 13.9) or from the dive, and processes it. PROCESS makes at
most one evaluation (line 18) and one branching (line 24), and for each
child it makes $O(1)$ work and either a record in $O(1)$ (Algorithm
13.4, amortized for the append) or a push, in $O(\log M)$ amortized
time; with plunging, lines 9 to 12 scan the children once, and the least
bound of line 5 is BESTBOUND, in $O(1)$. The memory holds the queue
(Proposition 13.9), the node of the dive, the children of one node and
the record of the leaves. $\square$

Note that $E \le |R| + G$, since each node processed was pushed once,
and that $G \le b E$ when no node has more than $b$ children; hence, the
overhead of the search is $O(b \log M)$ per evaluation, which is
negligible when $T_e$ is the time of a relaxation.

## 13.6 A$^*$ as a special case {#sec-13-6}

Nau, Kumar and Kanal [[17]](Z-bibliography.md#ref-17) formulated a
general B&B of which A$^*$ (and AO$^*$) are special cases. In our terms,
A$^*$ on a tree is the B&B in which a node is a path from $s_0$ to a
state $u$, and its subset is the set of the paths to a goal that extend
it. Its bound is $f(u) = g(u) + h(u)$, which is a lower bound on the
cost of these paths when $h$ is admissible, and a goal gives the
feasible value $g(u)$. In the benchmark of the chapter we use this
construction (`TourTree` in the file
[`tools/BranchAndBoundBench.cpp`][BranchAndBoundBench.cpp]) on the traveling
salesperson problem of [Chapter 14](14-domains.md#ch-14), whose search space
is a tree: `evaluate()` returns $g + h$ as the bound and $g$ as the feasible
value of a goal, and `branch()` gives each successor with its $g + h$ as
estimate.

<a id="prop-13-11"></a>**Proposition 13.11** (A$^*$ as best-first B&B).
On the tree of the paths from $s_0$, with an admissible heuristic,
$h = 0$ on the goals, nonnegative edge costs, zero tolerances and the
best-first selection, the first goal that Algorithm 13.3 evaluates has
the optimal cost $C^*$, and the search ends at the next test of line 6
with no further evaluation.

*Proof.* We first observe that, while no goal of cost $C^*$ has been
evaluated, $z > C^*$ and some open node $m$ lies on an optimal path
([Lemma 13.4](#lem-13-4)). Its bound is the largest $f$ along that path
up to $m$ (by the pathmax of [§13.2](#sec-13-2)), which is at most $C^*$
by admissibility. Let $u$ be the first goal evaluated; when it was
extracted it had the least bound among the open nodes, and therefore
$\beta(u) \le \beta(m) \le C^*$, while $\beta(u) \ge f(u) = g(u) \ge C^*$
since $h(u) = 0$. Hence $g(u) = C^*$, the evaluation sets $z = C^*$, and the
least bound of the open nodes is at least $\beta(u) = C^*$ (best-first
extracted $u$ as a node of least bound, and the children pushed since
then have bounds of at least that of their parent); the test at line 6
then prunes all of them. $\square$

We remark that the proof shows the role of pathmax: with an inconsistent
heuristic $f$ may decrease along a path, but the inherited bound does
not, and best-first on the inherited bound extracts the nodes in
nondecreasing order of their key. Still, the two searches differ in two
respects. First, a graph has *duplicates*, i.e., several paths to the
same state, of which only the cheapest matters. A$^*$ detects them with
CLOSED and keeps one node per state, while a B&B tree has none and needs
no closed list; on a graph with many duplicates the B&B view enumerates
the paths, and A$^*$ is the right tool. Second, A$^*$ stops at the first
goal extracted, while a B&B goes on until no open node can improve the
incumbent. In a general B&B the first feasible value is often not
optimal, and a node with a feasible value may hold better values below
it, as the root and the node 1 of [Figure 13.1](#fig-13-1) do (value 12,
and the optimum 15 below). This is why the two layers of the library share
the parallel schemes and the executors, but not the node table and the
OPEN lists of A$^*$. For the same reason SafePBNF and PA$^*$SE ([Chapter
11](11-safepbnf.md#ch-11) and [Chapter 8](08-shared-memory.md#ch-8))
have no counterpart here, since they exist to handle the duplicates and
the re-expansions, which a tree does not have.

## 13.7 What a parallel search has to guarantee {#sec-13-7}

We now turn to the parallel B&B searches of the library, all of which
build one tree with $p$ workers and differ in how they share the open
nodes and the incumbent. In the classification of Gendron and Crainic
[[16]](Z-bibliography.md#ref-16) they are of the second type, i.e., the
parallelism is in the exploration of the tree. Any parallelism inside
the evaluation of a node (their first type) is left to the problem, and
the search of several trees at once (their third type) is provided only
at the start, by the racing ramp-up of [§13.16](#sec-13-16). Within the
second type the searches are asynchronous (with the exception of the
deterministic rounds), and they keep either one pool of open nodes (the shared
queue, the MultiQueue, the farm and the rounds, [§13.8](#sec-13-8)) or one
pool per worker. The latter are the distributed queues, the processes of
MPI, the work stealing and the SelfSplit of [§13.9](#sec-13-9); the
skeletons, the hubs and the intervals of leaves of [§13.15](#sec-13-15),
[§13.18](#sec-13-18) and [§13.19](#sec-13-19) also keep one pool per
worker.

Note that the invariant of the sequential search holds for a parallel
one if the open nodes are taken in a wider sense. This *wider open set*
holds the nodes in any queue, those held by a worker (being processed, or
the next node of a dive), and those traveling in a message, a task, an offer
of a steal or a slot of a round. Since the incumbent is shared, each worker
prunes by the value it sees, which may be older than the current one; we show
in the following lemma that this is safe. The incumbent is an object of
the class `BBIncumbent`
([`ParallelBranchAndBound.h:412`][ParallelBranchAndBound.h:412]), i.e., the
`SharedIncumbent` of [§1.6](01-introduction.md#sec-1-6) whose payload is the
node of the incumbent, and its two
operations are lines 1 to 8 of the following algorithm. Lines 9 to 17 give
the dive and the test of the limits, which all the parallel searches share
and which we describe at the end of this section.

**Algorithm 13.6** (The shared incumbent, the dive and the limits of the
parallel searches).

```text
 1  function VALUE()                       ▷ read by the workers to prune
 2     return z, an atomic read with relaxed order if the values have a
          lock-free atomic type, else a read under the lock M
 3  function IMPROVE(v, n)                 ▷ the feasible value v of n
 4     if the values are atomic and v ≥ VALUE() then return false
 5     lock M
 6     if v ≥ z then unlock M;  return false
 7     z ← v;  the node of z ← n;  call on_incumbent(v);  unlock M
 8     return true
 9  function DIVE(K, bl, z)                ▷ bl: the least open bound known
10     if K = ∅ then return nil
11     if depth-first then return the last node of K
12     if not plunging then return nil
13     k ← the last node of K of least bound;  bl ← min(bl, β(k))
14     if z = ∞ or (bl is finite and β(k) ≤ bl + γ (z − bl)) then return k
15     return nil
16  function LIMIT(c)                      ▷ c: the nodes counted so far
17     return (node_limit > 0 and c ≥ node_limit) or the time limit has
          passed, setting the flags of the limit (and of the time) if so
```

<a id="lem-13-12"></a>**Lemma 13.12** (The shared incumbent). In
`BBIncumbent` ([`ParallelBranchAndBound.h:412`][ParallelBranchAndBound.h:412]),
and in every `SharedIncumbent` ([`Incumbent.h:109`][Incumbent.h:109])
between two calls of `reset()`, which are made while no worker runs, (i) the value never increases, (ii) each value it takes is the initial one or a
feasible value offered by a worker, and (iii) the stored node is a node of the
stored value whenever the lock is free, and the callback `on_incumbent`
is called with strictly decreasing values. Hence, a worker that prunes
by a value it read earlier prunes a subset of what it would prune by
the current one.

*Proof.* We note that the value changes only at line 7 of Algorithm
13.6, under the lock $M$, after the test of line 6, which reads the
value under the same lock. That value is the last one stored, since all
the stores are made under $M$, which orders them; the store of the node
and the call of the callback follow under $M$. The test of line 4 only
returns early, when $v$ is not below a value that $z$ had at some
moment, which is not below the current one, since each store of line 7
lowers $z$ (line 6), and this gives (i), (ii) and (iii). Now consider a worker
that read the value $z' \ge z$ earlier (the read without the lock may
return an older value): it prunes $\beta \ge \theta(z')$, which implies
$\beta \ge \theta(z)$ by [Lemma 13.3](#lem-13-3). $\square$

In the library the value is, when its type has a lock-free
`std::atomic`, an atomic variable on a separate line of cache; the workers
read it without a lock and with relaxed order when they prune. The first
test of `improve()` discards without the lock the values that are not better
than the one seen, and only an improvement
(which is usually "rare") takes the lock. For another type (e.g., the
rationals of an exact arithmetic) the value is read under the lock too.

<a id="thm-13-13"></a>**Theorem 13.13** (Correctness of a parallel
search). Under (A1) to (A4) and with $\tau_r \le 1$, let a parallel
search process each node by PROCESS with an incumbent value read from
`BBIncumbent` (or, over MPI, received from it,
[§13.9](#sec-13-9)), and let it move nodes only between the places of
the wider open set. Then at any moment every $x \in X(R)$ with
$v(x) < \theta(z)$, $z$ the current incumbent, belongs to $X(n)$ for a
node $n$ of the wider open set. Hence, if the search ends only when the
wider open set is empty, or when each node in it has a bound of at
least $\theta(z)$, its value satisfies
[Theorem 13.5](#thm-13-5), and the bound computed from the leaves of
all the workers satisfies [Theorem 13.6](#thm-13-6).

*Proof.* We note that the proof of [Lemma 13.4](#lem-13-4) applies to
each step of each worker, with the steps of different workers
interleaved. A step that moves a node keeps it in the wider open set, while
a step of PROCESS replaces the node by its children or makes it a leaf,
and a leaf pruned by a value $z'$ read earlier has no element below
$\theta(z') \ge \theta(z)$ ([Lemma 13.12](#lem-13-12)). An improvement of
$z$ shrinks the set to be covered. Finally, the leaves collected by the
workers cover $X(R)$ together with the wider open set, and once the nodes
left open are added as leaves (each search does so at its end) this gives
the bound as in [Theorem 13.6](#thm-13-6). $\square$

All the schemes below satisfy the hypotheses, except the SelfSplit, whose
workers prune by separate incumbents and which [Theorem 13.23](#thm-13-23)
treats apart. It remains to prove, for each scheme, that it ends only in
one of the two situations of [Theorem 13.13](#thm-13-13), and that it does
end. Of the two, the end is the delicate part: a worker that finds no node
cannot conclude that none exists, since another worker may be about to
generate some (cf. the general discussion of the termination of parallel
searches in [Chapter 8](08-shared-memory.md#ch-8) and [Chapter
9](09-hash-distributed.md#ch-9)). Also, one can stop each scheme at a node
or time limit (LIMIT, lines 16 and 17 of Algorithm 13.6, i.e.,
`detail::bb_limit()`,
[`ParallelBranchAndBound.h:518`][ParallelBranchAndBound.h:518]), and the node
that a worker holds when it sees the limit becomes an open leaf. In all the
searches the count $c$ is that of the evaluations, i.e., of the calls of
PROCESS that reach line 18 (a node pruned at line 17 is not counted). In the
shared queue, the MultiQueue, the farm, the distributed queues and the work
stealing it is a counter shared by the workers and raised after each such
call, and the limit is then exceeded only by a bounded amount, as follows.

<a id="prop-13-14"></a>**Proposition 13.14** (The node limit of the
asynchronous schemes). Let a node limit $L > 0$ be given, and no time
limit. In the shared queue, the MultiQueue, the distributed queues and
the work stealing, the evaluations are at most $L + p - 1$; in the
farm, with batches of $k$ nodes, at most $L + p k$.

*Proof.* In the first four schemes a worker calls LIMIT on the counter
$c$ before it processes each node, the node of a dive included, and
raises $c$ after an evaluation. Consider the last evaluation that
starts: at its test $c \le L - 1$, i.e., at most $L - 1$ evaluations
had ended, and at most $p - 1$ others were under way, one per other
worker; hence, the evaluations are at most $(L - 1) + (p - 1) + 1$. In
the farm the master tests the limit when a task comes back and
dispatches no task after the test has succeeded. A worker, instead, tests
it only after each evaluation, to stop the dive of the node, and
completes the at most $k$ nodes of its task. The evaluations that end
after $c$ has reached $L$ belong to the tasks out at that moment or sent
by the dispatch under way. These are at most $p$ together, since the
master never has more than $p$ tasks out, and each of them evaluates at most
its $k$ nodes, since no dive goes on once $c \ge L$. $\square$

We remark that the bound counts the evaluations, and therefore not the
nodes pruned when extracted, which cost no evaluation. The rounds, instead,
never exceed the limit (Theorem 13.18), and over MPI each process stops at
its share ([§13.9](#sec-13-9)).

An exception thrown by PROCESS (i.e., by `evaluate()`, `branch()` or
`child()` of the problem) stops a search as a limit does, and by the same
means. In the shared queue and in the MultiQueue these are the flag `done`, in
the other asynchronous schemes the stop of the mailbox or of the queues of the
work stealing or of the farm, and in the SelfSplit and in the race the next
read of the shared incumbent by the other workers; hence, the proofs of the
end below hold unchanged. The first exception is kept under a lock and thrown
again by the search once all the workers have returned, by the
`run_workers( ex , p , f , stop )` of [§1.6](01-introduction.md#sec-1-6). Over MPI, the process
that caught it first takes part in the detection of the end and in the gather
of the Solution, while the other processes throw `std::runtime_error`.

Since the next release, an evaluation may also fail without an exception, by
the flag `error` of its `BasicEvaluation< V >`
([`BranchAndBound.h:178`][BranchAndBound.h:178]) and the code `error_code`,
whose meaning is the business of the evaluator (e.g., the status of a solver of
the relaxation that broke down, which an evaluator behind an interface that
cannot throw has no other means to report); the rest of the outcome is then not
read. The search stops by the same means as for an exception: every worker
reads the stop before its next node, so that the evaluations running on the
other workers end and none starts after them (at most $p - 1$ evaluations
after the failure, or the rest of the round in the deterministic search), and
the node that failed is a leaf left open. The search then returns, rather than
throws, the incumbent found so far with the status `aborted` of `BBStatus`,
and `BBSolution::error` holds the first failure as a `BBError`
([`BranchAndBound.h:242`][BranchAndBound.h:242]), i.e., the node, its depth,
the code and the worker (the rank of the process over MPI). The first failure
is the first one kept in the asynchronous searches, the first in the order of
the nodes of the round in the deterministic search, which therefore does not
depend on the timing, the first in the order of the workers in the SelfSplit
and in the order of the settings in the race, and over MPI that of the least
rank, whose node is sent to every process, all of which return the same
status. In the code the failure unwinds the worker by an exception internal to
the library (`detail::BBAbortSignal`), which never leaves a search: the
sequential search catches it, the parallel ones keep it as the first exception
of their workers and then go on to the Solution instead of throwing, and the
SelfSplit and the race stop the sequential searches of their workers by
`set_stop()` of `BranchAndBoundSearch`, a flag read at each extraction. We
remark that the bound of [Theorem 13.6](#thm-13-6) needs every node of $R$ to
be covered by a leaf, while a worker unwound by a failure, or a scheme that
stops its queues, may leave nodes that no leaf of the Solution covers; hence,
with the status `aborted` the bound and the gap describe only the nodes that
the search still held, `bound_proven()` of the Solution is false, and
`on_bound` is not called at the end. A search in segments keeps in its file
the checkpoint of the last segment that ended ([§13.17](#sec-13-17)), from
which a later run starts again, and the incremental search drops its kept tree
as after an exception ([§13.12](#sec-13-12)). The test `bb-abort` makes the
evaluation fail at a chosen call, once or at each later call, in every scheme,
the farm, the race, the checkpoints and the incremental search with 1 and 4
workers, and checks the status, the first failure, that the search ends within
a watchdog, and that no evaluation follows the failure with one worker; with
more workers it checks no count, since the others go on until the failing one
has returned from `evaluate( n )` and set the stop, and a stall of that worker
(e.g., preempted by the system) lets them evaluate the rest of the tree;
`bb-abort-mpi` makes a rank fail (the last one, or the rank 0 with the hubs,
the only one sure to evaluate a node) and checks that every process returns
its failure.

### Anomalies

Of course, the evaluations of a parallel search are not those of the
sequential one, and they may be more or fewer (often, but not always,
more). On the one hand, a worker may evaluate a node that the
sequential search prunes by an incumbent which, in the parallel search,
another worker finds only later (a *detrimental* anomaly, which is the
search overhead of a B&B). On the other hand, a worker may find an
incumbent earlier than the sequential search does and prune nodes that
the latter evaluates (an *acceleration* anomaly, which gives a speedup
larger than $p$). Lai and Sahni [[149]](Z-bibliography.md#ref-149) showed
that both occur in parallel best-first B&B, and that adding workers may
even "slow" a search down; Gendron and Crainic
[[16]](Z-bibliography.md#ref-16) discuss them with the literature that
followed. With the best-first selection the detrimental part is
somewhat limited, since the nodes extracted by the workers are among
the best open ones. It grows with the distance between the order of
extraction and the sequential one, and the schemes below differ (arguably)
mostly in this distance.

### The dive in a parallel search

With depth-first and plunging, a worker of a parallel search goes on
with one child of the node it processed without putting it in a queue
(DIVE, lines 9 to 15 of Algorithm 13.6, i.e., `detail::bb_dive()`,
[`ParallelBranchAndBound.h:493`][ParallelBranchAndBound.h:493]). With
depth-first it is the last child, which the queue would extract next anyway.
With plunging it is the last child of least bound, if that bound is "close
enough" to the least open bound bl that the worker knows. This is the least
bound of the shared queue (read under its lock), and that of the queue of
the worker in the distributed queues, over MPI and in the work stealing. In
the farm it is the least open bound of the moment at which the task was
dispatched, and in the MultiQueue the bound of the node processed. We write
DIVE($K$) for that child, nil if there is none; it stays in the wider open
set as a node held by the worker.

## 13.8 One pool of open nodes {#sec-13-8}

### The shared queue

In the shared queue (`SharedBranchAndBound`,
[`ParallelBranchAndBound.h:670`][ParallelBranchAndBound.h:670]) the workers
extract the nodes from one queue under a lock $L$, evaluate and branch them
outside of it, and push the children back under it, as the workers of SPA$^*$
do with the states of A$^*$ ([Chapter 8](08-shared-memory.md#ch-8)), except
that a worker keeps the child of its dive. The order of extraction of this
scheme is close to the sequential one, from which it departs by the $p$ nodes
processed at once and by the times at which the incumbents are found. Also, the
lock is usually rather "cheap" (in a B&B the evaluation typically dominates),
and we give the pseudocode with a counter `busy` of the workers that hold a
node.

**Algorithm 13.7** (The shared queue).

```text
 1  procedure SHARED(R)       ▷ one queue Q, under the lock L, for all
 2     Q ← R;  busy ← 0;  done ← false
 3     in parallel, on each worker i = 0, ..., p − 1 do
 4        d ← nil
 5        loop
 6           if d ≠ nil then n ← d;  d ← nil
 7           else n ← NEXT();  if n = nil then return
 8           if done or a limit is reached then
 9              n is a leaf (open);  busy ← busy − 1;  done ← true;  return
10           K ← PROCESS(n)
11           lock L;  d ← DIVE(K);  push the nodes of K but d in Q
12           if d = nil then busy ← busy − 1
13           unlock L
14  procedure NEXT()
15     loop
16        if done then return nil
17        if Q = ∅ then                             ▷ read without the lock
18           if busy = 0 then
19              lock L;  if Q = ∅ and busy = 0 then done ← true;  unlock L
20           else wait a little
21           continue
22        lock L
23        if PRUNABLE(the least bound of Q) then
24           the nodes of Q are leaves (pruned);  Q ← ∅;  unlock L
25           continue
26        busy ← busy + 1;  n ← the first node of Q, removed;  unlock L
27        return n
```

[Figure 13.6](#fig-13-6) shows two steps: a worker extracts a node, raising
`busy`, while another pushes the children of the node it processed, lowering
it.

![Figure 13.6. The shared queue before and after two steps of
Algorithm 13.7 (minimization, each node with its bound): worker 1
extracts the first node a under the lock (line 26, busy $+ 1$), and
worker 0, having processed x, pushes its children x$_1$ and x$_2$
under the lock and, having no dive, leaves the count (lines 11 and 12,
busy $- 1$).](../figures/branch-and-bound-shared.svg){#fig-13-6}

<a id="prop-13-15"></a>**Proposition 13.15** (The end of the shared queue). In
Algorithm 13.7, (i) whenever $L$ is free, `busy` is the number of the workers
that hold a node (extracted but not yet pushed back, or kept for a dive); (ii)
if a worker finds $Q = \emptyset$ and `busy` $= 0$ under $L$ (line 19), no node
is open in the wider sense; (iii) if the evaluations terminate, each worker
returns.

*Proof.* (i) We observe that a worker raises `busy` under $L$ in the same
critical section in which it takes a node from Q (line 26). It keeps it raised
while it processes the node and the nodes of its dive (lines 6 and 10). It
lowers it under $L$ only in the critical section in which it has pushed the
children and kept no dive (lines 11 to 13), or when it stops at a limit (line
9). (ii) The wider open set of this scheme is made of Q and of the nodes held
by the workers (no node travels), and both are empty. (iii) A worker loops in
NEXT only while Q is empty and `busy` $> 0$, or while Q is not empty. In the
first case some worker holds a node, which it processes in finite time and
whose dive ends at a leaf of the finite tree, and that worker then pushes the
children or lowers `busy`; in the second case the worker takes a node or
empties Q at line 24. Since each node is processed once and the tree is finite
(A4), the loop ends by line 16 or 19. $\square$

The test of line 17 reads without the lock an atomic copy of the size of Q;
hence, a worker that finds no node waits, with a growing pause, without taking
the lock, while the decision to stop is taken under the lock, which makes the
stale reads harmless. We have put the counter `busy`, the size of Q, the
counter of the evaluations and the flag `done` on separate lines of cache.
Also, when the least bound of Q cannot improve the incumbent, the whole queue
becomes a set of leaves at once (line 24). Pushing the children (lines 11 to
13) holds the lock for the pushes of one node, i.e., for $O(|K| \log N)$ by
Proposition 13.9, and the extraction (lines 22 to 27) for one POP. Thus, each
node processed costs two critical sections (besides those of line 19), and the
lock of the incumbent is taken only when a node improves it.

The shared queue is therefore the baseline of the schemes, i.e., the order of
extraction closest to the sequential one with the simplest test of the end,
and not a scheme to scale: all the workers take $L$ twice per node, and when
an evaluation takes microseconds, as in the knapsacks of
[§13.21](#sec-13-21), the time under $L$ is a large part of the work and the
workers wait for one another (in the reduced campaign of the benchmark, the
shared queue with 16 workers took about 12 times the time of one worker on
the knapsacks). For such nodes the MultiQueue below, the work stealing of
[§13.9](#sec-13-9) and the affinity of [§13.24](#sec-13-24), whose pool is a
MultiQueue (since the next release), remove the common lock.

### The MultiQueue

The MultiQueue B&B (`MultiQueueBranchAndBound`,
[`MultiQueueBranchAndBound.h:146`][MultiQueueBranchAndBound.h:146]) is the
shared queue with the relaxed queue of MQA$^*$ ([Chapter
8](08-shared-memory.md#ch-8)). Its open nodes are in a MultiQueue of Rihani,
Sanders and Dementiev [[37]](Z-bibliography.md#ref-37), i.e., in $2p$
sequential queues, each under a separate lock. A pop reads, without locks, the
least keys of two queues drawn at random and takes the least node of the better
one, and therefore no lock is common to all the workers. This comes at the
price of a relaxed order of extraction, since a pop may return a node that is
not the least of all. In the sequential model of the MultiQueue (the nodes
spread at random, then removed by the better of two queues drawn at random) the
expected number of open nodes with a smaller key, the *rank error*, converges,
as the pops go on, to a value below $\frac{5}{6} \cdot 2p$, i.e., it is $O(p)$
(cf. [[37]](Z-bibliography.md#ref-37) and [[38]](Z-bibliography.md#ref-38)).
This result, which we do not prove here, holds in the model with two new queues
at each pop (by default the library draws two new queues at each operation,
i.e., it has a stickiness of 1), but it does not cover the buffers of the
queues nor the push of all the children of a node into one queue, and hence we
claim no bound on the rank error of the library. With the option `stickiness`
$s$ of `ParallelParams` (since the next release) a worker keeps the two queues
it drew for $s$ operations, which keeps their lines of cache in its core and
relaxes the order further; Williams, Sanders and Dementiev
[[231]](Z-bibliography.md#ref-231) measure rank errors that grow about
linearly in $s$, with a throughput several times that of $s = 1$ on many
threads. Since there is no lock under which Q and a
counter of the busy workers can be read together, we cannot use such a counter
in the termination test; we use instead a counter $m$ of the nodes that are in
the queue or held by a worker.

**Algorithm 13.8** (The MultiQueue).

```text
 1  procedure MULTIQUEUE(R)
 2     Q ← R;  m ← |R|;  done ← false
 3     in parallel, on each worker i = 0, ..., p − 1 do
 4        d ← nil
 5        while not done do
 6           if d ≠ nil then n ← d;  d ← nil
 7           else
 8              n ← a pop of Q, possibly nothing
 9              if no node was popped then
10                 if m = 0 then done ← true else wait a little
11                 continue
12              if PRUNABLE(the bound of n) then
13                 n is a leaf (pruned);  m ← m − 1;  continue
14           if a limit is reached then n is a leaf (open); done ← true; return
15           K ← PROCESS(n);  d ← DIVE(K)
16           m ← m + |K| − 1;  push the nodes of K but d in one queue of Q
```

![Figure 13.7. The MultiQueue with $p = 2$ workers and $2p = 4$
queues (minimization). (a) Worker 0 pops: it reads the least keys of
Q$_1$ and Q$_2$, drawn at random, and takes c, of bound 3, from the
better one, although a, of bound 2, is in Q$_0$; the counter $m$ counts
the six queued nodes and the node y held by worker 1. (b) Worker 1 has
processed y: it adds its two children and drops y in one atomic step,
$m \leftarrow m + 2 - 1$, before it pushes both children into one queue
under one lock.](../figures/branch-and-bound-multiqueue.svg){#fig-13-7}

<a id="prop-13-16"></a>**Proposition 13.16** (The end of the MultiQueue). In
Algorithm 13.8, $m$ is at any moment at least the number of the nodes in Q plus
those held by the workers; hence, $m = 0$ at line 10 means that no node is
open, and the search then ends. If the evaluations terminate, each worker
returns.

*Proof.* We first note that at the start $m = |R|$, and the claim holds with
equality. A pop moves a node from Q to a worker and leaves $m$ unchanged, while
a node pruned at line 13 leaves both and is subtracted. At line 16 the node
processed leaves and $|K|$ children appear, of which DIVE($K$) is held by the
worker and the others enter Q. Since $m$ is changed by $|K| - 1$ in one atomic
step *before* the pushes, between this step and the end of the pushes $m$ also
counts children not yet in Q, i.e., it may overcount but it cannot undercount.
A worker that stops at a limit sets `done` for all. As for the second claim, a
pop finds no node only after a scan of all the queues has found them empty.
Hence, a worker waits at line 10 only while $m > 0$ and each counted node is
held by a worker or being pushed, and those nodes are processed in finite time
in a finite tree. $\square$

Since each queue knows only its least key, the least bound of Q is not known;
hence, a node is pruned when popped (line 12) rather than with all the others,
and DIVE compares the children with the bound of the node processed. All the
children of a node go into one queue under one lock (the operation `pushAll` of
the MultiQueue), which saves a lock per child and relaxes the rank somewhat, as
a stickiness of their number would. Furthermore, the values must be atomic with
no lock (the concept `MultiQueueValue`,
[`MultiQueueBranchAndBound.h:112`][MultiQueueBranchAndBound.h:112]), since the
MultiQueue keeps the least key of each queue in an atomic word that the pops
read without the lock. Similarly, the counter of the evaluations, which each
worker would update, is touched only when a node limit is set. In the code Q is
a `MultiQueuePool` and $m$ the `PendingCount` `held`
([§1.6](01-introduction.md#sec-1-6)), and line 16 is one atomic addition of
$|K| - 1$ (a
subtraction of 1 when $K = \emptyset$, in the modular arithmetic of the
unsigned counter), made before the operation `pushAll` that moves the nodes of
$K$ but $d$ into one queue under its lock (with one child, which replaces the
node processed, no atomic operation is needed). With the option `pending_batch`
$k$ of `ParallelParams` (since the next release, 1 by default) a worker keeps
back up to $k$ decrements of $m$, i.e., its net decrease since its last change
of $m$, and applies them before it reads $m$ at line 10 (the class
`PendingShare`, [`SearchUtils.h:162`][SearchUtils.h:162]); an increase is
applied at once, net of what the worker keeps back, before the pushes of line
16. Then $m$ is the true count plus the decrements kept back, never less, and
the proof of Proposition 13.16 holds unchanged, while a node with one child or
none touches the line of $m$ once in $k$ nodes; `max_open` of the statistics,
the most of $m$ seen by the workers, is then above the open nodes by at most
$kp$. We expect the MultiQueue to pay off only when an evaluation is so "fast"
that the lock of the shared queue becomes the bottleneck; when the evaluation
dominates, its relaxed order may well cost more evaluations than the lock costs
time.

### The master-worker farm

The farm (`FarmBranchAndBound`,
[`FarmBranchAndBound.h:109`][FarmBranchAndBound.h:109]) is the master-worker
form of the shared queue, which we have written as a farm with feedback (the
pattern of FastFlow [[12]](Z-bibliography.md#ref-12)) on the executor of the
search; the tests run it on the three executors, i.e., the threads of C++,
OpenMP and FastFlow. Its master holds Q, extracts the nodes by the selection
and sends them in tasks of `batch` nodes to the free workers. A worker
evaluates and branches each node of its task (going on with the child of a dive
in the same task), and sends the task back with the children that survive the
pruning, which the master pushes in Q. Since the master and the workers wait
for each other's tasks, the farm, as every parallel scheme, takes an executor
that runs them all at once ([§1.6](01-introduction.md#sec-1-6)), as every
executor of ADS does, the one on oneTBB included.

**Algorithm 13.9** (The master-worker farm).

```text
 1  procedure MASTER(R, p)
 2     Q ← R;  out ← 0
 3     loop
 4        DISPATCH()
 5        if out = 0 and (a limit is reached or Q = ∅) then return
 6        receive a task T back from a worker;  out ← out − 1
 7        push the children of T in Q
 8  procedure DISPATCH()
 9     while no limit is reached, out < p and Q ≠ ∅ do
10        if PRUNABLE(the least bound of Q) then
11           the nodes of Q are leaves (pruned);  Q ← ∅;  return
12        T ← the first batch nodes of Q, removed
13        send T to a free worker;  out ← out + 1
14  procedure WORKER(T)                       ▷ on each of the p workers
15     for each n ∈ T do
16        while n ≠ nil do                  ▷ the node, then its dive
17           K ← PROCESS(n);  n ← DIVE(K), unless the node limit is reached
18           add the nodes of K but n to the children of T
19     send T back to the master
```

![Figure 13.8. The farm with batches of two nodes. (a) The master
holds Q and one task, with the nodes a and b, is out at worker 0.
(b) The master has sent the task of c and d to the free worker 1, and
worker 0 has sent its task back with the children a$_1$ and b$_1$,
which the master has pushed in Q; out is
$1 + 1 - 1 = 1$.](../figures/branch-and-bound-farm.svg){#fig-13-8}

<a id="prop-13-17"></a>**Proposition 13.17** (The end of the farm). In
Algorithm 13.9 each open node is either in Q or in a task that is out at a
worker, and `out` is the number of such tasks. Hence, the test at line 5 is
exact: the master returns only when each task is back and either no node is
open, or a limit is reached, or (through line 11) no open node can improve the
incumbent.

*Proof.* We observe that only the master changes Q and `out`: it moves nodes
from Q to a task and raises `out` (lines 12 and 13), and it lowers `out` when a
task comes back, pushing its children (lines 6 and 7). A worker changes only
the nodes of its task, replacing each node by the children that survive PROCESS
and keeping the dive within the task. Hence, when `out` = 0 no task is out, and
Q holds all the open nodes. $\square$

Furthermore, one can show that the farm ends if the evaluations terminate.
Indeed, a task that is out comes back in finite time, since its worker
processes at most `batch` nodes and their dives, each of which ends at a leaf
by (A4). Also, after each DISPATCH either `out` $> 0$, or Q is empty, or a
limit is reached, since DISPATCH sends a task whenever `out` $< p$, Q is not
empty and no limit is reached, unless it empties Q at line 11. Hence, the
receive of line 6 always has a task to wait for, and the farm ends, since each
node is processed once and the tree is finite.

In the farm the order of extraction is that of the selection, and the master
only moves nodes; hence, the farm suits an evaluation that is "expensive"
w.r.t. the transfer of a node. Also, the batch of a task trades the messages
for evaluations: the nodes of a task are extracted together, and the children
of the first of them cannot overtake the others. A batch of 1 therefore suits
an "expensive" evaluation, while the default of the parallel options, 16 nodes,
amortizes the messages when the evaluation is "cheap". Furthermore, the tasks
are recycled through a free list of the master, and the farm runs $p + 1$
threads, with the master on the first CPU of the affinity mask when the workers
are pinned. In the code, the dispatch is lines 8 to 13 of Algorithm 13.9, in
which each task also carries the least open bound of the moment of its
dispatch, i.e., the bound bl of the DIVE of its worker.

### The deterministic rounds

The rounds (`DeterministicBranchAndBound`,
[`DeterministicBranchAndBound.h:146`][DeterministicBranchAndBound.h:146]) make
the outcome independent of the timing of the workers, as the deterministic mode
of FiberSCIP [[18]](Z-bibliography.md#ref-18) does, and therefore one can
repeat a run exactly (e.g., for the experiments of a paper, or to find a bug).
At each round the $r$ best open nodes are extracted from one queue ($r$ =
`round`, or $p$ if 0). Then the worker $i$ processes the nodes $i, i + p, i +
2p, \ldots$ of the round against the incumbent $z_0$ of the start of the round.
When all of them are done, one worker merges the outcomes in the order of the
nodes of the round and extracts the next round, while the others wait at a
barrier.

**Algorithm 13.10** (The deterministic rounds).

```text
 1  procedure DETERMINISTIC(R)
 2     Q ← R;  z ← the given incumbent, or ∞;  N ← ()
 3     in parallel, on each worker i = 0, ..., p − 1 do
 4        loop
 5           barrier, at which one worker runs NEXTROUND()
 6           if done then return
 7           for j = i, i + p, i + 2p, ... while j < |N| do
 8              (K_j, v_j) ← PROCESS(N_j) against z₀, v_j being the best
                   feasible value of N_j below z₀, if any
 9  procedure NEXTROUND()
10     for j = 0, ..., |N| − 1 do                  ▷ in the order of N
11        if v_j < z then z ← v_j;  N_j is the node of z
12        for each m ∈ K_j do
13           if PRUNABLE(β(m)) then m is a leaf (pruned) else push m in Q
14     if a limit is reached, Q = ∅ or PRUNABLE(the least bound of Q) then
15        done ← true;  return
16     N ← the first min(r, evaluations left) nodes of Q, removed
17     z₀ ← z
```

![Figure 13.9. A round with $r = 4$ nodes and $p = 2$ workers
(minimization). (a) The four best nodes of Q form the round, the node
$j$ going to worker $j \bmod 2$, and each node is processed against
$z_0 = 10$. (b) After the barrier the outcomes are merged in the order
of $j$: the feasible value 9 of N$_0$ becomes the incumbent and its
child k$_1$ is pushed; the child k$_2$ of N$_2$ is pushed, since
$8 < 9$; the value 8 of N$_3$ becomes the incumbent and prunes the
child k$_3$, of bound 8. The order of the merge, not the order in which
the workers finished, decides all of
this.](../figures/branch-and-bound-deterministic.svg){#fig-13-9}

<a id="thm-13-18"></a>**Theorem 13.18** (Determinism of the rounds). Assume
that no time limit is set, and that the evaluator of each worker returns, for a
node and an incumbent given by `cutoff`, an outcome that depends only on them.
Then the nodes evaluated, the incumbent value, its node, the bound and the
counters other than the evaluations of each worker and the time are functions
of the problem, of $R$, of the options and of $r$, and depend neither on the
timing nor on the number $p$ of the workers. If the outcome of the evaluator of
worker $i$ also depends on the nodes that $i$ evaluated before, the same holds
with $p$ among the arguments. The node limit is exact.

*Proof.* We show by induction on the rounds that the state at the barrier (the
content of Q with the numbers of their pushes, $z$ and its node, the leaves and
the counters) is such a function. At the start it is fixed by $R$ and the
options; given the state, NEXTROUND extracts $N$ by the order of the queue,
which depends only on the keys and on the numbers of the pushes, and sets
$z_0$. Each outcome $(K_j, v_j)$ is computed by PROCESS on $N_j$ with the
incumbent $z_0$: the function `inc()` that the workers pass returns the
snapshot of the round, and `improve` records the best value of the node without
touching $z$. Hence, the outcome is a function of $N_j$ and $z_0$ under the
first assumption, and of $N_j$, $z_0$, $p$ and the earlier rounds under the
second one, since the nodes of worker $i$ are those of index $i \bmod p$. Then
the merge runs on one thread in the order of $j$. Finally, the last round is
shortened to the evaluations left (line 16), and since a round never stops in
the middle the node limit is met exactly. $\square$

We remark that the history of a worker depends on $p$, as the proof shows;
hence, the independence of $p$ needs an evaluation that depends on the node
(and on $z_0$) only, as that of the knapsack does, while a history-dependent
evaluator gives only the weaker property. In particular, the test
`bb-det-thread` checks that the status, the value, the node, the bound and the
counters of the evaluated, generated and pruned nodes are the same with 1, 2, 3
and 8 workers and at each repetition, also when a node limit stops the search.
Similarly, the test `bb-cutoff` checks that the value, the bound and the
numbers of the evaluated and of the infeasible nodes are the same with 1, 2, 3
and 8 workers that fence the nodes by the incumbent given by `cutoff`. Of
course, the time limit, checked between the rounds, makes the end depend on the
timing.

Its price is the wait of each round for its slowest node, which is usually
"small" when the evaluation dominates and its time varies little among the
nodes, and an incumbent that may be one round old (which may cost somewhat more
evaluations). Also, no dive is taken, and the plunging selection extracts the
nodes by their bound. In the code the barrier is a `std::barrier` whose
completion function is NEXTROUND, and the merge thus runs on one of the workers
(the standard does not say which; in practice, the last to arrive) while the
others are blocked. Furthermore, the slots of a round, each with its node, its
children, its best value, its counters and its leaves, are reused from round to
round, and an exception thrown by an evaluation is kept and thrown again by the
search after the workers have stopped. Within a round, the work of a worker is
line 8 of Algorithm 13.10, with the function `inc()` of PROCESS returning $z_0$
and the function `improve` keeping in the slot the best value below $z_0$. The
merge is lines 10 to 13, in the order of the slots, and it adds the counters of
each slot to those of the search, which therefore do not depend on which worker
processed the slot. It remains to show that the rounds are correct and end.

<a id="prop-13-19"></a>**Proposition 13.19** (The end of the rounds). Under
(A1) to (A4) and with $\tau_r \le 1$, (i) at each barrier, after NEXTROUND,
each $x \in X(R)$ with $v(x) < \theta(z)$ is in the subset of a node of Q or of
the new round $N$; (ii) when NEXTROUND sets `done` with no limit reached, the
value satisfies [Theorem 13.5](#thm-13-5) and the bound [Theorem
13.6](#thm-13-6); (iii) if the evaluations terminate, the search ends after
finitely many rounds.

*Proof.* (i) We argue by induction on the rounds. The slots of a round are the
nodes removed from Q at line 16, and each of them is processed once, by the
worker $j \bmod p$. PROCESS prunes by $z_0$, a past value of $z$, which is safe
by [Lemma 13.12](#lem-13-12). The value found by a slot is offered to $z$ at
line 11, before the end test, which covers a node with no child as in [Lemma
13.4](#lem-13-4). After the barrier each slot has been processed, and line 13
puts each child in Q or makes it a leaf by the current $z$; hence, at line 14
the open nodes are those of Q, and the claim follows from the proof of [Lemma
13.4](#lem-13-4) applied to each slot. (ii) At line 14 no node is held by a
worker and none is in a slot, since the end is decided by one thread while the
others wait at the barrier. Hence, `done` is set only when Q is empty or no
node of Q can improve $z$, which are the situations of [Theorem
13.13](#thm-13-13). (iii) A round processes at least one node, since $r \ge 1$
at line 16 (with a node limit, NEXTROUND stops at line 14 as soon as the
evaluations reach it), and each node is processed once in a finite tree; a
round ends when its at most $\lceil r / p \rceil$ processings per worker end.
$\square$

## 13.9 One pool per worker {#sec-13-9}

### The distributed queues

In the distributed queues (`DistributedBranchAndBound`,
[`ParallelBranchAndBound.h:1211`][ParallelBranchAndBound.h:1211]) each worker
has a queue $Q_i$ and sends each child, in batches, to the worker that owns it,
as HDA$^*$ does with the states of A$^*$ ([Chapter
9](09-hash-distributed.md#ch-9)). The owner of a node $m$ is $\mathrm{hash}(m)
\bmod p$ if the problem gives a hash of its nodes, and a random worker
otherwise. Since a tree has no duplicates, the owner only balances the load,
and a uniform hash is perhaps the most suitable distribution. The distributions
of HDA$^*$ that keep related states on the same worker (abstraction, abstract
Zobrist hashing) have little to gain here. In the Doxygen comment of
[`ParallelBranchAndBound.h`][ParallelBranchAndBound.h] the pseudocode follows
that of the shared queue, as its lines 28 to 45, while here its lines are
numbered from 1.

**Algorithm 13.11** (The distributed queues).

```text
 1  procedure DISTRIBUTED(R)  ▷ a queue Q_i per worker, nodes to the owners
 2     put each node of R in the queue of its owner
 3     in parallel, on each worker i = 0, ..., p − 1 do
 4        d ← nil
 5        while the search is not over do
 6           push the nodes received in Q_i
 7           if d ≠ nil then n ← d;  d ← nil
 8           else if Q_i ≠ ∅ and not PRUNABLE(the least bound of Q_i) then
 9              n ← the first node of Q_i, removed
10           else
11              the nodes of Q_i are leaves (pruned);  Q_i ← ∅
12              send all the outboxes;  wait for mail or the end; continue
13           if a limit is reached then n is a leaf (open); stop all; return
14           K ← PROCESS(n);  d ← DIVE(K)
15           for each m ∈ K but d do
16              j ← hash(m) mod p, or a random worker without hash(m)
17              if j = i then push m in Q_i else send m to j
18           every k evaluations, send the outboxes not yet full
```

![Figure 13.10. The distributed queues with three workers, the
color of a node being that of its owner. (a) Worker 0 extracts n and
branches it; its children are owned by the workers 0, 1 and 2.
(b) Worker 0 keeps n$_1$ in its queue (first, since the ties go to
the last node pushed) and sends n$_2$ and n$_3$, which are in flight
and counted as such until their owners receive
them.](../figures/branch-and-bound-distributed.svg){#fig-13-10}

<a id="prop-13-20"></a>**Proposition 13.20** (The end of the distributed
queues). Algorithm 13.11 ends only when no worker holds a node and no node is
in flight, with each queue empty (a queue whose least bound cannot improve the
incumbent having been emptied into leaves at line 11); if the evaluations
terminate, it ends.

*Proof.* As we said, the wider open set is made of the queues, the dives and
the nodes in the outboxes and in flight. A worker reaches the test of the end
(line 12) only with no dive and an empty queue, after sending all its outboxes.
This test is that of the mailbox (`quiescent()`), i.e., the deficit counting of
[Definition 9.6](09-hash-distributed.md#def-9-6), whose hypotheses hold here: a
worker sends only while it has work (at line 17, or when the mailbox flushes
its outboxes before it becomes passive), and it becomes active again only by
draining a message (line 6). By [Lemma 9.7](09-hash-distributed.md#lem-9-7) the
mailbox reports the end only when no worker is active and no message exists,
i.e., when each worker is at line 12 with no dive and an empty queue and each
node sent has been received. At that moment the wider open set is empty.
Conversely, while a node exists in the wider set, some worker holds it or will
receive it, and processes it in finite time; since each node is processed once
and the tree is finite, the end comes, and by part (iii) of the lemma all the
workers then read it. After a stop at a limit the mailbox reports the end to
all the workers at once. Any node left in the queues, in the dives, in the
outboxes or in the channels is then collected as an open leaf once the workers
have returned (`leftovers()`), and the bound covers it. $\square$

By default the batches are of 16 nodes, and the outboxes are flushed at each
evaluation (`flush_period` = 1), since an evaluation is usually "expensive" and
a node that waits in an outbox delays its owner. At the start, the nodes of $R$
go to their owners or, when the problem gives no hash, the $i$-th of them goes
to the worker $i \bmod p$. Without a hash, the later owners are drawn by a
generator of 64 bits per worker, seeded by `seed` plus the index of the worker
(lines 15 to 17 of Algorithm 13.11). We note that, since a worker extracts the
best node of its queue only, it may evaluate nodes "far" worse than the best
open one before an incumbent prunes them, and how many depends on when the
incumbent is found, i.e., on the timing. Plunging, whose dives reach a leaf
early, tends to keep them close to those of the sequential search.

### The distributed queues over MPI

Over MPI (`MPIBranchAndBoundSearch`,
[`MPIBranchAndBound.h:214`][MPIBranchAndBound.h:214]) we run the same scheme
with one process per worker, and the nodes travel as bytes, written by
`serialize()` and read by `deserialize()` (a trivially copyable node needs
neither). Each process has its queue and a copy of the incumbent value: a
process that improves it sends the value to all the others, while the node of
the incumbent stays with the process that found it until the end, when the
process of the least value sends it to all.

**Algorithm 13.12** (The distributed queues over MPI).

```text
 1  procedure MPI-B&B(R_i) on the process i       ▷ R_i: its own nodes
 2     Q_i ← R_i;  d ← nil
 3     loop
 4        for each message m received do
 5           if m is a batch of nodes then push them in Q_i
 6           else if m is an incumbent z' then z ← min(z, z')
 7           else if m is a stop then stop evaluating
 8        if not stopped and (d ≠ nil or not PRUNABLE(βmin(Q_i))) then
 9           n ← d, or the first node of Q_i, removed;  d ← nil
10           K ← PROCESS(n), a value v < z sending v to all the others
11           d ← DIVE(K)
12           for each m ∈ K but d do
13              j ← hash(m) mod p, or a random process without hash(m)
14              if j = i then push m in Q_i else send m to j
15           every k evaluations, send the outboxes not yet full
16           if the share of the node limit or the time limit is reached
                then stop all the processes
17        else send all the outboxes
18        if the mailbox detects the end then break
19     the nodes still traveling, after a stop, are put in Q_i
20     the process of the least z sends its node to all
```

![Figure 13.11. The distributed queues over MPI with three
processes (minimization, the color of a node being that of its owner).
(a) Process 1 finds the value 9 and sends it to the other two, while a
batch of nodes travels from process 0 to process 2; the processes 0
and 2 still prune by $z = 12$, which is safe. (b) After the receipts
each process prunes by $z = 9$, and the nodes whose bound is not less
than 9 are pruned when they reach the top of their queue, or with
their whole queue.](../figures/branch-and-bound-mpi.svg){#fig-13-11}

<a id="prop-13-21"></a>**Proposition 13.21** (Correctness and end over MPI).
The value and the bound returned by Algorithm 13.12 satisfy [Theorems
13.5](#thm-13-5) and [13.6](#thm-13-6) when no limit stops it, and the bound
satisfies [Theorem 13.6](#thm-13-6) in any case. The search ends when no
process has a node that can improve its incumbent and no message is in flight.

*Proof.* We first note that the value $z$ of a process is at any moment at
least the least value found by all, which plays the part of the shared
incumbent of [Theorem 13.13](#thm-13-13): indeed, it is the initial value or a
value received, each value sent is feasible, and a process that prunes by a
(possibly larger) value prunes less, as in [Lemma 13.12](#lem-13-12). In this
scheme the end is detected by the four-counter method of Mattern
[[11]](Z-bibliography.md#ref-11) in the mailbox of MPI (proved sound in
[Theorem 9.18](09-hash-distributed.md#thm-9-18)), which a process joins (line
18) only when it has no node to evaluate and has sent all its outboxes. This
method counts each message, the incumbents included, and reports the end only
when all the processes are passive and each message sent has been received. At
that moment each process has turned its queue into leaves by its incumbent
(line 8), which is at least the least value found, and no node travels; hence,
the wider open set is empty, and [Theorem 13.13](#thm-13-13) applies. After a
stop at a limit, the nodes still in flight are received as open leaves (line
19), and the bound covers them. $\square$

We split the node limit $L$ among the processes, each stopping at $\lceil L / p
\rceil$ evaluations, and a process that reaches its share, or the time limit,
stops the evaluations of all. Each process returns the same value, node and
bound: an all-gather of the values picks the process of the least value (the
least rank on ties), which broadcasts its node. However, each process keeps the
leaves it owns, and the reoptimization of [§13.11](#sec-13-11) then starts each
process from them, with no transfer. All sends are non-blocking, and MPI must
be initialized by the caller, with at least `MPI_THREAD_FUNNELED` if the
problem uses threads. Line 10 of Algorithm 13.12 is the broadcast of an
improvement: a value $v$ below the local $z$ becomes the local incumbent, with
its node, and is sent, as its bytes, to each other process with a separate tag.

### The work stealing

In the work stealing (`StealingBranchAndBound`,
[`StealingBranchAndBound.h:146`][StealingBranchAndBound.h:146]), after Blumofe
and Leiserson [[20]](Z-bibliography.md#ref-20), each worker pushes the children
it generates in its queue and extracts the best node of that queue. A worker
whose queue is empty steals about half of the queue of another one, drawn at
random, i.e., the half that leaves the victim its best node (cf. the steal-half
queues of Hendler and Shavit [[36]](Z-bibliography.md#ref-36)), and a worker
then typically stays in its part of the tree. We expect this to pay off when
moving its evaluator to a "distant" node is "costly" (e.g., when the evaluator
applies and undoes the branchings along the path from the root), whereas the
nodes of the distributed queues land on any worker. The queues are a
`StealPool` ([§1.6](01-introduction.md#sec-1-6)), which tells the end itself:
a pop that finds nothing means that no worker holds a node.

**Algorithm 13.13** (The work stealing).

```text
 1  procedure STEALING(R)
 2     the k-th node of R in Q_(k mod p)
 3     in parallel, on each worker i = 0, ..., p − 1 do
 4        d ← nil
 5        loop
 6           if d ≠ nil then n ← d;  d ← nil
 7           else n ← NEXT(i);  if n = nil then return
 8           if a limit is reached then
 9              n is a leaf (open);  stop all the workers;  return
10           K ← PROCESS(n)
11           d ← DIVE(K);  push the nodes of K but d in Q_i
12  procedure NEXT(i)
13     if Q_i ≠ ∅ and PRUNABLE(the least bound of Q_i) then
14        the nodes of Q_i are leaves (pruned);  Q_i ← ∅
15     if Q_i ≠ ∅ then return the first node of Q_i, removed
16     loop
17        if stopped, or no worker holds a node or works on one, return nil
18        v ← a worker ≠ i at random
19        if Q_v holds two nodes at least then
20           move about half of them, but the first, to Q_i
21           if some were moved, return the first node of Q_i, removed
22        wait a little
```

As queues we use the stealable priority queues of the default data structures
of the library, whose owner extracts its nodes in the order of the selection
and with no lock. Each queue keeps its nodes in two 4-ary heaps, $H_0$ and
$H_1$, which no other thread reads: a push goes into the smaller of the two,
and hence the nodes pushed one after the other (e.g., the children of a node)
are dealt to the two heaps in turn. A pop takes the better of their two least
nodes. A thief that finds no node to claim raises a flag of the queue of the
victim. Its owner reads it at its next operation. It then moves the heap whose
least node is not the least of the queue into the *offer* of the queue, an
atomic pointer, which a thief claims by an exchange with null ([Figure
13.12](#fig-13-12)); we note that the owner keeps its least node. Until a thief
claims the offer, its nodes still belong to the owner: a pop whose least local
key is not less than the least key of the offer takes the offer back by the
same exchange, and whoever of the two exchanges first gets it all. Hence, the
common case of the owner, a push or a pop with no thief waiting, costs no
read-modify-write and no fence. A steal costs the thief one exchange and the
store of the flag, and the owner the store of a pointer (or the time to deal
its nodes again to two heaps of equal size, when they differ in size by more
than a factor of 4). In return, a thief waits for the next operation of the
victim, i.e., at most for the processing of one node.

![Figure 13.12. A steal, with the keys of the nodes in the two
heaps of the victim. (a) Worker 0 has no node, leaves the counter $C$
of the workers that hold or work on a node, and raises the flag of the
queue of worker 1. (b) At its next operation worker 1 moves H$_1$,
whose least key 3 is not the least of its queue, into the offer, by a
pointer. (c) Worker 0 enters $C$ and claims the offer by an exchange;
worker 1 keeps its best node 2, and each worker pops its nodes with
no lock.](../figures/branch-and-bound-stealing.svg){#fig-13-12}

<a id="prop-13-22"></a>**Proposition 13.22** (The end of the work stealing).
Let $C$ be the number of the workers that hold a node or work on one, plus the
thieves that are trying to claim an offer. A worker leaves $C$ when its pop
finds its queue and its offer empty, and a thief enters $C$ before the exchange
that claims an offer and leaves it if the exchange fails. Then $C = 0$ only
when no node is open, and the test at line 17, which returns nil when $C = 0$,
is exact. If the evaluations terminate, each worker returns.

*Proof.* We claim that a node is at any moment in a heap of its owner, in an
offer (which belongs to the owner until claimed), in the hands of a thief
between its exchange and its first pop, or held by a worker. In the first two
cases the owner is counted in $C$, since it left $C$ only after finding its
heaps and its offer empty, and it re-enters only by a steal. In the third case
the thief entered $C$ before its exchange, and in the fourth the worker is
counted. Hence, a node exists only if $C > 0$. A worker loops at lines 16 to 22
only while $C > 0$, i.e., while some worker holds or works on a node. That
worker processes it in finite time, and then pushes children (which a thief can
claim after the next operation of the owner) or drops it; since the tree is
finite, the loop ends. $\square$

Its price is a selection that is best-first within each queue only, and hence
an order of extraction that may be farther from the sequential one than that of
the shared queue. Also, the nodes have to be copyable with moves that do not
throw, since a steal moves them to the thief, and we count the steals in the
counter of the nodes sent in `BBStats`. Finally, the extraction of a worker
(lines 12 to 15 of Algorithm 13.13) drops its queue at once when its least
bound, which counts the offer not yet claimed, cannot improve the incumbent.

The victim of line 18 is drawn among all the other workers by default. On a
machine of several sockets a steal from another socket moves the nodes, and
then the lines of cache that the thief reads, across the interconnect; with
the option `steal_group` $g > 1$ (since the next release) the workers are in
groups of $g$ consecutive indices, i.e., the sockets when each socket has $g$
of them and `PBEFS_PIN` places the workers in the order of the CPUs, and a
thief makes $g - 1$ attempts on the other workers of its group, in turn from
one drawn at random, then one on a worker drawn among all, and so on. The
choice is made by the hook `choose(i)` of the frontier, called before each
attempt, which changes which queue line 19 looks at but neither what a steal
takes nor the counter $C$; hence, Proposition 13.22 holds whatever $g$, and
with one worker, who never steals, the search is the same. The attempt on a
worker drawn among all keeps a worker of an idle socket from waiting while
another socket holds nodes.

### The SelfSplit

The SelfSplit of Fischetti, Monaci and Salvagnin
[[19]](Z-bibliography.md#ref-19) (`SelfSplitBranchAndBound`,
[`SelfSplitBranchAndBound.h:138`][SelfSplitBranchAndBound.h:138]) gives a B&B
whose workers communicate only at the end. First, the tree is explored
sequentially (the *sampling*), by the evaluator of the worker 0 and without
plunging, until the open nodes are $\sigma p$ ($\sigma$ being `split`, 4 by
default) or the tree is solved. Then, with `split_dive` (the default), the same
evaluator dives from a copy of the first open node to a leaf, taking at each
level the child of least estimate (of least bound, if the problem gives no
estimate). Finally, the $k$-th open node, in the order of the selection, goes
to the worker $k \bmod p$, and each worker searches its subtrees sequentially
(by `BranchAndBoundSearch`) with its evaluator, an incumbent starting from that
of the sampling, and its share of the node limit and of the time left. At the
end, the incumbents, the bounds and the leaves of the workers are merged in the
order of the workers.

**Algorithm 13.14** (The SelfSplit).

```text
 1  procedure SELFSPLIT(R)
 2     Q ← R;  z ← the given incumbent, or ∞     ▷ the sampling, by worker 0
 3     while p > 1 and Q ≠ ∅ and |Q| < σ p do
 4        if a limit is reached then break
 5        if PRUNABLE(the least bound of Q) then
 6           the nodes of Q are leaves (pruned);  Q ← ∅;  break
 7        n ← the first node of Q, removed;  Q ← Q ∪ PROCESS(n)
 8     if p > 1, split_dive and Q ≠ ∅ then         ▷ the dive, by worker 0
 9        n ← a copy of the first node of Q
10        while n ≠ nil and no limit is reached do
11           n ← the child of PROCESS(n) of least estimate, or nil
12     for k = 0, 1, ..., while Q ≠ ∅ do           ▷ the split
13        add the first node of Q, removed, to R_(k mod p)
14     in parallel, on each worker i = 0, ..., p − 1 do
15        S_i ← B&B(R_i) on the evaluator of i, from the incumbent z, with
             its share of the node limit and the time left, pruning also
             by the incumbent of all the workers if split_shared
16     z ← min(z, the values of the S_i), the node of the least i on ties
17     return z, its node, the leaves of the sampling and of the S_i, and
          the least of their bounds
```

![Figure 13.13. The SelfSplit with $p = 2$ and $\sigma = 2$
(minimization, the numbers being bounds). (a) The sampling by worker 0
evaluates r, s and s$_1$ and stops at four open nodes; the dive goes
from a copy of the first of them, s$_{11}$, to a leaf of value 7.
(b) The open nodes, in the order of the selection, go to the workers
$k \bmod 2$ (the colors), and each worker runs a sequential B&B on its
nodes from the incumbent $z = 7$, with no exchange until the
merge.](../figures/branch-and-bound-selfsplit.svg){#fig-13-13}

<a id="thm-13-23"></a>**Theorem 13.23** (The SelfSplit). Under (A1) to (A4) and
with $\tau_r \le 1$, (i) when no limit stops it, the value returned by
Algorithm 13.14 satisfies [Theorem 13.5](#thm-13-5), and its bound satisfies
[Theorem 13.6](#thm-13-6) in any case. (ii) Without `split_shared` and without
a time limit, its outcome depends only on the problem, $R$, the options,
$\sigma$ and $p$, provided that the evaluation of a node by a worker depends
only on the node, the incumbent given by `cutoff` and the nodes evaluated by
that worker before. (iii) If the evaluations terminate, the search ends, its
end being the return of the last worker.

*Proof.* (i) We observe that the sampling is Algorithm 13.3 stopped early;
hence, by [Lemma 13.4](#lem-13-4), each element of $X(R)$ below the threshold
of its incumbent $z_s$ is in an open node at its end, and its leaves bound the
rest. As for the dive, it works on a copy and records no leaf, and it may only
lower $z_s$, by a value found. Then the split partitions the open nodes among
the $R_i$, and each worker is a sequential B&B from $R_i$ with the initial
value $z_s$. Let $z = \min_i z_i$; the value $z_i \le z_s$ of the worker $i$
satisfies $\min \{ v(x) : x \in X(R_i) \} \ge \theta(z_i) \ge \theta(z)$ by
[Theorem 13.5](#thm-13-5) and [Lemma 13.3](#lem-13-3). With `split_shared` the
worker $i$ prunes by the least $c_i$ of $z_i$ and of the values found by the
others, and the same argument gives the bound $\theta(c_i) \ge \theta(z)$,
since $c_i \ge z$. The elements that the sampling left below $\theta(z_s)$ are
in some $X(R_i)$, and those of its leaves are not below $\theta(z_s) \ge
\theta(z)$; hence, $z^*_R \ge \theta(z)$. The bound is the least of the bounds
of the sampling and of the workers, each valid by [Theorem 13.6](#thm-13-6) for
the region it covers, and these regions cover $X(R)$. (ii) The sampling and the
dive are sequential, and the split depends only on the order of the queue and
on $p$. Worker $i$ receives $R_i$, $z_s$ and its share of the limit, all fixed,
and runs with its evaluator and with no exchange, while the merge goes in the
order of the workers. (iii) The sampling stops when its queue holds $\sigma p$
nodes, or earlier, and processes each node once in a finite tree; the dive ends
at a leaf by (A4); each worker runs Algorithm 13.3, which ends by [Theorem
13.5](#thm-13-5). Finally, the search waits for all the workers to return
before the merge, and therefore no node is open anywhere when it merges.
$\square$

From the proof one can also see why the dive matters: a best-first sampling
seldom reaches a leaf, and without an incumbent a worker whose subtrees do not
hold the optimum evaluates each node of them whose bound is better than the
best value in them. With the dive, each worker gets the incumbent of one leaf,
at the cost of the "few" nodes of the dive, which the worker whose subtree
holds them evaluates again (both evaluations are counted). With `split_shared`
the workers also prune by the best incumbent of all of them, which each reads
at each extraction through `shared_incumbent`. Even so, the value is still the
optimum, since the shared value is a value found (cf. [Lemma
13.12](#lem-13-12)), but the nodes evaluated, and the node of the optimum among
equal values, depend on the timing. With one worker no split is made: the root
goes to it with neither the sampling nor the dive, and the nodes evaluated are
those of the sequential search. The test `bb-split-thread` checks this, and
that the outcome is the same at each repetition, with a split of 1 and 4 nodes
per worker and with and without the dive.

In the library the sampling is done once, by the worker 0, rather than by each
worker as in the original scheme, since the workers share the memory and can
read its open nodes. Over MPI, where a node would otherwise travel as bytes,
each process would repeat it, as Fischetti, Monaci and Salvagnin do. We remark
that its price is a load that is balanced only as far as the subtrees of the
split are, and (without `split_shared`) an incumbent found by a worker that
does not prune the nodes of the others. In the code, the split is lines 12 and
13 of Algorithm 13.14. With $L'$ the evaluations left by the sampling, the
worker $i$ receives the share $\lfloor L' / p \rfloor + 1$ if $i < L' \bmod p$
and $\lfloor L' / p \rfloor$ otherwise, and hence the shares sum to $L'$. A
node whose worker has a share of 0 becomes an open leaf. Its dive is lines 8 to
11, taking the first of the children of least estimate (it is not made in the
mode `enumerate` of [§13.14](#sec-13-14)). Its leaves go to a record of
Algorithm 13.4 that keeps none of them, since the open nodes of the sampling
still cover them.

## 13.10 The schemes compared and chosen by name {#sec-13-10}

[Table 13.1](#sec-13-10) gathers, for each scheme, where the open nodes are,
how the end is detected and on what the outcome depends. By "the timing" we
mean that two runs with the same data may evaluate different nodes, and return
a different node among those of equal value. In any case, in each run that no
limit stops, the value is within the tolerance of the optimum.

**Table 13.1.** The B&B searches of the library: where the open nodes are, how
the end is detected (the condition of the proposition of each scheme), and on
what the outcome depends besides the problem and the options. For the rounds,
$p$ matters only with an evaluator that depends on the history of its worker
([Theorem 13.18](#thm-13-18)), and the SelfSplit depends on the timing with
`split_shared`. In the column "End", line 6 is the termination test of
Algorithm 13.3, busy is the number of the workers of the shared queue that hold
a node, and $m$ is the counter of the nodes of the MultiQueue (and of the
affinity with its pool on a MultiQueue, which with the pool under a lock ends
as the shared queue does). Also, out is the
number of the tasks that the master of the farm has sent but not yet received
back, $C$ the number of the workers of the work stealing that hold a node or an
offer, $\pi$ the number of the tasks of a skeleton made but not yet finished,
and `active` the number of the workers that hold a non-empty interval. In the
column "Depends on", $r$ is the number of the nodes of a round, $\sigma$ the
factor `split` of the SelfSplit and $p$ the number of the workers.

| Scheme | Open nodes | End | Depends on |
|:--|:--|:--|:--|
| sequential | one queue | Q empty, or line 6 | nothing |
| shared | one queue, a lock | Q empty, busy $= 0$ | the timing |
| multiqueue | $2p$ queues, a lock each | $m = 0$ | the timing |
| farm | the queue of the master | out $= 0$ | the timing |
| deterministic | one queue, by rounds | between rounds | $r$ (and $p$) |
| distributed | a queue per worker | message counts | the timing |
| MPI | a queue per process | Mattern's counters | the timing |
| stealing | a queue per worker | $C = 0$ | the timing |
| affinity | a queue per worker, a pool | $m = 0$, or as shared | the timing |
| selfsplit | a queue per worker | at each worker | $\sigma$, $p$ |
| skeletons | stacks, a pool per worker | $\pi = 0$ | the timing |
| ordered | stacks, one list of tasks | the list is taken | the timing |
| hubs (MPI) | a queue per process | Mattern's counters | the timing |
| intervals | an interval per worker | `active` $= 0$ | the timing |

We expect the choice among the schemes to depend on the cost of an evaluation
w.r.t. that of moving a node, and on the variance of that cost among the nodes,
which (arguably) only a measurement on the instances of interest can settle.
Among them, the shared queue and the farm keep the order of the selection, at
the price of a lock or of a master, whereas the MultiQueue removes the lock at
the price of the order. On the other hand, the distributed queues and the work
stealing remove the common pool, the latter keeping each worker, for most of
the time, in its part of the tree. Finally, the rounds and the SelfSplit
perhaps give up some speed for an outcome that does not depend on the timing.

All the schemes but the farm and the search over MPI, which build their
workers and their channels themselves, can be chosen at run time by a
value of the enumeration `BBScheme`, or by its name, read, e.g., from a
file of parameters. The enumeration is

```cpp
--8<-- "snippets/branch-and-bound-sig-scheme.cpp"
```

and the functions of [`BranchAndBoundScheme.h`][BranchAndBoundScheme.h] are
declared as follows (without their bodies; the template head of
`parallel_branch_and_bound()` has the problem type `P` and, as its second
parameter, the executor):

```cpp
[[nodiscard]] inline std::string_view bb_scheme_name( BBScheme s );
[[nodiscard]] inline BBScheme bb_scheme( std::string_view name );
[[nodiscard]] BBSolution< typename P::node_type , bb_value_t< P > >
parallel_branch_and_bound( const P & problem , BBScheme s ,
                           const BasicParallelBBOptions< bb_value_t< P > > &
                             o = {} ,
                           std::optional< std::vector< BBLeaf<
                             typename P::node_type , bb_value_t< P > > > >
                             seeds = std::nullopt ,
                           BBFeed< typename P::node_type ,
                                   bb_value_t< P > > * feed = nullptr ,
                           Observer * obs = nullptr ,
                           Executor * ex = nullptr );
```

where the feed, the observer and the executor, if given, are those of the
search of the scheme ([§13.24](#sec-13-24) and [Chapter
8](08-shared-memory.md#ch-8)); an executor lent to many searches starts its
threads once (the last argument since the next release). Since the next
release, the executor also runs the racers of a race
([§13.16](#sec-13-16)), and it must have at least as many threads as the
workers of the scheme (none for `sequential`) and as the settings of the race,
since a worker that waits for the others would otherwise wait for a thread
that never comes: with fewer, the call throws `std::invalid_argument` before
any search starts, as `run_astar_scheme()` does
([§2.16](02-best-first.md#sec-2-16)). The incremental search of
[§13.12](#sec-13-12) passes the executor of its `set_executor()` to its
searches, so that its repairs, its races and its searches share one set of
threads. The test `bb-executor-thread` (with `bb-executor-openmp` and
`bb-executor-fastflow`) lends one executor of 4 threads to 100 searches, half
of them after a race, and to 100 solves of two incremental searches after
random changes of a knapsack, and checks that each gives the optimum of the
same search on threads of its own, and the same counts, bound and node with the
deterministic rounds and no race; it also checks that an executor of 2 threads
is refused for 4 workers and for a race of 3 settings.

Thus, a program built on the library gets each new scheme with no change of its
code. We take the following example from the case `manual` of the tester, which
the build compiles and runs (`ctest -R PBeFS.manual`). It solves a knapsack
`kp` of 50 items by the sequential search `s`, with the options `o`, and by the
scheme `sch` read from its name, with the parallel options `po` and 4 workers.
It also shows that an unknown name is refused, and the case then checks both
solutions against the dynamic program.

```cpp
--8<-- "snippets/branch-and-bound-usage.cpp"
```

In order, the names are `sequential`, `shared`, `distributed`, `deterministic`,
`selfsplit`, `stealing`, `multiqueue`, and the four rules of the skeletons of
[§13.15](#sec-13-15), `depthbounded`, `budget`, `stackstealing` and `ordered`,
and `affinity` ([§13.24](#sec-13-24)). An unknown name throws `std::invalid_argument`, and so does `multiqueue` when
the values are not atomic with no lock. When the options list the settings of a
race ([§13.16](#sec-13-16)), `parallel_branch_and_bound()` runs the race first
and then goes on by the scheme of the call from the leaves of the winner.
`with_scheme( problem , s , o , k )` builds the search of the scheme and calls
`k` on it, so that the caller may give it an observer, an executor or a feed
before it solves; `parallel_branch_and_bound()` is written on it, and so are
`search_by_name()` and `run_by_name()` of [§1.6](01-introduction.md#sec-1-6),
which take the scheme by its name and the options from a file of parameters.

However, the farm, the search over MPI, the hubs of [§13.18](#sec-13-18) and
the intervals of [§13.19](#sec-13-19) are not among the named schemes, and we
use them by their classes, i.e., `FarmBranchAndBound< P , Executor >( problem ,
options )`, `MPIBranchAndBoundSearch< P >( problem , options , comm )`,
`MPIHubBranchAndBoundSearch< P >( problem , options , hub , comm )` and
`IntervalBranchAndBound< P , Executor >( problem , options )`, whose method
`solve()` returns the solution. In each parallel search on threads the executor
(the pool of C++ threads, OpenMP or FastFlow) is the second template parameter,
and `set_executor()` gives a search an executor that outlives it, while without
one each search builds a pool.

## 13.11 Reoptimization {#sec-13-11}

When the data of the problem change in a way that leaves the branching valid
(e.g., a restriction of the feasible region, or a change of the objective that
the nodes do not store), the tree explored by a previous search need not be
built again. In fact, its leaves cover the subtrees of the nodes that the
search started from, and a new search can start from them. With
`keep_frontier`, the `BBSolution` holds these leaves, each with its bound (in
the sense of the problem), its depth and its kind. For this purpose, the
overload `solve( seeds )` of each search (and `branch_and_bound( p , seeds ,
options )`) starts from any set of such nodes instead of the root, each of them
being an open node that is evaluated only when it is extracted. [Figure
13.14](#fig-13-14) shows the simplest use, in which a search stopped by a node
limit is resumed from its open leaves, together with its incumbent.

![Figure 13.14. Resuming a search from its leaves. (a) The
best-first search of the example stopped by a node limit of 3: the
open leaves 0, 10 and 110, with their inherited bound 16.29, give the
bound 16.29 and the gap 4.29. (b) A search started from these leaves
with the incumbent 12 evaluates 110, 10, where it finds 15, and 0, then
prunes the child 1100 of 110 with the open nodes, and ends with the gap
0, as the search of [Figure 13.1](#fig-13-1)
did.](../figures/branch-and-bound-frontier.svg){#fig-13-14}

<a id="prop-13-24"></a>**Proposition 13.24** (Reoptimization). Let
$L$ be the leaves of a search from $R$ with `keep_frontier`. (i) Every
element of $X(R)$ belongs to $X(l)$ for some $l \in L$. (ii) If the
problem changes to $X'$ and $v'$, with (A2) to (A4) holding for it,
with the children generated by the previous search still covering the
new subset of their parent (A1), with the subsets of the nodes
$X'(n) \subseteq X(n)$, and with
$v' = v$, then a search from the non-infeasible leaves of $L$, with
their bounds, solves the new problem over $X'(R)$ in the sense of
[Theorems 13.5](#thm-13-5) and [13.6](#thm-13-6). (iii) If instead
$X'(n) \supseteq X(n)$, or $v' \ne v$, the same holds when each leaf,
the infeasible ones included, is given back with an unknown bound
($-\infty$ in the minimization), or with a bound that the caller knows
to be valid for the new problem.

*Proof.* Part (i) is the covering shown in the proof of [Theorem
13.6](#thm-13-6). (ii) The bound of a leaf was a bound of $X(l)$ for $v$, and
hence of $X'(l) \subseteq X(l)$; an infeasible leaf has $X'(l) \subseteq X(l) =
\emptyset$. Hence, the seeds cover $X'(R)$ with valid bounds (the covering
follows, as in (i), from (A1) applied to the nodes that the previous search
branched); hence, the proofs of [Lemma 13.4](#lem-13-4) and of the theorems
apply with the seeds in place of $R$. (iii) An unknown bound is valid for any
problem. Also, the seeds cover $X'(R)$ by the same argument, since (A1) for the
new subsets is again assumed of the children that the previous search generated
(all the leaves, the infeasible ones included, are given back). $\square$

We leave to the caller the choice of which leaves are given back, and with
which bounds, since only the caller knows what has changed. After a restriction
of the region the bounds of the pruned leaves remain valid, and the infeasible
leaves need not be explored again; after an enlargement, instead, the
infeasible leaves have to be given back with an unknown bound. After a change
of the objective all of them have to be given back with an unknown bound,
unless one can correct the old ones (say, by a bound on the change of the
objective over the node). A search stopped by a limit is resumed by giving back
its open leaves together with its incumbent (cf. [Figure 13.14](#fig-13-14)).
The bound of the new `BBSolution` is that of the subtrees of the seeds, and the
caller combines it with the bounds of the leaves that it leaves out.

We check three uses on the knapsack in the test `bb` and in the parallel tests.
First, the leaves of a search carried out to the end bound the optimum and
solve the knapsack of three quarters of the capacity. Second, with
`explicit_children`, the leaves of the smaller knapsack, the infeasible ones
among them, solve the original one again. (Without `explicit_children` the
child that takes an item that did not fit is never generated, and (A1) fails
for the larger capacity.) Third, the open leaves of a search stopped by a node
limit end it.

In the parallel searches each worker collects its leaves, which are merged at
the end, and the seeds go to their owners as the children do. Over MPI each
process keeps the leaves that it owns and starts from its seeds, which avoids
sending them across the processes. We remark that in a tree where each inner
node has two children the leaves are one more than the inner nodes. Keeping
them may therefore take (typically) much more memory than the open nodes, and
for this reason `keep_frontier` is off by default.

## 13.12 Incremental reoptimization {#sec-13-12}

The rule of [§13.11](#sec-13-11) is applied by the caller to the whole tree:
after a restriction of the region all the leaves keep their bounds, and after
any other change all of them are given back with an unknown bound. This is
correct, but it (possibly) throws away what the previous search learned on the
subtrees that the change does not touch, which are usually most of them when
the change concerns a few variables or a few constraints. We now refine the
rule leaf by leaf, much as the incremental searches of graphs such as
LPA$^*$ [[54]](Z-bibliography.md#ref-54) refine a search from scratch. The
caller reports each change of the data as a *typed modification*, i.e., an
event whose type gives what happened to the subsets and to the objective and
whose content gives which nodes may be concerned. In turn,
`IncrementalBranchAndBound` (in
[`IncrementalBranchAndBound.h`][IncrementalBranchAndBound.h]) keeps the leaves
of its searches, repairs each of them by the events, and searches again only
the subtrees that the repair reopens. Since the library does not know the
nodes, the events carry tests and corrections that the caller writes on its
nodes; hence, the translation of a change of the caller's model into events is
left to the caller (as an example, [§13.20](#sec-13-20) gives the one of the
knapsack, of the clique and of the flowshop).

### The events

Let the problem change from $X$ and $v$ to $X'$ and $v'$, where $X(n)$ and
$X'(n)$ are the subsets of the node $n$ before and after the change. Each
event of [`BBModifications.h`][BBModifications.h] but the last three carries a
test `affects(n)`, true if the subset of $n$ may be concerned (an empty test is
true everywhere). Also, each of them comes with one hypothesis on the change,
which the caller guarantees:

* (M1) `BBRegionRestricted`: $X'(n) \subseteq X(n)$ for each node, with
  equality where `affects(n)` is false, and $v' = v$;
* (M2) `BBRegionEnlarged`: $X'(n) \supseteq X(n)$ for each node, with
  equality where `affects(n)` is false, and $v' = v$; its optional
  `bound(n, b)` returns a bound of $X'(n)$ from the bound $b$ that the tree
  holds for $n$, or nothing;
* (M3) `BBObjectiveChanged`: $X' = X$, $v' = v$ on $X(n)$ where `affects(n)`
  is false, and its optional `correction(n)` returns a $\delta$ with $v'(x)
  \ge v(x) + \delta$ for each $x \in X(n)$ (in the minimization), or nothing;
* (M4) `BBBoundsInvalidated`: $X'(n) = X(n)$ and $v' = v$ on $X(n)$ where
  `affects(n)` is false; what was learned of the affected subtrees is to be
  forgotten (e.g., because the caller changed its relaxation, or does not
  know what changed there);
* `BBIncumbentInvalidated` and `BBIncumbentRevalued`: the incumbent is no
  longer feasible, or it is still feasible with the value given;
* `BBNodesUpdated`: the data that the nodes store changed, and `update(n)`
  brings $n$ up to date (e.g., the sum of the profits taken, or the
  completion times of a partial sequence).

We remark that `affects`, `bound` and `correction` are called at the next
search, after all the changes of the batch, while each states a fact about
the change of its own event, i.e., between the problem before it and the
problem after it. Hence, they must read only values captured when the event is
built, never the data of the problem as they are at the search: e.g., a bound
of (M2) that read the profits of the knapsack would see those of a later
(M3), and the sum of two corrections of (M3) that read the same data would
count the second change twice. The library cannot check this, since a
callable does not tell what it reads; the events of its problems capture
their data by value (the capacities, the profits, the change of a profit),
and the batches of two random changes of the test `bb-inc` check them against
a search from the root. Only `update(n)` of `BBNodesUpdated` reads the data of
the problem as they are, since it brings a node up to date with them.

As in [§13.11](#sec-13-11), we assume that the children generated by the
previous searches cover the new subsets of their parents ((A1) for $X'$). This
holds with no further assumption after (M1), (M3) and (M4) when $X'(n) = X(n)
\cap X'$ and (A1) holds for $X$, while it is a real condition after (M2): the
knapsack satisfies it only with `explicit_children`, and the clique (whose
nodes store their candidates) never. We remark that (A1) has to hold in its
strict form: a search from the root also tolerates children that leave out
the element whose value the evaluation of their parent gives, since that
value is offered to the incumbent, but the kept tree does not hold the
branched nodes, and such an element would be lost. The children of the
clique leave out the clique $C$ of their parent; hence, the clique is
searched incrementally with `strict_children`, which adds $C$ alone as the
last child (always pruned when generated, since its estimate $|C|$ is a value
already offered). Furthermore, the evaluation and the branching have to
satisfy (A2) to (A4) for the new problem at each node of the kept tree,
including nodes that the new problem would never generate (e.g., the clique
reports infeasible a node whose vertices are no longer a clique). Each leaf
$l$ of the kept tree has a bound $\beta(l)$, a kind ([§13.4](#sec-13-4)) and
possibly a feasible value $\nu(l)$, i.e., the value of an element of $X(l)$
that its evaluation found (the member `value` of `BBLeaf`). A feasible leaf
with no child keeps its value as its bound, which (A3) makes valid. [Table
13.2](#sec-13-12) gives the rule of each event on a leaf that it affects, in
the minimization and with $-\infty$ as the unknown bound; a leaf that is not
affected keeps its bound, its kind and its value. The incumbent $z$, with the
node at which it was found, is dropped by (M1) and (M3) if they affect that
node, by (M4) if it affects that node, and by `BBIncumbentInvalidated`, and
`BBIncumbentRevalued` sets it again (e.g., after an (M4) that only changed the
relaxation, which leaves the incumbent feasible with its value).

**Table 13.2.** The rule of each event on an affected leaf $l$: its bound,
whether an infeasible leaf stays closed, and its feasible value.

| event | $\beta(l)$ | infeasible $l$ | $\nu(l)$ |
|---|---|---|---|
| (M1) restricted | kept | stays closed | dropped |
| (M2) enlarged | `bound(l, β(l))`, or $-\infty$ | reopened | kept |
| (M3) objective | $\beta(l) + \delta(l)$, or $-\infty$ | stays closed | dropped |
| (M4) invalidated | $-\infty$ | reopened | dropped |

<a id="prop-13-25"></a>**Proposition 13.25** (The rules of the events).
Assume that before an event each leaf $l$ satisfies (i) $\beta(l) \le v(x)$
for each $x \in X(l)$, (ii) $X(l) = \emptyset$ if $l$ is infeasible, and (iii)
$\nu(l) = v(x)$ for some $x \in X(l)$ if $\nu(l)$ is finite, and that the
incumbent $z$, if finite, is the value $v(x)$ of some $x \in X$. Then, under
the hypothesis of the event, the leaves after the rule of Table 13.2 satisfy
(i) to (iii) for $X'$ and $v'$, and so does the incumbent.

*Proof.* A leaf that the event does not affect has $X'(l) = X(l)$ and $v' = v$
on it, and keeps (i) to (iii); we therefore consider an affected leaf. Under
(M1), $X'(l) \subseteq X(l)$ and $v' = v$ give (i) and (ii) as in part (ii) of
[Proposition 13.24](#prop-13-24), while (iii) is not claimed (the value is
dropped). Under (M2), the bound is either one that the caller states valid or
$-\infty$, and the infeasible leaf is reopened; hence, (i) and (ii) hold
trivially. Also, the element $x$ of (iii) is in $X(l) \subseteq X'(l)$, and
$v'(x) = v(x)$. Under (M3), $X'(l) = X(l)$ keeps (ii), and $v'(x) \ge v(x) +
\delta(l) \ge \beta(l) + \delta(l)$ for each $x \in X(l)$ gives (i). Under
(M4), (i) and (ii) hold trivially and the value is dropped. Finally, (M1),
(M3) and (M4) keep the incumbent only if they do not affect its node $n$, and
then its element is in $X'(n) = X(n)$ with the same value; (M2) keeps it since
its element stays feasible with the same value, and `BBIncumbentRevalued` is a
statement of the caller. $\square$

Note that the rules do not need the bound of a leaf to come from its
evaluation: a bound inherited from an ancestor, or an estimate, is corrected
in the same way, since (M3) is stated on the elements. The bound of (M2) is
different, since a bound of $X(l)$ gives no information on the new elements.
Thus, `bound(l, b)` is a statement on the bounds that the caller's evaluator
computes (cf. `BasicKnapsack::set_capacity()`): for the knapsack, each of them
is the fractional bound of the node or of an ancestor, which grows by at most
the extra capacity times the best ratio of the free items as long as the node
fits in the old capacity. A node that did not fit in it holds the bound of an
ancestor (e.g., a child pruned before its evaluation), which may be below the
profit of the node itself; hence, since the next release, the bound of such a
node is $-\infty$, and its leaf is searched again (before, such a leaf could
stay closed with a bound below the optimum, and the search could end at a
worse value as if it were optimal). The argument holds for the fractional
bound of Dantzig, which is concave in the capacity with slope at most the
ratio of the first free item, and not for the bound U2 of Martello and Toth
(`martello_toth`), which may rise by more: a node with one free item of weight
and profit 10 in a residual capacity 9 has U2 equal to its profit, and the
optimum of its subtree rises by 10 with one unit more. With `martello_toth`,
the bound of an enlarged node is therefore its fractional bound in the new
capacity (since the next release; before, it was raised as above, and the
leaf could stay closed below the new optimum).

The rules hold as well for a node that the dominance of a
`DominatingBranchAndBound` discarded ([§13.25](#sec-13-25)): it is kept as a
pruned leaf with its own bound, which satisfies (i), although that bound may
beat the incumbent, since the node was cut because another one covers it and
not because of its bound. The dominance is a property of the problem, which
an event may break (the dominating subtree may lose its elements under (M1),
or another objective may favor the dominated one under (M3)); hence, the
repair never relies on it, and tests each leaf by its bound alone against the
new incumbent, so that a dominated leaf whose bound may still beat it is
searched again, and the new search applies the dominance only among its own
nodes, under (D1) to (D3) for the new problem. Of course, such a leaf is
searched again at every repair, even after a batch with no event, which is the
price of not relying on the dominance across a change.

### The batch

The events reported between two searches form a *batch*, which acts on each
leaf as their composition in the order in which they were reported. In fact,
each rule of Table 13.2 maps leaves satisfying (i) to (iii) for one problem
into leaves satisfying them for the next, and hence so does any sequence of
rules. The class `BBBatch` keeps the events and computes this composition,
applying all of them to a leaf in one pass over the tree when the next search
starts. Before that, as in the combining of Ramalingam and
Reps [[144]](Z-bibliography.md#ref-144), it drops the events that a later one
makes useless and merges those that compose into one, consolidating them as
they arrive in a holder of ADS (`ADS::mod::Pending`, the key of a
`BBObjectiveChanged` of all the nodes with a constant `shift`, or with neither
a shift nor a correction, being the run of such events it belongs to, and a
`BBBoundsInvalidated` of all the nodes dropping, when it arrives, the
restrictions, enlargements, changes of the objective and invalidations told
before it); a change of the objective with a correction of each node and no
shift (the knapsack) is kept as it is. The event merged from a run is valid
for their composition, as Proposition 13.26 below requires: its shift is the
sum of theirs, with no allocation, when all of them have one, and otherwise it
has no bound on the change, as the event of the run that has none (since the
next release; before, it kept the correction of the first event of the run,
so that a leaf could keep a bound raised by a change that has no bound). The
events act on a leaf in the order in which
they were told, since some pairs do not commute under the rules of `BBBatch`:
a change of the objective and an enlargement (the correction $\delta$ holds on
the region for which it was given, and the bound of the enlarged region is
computed from the bound the tree holds, so that the two orders agree only when
the bound is additive), two enlargements (the second reads the bound written
by the first), a revaluation of the incumbent with a restriction, a change of
the objective, an invalidation of the incumbent or another revaluation (the
incumbent is a single item, and the last writer wins), and an update of the
data of the nodes with any event whose tests or callables read them. A
restriction and an enlargement, on the contrary, commute under these rules,
since the first only drops the value of a leaf and the second only moves its
bound and reopens it, although the regions restricted and then enlarged are
not those enlarged and then restricted. Hence the order of ADS by role (the
erasures first, then the changes, then the insertions, for an observer that
asks for it) is not used: it would move an invalidation of the incumbent
before a revaluation told earlier, and a change of the objective before an
enlargement told earlier.

Each event has the static effects and role of the events of ADS and its class
for a search ([`ModelEvents.h`][ModelEvents.h], section 6.8), read from Table
13.2: `BBRegionRestricted` keeps the bounds and may drop the incumbent, a
`BBRegionEnlarged` may drop the bounds, a `BBBoundsInvalidated` forgets them
and may drop the incumbent, the events of the incumbent keep the bounds, and
`BBNodesUpdated` changes only data. A `BBObjectiveChanged` carries the
direction of the change when the problem knows it (`dir`,
`ADS::mod::effect::up` when no value falls, `down` when none rises, both by
default), and its class follows from it and from the sense
([`search_effects_of()`][ModelEvents.h]): a rise keeps the bounds of a
minimization, since $v' \ge v$ on every subset, and may drop its incumbent,
and a fall does the same in a maximization; the knapsack and the flowshop
give the direction of each change of a profit or of a time. Hence
`BBBatch::restricting()`, the case (ii) of [Proposition 13.24](#prop-13-24)
extended to the changes of the objective that keep the bounds, is a batch
none of whose events may drop the bounds, known in $O(1)$ from the union of
the classes of the events told; with `BBRepair::per_batch`, such a batch keeps
the bounds and the infeasible leaves, and drops the values of the leaves if it
changes the objective. Their list is
`BBModifications< Node , V >`, and `BBModification` is its variant. A problem
may hold a subject of ADS of that list, as the domains of section 6.8 do:
`BasicKnapsack< V , Obs >`, `BasicMaxClique< Obs >` and `BasicFlowshop< Obs >`
(of which `Knapsack`, `MaxClique` and `Flowshop` are the instances without
observers, at no cost) tell the events that their setters return to the
observers of `subject()`, and `IncrementalBranchAndBound` is such an observer
(`kp.subject().attach( inc )`), with an `on()` for each event that never
throws (the kept tree is dropped, and the next search is from the root, if an
event cannot be kept). The list ends with `ADS::mod::Rebuilt`, the change of
anything: `on( Rebuilt )` drops the kept tree and the events told, so that
the next `solve()` searches from the root, and `restart()` is a shorthand for
it. A setter builds its events only if it returns them (its last argument,
`returned`, true by default) or if an observer of `subject()` wants them, so
that with neither it changes the data and nothing else. Since the incumbent
follows each event as it is
reported, a batch of ADS hands these events over as they were told, and
`BBBatch` coalesces them.

<a id="prop-13-26"></a>**Proposition 13.26** (The coalescing). A
`BBBoundsInvalidated` of all the nodes may drop the events (M1) to (M4)
reported before it, and two `BBObjectiveChanged` of all the nodes reported one
after the other may become one whose correction is the sum of theirs (none if
either has none), without changing the leaves after the batch nor the
incumbent.

*Proof.* A `BBBoundsInvalidated` of all the nodes sets all the bounds to
$-\infty$, reopens the infeasible leaves and drops their values, whatever the
events before it did to them; the updates of the nodes are not dropped, and
the incumbent is updated as each event is reported, before any coalescing. For
the second part, one has $v''(x) \ge v'(x) + \delta_2(l) \ge v(x) +
\delta_1(l) + \delta_2(l)$ on $X(l)$, and a missing correction gives $-\infty$
in both orders. $\square$

### The re-solve

We give the repair and the search that follows as Algorithm 13.15, with the
procedure PRUNABLE of Algorithm 13.3.

**Algorithm 13.15** (The incremental re-solve).

```text
 1  procedure RESOLVE(B)         ▷ B: the events reported since the last search
 2     (z₀, n₀) ← the incumbent that the events of B leave
 3     in parallel, on each worker i = 0, ..., p − 1 do
 4        for each leaf l of the part i of T do
 5           apply the events of B to l, in their order   ▷ Table 13.2
 6           if ν(l) < z₀ then (z₀, n₀) ← (ν(l), l)       ▷ reduced at the end
 7     in parallel, on each worker i = 0, ..., p − 1 do
 8        for each leaf l of the part i of T do
 9           if l is infeasible or PRUNABLE(β(l)) with z₀ then C ← C ∪ {l}
10           else S ← S ∪ {l}
11     if |S| > ρ E then S ← {root};  C ← ∅          ▷ the restart
12     s ← the search of the scheme from S, with the incumbent z₀
13     T ← C ∪ the leaves of s;  if S = {root} then E ← its evaluations
14     (z, n) ← the incumbent of s if it improved on z₀, else (z₀, n₀)
15     return z, n and the bound min(z, the least bound of s and of C)
            (an infeasible leaf of C counting with the bound +∞)
```

The first call of `solve()` searches from the root, with the incumbent of the
options if any, and keeps its leaves as $T$; each later call runs Algorithm
13.15 on the events reported by `on()` since the previous one. Line 6 is the
reason for keeping the feasible values. In fact, when the incumbent is
dropped, the best value of the leaves that the batch does not affect is a
feasible value of the new problem (by part (iii) of [Proposition
13.25](#prop-13-25)), from which the search then starts at no cost. A leaf of
$C$ (line 9) is never evaluated, while those of $S$ are evaluated unless an
incumbent found meanwhile prunes them when they are extracted. In particular,
a leaf whose bound is unknown is always evaluated, and many such leaves (e.g.,
after a change of the objective with no correction) may cost more than a
search from the root, which (possibly) prunes large subtrees by the bounds of
their ancestors. For this reason, line 11 restarts from the root, with the
incumbent $z_0$, when $S$ has more leaves than $\rho$ times the nodes $E$
evaluated by the last search from the root ($\rho$ is set by `set_restart()`,
1 by default, and 0 never restarts), much as an incremental search of a graph
falls back to a search from scratch when "too much" changes. The test of
line 11 is that of a recompute policy of ADS (the concept `ADS::ReoptPolicy`),
by default `ADS::EffectsPolicy< BBRestartPolicy >`, which decides as
`BBRestartPolicy`, whose events are the leaves of $S$ and whose size is $E$;
its statistics also carry the union of the effects of ADS of the batch and
their counts by effect (`BBBatch::effects()` and `by_effect()`, which the batch
keeps together with the classes of its events for a search in an
`ADS::mod::ClassSummary`), from which a policy may decide in $O(1)$, and
`set_policy()` replaces it. We remark that
the test is (arguably) a rather crude guess, since neither cost is known in
advance. Also, `repair_stats()` gives the counters of the last repair
(`BBRepairStats`: the leaves given back, kept closed, corrected, made unknown
and reopened, the events merged, and whether the search restarted), and
`leaves()` the leaves of the kept tree as the last `solve()` left them, with
their bounds and values in the sense of a minimization, e.g., to draw the
subtrees that survive a change (the notebook search-knapsack of
[§1.6](01-introduction.md#sec-1-6) does).

With `BBRepair::per_batch`, line 5 is instead the rule of [Proposition
13.24](#prop-13-24) on all the leaves at once (all the bounds and the
infeasible leaves kept after a batch of restrictions, all forgotten
otherwise), and lines 6 and 11 are skipped, as a caller of `solve( seeds )`
would do by hand. The
two repairs are compared by `BranchAndBoundBench --changes`, which counts the
nodes evaluated by each of them and by a search from the root after each batch
of random changes. We now prove that the re-solve returns what a search from
the root of the new problem would return.

<a id="thm-13-27"></a>**Theorem 13.27** (The incremental re-solve). Let the
kept tree $T$ satisfy (i) to (iii) of [Proposition 13.25](#prop-13-25) with
its subsets covering $X(R)$, let the hypotheses of the events of $B$ hold,
together with (A1) for the children generated by the previous searches and
(A2) to (A4) for the new problem, and let $\tau_r \le 1$. If no limit stops
it, Algorithm 13.15 returns either $z < +\infty$ with

$$
z - z'^* \le \max \{ \tau_a, \; \tau_r |z| \} ,
$$

where $z'^* = \min \{ v'(x) : x \in X'(R) \}$, or $z = +\infty$ and $X'(R) =
\emptyset$. Whatever the status, its bound is at most $z'^*$, and the new $T$
satisfies the same hypotheses for the next batch. In particular, with zero
tolerances and no limit, the value and the bound returned are $z'^*$, i.e.,
those of a search from the root of the new problem ([Theorem 13.5](#thm-13-5)).

*Proof.* By [Proposition 13.25](#prop-13-25), applied event by event, the
leaves after line 5 satisfy (i) to (iii) for $X'$ and $v'$, and so does the
incumbent of line 2; hence, $z_0$ and $n_0$ after line 6 are a feasible value
of the new problem and its node (or $+\infty$). By (A1) for the new subsets,
the leaves of $T$ cover $X'(R)$, as in part (i) of [Proposition
13.24](#prop-13-24). Each leaf of $C$ has $X'(l) = \emptyset$ or $\beta(l) \ge
\theta(z_0) \ge \theta(z)$, since $z \le z_0$ and $\theta$ is nondecreasing
([Lemma 13.3](#lem-13-3)); therefore, no element of $X'(l)$ is below
$\theta(z)$. After a restart at line 11 the claims are those of [Theorems
13.5](#thm-13-5) and [13.6](#thm-13-6) for the new problem with a feasible
initial incumbent. Otherwise, the search of line 12 starts from $S$ with valid
bounds and a feasible incumbent, and the same theorems, with $S$ in place of
$R$, give that no element of $X'(S)$ is below $\theta(z)$ when no limit stops
it, and that $\min \{ z, \text{the least bound of the leaves of } s \} \le
\min \{ v'(x) : x \in X'(S) \}$ in any case (for a parallel scheme, the same
follows from its correctness theorem in [§13.8](#sec-13-8)
or [§13.9](#sec-13-9)). Since $X'(R) \subseteq X'(S) \cup \bigcup_{l \in C}
X'(l)$, both claims follow, and $z$ is the value of an element of $X'(R)$,
found or kept. As for the new $T$, the leaves of $C$ keep (i) to (iii), and
those of $s$ satisfy (i) and (ii) by (A2) and (A3) and (iii) since a value
recorded at a leaf is that of its evaluation; also, they cover $X'(R)$, since
the leaves of $s$ cover $X'(S)$ (as in the proof of [Theorem
13.6](#thm-13-6)). With zero tolerances, $z - z'^* \le 0$ and $z \ge z'^*$
give $z = z'^*$. Finally, the bound is at most $z'^*$, and at least $z$ since
each leaf left by the search has a bound at least $\theta(z) = z$; hence, it
is $z'^*$ too. $\square$

We remark that the theorem compares the value and the bound, not the node:
when several elements are optimal, the incremental search may return another
one than the search from the root. Also, its node may be one kept from a
previous search, whose solution (e.g., the greedy completion of the knapsack)
the caller has to read in the data of that search. Furthermore, one cannot
expect the nodes evaluated to be always fewer: the theorem only
guarantees that no node outside the subtrees of $S$ is evaluated, while the
search from $S$ may, with a weaker starting incumbent, evaluate nodes that a
search from the root (with a good incumbent found early) would prune.

We check the theorem in the test `bb-inc` on sequences of batches of random
changes of the knapsack (capacities lowered and raised, profits changed within
the order of the ratios, with values of type `double` and `long`, with a
tolerance, and with bounds and incumbent forgotten), of the clique (with
`strict_children`, edges removed, the incumbent revalued when its vertices are
still a clique, and the complete graph of 6 vertices with all its edges but
one removed, whose answer is the clique of a branched node without
`strict_children`) and of the flowshop (times changed, the bounds corrected
and the incumbent revalued).
The test runs both repairs, the first with and without the restart, and the
selections best-first, depth-first and plunging; it also checks that a batch
with no event leaves all the leaves closed, i.e., that the re-solve then
evaluates no node.

### The parallel re-solve

In the parallel re-solve, the two passes of Algorithm 13.15 over $T$ are split
among the $p$ workers of `threads`, in contiguous parts (lines 3 and 7), and
the least value of line 6 is reduced at the end of the first pass. Hence, the
tests and the corrections of the events are called by several workers at the
same time, on different nodes, which they must allow. At line 12, the search
is that of the scheme given to the constructor, any of those of
[§13.10](#sec-13-10): it distributes the seeds as it distributes the nodes of
$R$ (the distributed queues by the hash of each node, the work stealing
round-robin), and it collects the leaves of all its workers. The proof of
[Theorem 13.27](#thm-13-27) uses of the search only its correctness theorem,
and therefore holds for each scheme. The test `bb-inc-thread`, with
`bb-inc-openmp` and `bb-inc-fastflow` on the other runtimes, runs the
sequences above with the distributed queues, the work stealing, the shared
queue and the deterministic rounds, on 2 and 4 workers.

Over the distributed queues, the children and the seeds travel through the
bounded mesh of channels of the mailbox, where a push may be refused while the
receiver does not run, the rest of the batch staying in the outbox of the
sender (as for HDA$^*$ in [Chapter 9](09-hash-distributed.md#ch-9)). The
receiver drains its inbox into its queue at each turn of its loop, and on that
side no node waits behind worse ones. However, with more workers than cores, a
sender may go on evaluating nodes of its queue that are worse than those held
in its outboxes, and the outboxes may grow while the receiver waits for a
core. This changes the order of the evaluations, not their correctness, and
the incumbent (typically) limits the damage once it is close to the optimum;
until then, the outboxes are bounded only by the size of the tree.

> **Status — planned.** The distributed queues do not hold a worker whose
> outboxes keep messages refused by a full channel; with more workers than
> cores they may therefore evaluate nodes that such a hold would leave for
> later, and keep more nodes in the outboxes.

The signatures of the repair:

```cpp
--8<-- "snippets/branch-and-bound-sig-incremental.cpp"
```

## 13.13 The interface for a branch-and-bound solver {#sec-13-13}

A B&B solver built on a modeling system (e.g., for Mixed-Integer Linear
Programs) would provide a problem whose `node_type` is the list of the
branching decisions from the root (e.g., the bounds changed on the variables),
which is usually "small" and hence "cheap" to copy and to send. Its
`make_worker( i )` would return an object holding a copy of the model and of
the solver of the relaxation. In such a worker, the method `evaluate` applies
the decisions of the node to its model and solves the relaxation; possibly, it
undoes only the decisions that differ from the previous node, which (hopefully)
makes a dive "cheap". It returns the value of the relaxation as the bound, its
infeasibility, and the same value as a feasible one if the solution is
integral. Its `branch` chooses a fractional variable in the solution stored in
the node, and gives the two children with the bound of the parent as their
estimate.

Its `cutoff( z )` should keep the incumbent value (and pass it to the solver of
the relaxation as an objective limit), and its `evaluate` should return as
feasible only the values found at the node, keeping the solution in the node;
then the outcome is that of the scheme it runs, whichever it is. In particular,
the deterministic rounds and the SelfSplit then give a solver whose runs can be
repeated exactly, under the conditions of [Theorem 13.18](#thm-13-18) and
[Theorem 13.23](#thm-13-23); however, a warm start from the previous node of
the worker satisfies them only in their weaker form, in which the outcome
depends on $p$. Such a solver calls `parallel_branch_and_bound()` with the name
of a scheme typically read from its parameters, (cf. [§13.10](#sec-13-10)), and
reads the incumbent, its node, the bound and the gap from the `BBSolution`. In
the options it gives the selection, the tolerances, the initial incumbent and
the callback, and, for the parallel searches, also the number of workers, the
batch, the nodes of a round and those of the split. We check this interface in
the test `bb-cutoff`, with workers that fence the nodes by the incumbent they
receive.

## 13.14 Lazy children, indexed children and the modes {#sec-13-14}

We now treat the parts of the layer that extend the core of the previous
sections. They are the children given one at a time and the modes of the
search (this section), the depth-first skeletons ([§13.15](#sec-13-15)),
the racing ramp-up ([§13.16](#sec-13-16)) and the checkpoints
([§13.17](#sec-13-17)). Then come the master, the hubs and the workers
over MPI ([§13.18](#sec-13-18)), the work stealing of intervals of leaves
([§13.19](#sec-13-19)) and the example problems that exercise them
([§13.20](#sec-13-20)). Their benchmark, notes and exercises are in
[§13.21](#sec-13-21), [§13.22](#sec-13-22) and [§13.23](#sec-13-23),
with those of the core.

### The children one at a time

As we have seen in [§13.1](#sec-13-1), the method `branch( n , sink )` gives
all the children of a node at once, which suits the searches that keep a queue,
since each child that survives the test of line 26 of Algorithm 13.3 is pushed
anyway. A depth-first search, instead, visits the children of a node one at a
time, and it often abandons the rest of them (e.g., when the children come by
increasing estimate and the first one pruned makes the others prunable too).
Building the children that it never visits is then wasted work, which in some
problems (the cliques of [§13.20](#sec-13-20) among them) is often most of the
work of a branching. Hence, the evaluator may give the method `children( n )`
in place of, or besides, `branch( n , sink )`. This method returns a *cursor*,
i.e., a model of the concept `BBCursor`, whose `next()` gives the next child of
the evaluated node `n` with its estimate, as a `BBChild`, or nothing when there
is no more. The child and the cursor are the following
([`BranchAndBound.h:253`][BranchAndBound.h:253] and
[`BranchAndBound.h:295`][BranchAndBound.h:295]):

```cpp
--8<-- "snippets/branch-and-bound-sig-child.cpp"
```

```cpp
--8<-- "snippets/branch-and-bound-sig-cursor.cpp"
```

The concept `BBEvaluator` of [§13.1](#sec-13-1) accepts an evaluator that
gives either method, and two refinements of it name the evaluators that
give the optional ones ([`BranchAndBound.h:380`][BranchAndBound.h:380]
and [`BranchAndBound.h:389`][BranchAndBound.h:389]):

```cpp
--8<-- "snippets/branch-and-bound-sig-lazy.cpp"
```

A `LazyBBEvaluator` gives `children( n )`; an `IndexedBBEvaluator` gives
`child( n , k )`, i.e., the child $k$ (counted from 0) of `n` built without the
evaluation of `n`, or nothing if `n` has fewer children. This method is used by
the searches that rebuild a node from the path of the choices that lead to it
([§13.15](#sec-13-15)) or from its interval of leaves ([§13.19](#sec-13-19)),
and it requires that the children of a node come in an order that depends only
on the node, and that `child( n , k )` give the $k$-th of them in that order.
When the problem has no `make_worker( i )`, the problem is the evaluator of
each worker, and it gives each of these methods that it declares.

Each problem runs on each search, whichever methods its evaluator gives, since
the searches that take all the children at once call `branch( n , sink )` when
the evaluator has it, and otherwise they read the cursor of `children( n )` to
its end (`detail::bb_branch()`). Conversely, the skeletons of
[§13.15](#sec-13-15) take the children one at a time: they use the cursor of
`children( n )` when the evaluator gives it, and otherwise a cursor on a vector
filled by `branch( n , sink )` (`detail::bb_children()`). The skeletons draw a
benefit from the lazy children, since they may stop reading a cursor before its
end, and so do the sequential search, the shared queue, the work stealing and
the affinity with the option `lazy_children` described below; in the other
searches a lazy evaluator builds all the children as an eager one does. Note
that the cursor of a frame of a skeleton may refer to its node, which does not
move while the frame exists (the cursor of `MaxClique` does so).

The option `prune_level` of `BasicBBOptions` states that the children of each
node come by their estimates, the best first, i.e., by nondecreasing estimate
in the minimization. Under this assumption a child pruned at its generation
(line 26 of Algorithm 13.3) ends its siblings. Indeed, the search marks the
rest of them as pruned without testing them, and a skeleton does not take them
from its cursor, which therefore never builds them. An exception is made with
`keep_frontier`, which keeps them as leaves: then they are built, counted as
generated and pruned, and recorded.

<a id="prop-13-28"></a>**Proposition 13.28** (The children pruned by level).
Let the estimates $e_1, e_2, \ldots$ of the children of each node be
nondecreasing in the order of the children, in the minimization, and let
$\tau_r \le 1$. If the child $m_j$ is pruned at its generation, then each later
child $m_k$, $k > j$, would be pruned at its generation too, in each of the
three modes defined below. Hence, with `prune_level` each search of the library
keeps the guarantees of its scheme, a sequential search evaluates the same
nodes and returns the same value and bound as without it, and the counter
`generated` of a skeleton is lowered by the children it does not build.

*Proof.* Let $z_j$ be the incumbent at the generation of $m_j$ and $z_k$ that
at the generation of $m_k$; since the incumbent never increases ([Lemma
13.12](#lem-13-12)), one has $z_k \le z_j$. Then the bound of $m_k$ is
$\beta(m_k) = \max \{ \beta(n), e_k \} \ge \max \{ \beta(n), e_j \} =
\beta(m_j)$. In the mode `optimize`, $\beta(m_j) \ge \theta(z_j) \ge
\theta(z_k)$ by [Lemma 13.3](#lem-13-3), and therefore $\beta(m_k) \ge
\theta(z_k)$. In the mode `enumerate`, $\beta(m_j) = +\infty$, and then so is
$\beta(m_k)$. In the mode `decide`, either the target was met by $z_j$, and
then it is met by $z_k \le z_j$, or $\beta(m_j)$ exceeds the target or is
infinite, and then so does $\beta(m_k)$. In each case the test PRUNABLE of the
mode is true for $\beta(m_k)$. A child pruned at its generation lowers only the
bound `low` of the record of the leaves (Algorithm 13.4) by its bound, which is
at least the bound of the child that started the cut; hence, `low` is unchanged
as well. $\square$

With `prune_level`, a problem whose children do not come by their estimates
may therefore get a search that misses its optimum. The library checks the
assumption only where it can, i.e., when the children of a node are built
together: with `ADS_CONTRACTS` at least 1, a child cut after the first pruned
one whose own bound would not prune it throws `ADS::contract_violation`. With
`lazy_children` the children after the cut are not built, and nothing is
checked. In the work stealing of intervals ([§13.19](#sec-13-19))
each child is built separately by `child( n , k )`, and the option has no
effect there.

### The lazy children in the sequential search

With the option `lazy_children` (since the next release) and an evaluator that
gives `children( n )`, the sequential search of [§13.3](#sec-13-3) does not
push all the children of a node at line 13 of Algorithm 13.3: it keeps in Q
only the first child of the node that survives the test of line 26, together
with the node and its cursor (`detail::BBLazyItem`), and when that child is
extracted and processed it takes the next one from the cursor, tests it against
the incumbent of that moment and pushes it, with the node, in its place. Hence,
a node branched holds one place of Q rather than one per child that survives,
and each child is tested against an incumbent not larger than that of the
eager search, so that some children are pruned at their generation rather than
at their extraction. A child stands in Q with the bound of its parent, which
bounds the children after it as well, so that the termination test of line 6
and the bound of the Solution are still those of [Theorem 13.6](#thm-13-6);
with `prune_level` it stands with its own bound, which bounds the later
children by the assumption of [Proposition 13.28](#prop-13-28), and the
children after one pruned at its generation are not built, as in the
skeletons, unless `keep_frontier` keeps them as leaves. The children left in
the cursors when the search ends are built only if the leaves are kept, and
they are then recorded with their bounds as in the eager search.

A node kept with its cursor may be larger than the children it stands for
(the node of `MaxClique` holds the coloring of its candidates), and when few of
its children survive it raises the memory rather than lowering it. Two remedies
are taken. First, when a node pushes a child, it also takes from its cursor,
ahead of time, the next child that survives (`detail::bb_lazy_next()`), and it
is kept with the child pushed only if there is one; otherwise the child stands
alone in Q with its own bound, and the node and its cursor are dropped
(`detail::bb_lazy_emit()`, whose constant `detail::bb_lazy_ahead` gives the
children taken ahead of time beyond the first, 0 in the library). The child
taken ahead of time is tested again against the incumbent when its turn comes,
and pruned then if the incumbent has improved (or if a child before it has
been pruned with `prune_level`), as it would be at its generation; only the
feasible value given with it is offered earlier. Second, an evaluated node of
`MaxClique` keeps only the vertices that give its children (the branching set
$B$ of [§13.20](#sec-13-20)), and not the pruned set, which makes most of its
coloring when the bound is that of a pruned set.

When the children of each node come by their keys (by their estimates with
best-first, which is what `prune_level` states, and always with depth-first and
breadth-first, whose keys are the depths), the eager search never extracts a
child before the one that precedes it, and the lazy search extracts the nodes
in the same order, provided that the ties are broken in the same way. To this
end, each node branched reserves 1024 places in the order of the pushes of Q
(`BBQueue::reserve()`), and its child $k$ is pushed in the place $1024 - k$ of
them, i.e., where line 13 would have pushed it at the branching; hence, the
search evaluates the same nodes as the eager one, and only the counters
`generated` and `max_open` change. The children after the 1023-rd share the
last place, and the order of the pushes, of 40 bits, lasts for $2^{30}$ nodes
branched rather than $2^{40}$ pushes, after which only the order of the ties
changes. The option is ignored with plunging, whose dive chooses among all the
children of a node, with the selection by locality, and with an evaluator that
gives only `branch( n , sink )`; the observer is told by `on_branch()` one
child if the first one survives, and none otherwise.

On the ten graphs `brock200_1` to `brock200_4`, `hamming8-4`, `keller4`,
`MANN_a27` and `p_hat300-1` to `p_hat300-3` of the DIMACS challenge, the
best-first search with `prune_level` and `lazy_children` evaluates the same
nodes as without the option, builds 7 to 96 times fewer children and keeps 17
to 280 times fewer open nodes (on `brock200_1`, 1174297 children and 391377
open nodes against 14814784 and 9608542, for 391545 nodes evaluated); without
`prune_level` the open nodes are as few, while the children built are only
1.3 to 2.0 times fewer. The depth-first search, whose queue is short anyway,
builds 6 to 96 times fewer children (693915 against 7445660 on `brock200_1`).

### The lazy children in the parallel searches

Since the next release, the option `lazy_children` is taken also by the shared
queue and the work stealing of [§13.8](#sec-13-8) and [§13.9](#sec-13-9) and by
the affinity of [§13.24](#sec-13-24), with the same exceptions as the
sequential search (plunging, the dominance and, in the shared queue, the
selection by locality); the other parallel searches ignore it. In each of the
three, a node branched is kept with its cursor (`detail::BBLazyParent`) by its
next child that survives, as long as another one is left after it, and that
child stands in a queue with the bound of the node,
and the worker that extracts the child evaluates it, branches it, and then
takes the next child from the cursor of its parent
(`detail::bb_lazy_process()`), outside of the lock in the shared queue, since
the child extracted and its parent are held by that worker alone. The dive of
[§13.7](#sec-13-7) is not used, since the deepest child is extracted next
anyway with depth-first.

The question is what a thief takes when the nodes of its victim are children
standing for the rest of their cursors. Either it splits a cursor, taking the
second half of the children left in it, or it takes whole entries, i.e., each
child with the cursor on the children after it. The first answer needs a
cursor that can be split, which `BBCursor` does not require and the cursors of
the domains of the library do not give; we take the second one, which changes
neither the frontier of the work stealing nor the steal itself. A steal moves
about half of the children of the victim, but its best one, each with the
cursor on its siblings (with a shared pointer, since the deal of the heaps
copies the nodes; a parent belongs to one entry at a time); the thief goes on
with the siblings of the children it stole, and the victim with those of the
rest. Since the bound of a child covers its siblings, the least bound of a
queue still bounds the nodes of its worker, and [Proposition
13.22](#prop-13-22) holds unchanged. In the affinity, likewise, a child handed
to the pool takes the cursor on its siblings with it. A cursor may thus be
advanced by a worker other than the one that made it, and it must not refer to
the evaluator of that worker; those of the domains of the library refer to the
problem and to the node only.

With one worker, the shared queue and the work stealing reserve the places of
the children of each node in the order of the pushes as the sequential search
does, and they evaluate the same nodes as it; the affinity reserves them in the
order of the pool under the lock, so that a child handed to the pool keeps its
place among the ties, and in the order of its own pushes with the MultiQueue,
whose ties come out in no given order. Even so, with one worker the affinity
does not evaluate the nodes of the sequential search, with or without the
option: a worker takes the least bound of its local queue if it is within the
window of the least bound it sees, before the nodes of the pool, so that among
the ties a local node is
extracted before a node of the pool pushed after it (with a window of 0, the
default, the order differs from that of the sequential search only among the
ties). On `brock200_1`, it evaluates 391536 nodes without the option and
391547 with it, against 391545.

On `brock200_1`, by best-first with `prune_level` and the coloring bound, the
three searches with one worker evaluate the nodes of the sequential search
(391545, or 391547 in the affinity) with and without the option, and the peak
of resident memory of the work stealing falls from 3.2 GB to 0.54 GB. Over five
runs with 4 workers, the work stealing evaluates 354604 to 461507 nodes without
the option and 394868 to 480943 with it, while the largest queue falls from
172810–486837 to 36319–52225 nodes and the peak (of the five runs) from 0.76 GB
to 0.22 GB; with 16 workers, the nodes evaluated range from 406258 to 514289
and from 385381 to 449974, and the peak falls from 0.36 GB to 0.16 GB. The shared
queue and the affinity, with 4 and 16 workers, evaluate 389286 to 395548 nodes
with and without the option, and their peak falls from 3.6–3.7 GB to 0.47–0.59
GB. On `p_hat500-3` with the initial clique and the bound `maxsat`, where every
search evaluates 963520 nodes (the initial clique is optimal) and about one
child of a node survives, the option would raise the memory without the two
remedies above (from 0.26 GB to 0.51 GB with one worker); with them, the peak
falls from 0.26 GB to 0.17–0.21 GB with one worker, and over five runs from
0.32–0.50 GB to 0.21–0.24 GB in the shared queue and the affinity, from 0.58 GB
to 0.25 GB in the work stealing with 4 workers and from 0.84 GB to 0.18 GB with
16. On `keller5` with the initial clique, the bound `maxsat` and 16 workers of
the work stealing, the best-first search outgrows 64 GB with and without the
option; under node limits, the peak at 16 million nodes evaluated is 24.0 GB
with the option, while the search without it fails at 48.9 GB, and at 8
million it is 10.1 GB with the option and between 6.2 GB and 47 GB (the
failure) over three runs without it. Note that these runs of `keller5` differ
from each other by the time at which the incumbent is found, which changes the
nodes kept by a factor of 4, so that they show the order of magnitude only.

### The modes

The *mode* of the options (`BBMode`,
[`BranchAndBound.h:208`][BranchAndBound.h:208]) states what the search
looks for:

```cpp
--8<-- "snippets/branch-and-bound-sig-mode.cpp"
```

In the mode `optimize`, the default, the search seeks an optimal value, as in
the previous sections. In the mode `decide` it seeks a feasible value at least
as good as the `target` of the options (any feasible value if no target is
given), and it stops as soon as it finds one. This is the decision problem of,
e.g., the subgraph isomorphism of [§13.20](#sec-13-20), while in the mode
`enumerate` the search visits the whole tree, pruning only the infeasible
nodes. Then the counter `solutions` of `BBStats` holds the number of the
feasible values found, i.e., of the feasible nodes of the tree; this is how one
counts the nodes of a tree of UTS or the embeddings of a pattern graph. (In
each mode, the counter `solutions` is raised at each evaluation that gives a
feasible value.) Both modes are implemented only in the test PRUNABLE
(`detail::bb_prunable()`). In the minimization, with $t$ the target turned to
the minimization ($t = +\infty$ when none is given) and $z$ the incumbent, the
test reads

$$
\mathrm{PRUNABLE}(\beta) =
\begin{cases}
\beta \ge \theta(z) \text{ (or } \beta = +\infty \text{ if } z = +\infty) & \text{in the mode optimize,} \\
\beta = +\infty & \text{in the mode enumerate,} \\
z \le t \text{ or } \beta = +\infty \text{ or } \beta > t & \text{in the mode decide,}
\end{cases}
$$

where $z \le t$ with $z$ finite is the test `detail::bb_met()` that the target
is met. In the mode `decide` each node is prunable once the target is met, and
therefore each scheme stops there with no further signal. In fact, the
termination test of line 6 of Algorithm 13.3 (or its version in each scheme)
finds the least open bound prunable, and the queue is dropped as when no node
can improve the incumbent. When a search ends with no limit, its status is then
`optimal` if the target is met and `infeasible` otherwise
(`detail::bb_status()`), with the value of the incumbent. We stress that an
incumbent given in the options counts: with no target, a given incumbent meets
the target at once, and the search ends before its first evaluation with that
value and no node.

<a id="prop-13-29"></a>**Proposition 13.29** (The modes decide and enumerate).
Under (A1) to (A4), let a search of the library run with no limit. (i) In the
mode `decide`, its status is `optimal` if and only if it found (or was given) a
feasible value $z \le t$, and if its status is `infeasible` then no $x \in
X(R)$ has $v(x) \le t$. (ii) In the mode `enumerate`, it evaluates exactly once
each node of the tree $T(R)$ of the nodes reached from $R$ by branching each
node whose evaluation finds it neither infeasible nor of bound $+\infty$, the
nodes whose inherited bound is $+\infty$ being left out; hence, `solutions` is
the number of the nodes of $T(R)$ that give a feasible value, and the incumbent
is the least of their values.

*Proof.* (i) The first claim is the definition of the status. For the second,
we repeat the proof of [Lemma 13.4](#lem-13-4) (in its parallel form, [Theorem
13.13](#thm-13-13)) as long as the target is not met, with the set of the $x
\in X(R)$ with $v(x) \le t$ in place of those below the threshold. A node
pruned while the target is not met has $\beta = +\infty$ or $\beta > t$, and by
(A2) it holds no $x$ with $v(x) \le t$. An infeasible node holds none, and a
node with no child is solved by (A3), since its value, if not above $t$, would
have met the target. Hence, while the target is not met, each such $x$ lies in
the subset of an open node. A search that ends with no limit and the target not
met has no open node, since the termination test, with the target not met,
fails on any finite bound not above $t$; therefore, no such $x$ exists. (ii) In
the mode `enumerate` a node is pruned only if its bound is $+\infty$, and the
termination test of line 6 succeeds only when all the open bounds are
$+\infty$. Such nodes have empty subsets by (A2), and they are not in $T(R)$;
thus, each node of $T(R)$ is processed, and by (A4) the tree is finite. Each
node is processed once, since each scheme moves a node between the places of
the wider open set without copying it ([Theorem 13.13](#thm-13-13)). The
evaluations made only to rebuild a node ([§13.15](#sec-13-15),
[§13.19](#sec-13-19)) are made outside PROCESS, and they are not counted among
`solutions`. Finally, the incumbent is offered each feasible value at line 21,
and in this mode it prunes no node. $\square$

Two schemes treat the modes somewhat apart. In the SelfSplit
([§13.9](#sec-13-9)) the workers share their incumbent in the mode `decide`
even without `split_shared`, so that a worker that meets the target stops the
others. Also, the dive that ends the sampling of the SelfSplit is skipped in
the mode `enumerate`, since its nodes would be counted twice. Similarly, the
racing ramp-up of [§13.16](#sec-13-16) is skipped in the mode `enumerate`,
where there is no point in a race.

Furthermore, the searches call `cutoff( z )` of an evaluator with $+\infty$ in
the modes `decide` and `enumerate` (`detail::bb_cutoff()`), since an evaluator
that fenced its node by the incumbent would report as infeasible the nodes of
the tree that do not improve it. In the mode `enumerate` this would lose them
from the count, while in the mode `decide` the search applies the target
directly. We leave to the evaluator a richer enumeration than the count (e.g.,
the number of the nodes of each depth, or any other monoid): the evaluators
given by `make_worker( i )` may accumulate into storage of the problem indexed
by $i$, which the caller combines at the end.

We check both modes in the test `bb-modes`, with each of the eleven named
schemes and with 1 and 3 workers, on small knapsacks of 14 items. In the mode
`decide` the search has to find a value within a target 50 below the optimum,
none with a target 1 above the optimum, and some value without a target. In the
mode `enumerate` it has to count the feasible nodes of the tree as a recursion
on `evaluate` and `branch` does, and to end with the optimum as its incumbent.

## 13.15 The search skeletons {#sec-13-15}

The parallel searches of [§13.8](#sec-13-8) and [§13.9](#sec-13-9) share a
queue, or keep one per worker, and order it by the selection. The search
skeletons of Archibald, Maier, Stewart and Trinder
[[67]](Z-bibliography.md#ref-67) [[68]](Z-bibliography.md#ref-68) are
depth-first instead: a worker searches a *task*, i.e., a node and its subtree,
with a stack of frames, each holding an evaluated node and the cursor of its
children. The workers share the work by one of four rules, the values of the
enumeration `BBRule`
([`SkeletonBranchAndBound.h:137`][SkeletonBranchAndBound.h:137]):

```cpp
--8<-- "snippets/branch-and-bound-sig-rule.cpp"
```

The class `SkeletonBranchAndBound< P , Executor >`
([`SkeletonBranchAndBound.h:177`][SkeletonBranchAndBound.h:177])
implements the four of them on the executors of the library. Each worker
keeps the tasks it makes in a pool by depth, from which its owner takes
the deepest task and a thief the shallowest (each depth is first in,
first out). The constructor and the methods of the class are declared as
follows (the bodies are left out):

```cpp
explicit SkeletonBranchAndBound( const P & problem ,
                                 BBRule rule = BBRule::stack_stealing ,
                                 const Options & options = {} );
void set_executor( Executor & ex ) noexcept;
[[nodiscard]] SolutionT solve( void ) const;
[[nodiscard]] SolutionT solve( std::vector< Leaf > seeds ) const;
```

where `Options` is `BasicParallelBBOptions< bb_value_t< P > >`, whose
fields for the skeletons are

```cpp
--8<-- "snippets/branch-and-bound-sig-skeleton-options.cpp"
```

i.e.,

* with `depth_bounded`, the children of the nodes of depth less than
  `spawn_depth` $d$ become tasks, and those below are searched in place;
  the tasks are as many as the nodes of depth $d$ that survive, whatever
  the shape of the tree;
* with `budget`, a worker that has backtracked `budget` $b$ times turns
  into tasks the children left in all the frames of its stack but the
  top, and starts counting again; hence, the tasks adapt to the tree, as a
  worker in a "small" subtree finishes before its budget, and one in a
  "large" subtree shares it;
* with `stack_stealing`, an idle worker sends a request to a busy one,
  which answers at its next step (i.e., after at most an evaluation) with
  the next child of the lowest frame of its stack that has one, the top
  excepted, or with all the children of that frame (`steal_all`), which
  are the largest pieces of work it holds;
* with `ordered`, the nodes of depth $d$ are the tasks, made at the start
  by the worker 0, which evaluates and branches the nodes above them, and
  ordered by their *discrepancy*, i.e., the sum of the indices of the
  children on their path from the root, ties broken left to right (or only
  left to right, with `discrepancy` false); all the workers take them in
  this order.
* with `share_depth` $k$ (since the next release, 0 by default), the
  frames of depth less than $k$ of the stack stealing and of the budget
  are given to `share( n )` of the evaluator when they are pushed
  ([§13.24](#sec-13-24));
* with `adaptive_granularity` (since the next release, false by default),
  the budget $b$ and the spawn depth $d$ are those given only at the start,
  and then follow the time of an evaluation, so that a task takes about
  `adaptive_task_ms` milliseconds (10 by default, taken in $[0.01,
  10^4]$).

The rules above size the tasks by counts, i.e., by backtracks and depths,
while what matters to the cost of a task is its time: a budget of $10^4$
backtracks is a task of milliseconds when an evaluation takes a
microsecond, and of minutes when it solves a relaxation. With
`adaptive_granularity` each worker reads a steady clock after its first
evaluation, again after 8 more (i.e., after its first node and the first
children), and then every 64 evaluations, so that the cost of the clock is
nothing next to that of the evaluations; the time $\tau$ of an evaluation is
that of the last window, averaged with the previous one (`BBGrain`,
[`ParallelBranchAndBound.h:330`][ParallelBranchAndBound.h:330]). With
`budget`, after each reading the budget of the worker becomes $\lfloor T /
\tau \rfloor$ for the target $T$, within $[4, 10^7]$. With `depth_bounded`,
after each task of depth at least $d$, i.e., searched in place, which took
$e$ evaluations, the spawn depth of the worker grows by one if $e \tau > T$
and decreases by one (but not below 1) if $4 e \tau < T$, within $[1, 64]$, so
that a tree whose subtrees at depth $d$ are too large for $T$ spawns deeper.
The counter `grain` of `BBStats` gives the largest last budget, or spawn
depth, of the workers (0 without the option). Correctness and end are as in
the next subsections, which do not depend on $b$ and $d$; however, the tasks,
and with them the counts, depend on the timing, and a run is no longer
reproducible. The stack stealing and the ordered rule, which have no such
threshold, ignore the option, and so do the other searches, the deterministic
one included, whose outcome thus stays independent of the timing. The test
`bb-grain-thread` (with `bb-grain-openmp` and `bb-grain-fastflow`) checks on
complete binary trees that without the option the counts are those of the
search without it whatever `adaptive_task_ms`, and that with it the optimum is
found and the budget (the spawn depth) ends below (above) the one given and
smaller (deeper) when each evaluation spins for 100 microseconds than when it
does not, by the counter `grain` and not by the clock of the test; it also
checks that the deterministic search counts the same with and without it.

We do not use the selection of the options in the skeletons, since the order is
depth-first in the order of the children, and the incumbent is the shared one
(cf. [Lemma 13.12](#lem-13-12)). We give below the pseudocode, which is that of
the header. In it EVALUATE($n$) is lines 17 to 22 of PROCESS in Algorithm 13.3,
$d$ is the spawn depth, $b$ the budget and $P_i$ the pool of the tasks of the
worker $i$.

**Algorithm 13.16** (The search skeletons).

```text
 1  procedure SKELETON(R)
 2     with ordered: T ← the nodes of depth d under R, by discrepancy;
          the nodes above them evaluated and branched
       else the k-th node of R in P_(k mod p)
 3     in parallel, on each worker i = 0, ..., p − 1 do
 4        while t ← NEXT(i) ≠ nil do DFS(t)
 5  procedure DFS(t)
 6     S ← ();  VISIT(t);  c ← 0                 ▷ c: the backtracks
 7     while S ≠ () do
 8        if a limit is reached then the rest of S are leaves (open); stop
 9        with stack stealing, if a thief j asks, move to P_j the next
             child (all of them with steal_all) of the lowest frame of S,
             the top excepted, that has one
10        with budget, if c = b then move the children left in the
             frames of S, the top excepted, to P_i;  c ← 0
11        (m, e) ← the next child of the top frame of S, if any
12        if there is none then pop S;  c ← c + 1;  continue
13        β(m) ← max(β(top), e);  if PRUNABLE(β(m)) then m is a leaf
             (pruned), and so are the next children with prune_level
14        else VISIT(m)
15  procedure VISIT(n)
16     if EVALUATE(n) makes n a leaf then return
17     if depth-bounded and depth(n) < d then move all the children of n
          that survive to P_i
18     else push n and the cursor of its children on S
19  procedure NEXT(i)
20     loop
21        if ordered then return the next task of T, or nil
22        if P_i ≠ ∅ then return its deepest task, removed
23        if a pool P_v ≠ ∅ then return its shallowest task, removed
24        with stack stealing, ask a busy worker v for its work
25        if no task is left anywhere then return nil
```

In the code the victim of lines 23 and 24 is one worker that we draw at random
at each turn of the loop (by the `seed` of the options, plus the index of the
thief), and the loop waits a little after a turn that found no task. At line 9,
the tasks go to the thief $j$ through a slot reserved to it (an *answer*),
which the thief moves into its pool when it sees it. A task of the ordered rule
is never split further, since that rule neither spawns nor steals; hence, its
subtree is searched by the worker that took it. With the other three rules a
task is counted when it is made (by line 2, 9, 10 or 17) and when its subtree
is done (line 4), in a shared counter $\pi$ of the tasks made but not yet
finished (the `PendingCount` of the schemes on one pool,
[§1.6](01-introduction.md#sec-1-6)), and line 25 is then the test $\pi = 0$;
instead, the ordered rule
does not count its tasks in $\pi$, and its NEXT returns nil when T is used up
(line 21).

### Tasks as nodes and tasks as paths

A task is the node, or, with `indexed`, the path of the choices that lead to
it, i.e., the index of the child taken at each level, from the node of $R$ it
comes from (four bytes per level). Before VISIT, the worker that takes a task
given as a path rebuilds its node. From the node of $R$ it follows the path by
`child( n , k )` if the evaluator is an `IndexedBBEvaluator`; otherwise, it
evaluates each node of the path and takes its child $k$ from its cursor. We
count these evaluations apart, in the counter `recomputed` of `BBStats` (not in
`evaluated`); since they call `evaluate` outside PROCESS, they neither prune
nor offer a value to the incumbent. A task then takes a few bytes per level,
whatever the node, as the messages of a search over many processes would need,
while within one process it saves the copies of "large" nodes at the price of
the rebuilds.

<a id="lem-13-30"></a>**Lemma 13.30** (The rebuild of a path). Let the
children of every node come in an order that depends only on the node
(and `child( n , k )` give the $k$-th of them, if the evaluator has it),
and let the evaluation of a node, if done, not change which children the
node has nor their order. Then the node rebuilt from a task given as a
path is the node that was spawned, and the bound carried by the task is a
bound of it.

*Proof.* We note that the path of a task spawned from the frame at level
$j$ of a worker, while it searches a task of path $\rho_0$, is $\rho_0$
followed by the indices of the children taken by the frames
$0, \ldots, j - 1$ of its stack and by the index $k$ of the spawned child
in the frame $j$ (`task_of()`). Indeed, the frame $l$ holds the child of
index $\rho_l$ of the node of the frame $l - 1$. This holds since an
index is pushed on the path when a child is visited and popped when its
frame is (the frames of the nodes spawned or pruned push no index). By
induction on the length of the path, the node reached after $l$ steps
from the node of $R$ is the node of the frame $l - 1$ of the worker that
spawned the task. In fact, the step takes the child of the same index of
the same node, which is the same child by the assumption on the order.
The bound of the task is the bound
$\max \{ \beta(\text{parent}), e \}$ computed at the spawn, which is a
bound of the spawned node by (A2). $\square$

The assumption fails for a branching that depends on the incumbent, such as the
dynamic branching of the flowshop of [§13.20](#sec-13-20), whose `child( n , k
)` therefore throws `std::logic_error`. With tasks as nodes, instead, such a
branching is valid, since (A1) holds whichever direction a node takes.

### Correctness and end

In the skeletons, we take the open nodes in a sense wider still than in the
schemes of [§13.7](#sec-13-7). They are the tasks in the pools, the children
that the cursors of the frames of the stacks have not given yet, and the tasks
of an answer that the thief has not taken yet. A steal of line 9 follows a
protocol of three states on a request slot of the victim $v$: free, "requested
by $j$", or claimed; first, the thief moves the slot from free to "requested by
$j$", with an exchange that fails if another thief is requesting. Then the
victim moves it from "requested by $j$" to claimed before it builds the answer,
and back to free after it has raised $\pi$ by the tasks of the answer and set
the flag `answered` of $j$. A thief that waits, if it sees $\pi = 0$ or a
limit, withdraws its request only by moving the slot from "requested by $j$" to
free. Finally, a worker that waits for an answer, or that has no stack (it is
in NEXT), or that ends, answers with no task the requests it gets.

<a id="prop-13-31"></a>**Proposition 13.31** (Correctness and end of the
skeletons). Under (A1) to (A4) and with $\tau_r \le 1$, and with the
assumptions of [Lemma 13.30](#lem-13-30) when `indexed` is set,
Algorithm 13.16 satisfies the hypotheses of
[Theorem 13.13](#thm-13-13); $\pi = 0$ holds only when no node is open,
an answer is never lost, no two workers wait for each other, and, if the
evaluations terminate, each worker returns.

*Proof.* A child leaves a cursor only by the worker that owns the stack. This
happens when the worker visits the child (line 14), when it prunes it (line
13), or when it turns it into a task (lines 9, 10 and 17); a task leaves a pool
under its lock, and an answer only by its thief. Hence, no open node is lost or
taken twice, and the moves keep the nodes in the wider open set. Also, the
nodes are processed by PROCESS (lines 13 and 16, the test at generation
included), and the node of a task given as a path is the spawned node by [Lemma
13.30](#lem-13-30); the first claim follows. Each open node belongs to a task
not finished, since a child of a frame belongs to the task being searched, and
a task in a pool or in an answer is one. Now, $\pi$ is raised before a task is
published (in a pool, or in an answer, whose flag is set after the raise), and
it is lowered only after the stack of its search is empty. Hence, $\pi = 0$
implies that no task is made but not yet finished, and that no node is open;
therefore, a worker that returns nil at line 25 leaves no work behind. (With
the ordered rule, which does not use $\pi$, a worker returns nil at line 21
only when T is used up, and each task taken is searched to its end by its
worker.)

For the protocol, we observe that the slot of $v$ is "requested by $j$" only
while $j$ waits. If the victim claims it, the thief cannot withdraw, as its
exchange from "requested by $j$" fails; the victim sets the flag after the
answer, and the thief receives it. If the thief withdraws, the exchange of the
victim from "requested by $j$" fails, and no answer is built. A worker waiting
for an answer answers the requests addressed to it with no task; hence, in a
cycle of thieves each one answers the next, and no two wait for each other. A
victim answers at its next turn of the loop of line 7 (at most one evaluation
later), or with no task when it has no stack. A victim that has returned did so
with $\pi = 0$ or after a limit, either of which makes the thief withdraw.
Finally, if $\pi > 0$, some task is under search by a worker, which ends it in
finite time by (A4), or is in a pool or an answer, from which its owner (or the
thief) takes it at its next call of NEXT. As $\pi$ counts the tasks of a finite
tree, it reaches 0. $\square$

After a limit (line 8), the children left on the stacks and the tasks left in
the pools and in the answers are open leaves of the Solution, and so are, for
the ordered rule, the tasks in the part of T not yet taken (the tasks given as
paths are rebuilt). Hence, one can resume a search from them as from the leaves
of any other ([§13.11](#sec-13-11)). In the statistics, the counter `sent`
holds the tasks that moved between the workers, and `messages` the successful
steals.

Each worker tests the node limit at each turn of the loop of line 7, i.e.,
before each evaluation, with the shared count of the evaluations. Therefore,
the bound $L + p - 1$ of [Proposition 13.14](#prop-13-14) holds for the
evaluations of the search of the tasks. However, the ordered rule does not test
the limits while the worker 0 makes the tasks at line 2, which may therefore
exceed a node limit by the nodes above the depth $d$.

### What the skeletons repeat

With an incumbent that changes during the search, the nodes evaluated by a
skeleton depend on the timing, as in the other asynchronous schemes. With a
fixed incumbent, instead, they depend neither on the rule nor on the number of
the workers, which makes the skeletons convenient when we want to measure the
cost of the exploration. For this reason, the experiments of
[[67]](Z-bibliography.md#ref-67) and of [[71]](Z-bibliography.md#ref-71) often
give the optimum as the initial incumbent.

<a id="prop-13-32"></a>**Proposition 13.32** (The nodes evaluated with
a fixed incumbent). Let the incumbent not change during the search (e.g.,
the optimal value is given in the options, which no feasible value
improves), let the outcome of `evaluate( n )` depend only on the node,
and let no limit stop the search. Then each skeleton, with each rule,
with tasks as nodes or as paths, and with any number of workers, evaluates
the same set of nodes, i.e., the nodes of the tree of the children that
survive their generation below nodes that survive their evaluation, from
$R$; each of them once.

*Proof.* With $z$ fixed, the test PRUNABLE is a function of the bound alone.
The bound of a node is the function of its path $\beta(m) = \max \{ \beta(n),
e(m) \}$ (line 13), where $\beta(n)$ is the bound of the parent after its
evaluation, a function of the parent by the assumption on `evaluate`. Hence, it
depends only on the path of a node whether the node is pruned at its
generation, at its extraction or after its evaluation (at its extraction its
bound is the one of its generation, and the test, with the same $z$, gives the
same outcome). So does the set of its children that are generated. As for
`prune_level`, its cut is made in the order of the cursor of a frame, which all
the takers of a child (lines 9 to 13 and 17) read in turn, and therefore it
falls on the same child. By the first part of the proof of [Proposition
13.31](#prop-13-31), each child that survives its generation is processed
exactly once, by some worker, and each node that is evaluated is branched
exactly when it survives its evaluation; hence, the set is defined by the tree.
The evaluations of a rebuild are counted in `recomputed`, not in `evaluated`.
$\square$

The test `bb-ivm-thread` checks the analogous statement for the intervals of
[§13.19](#sec-13-19), while for the skeletons we have no test of it. With an
incumbent that improves, the ordered rule gives a weaker guarantee, which is
the reason why we provide the rule.

<a id="prop-13-33"></a>**Proposition 13.33** (The order of the ordered tasks).
With the ordered rule, the sequence T of the tasks depends only on the problem,
on $R$, on the options and on the evaluator of the worker 0 (in particular, not
on $p$ or on the timing), and a task is started only after all the tasks before
it in T have been started.

*Proof.* We note that T is made by the worker 0 only, before any other worker
starts (line 2), by a depth-first search of the nodes above the depth $d$ that
prunes by the incumbent that this search improves. Then T is sorted by a stable
sort on the discrepancy, a function of the path. Finally, the workers take the
tasks by an atomic fetch-and-add on the index of the next task (`next`), which
gives the indices in increasing order of the increments; hence, the task $k$ is
taken after the tasks $0, \ldots, k - 1$. $\square$

The proposition is about the start of the tasks, not about their end. A task is
pruned by the incumbent found by the tasks before it only if they have found it
by the time it is started (or while it runs), which depends on the timing.
Archibald et al. [[67]](Z-bibliography.md#ref-67) build on this order the
replicability of their Ordered skeleton, i.e., runtimes that are never much
worse than those of one worker searching the tasks in the same order, and that
repeated runs make close to each other. We have not proved those bounds for
this implementation, whose worker 0 takes the tasks as the others do. Note that
the order by discrepancy puts first the tasks whose path deviates least from
the order of the children, i.e., from the heuristic of the branching, where an
incumbent is most often found early [[67]](Z-bibliography.md#ref-67).

The test `bb-skel-thread` (and its versions on OpenMP and FastFlow)
checks the four rules, with nodes and with paths as tasks, and with 1, 2,
3 and 8 workers. On six random knapsacks of 30 items, with `budget` 10
and `spawn_depth` 3, each rule has to give the optimum of the dynamic
program and its node. A search stopped by a node limit of 15 has to
report a bound not worse than the optimum, and a search from its open
leaves with its incumbent has to end it. On a tree of UTS
([§13.20](#sec-13-20)), in the mode `enumerate`, the counters `solutions`
and `evaluated` have to equal the number of the nodes of the tree counted
by a plain recursion. Finally, on the cliques of a random graph of 60
vertices, the stack stealing and the budget have to give cliques of the
same size with and without `prune_level`. With one worker, the stack
stealing has to build fewer children with the option than without it.

## 13.16 The racing ramp-up {#sec-13-16}

At the start of a search there are typically fewer open nodes than workers, and
the schemes of [§13.8](#sec-13-8), [§13.9](#sec-13-9) and [§13.15](#sec-13-15)
can only wait for the tree to grow. The racing ramp-up of the Ubiquity
Generator of Shinano et al. [[69]](Z-bibliography.md#ref-69) uses this time to
search the tree from the root with several settings at once, and then keeps the
tree of the best one. In the library this is done before any scheme by the
function `racing_branch_and_bound()` of
[`RacingBranchAndBound.h`][RacingBranchAndBound.h], which
`parallel_branch_and_bound()` calls when the options list settings in `race`.
Its declaration, without its body, is the following.

```cpp
template< BranchAndBound P , ADS::WorkerExecutor Executor = ADS::ThreadPool ,
          class Search >
[[nodiscard]] BBSolution< typename P::node_type , bb_value_t< P > >
racing_branch_and_bound( const P & problem ,
                         const BasicParallelBBOptions< bb_value_t< P > > & o ,
                         Search && search ,
                         std::optional< std::vector< BBLeaf<
                           typename P::node_type , bb_value_t< P > > > >
                           seeds = std::nullopt ,
                         Executor * ex = nullptr );
```

Here `search( problem , options , starts )` runs the scheme from the given
nodes (`parallel_branch_and_bound()` passes a call of the same function, with
the scheme of the call and the options without the race). Its options have the
following fields.

```cpp
--8<-- "snippets/branch-and-bound-sig-race-options.cpp"
```

The racer $k$ runs the sequential search of Algorithm 13.3 with the evaluator
of the worker $k$ and the options `o` (its time limit included), except for the
selection, the `plunge_gap` and the `prune_level`, which are those of `race[ k
]`. It makes at most `race_nodes` $N$ evaluations (100 times the workers if 0,
and no more than the node limit of `o`). A setting that differs in the
evaluator (e.g., in the branching rule, or in the cuts of a relaxation) is
obtained by `make_worker( k )`, since the problem may build the evaluator of
the worker $k$ as it likes. All the racers run at once, on the executor `ex`
(since the next release), or else on one built for the purpose with as many
threads as there are settings, which `ex` must have at least, or the call
throws `std::invalid_argument`; with no setting, or
in the mode `enumerate`, there is no race and the scheme starts at once. We
give the pseudocode of the header.

**Algorithm 13.17** (The racing ramp-up).

```text
1  procedure RACE(R)
2     in parallel, for each setting k do
3        S_k ← B&B(R) with the selection of s_k, the evaluator of the
            worker k, at most N evaluations, pruning by the best
            incumbent of all the racers, and keeping its open leaves
4     if some S_k ended without a limit then return the first of them
5     w ← the k of the best bound of S_k, the fewest open leaves on ties
6     z ← the best value of all the S_k
7     S ← the scheme from the open leaves of S_w, with the incumbent z
8     return S, its bound lowered by the closed leaves of S_w
```

All the racers share one incumbent, a `BBIncumbent`, to which each of them
offers its improvements (by `on_incumbent`) and which each reads at each
extraction (by `shared_incumbent`, cf. [§13.1](#sec-13-1)). Each racer keeps
its leaves with `keep_open_only` ([§13.17](#sec-13-17)), and its Solution thus
holds its open leaves and, in `closed_bound`, the least bound of the others. If
the caller wants the whole frontier (`keep_frontier` without `keep_open_only`),
the racers keep all their leaves and the closed leaves of the winner are added
to the frontier of the result. In this case the ties of line 5 are broken by
the size of the whole frontier of each racer. We give the scheme the node limit
of `o` less the evaluations of all the racers (at least 1), and the time limit
of `o` less the time of the race (at least $10^{-9}$ seconds; hence, a race
that used up the time leaves the scheme none). If the winner ended without a
limit, the scheme is not run, and the result is the incumbent of the race with
its bound. In any case, the counters of the Solution add those of all the
racers.

<a id="prop-13-34"></a>**Proposition 13.34** (The race). Under (A1) to
(A4) and with $\tau_r \le 1$, the value returned by Algorithm 13.17 with
no limit satisfies [Theorem 13.5](#thm-13-5) over $X(R)$, and its bound
satisfies [Theorem 13.6](#thm-13-6) whatever the status but `aborted`.

*Proof.* Let $c$ be the value of the shared `BBIncumbent` at the end of the
race; it is the least of the initial incumbent and of the values found by the
racers ([Lemma 13.12](#lem-13-12)), and line 6 computes the same value $z = c$.
Now $S_w$ is a sequential search from $R$ that prunes by the least of its
incumbent and of the shared value, which is never below $c$ and is the value of
a feasible solution or the initial one. By the remark after [Theorem
13.6](#thm-13-6), its leaves cover $X(R)$, and each $x \in X(R)$ outside the
subsets of its open leaves has $v(x) \ge \min \{ c, \beta_c \}$, where
$\beta_c$ is the least bound of its closed leaves that lower the bound (its
`closed_bound`). Moreover, the argument of [Lemma 13.4](#lem-13-4) with the
threshold of the moment shows that such an $x$ has $v(x) \ge \theta(c') \ge
\theta(z)$ for the value $c' \ge z$ that pruned it, or lies in a solved leaf of
value at least $c' \ge z$ ([Lemma 13.3](#lem-13-3)). Now the scheme of line 7
starts from the open leaves $O$ with the incumbent $z$. By [Theorem
13.5](#thm-13-5) (or its parallel form), it ends with a value $z' \le z$ and
$z' - z^*_O \le \max \{ \tau_a, \tau_r |z'| \}$. If the optimum $x^*$ over
$X(R)$ lies in $X(O)$, the claim follows. Otherwise, one has $v(x^*) \ge
\theta(z) \ge \theta(z')$, since $\theta$ is nondecreasing and $z' \le z$,
which is again the claim. When the winner ended without a limit, $O$ is empty
and the same argument applies with $z' = z$. As for the bound, the leaves of
the scheme cover $X(O)$, and the closed leaves of the winner, the solved ones
and the subsets of $O$ cover $X(R)$. The bound of line 8, $\min \{ \beta_c, z',
L_S \}$ with $L_S$ the bound of the scheme, is therefore a bound of $z^*_R$ by
[Theorem 13.6](#thm-13-6) applied to both stages. $\square$

The racers that lose give only their incumbents, and their trees are lost. This
is the price of the race, which is (usually) repaid when the settings differ
much in how early they find a "good" incumbent or in how fast they raise the
bound, as is typical of the first nodes of a B&B. In the code, a racer that
ends without a limit replaces the winner chosen so far when the latter was
stopped by the node limit or by the time limit
([`RacingBranchAndBound.h:213-215`][RacingBranchAndBound.h:213-215]), which
gives line 4 of the pseudocode. In the test `bb-race` we run a race of three
settings (best-first, depth-first and plunging), with budgets of 5, 50 and
100000 nodes and 3 workers, before each of the eleven named schemes, on six
knapsacks; the value, its node and the bound have to be the optimum.

## 13.17 Checkpoints {#sec-13-17}

A search that may run longer than the time granted to it (say, by a batch
system) needs a *checkpoint*, i.e., a file from which it can be resumed. Since
the searches of the library already start from any set of nodes (cf.
[§13.11](#sec-13-11)), what is missing is the file, and the bound of the part
of the tree that the search has closed. We obtain the latter by the option
`keep_open_only` of `BasicBBOptions`: together with `keep_frontier`, it makes
the Solution keep only the leaves left open by a limit. Its field
`closed_bound` then holds the least bound of the other leaves that lower the
bound (those pruned by the tolerance), and thus bounds their region without
them; in the sense of the problem, it is $+\infty$ ($-\infty$ in a
maximization) when no such leaf exists.

In the header [`BBCheckpoint.h`][BBCheckpoint.h] we give the state that a
checkpoint holds and the concept of the problems whose nodes can be written as
bytes.

```cpp
--8<-- "snippets/branch-and-bound-sig-checkpoint.cpp"
```

```cpp
--8<-- "snippets/branch-and-bound-sig-serializable.cpp"
```

Over MPI the search needs the same concept (`MPIBranchAndBound` is
`SerializableBranchAndBound` under another name). In it the values are
trivially copyable and written as their bytes; the nodes are either trivially
copyable too, or written by `serialize( n , out )`, which appends their bytes
to a vector, and read back by `deserialize( in )`, which moves the pointer `in`
past them. A problem may also give `deserialize( in , end )`, which throws if
the bytes up to `end` hold no whole node; `bb_read_checkpoint()` then calls it,
while with `deserialize( in )` alone it checks only after each node that the
node has not gone past the end of the file. Three functions write, read and use
a checkpoint; their declarations, without their bodies, are the following.

```cpp
template< SerializableBranchAndBound P >
void bb_write_checkpoint( const P & p ,
                          const BBCheckpoint< typename P::node_type ,
                                              bb_value_t< P > > & c ,
                          const std::string & file );
template< SerializableBranchAndBound P >
std::optional< BBCheckpoint< typename P::node_type , bb_value_t< P > > >
bb_read_checkpoint( const P & p , const std::string & file );
template< SerializableBranchAndBound P , class Search >
[[nodiscard]] BBSolution< typename P::node_type , bb_value_t< P > >
checkpointed_branch_and_bound( const P & problem ,
                               const BasicParallelBBOptions<
                                 bb_value_t< P > > & o ,
                               Search && search , const std::string & file ,
                               std::size_t every );
```

A file written by `bb_write_checkpoint()` holds, in this order, a signature of
eight bytes, the size of a value, the incumbent value and its node (each
preceded by a byte that marks whether it is present), the bound `closed` of the
region closed so far. Then come the twelve counters of `BBStats` (all but
`max_open`, `seconds` and `evaluated_by`), the number of the open nodes and the
open nodes, with their bounds and depths. We write it first under a temporary
name (the name with `.tmp` appended), and then renamed; hence, a run stopped
while writing leaves the previous checkpoint whole. If the file cannot be
written, we throw `std::runtime_error`. In turn, `bb_read_checkpoint()` returns
no checkpoint if the file does not exist, and throws `std::runtime_error` if it
is not a checkpoint, if its values have another size, if it ends before its
content (as a truncated file does, or one whose number of open nodes or flags
are corrupted), which it checks before each read, or if, once read, its length
does not match its content. Since the bytes are those of the machine
that writes them, a checkpoint is therefore read back on a machine with the
same representation of the values and of the nodes (as is the case for the
messages over MPI).

Finally, `checkpointed_branch_and_bound()` runs any search, given as `search(
problem , options , starts )` (e.g., a call of `parallel_branch_and_bound()`
with a scheme), in *segments* of `every` evaluations, and writes a checkpoint
after each of them. A segment is a search from the open nodes of the previous
one (from the root at first, or from those of the file if it holds a
checkpoint). Its options are `o` changed in four fields: (i) the incumbent is
the one found so far, (ii) the node limit is that of the segment, (iii) the
time limit is the rest of that of `o`, and (iv) `keep_frontier` and
`keep_open_only` are set. In (ii), the node limit is no more than what is left
of the node limit of `o`, which counts the evaluations of the earlier runs too.
After a segment, the incumbent and its node are replaced by those of the
segment if better, `closed` is lowered by its `closed_bound`, the open leaves
of a segment stopped by a limit become the open nodes, and the checkpoint is
written. The loop stops when no open node is left, when the node limit of `o`
is reached, or when a segment ends by the time limit; with `every` equal to 0,
a segment has no limit beyond those of `o`. At the end, the file holds the last
checkpoint, which has no open node if the search ended, and the Solution has
the incumbent, the bound, the counters of all the segments (those of the
earlier runs included) and, as frontier, the open nodes of the last checkpoint.
One can resume a run from an existing checkpoint by giving its name, with any
scheme and any number of workers. Note that it then uses the incumbent of the
checkpoint instead of that of `o`.

<a id="prop-13-35"></a>**Proposition 13.35** (Segments and checkpoints). Under
(A1) to (A4) and with $\tau_r \le 1$, after each segment the subsets of the
open nodes of the checkpoint, together with the subsets of the closed leaves of
all the segments so far, cover $X(R)$, and each $x \in X(R)$ outside the former
has $v(x) \ge \min \{ \theta(z), \text{closed} \}$, $z$ being the incumbent of
the checkpoint. Hence, the bound of the Solution, the least of `closed`, of the
bounds of the open nodes and of the incumbent, satisfies [Theorem
13.6](#thm-13-6) at each checkpoint, and a run whose last segment ends with no
open node returns a value that satisfies [Theorem 13.5](#thm-13-5).

*Proof.* We proceed by induction on the segments. Before the first one the open
node is the root (or the nodes of $R$), and the claim holds with an empty
closed region. A segment starts from the open nodes $O$ of the previous
checkpoint with its incumbent $z$; by [Theorem 13.6](#thm-13-6) (or [Theorem
13.13](#thm-13-13)), its leaves cover $X(O)$. Its open leaves become the new
$O'$, while an $x$ in a closed leaf has $v(x)$ at least the `closed_bound` of
the segment, or at least the incumbent $z'' \ge z'$ by which a solved leaf was
offered, where $z' \le z$ is the incumbent after the segment. Note that the
threshold of a pruned leaf only decreases with the incumbent ([Lemma
13.3](#lem-13-3)). Each element outside $X(O)$ satisfies the claim for $z$ and
the old `closed` by the induction hypothesis, and $\theta(z) \ge \theta(z')$,
while `closed` only decreases; this gives the claim for $O'$, $z'$ and the new
`closed`. The bound is then the minimum over a cover, which is [Theorem
13.6](#thm-13-6). Finally, when $O'$ is empty with zero tolerances and no
limit, the argument of [Theorem 13.5](#thm-13-5) applies. $\square$

The price of a segment is the synchronization of a search that ends and of one
that starts, which is usually "small" when a segment is long w.r.t. the time of
an evaluation; on the other hand, a run stopped at any moment loses at most the
work of a segment. In the test `bb-checkpoint` we run, on six knapsacks, the
sequential search, the shared queue, the stack stealing and the deterministic
rounds with 3 workers. It checks that segments of 7 evaluations give the
optimum, its node and the exact bound, and leave an empty checkpoint. Also, a
run stopped by a node limit of 20, in segments of 6, has to leave a checkpoint
with open nodes and a valid bound, from which a second run ends the search with
the counters going on.

## 13.18 Master, hubs and workers over MPI {#sec-13-18}

Over many processes, a search that sends each child to its owner, as the
distributed queues over MPI of [§13.9](#sec-13-9) do, usually moves much more
than the balance of the load needs. In the master-hub-worker organization of
ALPS, the framework of Xu, Ralphs, Ladányi and Saltzman
[[70]](Z-bibliography.md#ref-70), each process searches its subtrees (i.e., the
open nodes it holds) a unit of work at a time. It then reports its workload to
the hub of its cluster: its *quantity* (the number of its open nodes) and its
*quality* (the mean bound of its best nodes, the *elite*). A hub pairs the
workers of its cluster that are "short" of work with those that have more, and
orders each donor to give some of its nodes to its receiver; a receiver with no
donor in its cluster is passed to the master, which passes it to the hub with
the largest quantity. We implement this organization in the class
`MPIHubBranchAndBoundSearch< P >`
([`MPIHubBranchAndBound.h:149`][MPIHubBranchAndBound.h:149]), for a model `P`
of `MPIBranchAndBound`. Its constructor and its methods are declared as follows
(the bodies are left out).

```cpp
explicit MPIHubBranchAndBoundSearch( const P & problem ,
                                     const Options & options = {} ,
                                     const BBHubParams & hub = {} ,
                                     MPI_Comm comm = MPI_COMM_WORLD );
[[nodiscard]] SolutionT solve( void ) const;
[[nodiscard]] SolutionT solve( std::vector< Leaf > seeds ) const;
```

Here the options are the parallel ones (`threads` is ignored, since the workers
are the processes of the communicator). For the parameters of the balance one
gives a `BBHubParams`
([`MPIHubBranchAndBound.h:128`][MPIHubBranchAndBound.h:128]), i.e.,

```cpp
--8<-- "snippets/branch-and-bound-sig-hub.cpp"
```

the processes of a cluster (`cluster`, at least 1), the evaluations of a unit
of work between two reports (`unit_work`), the open nodes at which a process is
a receiver (`need_work`), the size of the elite (`elite`), and the fractions by
which the quality of a donor is better, and that of a receiver worse, than the
mean of its cluster (`donor_threshold` and `receiver_threshold`). Their
defaults are those of the listing above. We split the processes in clusters of
`cluster` consecutive ranks, the first of which is the hub; the rank 0 is also
the master, and all the processes search. MPI must be initialized by the
caller, all the processes of the communicator call `solve()`, and the rank 0
starts from the root (with `solve( seeds )`, each process starts from its
seeds). We give the pseudocode of the header, where $u$ is `unit_work`.

**Algorithm 13.18** (Master, hubs and workers).

```text
 1  procedure HUB-B&B() on the process i
 2     Q_i ← {root} on the rank 0, ∅ elsewhere
 3     loop
 4        for each message m received do
 5           nodes: push them in Q_i;  incumbent z': z ← min(z, z')
 6           donate k to j: send to j up to k nodes of Q_i, the 2nd,
                4th, ... best, keeping the best;  report to the hub,
                and release j at its hub if j is of another cluster
 7           (hub) report of a worker: BALANCE()
 8           (master) report of a hub, or a need: send to the hub of the
                largest quantity "donate to j";  (hub) "donate to j":
                order it to its worker of the largest quantity, or else
                tell the master, which tries the next hub
 9        evaluate up to u nodes of Q_i by PROCESS
10        report the quantity and the quality of Q_i to the hub, after
             each unit and when Q_i becomes empty
11        if Q_i = ∅ and the mailbox detects the end then break
12  procedure BALANCE() on a hub
13     R ← the workers of quantity ≤ need_work
14     if R ≠ ∅ then D ← those of quantity > need_work   ▷ quantity
15     else (quality, once every |cluster| reports) D ← those whose quality
          is better than the mean by more than the fraction
          donor_threshold, R those worse than it by more than
          receiver_threshold
16     pair the k-th donor of D with the k-th receiver of R, and send
          to each donor "donate half of your nodes to its receiver"
17     the receivers left unpaired and with no node are sent to the
          master
```

A few details of the code complete the pseudocode. A unit of line 9 stops early
when no node of $Q_i$ can improve the incumbent, which then turns $Q_i$ into
leaves. In BALANCE, the receivers are taken in the order of their ranks. In the
balance of the quantity the donors are taken by their quality, the best first;
in that of the quality, instead, they are taken in the order of their ranks and
need more than `need_work` nodes. This balance is skipped when fewer than two
workers have a finite quality; otherwise, it measures the deviation from the
mean relative to the larger of $|\mu|$ and 1, $\mu$ being the mean quality. A
receiver paired with a donor is not paired again until that donor reports,
which it does after each order (line 6). A receiver sent to the master,
instead, is not paired again until it is released at its hub, either by the
donor of another cluster that serves it (line 6) or by the master when no hub
has work for it. Until the donor reports again, the hub counts the order as
half of the quantity of the donor (the donor gives at least one node). As for
the master, it chooses, among the hubs other than that of the receiver, the one
of the largest quantity above `need_work`, as last reported by the hubs after
each balance. Since that quantity is the sum over a cluster, the hub may find
no worker above `need_work`; it then tells the master, which counts that hub as
empty until its next report and chooses again (line 8). A donation moves the
2nd, 4th, ... nodes in the order of their bounds: the donor keeps its best
node, and the two halves have about the same quality. Of the counters, `sent`
holds the nodes donated, and `messages` the donations.

Furthermore, the incumbent, the node limit (split evenly among the processes),
the end and the Solution are those of `MPIBranchAndBoundSearch` (cf.
[§13.9](#sec-13-9)). Thus, an improvement is sent to all the processes, the
node of the incumbent is broadcast at the end by the process of the least
value, and all the processes get the same Solution but for the frontier, which
holds the leaves each of them owns.

<a id="prop-13-36"></a>**Proposition 13.36** (Correctness and end of
the hubs). Under (A1) to (A4) and with $\tau_r \le 1$, the value and the
bound returned by Algorithm 13.18 satisfy
[Theorems 13.5](#thm-13-5) and [13.6](#thm-13-6) when no limit stops it,
and the bound satisfies [Theorem 13.6](#thm-13-6) in any case. If the
evaluations terminate, the search ends.

*Proof.* We note that a node moves only in a message of nodes (line 6), which
the mailbox counts. Also, the incumbent value of each process is at least the
least value found (cf. the proof of [Proposition 13.21](#prop-13-21)); hence,
[Theorem 13.13](#thm-13-13) applies with the queues and the messages in transit
as the wider open set. In the mailbox, the end is detected by the four counters
of Mattern [[11]](Z-bibliography.md#ref-11) (sound by [Theorem
9.18](09-hash-distributed.md#thm-9-18)), which a process joins only with an
empty queue (line 11), and all the messages are counted. When it reports the
end, the queues are empty and no message is in transit; hence, the theorem
gives the claims, the nodes received after a stop by a limit being open leaves.
For the end, let all the queues be empty and the messages of nodes be
delivered, which happens in finite time since the tree is finite (A4) and each
process evaluates the nodes it holds. Then no process sends a report but the
one that announces that its queue is empty (line 10), once. A hub answers a
report by at most one order per receiver, one message to the master and its
report to the master; since no worker has more than `need_work` nodes, no order
is sent, and each receiver with no donor goes to the master. In turn, the
master answers each such need by one message, either to the hub of the
receiver, which releases it and answers nothing, or to another hub, which finds
no worker above `need_work` among the last reports, sends no order and tells
the master. The master then counts that hub as empty and chooses again; since a
hub is counted as empty until it sends the master another quantity, which it
does only after a report, and the reports are finite, each need causes finitely
many messages, the last of which releases the receiver at its hub. A donor that
receives an order late donates no node (it has fewer than two), reports once,
and releases its receiver at the hub of the receiver if that is another, which
answers nothing. Hence, the messages caused by the last reports are finite,
after them no process sends anything, and the wave of Mattern ends the search.
$\square$

We remark that the proposition does not cover the balance, which is a
heuristic. In particular, a cluster whose processes are all empty runs its
balance only when one of them reports, and its receivers, released by the
master when no hub had work for them, may wait until another report of their
cluster; meanwhile, the work generated by the other clusters does not reach
them. The test `bb-hub-mpi`, run with the processes that `ctest` gives it,
checks clusters of 1, 2 and 4 processes, with units of 3 evaluations, an elite
of the size of the cluster and a `need_work` of 2 and of 6 (with which a hub
asked by the master may have no worker above it), on six knapsacks. There the
value and its node have to be the optimum, and a search stopped by a node limit
of 20 has to report a bound not worse than the optimum. In the mode
`enumerate`, with clusters of 2, the count of a tree of UTS has to be that of a
plain recursion.

## 13.19 Intervals of leaves {#sec-13-19}

We now consider a tree whose nodes of depth $d$ all have the same number
$r_d$ of children, such as the trees of the permutation problems ($r_d =
n - d$ for the permutations of $n$ elements). In such a tree a leaf is the
vector of the indices of the children on its path, i.e., an integer in a
mixed radix (the factorial number system for the permutations), and the
leaves of a node are an interval of such integers. The
Integer-Vector-Matrix (IVM) of Mezmaz, Leroy, Melab and Tuyttens
[[71]](Z-bibliography.md#ref-71) and of Gmys et al.
[[72]](Z-bibliography.md#ref-72) makes such an interval the unit of work.

In the IVM a worker explores depth-first the leaves of its interval $[a, b)$,
holding the path to $a$ (the vector and the matrix of the IVM are the digits of
$a$ and the nodes of the path). An idle worker takes the second half of the
interval of another one, which moves two vectors of digits, however "large" the
node. We implement it in the class `IntervalBranchAndBound< P , Executor >`
([`IntervalBranchAndBound.h:137`][IntervalBranchAndBound.h:137]) for the
problems of the concept `RadixBranchAndBound`
([`IntervalBranchAndBound.h:115`][IntervalBranchAndBound.h:115]), whose
definition is the following.

```cpp
--8<-- "snippets/branch-and-bound-sig-radix.cpp"
```

Hence, a problem of this concept gives `arity( d )`, the number $r_d$ of the
children of a node of depth $d$ (0 at the depth $D$ of the leaves), and an
evaluator with `child( n , k )` (cf. [§13.14](#sec-13-14)). The constructor of
the class reads the arities $r_0, \ldots, r_{D-1}$ once; its declarations,
without their bodies, are

```cpp
explicit IntervalBranchAndBound( const P & problem ,
                                 const Options & options = {} );
void set_executor( Executor & ex ) noexcept;
[[nodiscard]] SolutionT solve( void ) const;
```

with the parallel options; the search starts from the root only, and the
selection of the options is not used.

### The numbering of the leaves

A leaf is the vector $x = (x_0, \ldots, x_{D-1})$ with
$0 \le x_d < r_d$, the child of index $x_d$ being taken at the depth $d$,
and its *number* is

$$
N(x) = \sum_{d=0}^{D-1} x_d \, w_d , \qquad
w_d = \prod_{e = d+1}^{D-1} r_e ,
$$

hence, the leaves are the integers of $[0, W)$, with $W = r_0 w_0 =
\prod_d r_d$. The code keeps a number as its vector of digits, compares
two of them lexicographically, and lets the digit 0 exceed $r_0 - 1$. In
this way, the end $W$ of the tree is the vector $(r_0, 0, \ldots, 0)$.

<a id="lem-13-37"></a>**Lemma 13.37** (The numbering of the leaves). The
map $N$ is a bijection between the leaves and $[0, W)$ that preserves the
lexicographic order of the vectors, i.e., the left-to-right order of the
leaves. The leaves of a node $n$ of depth $d$ with path
$(y_0, \ldots, y_{d-1})$ are the interval $[f(n), f(n) + w_{d-1})$ of the
numbers whose first $d$ digits are those of the path ($[0, W)$ for the
root), where $f(n) = N(y_0, \ldots, y_{d-1}, 0, \ldots, 0)$ is its first
leaf; and a number $a$ is the first leaf of the node of depth $d$ on its
path if and only if $a_e = 0$ for every $e \ge d$.

*Proof.* We note that $w_{d} \, r_{d} = w_{d-1}$, and that $\sum_{e > d} x_e
w_e \le \sum_{e > d} (r_e - 1) w_e = w_d - 1$ (a telescoping sum). Hence, the
digits after $d$ contribute less than $w_d$, and two vectors that first differ
at the digit $d$ have numbers in the order of that digit; this gives the
preservation of the order, and the injectivity. The image has $\prod_d r_d = W$
elements in $[0, W)$, by the same bound, which gives the bijection. Now the
leaves of $n$ are the vectors with the prefix of its path and any suffix, whose
numbers are $f(n)$ plus the numbers of the suffixes, i.e., the $w_{d-1}$
consecutive integers from $f(n)$. Finally, the last claim is the definition of
$f$. $\square$

The arithmetic of the steals works on the digits. We compute the difference
$b - a$ and the sum $a + h$ digit by digit from the last one, with a borrow or
a carry (the digit 0 being unbounded). The half $\lfloor (b - a)/2 \rfloor$ is
computed by the school division from the first digit, in which the remainder of
the digit $d$ enters the digit $d + 1$ multiplied by $r_{d+1}$. Each of these
operations is exact on the numbers of $[0, W]$, since the same identity $w_d
r_d = w_{d-1}$ holds, and costs $O(D)$ operations.

### The search

The pseudocode is that of the header.

**Algorithm 13.19** (The work stealing of intervals of leaves).

```text
 1  procedure INTERVAL()
 2     the worker 0 holds [0, ∏ r_d), the others nothing
 3     in parallel, on each worker i = 0, ..., p − 1 do
 4        loop
 5           while a_i < b_i do
 6              n ← the node of the path to a_i at the current depth d
 7              if d = D or PRUNABLE(β(n)) after EVALUATE(n) then
 8                 a_i ← the first leaf after the subtree of n
 9              else go down to the child a_i[d] of n
10           if no worker holds leaves then return
11           v ← a random worker;  with the lock of v, if b_v − a_v ≥ 2
                then m ← a_v + ⌊(b_v − a_v)/2⌋;  e ← b_v;  b_v ← m;
                then, with the lock of i alone, [a_i, b_i) ← [m, e)
```

In the code a child is built by `child( n , k )` and tested at its generation
by its estimate (cf. lines 25 and 26 of Algorithm 13.3), and a child pruned
there advances $a_i$ past its subtree as at line 8. Each worker keeps its path
as the nodes from the root to the current one with their bounds, and after line
8 only the nodes below the last digit changed are built again. Each worker
guards its interval by a lock, which it takes to read $a_i$ before each node,
to compare it with $b_i$, and to move it, while the evaluation is made without
the lock. At line 11 the victim is drawn uniformly among the other workers, and
the counters `sent` and `messages` hold the steals. Line 10 is a shared counter
of the workers that hold a non-empty interval (`active`), which the worker 0
starts at 1, a thief raises under the lock of its victim at line 11, and a
worker lowers when its interval becomes empty. Finally, the node of line 6 is
evaluated as such only if $a_i$ is its first leaf. Otherwise, it is an ancestor
of the leaf at which the worker took its interval (which the worker it came
from evaluated, or will evaluate, as its own), and its evaluation, made only to
obtain its bound, is counted in `recomputed`, neither in `evaluated` nor in
`solutions`. [Figure 13.15](#fig-13-15) shows a steal on the tree of the
permutations of three elements.

![Figure 13.15. A steal of an interval on the tree of the permutations of
three elements, radix $(3, 2, 1)$, whose six leaves are numbered 0 to 5,
with their digits below; the color of a node is that of the worker whose
interval holds its first leaf. Worker 0 has explored the leaf 0 and holds
$[1, 6)$; the thief, worker 1, halves $b - a = 5$ and takes $[3, 6)$,
leaving $[1, 3)$ to worker 0, then builds the path to the leaf $110$ by
`child( n , k )`, evaluating the root and the node 1 again for their bounds
(they are counted as recomputed) and the node 11 as its
own.](../figures/branch-and-bound-intervals.svg){#fig-13-15}

<a id="prop-13-38"></a>**Proposition 13.38** (Correctness and end of the
intervals). Under (A1) to (A4), with $\tau_r \le 1$ and with the assumptions of
[Lemma 13.30](#lem-13-30) on `child( n , k )`, let the problem give the arities
of its tree. Then (i) at any moment the intervals of the workers are disjoint,
and each leaf of $[0, W)$ that is in no interval is a leaf of a subtree already
explored or pruned, i.e., whose elements have values not below $\theta(z)$ or
were offered to $z$; (ii) `active` is 0 only when all the intervals are empty;
hence, Algorithm 13.19 satisfies the conclusions of [Theorem
13.13](#thm-13-13), and, if the evaluations terminate, each worker returns.

*Proof.* (i) At the start the only interval is $[0, W)$. A worker moves $a_i$
forward only at line 8, past the subtree of a node that is a leaf of the tree,
or infeasible, or pruned at its evaluation or at its generation, all of whose
elements are therefore covered as in [Lemma 13.4](#lem-13-4) (by [Lemma
13.37](#lem-13-37) the leaves it skips are exactly those of the subtree, and
the remaining ones of the interval come after it). A steal takes the lock of
the victim, cuts its interval at $m$ with $a_v < m < b_v$, and releases the
lock; the thief, whose interval is empty and which no other worker can take
from (a steal needs $b - a \ge 2$), then sets $[m, e)$ under its lock. Hence,
the two halves are disjoint and their union is the old interval, the second
half belonging only to the thief in between, and no worker holds two locks at
once. (ii) The counter is raised by a thief under the lock of a victim whose
interval is not empty, and which is therefore counted. In fact, a worker lowers
the counter only after it has seen its interval empty under its lock, and an
interval becomes non-empty again only by a steal of its holder, which raises
the counter first. Hence, the counter is never below the number of the
non-empty intervals plus the thieves between lines 11 and 5, and 0 means that
all the intervals are empty, i.e., by (i), that all the leaves have been
explored or pruned. Note that the nodes of the paths are rebuilt by `child( n ,
k )`, which gives the node of the path by [Lemma 13.30](#lem-13-30), with a
bound computed along the path. Finally, each worker moves its $a_i$ forward at
each evaluation or pruning, and the leaves are finite; a worker that finds no
victim with two leaves at least waits until `active` is 0, which happens when
the others end their intervals. $\square$

<a id="prop-13-39"></a>**Proposition 13.39** (Each node once, and the
nodes with a fixed incumbent). In Algorithm 13.19 each node of the tree is
evaluated as its own by at most one worker, the one whose interval holds
its first leaf when it reaches it, and at most once. If, moreover, the
incumbent does not change during the search and the outcome of `evaluate(
n )` depends only on the node, then the set of the nodes evaluated as
their own is that of the sequential depth-first search (one worker),
whatever the steals and the number of the workers.

*Proof.* A node $n$ of depth $d$ is evaluated as its own by the worker $i$
only when $a_i = f(n)$ (by [Lemma 13.37](#lem-13-37), $a_i$ has zeros
from the digit $d$). Then $a_i$ moves past $f(n)$ before the worker
returns to the depth $d$ (it goes down, or it skips the subtree). Since
the intervals are disjoint and their starts never move backwards, the
leaf $f(n)$ is the start of an interval at most once, and in at most one
worker. A thief that takes $[m, e)$ with $m = f(n)$ evaluates $n$ as its
own, and its victim, whose interval now ends at $m$, never reaches $f(n)$;
the ancestors of $m$ whose first leaf precedes $m$ are evaluated by the
thief only for their bound. As for the second claim, with $z$ fixed,
whether a node is pruned at its generation or at its evaluation depends
only on its path, as in the proof of [Proposition 13.32](#prop-13-32).
Indeed, the bound of a node is the maximum of the estimates and of the
bounds along its path, which the thief computes again by the same
evaluations.
Hence, a node is evaluated as its own if and only if none of its proper
ancestors is pruned or is a leaf, which is the condition of the
sequential depth-first search; the recomputations of the thieves do not
change it. $\square$

The test `bb-ivm-thread` (and its versions on OpenMP and FastFlow) checks
both claims on four random flowshops of 7 jobs on 3 or 4 machines, with
both bounds, the forward and the alternate branchings and the children
sorted by their bound: the search with 1, 2, 3 and 8 workers has to give
the makespan found by enumerating all the permutations, and, with the
optimum given as the incumbent, it has to evaluate the same number of
nodes as with one worker. On three random quadratic assignments of 7
facilities (the third one asymmetric), it has to give the cost of the
enumeration with 1 and 4 workers.

After a limit, the leaves left in an interval $[a_i, b_i)$ are covered by the
fewest nodes. Each of them is the shallowest node whose leaves begin at the
current $a_i$ and end before $b_i$, after which $a_i$ moves past its subtree.
These nodes are open leaves of the Solution, built by `child( n , k )` from the
root, with the largest estimate along their path as their bound.

<a id="prop-13-40"></a>**Proposition 13.40** (The leaves after a limit).
The nodes left by a worker after a limit have disjoint subtrees whose
leaves are exactly those of $[a_i, b_i)$, and no set of fewer nodes has
this property; their bounds are bounds of their subtrees by (A2).

*Proof.* We proceed by induction on the nodes chosen. For $a$ we choose the
shallowest node whose interval $[f, f + w)$ has $f = a$ and $f + w \le b$ (the
leaf of $a$ is one, at the depth $D$, so that one exists); after it $a$ moves
to $f + w$, and the rest of the interval is covered in the same way. Hence, the
intervals of the chosen nodes are disjoint and their union is $[a_i, b_i)$. Any
cover of $[a_i, b_i)$ by subtrees needs a node whose interval begins at $a_i$
and lies within the interval; this interval is then contained in that of the
chosen node, which is the largest such. By an exchange argument on the first
node of a minimal cover that differs from the chosen ones, the greedy choice is
minimal. Finally, the bounds are the maxima of estimates, each a bound by (A2).
$\square$

The test also checks the restart: with a node limit of 30 and
`keep_open_only`, a stack stealing from the open leaves, with the
incumbent of the stopped search, has to find the optimum of the
flowshop. Note that the dynamic branching of the flowshop
([§13.20](#sec-13-20)), whose tree depends on the incumbent, makes
`child( n , k )` throw, and is therefore refused by this search; also,
the option `prune_level` has no effect here, since each child is built
separately.

## 13.20 The example problems {#sec-13-20}

Besides the knapsack of [§13.2](#sec-13-2), the layer comes with six problems
that exercise its parts, each in a header of [`include/PBeFS/bnb`][bnb] and
each a model of `BranchAndBound` that a program can use with any scheme. They
are examples, i.e., they are not part of the engine of the library, and their
bounds are the classical ones (not necessarily those of the best solvers of
each problem); [Table 13.3](#sec-13-20) gathers what each one gives.

**Table 13.3.** The example problems of the B&B layer: the sense, the values,
the methods of the evaluator beyond `evaluate`, and the parts of the layer it
exercises.

| Problem | Sense, values | Children | Exercises |
|:--|:--|:--|:--|
| `MaxClique` | max, `int` | `children` | lazy children, `prune_level` |
| `MaxCommonSubgraph` | max, `int` | `children` | lazy children |
| `SubgraphIsomorphism` | min, `int` | `children` | the modes |
| `QAP` | min, `long` | `branch`, `child`, `arity` | the intervals |
| `Flowshop` | min, `int` | `branch`, `child`, `arity` | the intervals, `cutoff` |
| `UTS` | min, `long` | `children`, `child` | the mode `enumerate` |

In the column "Children", `children` is the cursor of the lazy children,
`branch` gives all the children of a node at once, and `child` and `arity` are
the indexed children of [§13.14](#sec-13-14). In the column "Exercises" we name
the parts of the layer that the problem is used to test.

### The maximum clique

The header [`MaxClique.h`][MaxClique.h] gives two small structures on which the
graph problems are built. A `BitSet` is a set of the integers below a given
size, stored as words of 64 bits, with the operations of a set (`set`, `reset`,
`test`, `count`, the least element `first()`, the intersection and the
difference). A `BitGraph` is an undirected graph without loops, stored as the
bitsets of the neighbors of its vertices. Its function `dimacs( file )` reads
a graph in the format of the DIMACS challenges (the lines `p edge n m` and `e u
v`, with the vertices counted from 1) [[174]](Z-bibliography.md#ref-174), and
`by_degree()` renumbers the vertices by decreasing degree, the lower number
first on ties.

We now come to `MaxClique`, the maximum clique of a graph, which is renumbered
by decreasing degree when the problem is built. Its bound is that of a greedy
coloring, computed on bitsets as in the algorithms of Tomita and
Kameda [[74]](Z-bibliography.md#ref-74) and of San Segundo, Rodríguez-Losada
and Jiménez [[75]](Z-bibliography.md#ref-75). A node is a clique $C$ together
with the set $P$ of the vertices adjacent to all those of $C$. Its evaluation
colors $P$ greedily, one color class at a time, each class taking in their
order the vertices of $P$ that are not adjacent to those already in it; with
$k$ colors, the bound is $|C| + k$, and $|C|$ is a feasible value. In the
reverse order of the coloring, the child of the vertex $v$ of color $c$ adds
$v$ to $C$, restricts $P$ to the neighbors of $v$ that come before it in the
coloring, and has the estimate $|C| + c$. These children come one at a time
from a cursor that refers to the node (the evaluator gives no `branch`).
Finally, `vertices( n )` gives the clique with the vertices numbered as in the
file (from 0), and `check( n )` tests that it is a clique.

<a id="lem-13-41"></a>**Lemma 13.41** (The coloring bound). The value $|C| +
k$ bounds the size of every clique of the node, the estimate $|C| + c$ bounds
the cliques of the child of a vertex of color $c$, the estimates of the
children are nonincreasing in the order of the cursor, and the children cover
the cliques of the node but $C$, which is its feasible value (and $C$ too with
`strict_children`, whose last child is $C$ alone). Hence, the assumptions (A2)
to (A4) hold, and so does the assumption of [Proposition
13.28](#prop-13-28), in the maximization; (A1) holds with `strict_children`,
and otherwise in the weaker form that a search from the root tolerates, the
clique left out by the children being offered to the incumbent
([§13.12](#sec-13-12)).

*Proof.* A color class is an independent set, and a clique has at most one
vertex in each; hence, a clique $C \cup K$ with $K \subseteq P$ has $|K| \le
k$. In the coloring, the vertices that come before a vertex $v$ of color $c$
have colors at most $c$, and those of color $c$ are not adjacent to $v$,
since they are in its class. Hence, the $P$ of its child has colors at most
$c - 1$, and the same argument bounds the child by $|C| + 1 + (c - 1)$; since
the cursor takes the vertices from the last colored, their colors do not
increase. A clique of the node that contains some vertex of $P$ contains a last
one, $v$, in the order of the coloring, and its other vertices of $P$ come
before $v$ and are adjacent to it; hence, it is a clique of the child of $v$,
while the clique $C$ is the feasible value of the node, and with
`strict_children` the subset of its last child. Each child adds a
vertex and $P$ shrinks, which gives (A4); a node with no child has $P =
\emptyset$ and is solved by its feasible value. $\square$

In the test `bb-domains` the cliques of four random graphs of 50 to 80
vertices, found by the shared queue, have to be those of the algorithm of Bron
and Kerbosch with a pivot [[175]](Z-bibliography.md#ref-175). That of the graph
`brock200_1` of the DIMACS challenge, found by the stack stealing with
`prune_level` and 4 workers, has to have the size 21; a light run leaves out
the last random graph and this search, and only reads the file of `brock200_1`
and counts its edges. On `brock200_1`, the stack stealing with one worker and
`prune_level` builds 693899 children and evaluates 524730 nodes.

The constructor takes the initial numbering of the vertices (`Order`): by
decreasing degree (`degree`, the default), by decreasing degree and then sum of
the degrees of the neighbors (`degree_sum`), or in the smallest-last order of
least width (`min_width`), in which the vertex of least degree in the graph left
(the lower number first on ties) is removed until none is left and the vertices
are numbered in the reverse order of removal. These are the styles 1, 3 and 2
of the study of Prosser [[206]](Z-bibliography.md#ref-206), and our coloring,
in the order of the numbering at every node, is that of his MCSa and BBMC. With
`renumber`, a vertex that opens a class $k > z - |C|$, $z$ being the incumbent
that the searches give to the evaluator of each worker by `cutoff( z )`, is
moved to a class $i < k - 1$ in which it has a single neighbor $w$, which moves
to a class $j$, $i < j < k$, in which it has none, if there are such $i$ and $j$
(the least $i$, then the least $j$), and the class $k$ is closed; this is the
Re-NUMBER of MCS [[207]](Z-bibliography.md#ref-207), whose classes keep their
vertices in the order of entry. Since a class is still an independent set,
Lemma 13.41 holds with it. The algorithms of Prosser count as a node each call
of their recursion, which solves a child with no candidate without calling it,
and start from the incumbent 0; with the sequential depth-first search,
`prune_level` and the incumbent 0, the nodes we evaluate with a nonempty $P$
are his calls, and the test `bb-domains` checks the six counts of `brock200_1`
of his raw results (`MCSa` and `MCSb` in the three styles: 524723, 320219,
301726, 245146, 267102 and 257330). We evaluate one node fewer in the style 1,
since a child takes the bound of its parent when it is less than its own
estimate, which happens once after the incumbent improves within the subtree of
the parent. With best-first, from the incumbent 0, the coloring evaluates
391545 nodes of `brock200_1`, and 305938 when the search is given the
incumbent 21, i.e., only the nodes whose bound exceeds the optimum; the
difference is made by the nodes of bound 21 evaluated before a clique of 21
vertices is found. With `renumber`, the best-first search evaluates 204433
nodes from the incumbent 0, fewer than the coloring given the optimum, and
204078 from the initial clique of `start` (see below); on `brock200_4` these
four counts are 42195, 31624, 21620 and 21366.

The field `bound` (`Bound`) chooses between the coloring above (`coloring`, the
default) and three bounds of a pruned set, which follow the selective coloring
of San Segundo et al. [[211]](Z-bibliography.md#ref-211) and the branching of
CliSAT [[215]](Z-bibliography.md#ref-215). Let $\kappa = \max \{ z - |C|, 0
\}$. The evaluation colors $P$ greedily as above, but only the first $\kappa$
classes, which hold no clique that improves $z$ together with $C$ and are the
pruned set; the vertices of $P$ left are the branching set $B$, which a
procedure examines in their order, moving into the pruned set those that it can
bound. With `infra_chromatic`, a vertex $v$ of $B$ joins a class in which it
has no neighbor. If instead a class $k_1$ holds a single neighbor $w$ of $v$,
then $w$ moves to a class $k_2$ in which it has no neighbor, and $v$ takes its
place (the recoloring); or, when every vertex of $k_2$ adjacent to $w$ is not
adjacent to $v$, the classes $k_1$ and $k_2$ and the vertex $v$ hold no
triangle through $v$, i.e., they are an inconsistent triplet, and $k_1$ and
$k_2$ take part in no later inference. This is the combined filter of
[[211]](Z-bibliography.md#ref-211) (its Algorithm 8), which improves the
infra-chromatic bound of BBMCX [[212]](Z-bibliography.md#ref-212).

The other two bounds reason, as IncMaxCLQ [[213]](Z-bibliography.md#ref-213)
and MoMC [[214]](Z-bibliography.md#ref-214) do, on a partial maximum
satisfiability problem: each class is a soft clause, satisfied by one of its
vertices, and two vertices that are not adjacent exclude each other. With
`maxsat`, a vertex $v$ of $B$ is set true and the unit clauses are propagated.
If a clause becomes empty, the clauses that received a true literal, the empty
one and the clause $\{ v \}$ are a conflict, i.e., a clique satisfies all of
them but one at most; hence, $v$ joins the pruned set as the clause $\{ v \}$.
Each clause of the conflict then receives a new literal, compatible with the
vertices and exclusive with the other new literals of the conflict (the
transformed graph of [[215]](Z-bibliography.md#ref-215)), and the conflicts
found one after the other are a proper set. With `clisat`, if $B$ is an
independent set, $P$ is $(\kappa + 1)$-partite, and a vertex from which the
propagation reaches a conflict on the $\kappa + 1$ classes (a failed literal)
is in no clique of $\kappa + 1$ vertices of $P$. Such a vertex leaves $P$
(those of $B$ first, then those of the classes, each in its order), and the
node is fathomed when a class is left empty; this is the FiltSAT of CliSAT.
Otherwise, two procedures are applied, each to its own copy of the pruned set
and of $B$. In the first, $B$ is split greedily, in its order, into independent
sets, each of which joins the pruned set as one clause when all its literals
fail, until one does not; the union of their conflicts and the new clause is
the conflict (the SATCOL of CliSAT). The second is that of `maxsat`. We keep
the outcome whose $B$ takes fewer colors in its first-fit coloring (the one
with fewer vertices on ties, and that of `maxsat` if they still tie); hence,
the bound of `clisat` is never above that of `maxsat` at the same node and
incumbent, since FiltSAT, which removes the vertices whose literal fails
instead of relaxing their conflicts, removes from $B$ all the vertices that
`maxsat` moves into the pruned set (and possibly more). Since SATCOL leaves
unexamined the rest of $B$ after the first independent set with a literal that
does not fail, it is not enough by itself: on the trees of the ten graphs of
the DIMACS challenge below, its bound alone is above that of `maxsat` on 11% to
22% of the nodes, and below it on at most 3% (from 0 on `MANN_a27` to 2099 of
the 70736 nodes of `p_hat300-3`), where it moves into the pruned set, as one
clause relaxed once, an independent set whose vertices `maxsat` cannot all
move one at a time.

The children are those of $B$, in its order. With $B = (b_1, \dots, b_m)$, the
child of $b_j$ adds $b_j$ to $C$ and restricts $P$ to the neighbors of $b_j$ in
the pruned set and in $b_1, \dots, b_{j - 1}$. Let $s_j$ be the colors that the
first-fit coloring of $B$, in its order, uses for $b_1, \dots, b_{j - 1}$, $s$
those it uses for all of $B$, and $k$ the colors of the greedy coloring of the
whole $P$ (with $k = \kappa + 1$ in a partite node). The child of $b_j$ has the
estimate $|C| + \min \{ \kappa + 1 + s_j, k \}$, and the node the bound $|C| +
\min \{ \kappa + s, k \}$. With `strict_children`, whose children must also
cover the cliques that do not improve $z$, we use the coloring.

<a id="lem-13-42"></a>**Lemma 13.42** (The bounds of the pruned set). At the
end of each procedure, the pruned set $U$ has no clique of more than $\kappa$
vertices, and the cliques of the node that improve $z$ are those of the
children. The values $|C| + \min \{ \kappa + s, k \}$ and $|C| + \min \{ \kappa
+ 1 + s_j, k \}$ bound the cliques of the node and of the child of $b_j$, and a
vertex that leaves $P$ in a partite node is in no clique of $C \cup P$ with
more than $|C| + \kappa$ vertices.

*Proof.* A class stays an independent set, since a vertex joins it only when it
has no neighbor there, or when its single neighbor $w$ there leaves for a class
in which $w$ has no neighbor. A clique that meets the classes $k_1$ and $k_2$
of a triplet and $v$ would contain $v$, the vertex $w$ (the only one of $k_1$
adjacent to $v$) and a vertex of $k_2$ adjacent to both, which does not exist;
the triplets are disjoint, since their classes take part in no later inference
and do not change afterwards. In the propagation, each literal set true is
forced by the clauses already satisfied and by the exclusions, and therefore a
clique cannot satisfy all the clauses of a conflict. The conflicts relaxed one
after the other are a proper set [[215]](Z-bibliography.md#ref-215), and so are
the unions of the conflicts of the literals of an independent set, each of
which forces a conflict; the outcome that `clisat` keeps is that of one of
these procedures, run on its own copy. Hence, a clique of $U$ misses a clause
of each triplet and of each conflict, i.e., it has at most $\kappa$ vertices,
one per class. A
clique of the node that improves $z$ is larger than $|C| + \kappa$, and so it
has a vertex of $B$, and a last one, $b_j$, in the order of $B$. Its other
vertices of $P$ are in $U$ or come before $b_j$, and are adjacent to it; hence,
it is a clique of the child of $b_j$, whose candidates hold at most $\kappa$ of
its vertices in $U$ and at most $s_j$ in $b_1, \dots, b_{j - 1}$, one per color
of the first-fit coloring. The same argument over all of $B$ bounds the node;
the bound $k$ is that of Lemma 13.41, which the vertices that leave $P$ do not
raise, and in a partite node a clique has at most one vertex in each of the
$\kappa + 1$ classes. Finally, a clique of $\kappa + 1$ vertices of a partite
$P$ has one vertex in each class, and its vertices satisfy all the clauses;
hence, a vertex whose literal fails is in none. $\square$

The estimates do not increase along the cursor, which takes $B$ from its end,
since $s_j$ does not decrease with $j$; hence, `prune_level` is still valid.
The vertices of the pruned set are not children, which amounts to pruning at
the evaluation the children whose estimate does not exceed $z$, and $z$ is
never above the incumbent of the search. On `brock200_1`, with the numbering by
degree, the sequential depth-first search with `prune_level` from the incumbent
0 evaluates 524730 nodes with the coloring, 115443 with `infra_chromatic`,
52398 with `maxsat` and 50902 with `clisat`. The test `bb-domains` checks these
counts, and the cliques of the random graphs with each bound, depth first and
best first, in the numbering of least width and in that by independent sets. We
remark that these counts are not those published (e.g., 33445 steps of BBMCX
and 2700 of IncMaxCLQ on `brock200_1` in [[211]](Z-bibliography.md#ref-211)),
since those algorithms start from a clique found by a heuristic and from their
own initial orderings.

The three bounds need an incumbent: from the incumbent 0, $\kappa$ is 0 until
the incumbent grows, and the estimates by the order of the numbering are weaker
than those by the colors. Without one, the best-first search evaluates more
nodes with them than with the coloring (on `brock200_1`, 906653, 899595 and
899596 against 391545), while the depth-first search with `prune_level`, which
reaches large cliques early, does not suffer from it. As the solvers of the
papers do, a search can start from a clique found by a heuristic: with `start`,
the evaluation of the root finds a clique by `detail::local_clique()`, i.e.,
the greedy clique of the vertices in their order improved by a local search of
`start_moves` moves (1000 by default), each of which adds a vertex adjacent to
the whole clique, replaces one vertex with two adjacent ones adjacent to the
others (a (1,2)-swap), or else, on the plateau, replaces one vertex with one
adjacent to the others, drawn by `start_seed`, the vertex removed not coming
back for 7 moves. The size of this clique, kept in the field `found` of the
root, is the feasible value of the root when it is larger than $|C| = 0$, and
therefore the incumbent of every search, sequential or parallel, from its first
evaluation; `solution( n )` gives the clique of the feasible value of a node,
and `vertices( n )` numbers it as in the file. On `brock200_1`, from the
initial clique (of 19 vertices, the optimum being 21), the best-first search
evaluates 391545 nodes with the coloring, 154607 with `infra_chromatic`, 85392
with `maxsat` and 84497 with `clisat`, and the depth-first search 520272,
113734, 52028 and 50546. On the nine graphs of the DIMACS challenge that we tried
(`brock200_1` to `brock200_4`, `hamming8-4`, `johnson16-2-4`, `keller4`,
`MANN_a27` and `sanr200_0.7`), the best-first search from the initial clique
evaluates fewer nodes than with the coloring with `maxsat` on all of them, with
`infra_chromatic` on all but `brock200_2` and `keller4`, and with `clisat` on
the seven other than `johnson16-2-4` and `sanr200_0.7`, on which we have not
run it (barely on `brock200_2`, 2575 nodes against 2593); what remains of the
weakness of the estimates by the order of the numbering is therefore limited
to these few cases. Since the initial clique changes the counts from the
incumbent 0, among which those of Prosser, `start` is off by default, and it is
off with
`strict_children` too, whose searches revalue their incumbent
([§13.12](#sec-13-12)).

Our implementation departs from the papers in a few points, all of which keep
the bounds valid: (i) the branching set is examined and branched in the order
of the numbering, as in the selective coloring, for the three bounds; (ii) with
`maxsat` only the unit propagation from the vertex is used, as in the
description of MoMC in [[215]](Z-bibliography.md#ref-215); (iii) with `clisat`
the filtering is applied, with its own coloring, to each node whose $\kappa$
classes and branching set make a $(\kappa + 1)$-coloring, instead of the
coloring of the first partite node of a subtree induced on its descendants
(FiltCOL, whose filtered vertices the failed literals find too); (iv) the
incremental upper bounds of CliSAT are not used, since they take the bound of a
vertex from the subproblems of the vertices before it once these are solved,
and the schemes of PBeFS do not solve the children in that order; (v) the
initial clique, when asked for, is that of `start` above, a greedy clique
improved by a short local search, instead of the tabu search AMTS of CliSAT or
the iterated local search of [[211]](Z-bibliography.md#ref-211). The numbering
`Order::color_sort` is the COLOR-SORT of CliSAT: the first vertices are a
largest independent set of the graph, the next ones a largest independent set
of the graph left, and so on, each set by decreasing degree. Each set is found
by an exact search stopped after 10000 nodes (`BitGraph::by_color_sort()`),
instead of the time limit of 0.05 seconds of
[[215]](Z-bibliography.md#ref-215), and therefore the numbering does not depend
on the machine; the choice between it and `min_width`, which CliSAT makes by a
rule of its own, is left to the caller.

### The maximum common subgraph

In [`MaxCommonSubgraph.h`][MaxCommonSubgraph.h], `MaxCommonSubgraph` is the
maximum common induced subgraph of two graphs $G$ and $H$ (the fields `g` and
`h`, which are `BitGraph`s). It uses the partition of the vertices into label
classes and the bound of the algorithm McSplit of McCreesh, Prosser and
Trimble [[76]](Z-bibliography.md#ref-76). A node is a matching $M$ of vertices
of $G$ to vertices of $H$ that induce isomorphic subgraphs, together with a
partition of the remaining vertices into classes $(L_c, R_c)$. In a class, the
vertices of $L_c$ (in $G$) and of $R_c$ (in $H$) have the same adjacency to the
matched vertices, and only a vertex of $L_c$ can be matched to one of $R_c$.
The bound of the node is $|M| + \sum_c \min \{ |L_c|, |R_c| \}$, and $|M|$ is a
feasible value; its evaluation picks the class of the least $\max
\{ |L_c|, |R_c| \}$, and in it the vertex $v$ of $G$ of the largest degree.
Then the children match $v$ to each vertex $w$ of $R_c$, by decreasing degree
in $H$, splitting each class into the neighbors and the non-neighbors of $v$
and of $w$ (a class empty on either side is dropped); the last child leaves $v$
unmatched, and the estimate of each child is its bound.

<a id="lem-13-43"></a>**Lemma 13.43** (The bound of McSplit). The bound of a
node bounds the size of every common induced subgraph that extends its
matching, and its children cover them.

*Proof.* Let $M' \supseteq M$ be the matching of a common induced subgraph. A
pair $(x, y) \in M' \setminus M$ has the same adjacency to the matched vertices
in $G$ and in $H$, since the subgraphs are isomorphic under $M'$; hence, $x$
and $y$ are in the same class. The pairs of a class are a matching between
$L_c$ and $R_c$, of size at most $\min \{ |L_c|, |R_c| \}$, which gives the
bound. For the cover, either $v$ is matched in $M'$, to some $w \in R_c$ by the
first argument, and $M'$ extends the child of $w$, whose classes are those of
the vertices with the same adjacency to the matched vertices and to the pair
$(v, w)$; or it is not, and $M'$ extends the last child. $\square$

Since the estimates of the children are not monotone in general (cf. Exercise
13.15), `prune_level` is not valid for this problem. Also, `check( n )` tests
that a matching induces isomorphic subgraphs, and `modular_product()` gives the
modular product of $G$ and $H$, whose largest clique has the size of the
largest common induced subgraph. On four pairs of random graphs of 7 or 8 and 8
vertices, the test `bb-domains` compares the value of the sequential search, of
the stack stealing and of the distributed queues with the clique of the modular
product found by `MaxClique` (i.e., by a different algorithm on a different
graph). As the vertices are stored in 16 bits, each graph has at most 65536
vertices.

### The subgraph isomorphism

In [`SubgraphIsomorphism.h`][SubgraphIsomorphism.h], `SubgraphIsomorphism` is
the problem of an embedding of a pattern graph into a target graph (the fields
`pattern` and `target`), i.e., of an injection of its vertices that maps its
edges to edges (and, with `induced`, its non-edges to non-edges). It is solved
in the modes `decide` (whether there is one) and `enumerate` (how many there
are) of [§13.14](#sec-13-14). Its values are all 0, since any embedding is a
solution, and its bounds are the default 0 of `BasicEvaluation`. A node gives
each vertex $p$ of the pattern a domain $D_p$ of target vertices, stored as a
bitset; at the root, $D_p$ holds the target vertices of degree at least that of
$p$. The evaluation finds the node infeasible if a domain is empty, or if the
union of the domains of the unassigned vertices (those with more than one
value) is smaller than their number. If all the domains are single values, the
node is feasible when they make an embedding and infeasible otherwise. In the
remaining case the evaluation picks the unassigned vertex of the smallest
domain (of the largest degree on ties), and the children give that vertex each
value $t$ of its domain, by increasing number. Each child removes $t$ from the
other domains and restricts the domains of the neighbors of the vertex to the
neighbors of $t$ (and, with `induced`, those of its non-neighbors to the
non-neighbors of $t$); this is the forward checking of constraint programming.
Finally, `lad( file )` reads a graph in the format of the solver LAD (the
number of vertices, then, for each vertex, its degree and its neighbors,
counted from 0, an edge given in one direction being taken in both), and
`check( n )` tests an embedding.

<a id="lem-13-44"></a>**Lemma 13.44** (The pruning of the subgraph
isomorphism). No embedding is lost by the root, by the tests of infeasibility,
or by the branching: every embedding $f$ with $f(p) \in D_p$ for every $p$
belongs to exactly one child of a node that is branched.

*Proof.* An embedding maps a vertex $p$ to a vertex of degree at least that of
$p$, since the neighbors of $p$ go to distinct neighbors of $f(p)$; this
gives the root. If a domain is empty, no $f$ exists. The values of the
unassigned vertices are distinct and lie in their domains, hence in the union,
which therefore has at least as many elements as they are. The child of the
value $f(v)$ of the vertex $v$ of the branching keeps $f$, since $f$ is
injective ($f(q) \ne f(v)$ for $q \ne v$) and maps the neighbors of $v$ to
neighbors of $f(v)$ (and, when induced, the non-neighbors to non-neighbors).
As the children give distinct values to $v$, $f$ belongs to one child only. A
node whose domains are all single values is one candidate, which `check()`
accepts if and only if it is an embedding. $\square$

Hence, in the mode `enumerate` the counter `solutions` is the number of the
embeddings, each of which is a distinct node of the tree (cf. [Proposition
13.29](#prop-13-29)). The test `bb-domains` checks six pairs of random graphs
(patterns of 4 or 5 vertices, targets of 9, two of the pairs induced) by the
sequential search, the shared queue, the depth-bounded skeleton and the stack
stealing. In it, the count has to be that of an enumeration of all the
injections, and the mode `decide` has to find an embedding if and only if one
exists.

### The quadratic assignment

In [`QAP.h`][QAP.h], `QAP` is the quadratic assignment problem of Koopmans and
Beckmann [[176]](Z-bibliography.md#ref-176): given the flows $F = (f_{ij})$
between $n$ facilities and the distances $D = (d_{kl})$ between $n$ locations,
it is

$$
\min_\pi \sum_{i,j} f_{ij} \, d_{\pi(i) \pi(j)}
$$

over the permutations $\pi$, with the bound of
Gilmore [[77]](Z-bibliography.md#ref-77) and
Lawler [[166]](Z-bibliography.md#ref-166). Its function `qaplib( file )` reads
an instance of QAPLIB [[78]](Z-bibliography.md#ref-78) (the size, then the two
matrices) and calls `prepare()`, which orders the facilities by decreasing
total flow (in and out, the lower number first on ties); note that a program
that sets the matrices itself has to call it too. A node assigns the first $d$
facilities of this order to locations, and its children assign the next
facility to each free location, in increasing order, with no estimate (the
least `long`, so that a child gets the bound of its parent until it is
evaluated). Also, `child( n , k )` gives the child $k$ at once, without
evaluating $n$; together with `arity( d )` $= n - d$, this makes `QAP` a
`RadixBranchAndBound`. With $U$ the facilities left and $L$ the locations left,
the bound of a node is the cost of the pairs of assigned facilities plus the
value of the linear assignment of $U$ to $L$ whose cost of $i \to l$ is

$$
c_{il} = f_{ii} d_{ll}
       + \sum_{j \text{ assigned}} \bigl( f_{ij} d_{l \pi(j)} + f_{ji} d_{\pi(j) l} \bigr)
       + \langle f_{i, U \setminus \{i\}}, d_{l, L \setminus \{l\}} \rangle_- ,
$$

where $\langle \cdot , \cdot \rangle_-$ is the least scalar product of the two
vectors, obtained by sorting the first up and the second down. We solve the
linear assignment by `linear_assignment( c , m )`, the Hungarian method with
potentials [[177]](Z-bibliography.md#ref-177), in $O(m^3)$ for a square matrix
of size $m$ given by rows. A complete assignment is feasible, with its cost
(`cost( n )`) as value.

<a id="lem-13-45"></a>**Lemma 13.45** (The Gilmore-Lawler bound). For every
completion $\pi$ of the assignment of a node, the cost of $\pi$ is at least the
bound of the node, for any (possibly asymmetric) matrices.

*Proof.* We split the sum over the ordered pairs $(i, j)$ by the kind of $i$
and $j$. The pairs of two assigned facilities give the fixed cost. A pair with
$i \in U$ and $j$ assigned, and the pair $(j, i)$, give the middle terms of
$c_{i \pi(i)}$; the pair $(i, i)$ with $i \in U$ gives $f_{ii}
d_{\pi(i)\pi(i)}$. The pairs $(i, j)$ with $i \ne j$ both in $U$ are counted
once, by their first facility $i$, as $\sum_{j \in U \setminus \{i\}} f_{ij}
d_{\pi(i) \pi(j)}$, the scalar product of the flows of $i$ with a permutation
of the distances from $\pi(i)$ to $L \setminus \{\pi(i)\}$; by the
rearrangement inequality it is at least the least scalar product. Hence, the
cost of $\pi$ is at least the fixed cost plus $\sum_{i \in U} c_{i \pi(i)}$,
and the latter is at least the value of the linear assignment. $\square$

Since each ordered pair is counted once, by its first facility, the bound holds
for asymmetric matrices too, and the rearrangement inequality holds for any
real entries. However, the code computes in `long` and does not check for an
overflow, which may occur on instances with "large" flows and distances; also,
as the locations are stored in 16 bits, one has $n \le 32767$. In the test
`bb-domains` we solve the instances `chr12a`, `had12` and `nug12` of QAPLIB by
the stack stealing with 4 workers, with the published optimum plus 1 as the
initial incumbent, and check their published optima 9552, 1652 and 578 (a light
run leaves out `nug12`).

### The permutation flowshop

In [`Flowshop.h`][Flowshop.h], `Flowshop` is the permutation flowshop of the
least makespan, $F_m | \mathit{prmu} | C_{\max}$, with the one-machine and the
two-machine bounds of Lageweg, Lenstra and Rinnooy
Kan [[79]](Z-bibliography.md#ref-79). Its $n$ jobs are processed on the $m$
machines in the same order, the job $j$ taking $p_{kj}$ on the machine $k$ (the
field `p`, by machines), and the makespan of a sequence is the time at which
its last job leaves the last machine. A node fixes a head $\sigma_1$ and a tail
$\sigma_2$ of the sequence, with the unscheduled jobs $U$ in between. Let $f_k$
be the completion time of $\sigma_1$ on the machine $k$ (the least head $\min_j
\sum_{l < k} p_{lj}$ if $\sigma_1$ is empty), $b_k$ the time from the start of
$\sigma_2$ on $k$ to the end (the least tail if it is empty), and $r_k =
\sum_{j \in U} p_{kj}$. Then the one-machine bound is $\max_k (t_k + b_k)$ with
$t_0 = f_0 + r_0$ and $t_k = \max \{ t_{k-1}, f_k + r_k \}$. The two-machine
bound is the largest, over the pairs $k < l$ of machines, of the makespan of
the two-machine flowshop on $U$ with the time lags $\sum_{k < i < l} p_{ij}$,
started at $f_k$ and $f_l$ and followed by $b_k$ and $b_l$. This makespan is
taken in the order of Johnson [[178]](Z-bibliography.md#ref-178) for the pair,
which `prepare()` computes once on all the jobs. A complete sequence is
feasible, with its makespan as value, and the field `bound` chooses the bound
(`Bound::one_machine`, or `Bound::two_machine`, the default).

According to the field `branching`, the children of a node append a job of $U$
to $\sigma_1$ (forward) or prepend it to $\sigma_2$ (backward). The direction
is fixed (`forward`, the default, or `backward`), alternates with the depth
(`alternate`), or is chosen at each node, on the bounds of the children of both
directions, by one of the rules of Gmys et
al. [[208]](Z-bibliography.md#ref-208): `dynamic` (their MinBranch) takes the
direction with the fewer children whose bound is below the incumbent, the larger
sum of their bounds on ties and the forward one on ties again, `max_sum` the
larger sum of the bounds (the forward one on ties), and `min_min` the
direction in which the least bound of all these children occurs fewer times,
then the one with more children pruned by the incumbent, and the backward one
on ties. A node with one job left has a single completion, which its bound
evaluates (it is feasible, with that makespan as value). We compute the bound of each
child when the node is branched, and use it as its estimate, which its
evaluation does not compute again. The children come by increasing job, or,
with `sort_children`, by increasing bound (the job on ties). Furthermore,
`make_worker( i )` gives an evaluator that keeps the incumbent of `cutoff( z )`
([§13.1](#sec-13-1)), which the dynamic branching needs. Also, `child( n , k )`
gives the child $k$ of a node without evaluating it, except with the dynamic
branching, whose tree depends on the incumbent ([§13.15](#sec-13-15)); `arity(
d )` is $n - d$. Finally, `Flowshop::taillard( id )` builds the instances
`ta001` to `ta120` of Taillard [[80]](Z-bibliography.md#ref-80) from their
seeds, by the generator of the paper, and `taillard_optimum( id )` gives the
proven optimal makespans of the list of Taillard (updated in 2015) and of Gmys
et al. [[208]](Z-bibliography.md#ref-208) [[209]](Z-bibliography.md#ref-209),
i.e., of all the instances but `ta051`, `ta054`, `ta055`, `ta059`, `ta060`,
`ta081`, `ta085` to `ta089` and `ta102`, still open (the value $-1$ for these).

<a id="lem-13-46"></a>**Lemma 13.46** (The one-machine bound). For every
completion of the head and of the tail of a node, the makespan is at least the
one-machine bound.

*Proof.* In any completion the jobs of $U$ are processed on the machine $k$ one
at a time, after the head and before the tail. They start at $f_k$ at the
earliest (when the head is empty, the least head bounds the start of the first
job on $k$), and the tail needs $b_k$ after its start on $k$; hence, the
machine $k$ finishes $U$ at a time $T_k \ge f_k + r_k$, and the makespan is at
least $T_k + b_k$. Moreover, the last job of $U$ on the machine $k$ ends there
after it ends on the machine $k - 1$, which gives $T_k \ge T_{k-1}$, and by
induction $T_k \ge t_k$. $\square$

For the two-machine bound we rely on [[79]](Z-bibliography.md#ref-79): it is
the optimal makespan of a relaxation in which only the machines $k$ and $l$ are
capacitated (the machines between them being delays), which the order of
Johnson solves exactly, by the rule of Mitten
[[236]](Z-bibliography.md#ref-236) for the time lags (Johnson's rule on the
times $p_{kj} + \lambda_j$ and $p_{lj} + \lambda_j$, $\lambda_j$ being the lag
of
the job $j$). The order computed once on all the jobs and restricted to $U$ is
that of the rule on $U$, since the rule compares each job by its own times
only; the start times $f_k$, $f_l$ and the tails $b_k$, $b_l$ do not change
it, since the makespan is the largest of $f_l + \sum_{j \in U} p_{lj} + b_l$,
of $f_k + r_k + b_k$, both constant, and of $f_k$ plus the makespan from 0 of
the two-machine problem plus $b_l$, which the order minimizes. The test
`bb-domains`
checks four random flowshops of 7 jobs on 4 machines, solved by the shared
queue with both bounds and the four branchings, against the enumeration of all
the permutations. It also checks the instance `ta001`, solved by the stack
stealing with the dynamic branching, 4 workers and the optimum plus 1 as the
initial incumbent, against its optimum 1278.

### The unbalanced tree search

In [`UTS.h`][UTS.h], `UTS` is the Unbalanced Tree Search benchmark of Olivier
et al. [[73]](Z-bibliography.md#ref-73), cast as a problem of the mode
`enumerate` whose tree is implicit and whose count of nodes is the answer. A
node holds its depth and the 20 bytes of the state of a random generator: for
the child $i$, the state is the SHA-1 digest [[179]](Z-bibliography.md#ref-179)
of the state of its parent followed by the four bytes of $i$ (most significant
first); for the root, it is the digest of 16 zero bytes followed by the four
bytes of the seed. In each state, the last four bytes with the sign bit cleared
are the random number $r$ of the node, read as the probability $u = r /
2^{31}$. We compute the digest by the structure `SHA1` of the header, a plain
implementation of the standard for messages of a few bytes. In a binomial tree
the root has $\lfloor b_0 \rfloor$ children, and any other node has $m$
children if $u < q$ and none otherwise. In a geometric tree the number of
children of a node of depth $d$ is $\lfloor \log(1 - u) / \log(1 - p) \rfloor$
with $p = 1 / (1 + b_d)$, i.e., geometric of mean $b_d$. Here $b_d = b_0$ at
the root and otherwise $b_0 (1 - d / g)$ (`linear`), $b_0 d^{- \log b_0 / \log
g}$ (`expdec`), $b_0^{\sin(2 \pi d / g)}$ up to $d = 5 g$ and 0 below
(`cyclic`), or $b_0$ for $d < g$ and 0 below (`fixed`), with $g$ the depth
parameter (`gen_mx`); a node of a geometric tree has at most 100 children. The
trees of the benchmark are T1 (geometric, fixed, $b_0 = 4$, $g = 10$, seed 19),
T2 (geometric, cyclic, $b_0 = 6$, $g = 16$, seed 502) and T3 (binomial, $b_0 =
2000$, $m = 8$, $q = 0.124875$, seed 42). They are given by `UTS::t1()`, `t2()`
and `t3()`, whose comments give 4130071, 4117769 and 4112897 nodes, and any
other tree by `UTS::geometric()` and `UTS::binomial_tree()`.

All the nodes are feasible, of value 0, and therefore `solutions` counts the
nodes of the tree (cf. [Proposition 13.29](#prop-13-29)). The children come one
at a time, and `child( n , k )` gives the child $k$ of a node at once; hence,
the searches that send a node as the path that leads to it rebuild it without
an evaluation. Since the number of the children depends on the node (not only
on its depth), `UTS` is not a `RadixBranchAndBound`; its nodes are trivially
copyable, and travel over MPI as they are. The test `bb-domains` counts three
"small" trees (a linear and a cyclic geometric one and a binomial one) by the
sequential search, the work stealing, the budget and the ordered skeletons,
with tasks as paths and 4 workers, against the plain recursion `count( n )` of
the header; no test checks the counts of T1, T2 and T3.

## 13.21 Benchmark {#sec-13-21}

We measure the schemes
by [`tools/BranchAndBoundBench.cpp`][BranchAndBoundBench.cpp], which the table
F of [`tools/bench/campaign.sh`][campaign.sh] runs on two problems (its rows
`knapsack` and `tsp-bb`), each giving one part of Table 13.4. The first is made
of random 0-1 knapsacks of the strongly correlated class of Pisinger, with 90
items of weight at most 1000 (the seeds 3, 8 and 13) and values of type
`double`. Their feasible values are exact, since the profits are integer and
their sums much smaller than $2^{53}$, while the fractional bounds are rounded.
Our second problem is the tree of the partial tours of random traveling
salesperson problems with 24 cities of the unit square (the seeds 2, 3 and 4).
Its B&B is the `TourTree` of [§13.6](#sec-13-6), with the bound $g + h$ of the
minimum spanning tree heuristic ([Chapter 5](05-heuristics.md#ch-5)) in double
precision; in all the runs the selection is best-first. While the sequential
search runs on one core, each parallel scheme runs on $t$ cores, for the
numbers of cores in the header of the table, with one worker per core, the
cores of one NUMA node and the memory on that node. On each of the three
executors we run the shared queue, the distributed queues, the rounds (one node
per worker and round), the SelfSplit (with and without the shared incumbent),
the work stealing and the MultiQueue. The farm runs with $t - 1$ workers and
its master on FastFlow, and the search over MPI with one process per core. We
run each configuration twice, each run in a separate process, and the gap
between the two runs is the A/A noise of the machine, which the note of the
table gives.

As the time we take the wall-clock time measured by the `Stopwatch` of the
search, which starts when `solve()` starts. Hence, it does not include the
generation of the instance, the sorting of the items, the dynamic program that
checks the optimum, nor (for MPI) the start of the processes and `MPI_Init`. It
does include the start of the threads of the parallel searches, since by
default the benchmark gives them no executor and each search builds a pool;
with `--executor once` (since the next release) the benchmark builds one
executor of `--threads` threads before the first run, starts its threads by
an empty run, lends it to every search by `set_executor()` (the last argument
of `parallel_branch_and_bound()`), and prints the seconds of that start on
stderr as a line `start,<runtime>,<threads>,<seconds>`, which on short runs
separates the start of the threads from the search. We state the machine and
the compiler in the note of the table.

**Table 13.4.** The B&B schemes on the two problems of table F described above,
in two parts, `knapsack` and `tsp-bb`. In each part a row is a search and a
column a number of cores; each cell is the time in seconds summed over the
three instances of the problem, each the median of its two runs, and in
parentheses the speedup over the row `B&B sequential`, i.e., the sequential
search on one core; an empty cell is a search that did not solve every
instance. The note under each part gives the machine and the A/A noise.

--8<-- "tables/branch-and-bound-schemes.md"

The table is a placeholder until it is measured on an idle machine. For each
run, our benchmark also writes the counters by which one can read the anomalies
(cf. [§13.7](#sec-13-7)). They are the nodes evaluated (the column `expanded`
of the CSV, in the format shared with the benchmark of A$^*$), branched
(`reexpanded`) and pruned (`duplicates`), and the largest queue (`stored`).
Also, it writes the load balance LB (the largest number of evaluations of a
worker over their mean) and the communication overhead CO (the nodes sent to
another worker over those generated). With `--slow`, each evaluation first
performs a fixed amount of busy work, as a bound computed by an "expensive"
relaxation would; this moves the comparison toward the regime the layer is
meant for. Finally, `--limit` and `--time` (since the next release) give the
node limit and the time limit of the options, and a run stopped by one of them
writes its counters with the status `node_limit` or `time_limit`.

On the example problems of [§13.20](#sec-13-20), the same benchmark measures
the searches of [§13.14](#sec-13-14) to [§13.19](#sec-13-19), which its options
select. In particular, `--domain` chooses the problem: `clique` and `qap` read
their instance from `--file`, `flowshop` builds the instances of Taillard given
by `--ids`, `uts` the trees given by `--size`, and `sip` and `mcs` random pairs
of graphs of the sizes given by `--size`. With `--algo` one chooses the scheme
(the four skeletons, `ivm` for the intervals and, compiled for MPI, `hub` for
the master, hubs and workers). Then `--indexed`, `--spawn`, `--budget`,
`--stealall` and `--discrepancy` set the options of the skeletons, `--race` and
`--racenodes` the race, `--checkpoint` and `--every` the segments, `--cluster`
and `--unit` the hubs, `--mode` the mode, `--prune` the option
`prune_level`, `--lazy` the option `lazy_children` (since the next release),
`--dominance` the option `dominance` (the nodes it discards are counted in the
column `duplicates` with the pruned ones), and `--ties_by_depth` the option
`ties_by_depth`; with
`--algo affinity` it measures the affinity of [§13.24](#sec-13-24), and
`--locality-select`, `--locality-count`, `--locality-abs`,
`--locality-gap`, `--locality-scan` and `--locality-locked-scan` set the
fields `select`, `count`, `abs`, `gap`, `scan` and `locked_scan` of
`BBLocalOptions` for it, for the shared queue and for the sequential search
(their defaults are those of the library). Since the next release,
`--stickiness` and `--pending` set the options `stickiness` and
`pending_batch` of the MultiQueue and of the pool of the affinity,
`--locked-pool 1` puts that pool back under one lock, `--steal-group` sets the
groups of victims of the work stealing, and `--executor` is described above;
`--help` prints the options. In Table 13.5 there is one part per problem: the
clique of the graph `brock200_1` with `prune_level`, the quadratic assignment
`nug12` and the flowshop `ta001` with the two-machine bound, each with its
optimum plus 1 as
the initial incumbent, and the tree T1 of UTS in the mode `enumerate`. With the
optimum given, by [Propositions 13.32](#prop-13-32) and [13.39](#prop-13-39)
the nodes evaluated by the skeletons and by the intervals do not depend on the
number of the workers, and the times measure only the exploration. We measure
the time as for Table 13.4, and write the counter `recomputed` of each run
(i.e., the price of the tasks given as paths and of the steals of intervals) in
the last column of the CSV, which has the same name.

**Table 13.5.** The depth-first schemes on the example problems, in four parts,
`clique` (`brock200_1`), `qap` (`nug12`), `flowshop` (`ta001`) and `uts` (T1).
In each part a row is a search, i.e., the sequential search with the
depth-first selection, the four skeletons with tasks as nodes and as paths, the
intervals (for `qap` and `flowshop` only), the shared queue after a race of
three selections, and the hubs over MPI, and a column a number of cores; each
cell is the time in seconds, the median of two runs, and in parentheses the
speedup over the row of the sequential search; an empty cell is a search that
does not apply to the problem. The note under each part gives the machine and
the A/A noise.

--8<-- "tables/branch-and-bound-domains.md"

The table is a placeholder until it is measured on an idle machine.

## 13.22 Notes and references {#sec-13-22}

Branch-and-bound goes back to Land and Doig [[146]](Z-bibliography.md#ref-146),
who solved discrete programs by partitioning the feasible region and bounding
each part by the Linear Programming relaxation. Our bound of the knapsack is
the fractional relaxation of Dantzig [[147]](Z-bibliography.md#ref-147), and
the classes of the random instances are among those that
Pisinger [[148]](Z-bibliography.md#ref-148) discusses in his study of which
knapsacks are "hard". Nau, Kumar and Kanal [[17]](Z-bibliography.md#ref-17)
gave the general formulation of B&B of which A$^*$ and AO$^*$ are special
cases, i.e., the view of [§13.6](#sec-13-6); depth-first B&B on a graph is
treated with the other memory-bounded searches in [Chapter
4](04-memory-bounded.md#ch-4). In the textbook of
Jinnai [[164]](Z-bibliography.md#ref-164), B&B is introduced as a depth-first
search pruned by the incumbent (its section 3.4), and the recursive DFBnB is
given with the successors sorted by $h$ (its section 6.2, Algorithms 8 and 9).
It is worth noting that in its Algorithm 9 a successor $v$ of $u$ is tested by
$g + h(v) < U$, while the bound of $v$ is $g + c(u, v) + h(v)$, which prunes
more.

For the parallel schemes, the survey of Gendron and
Crainic [[16]](Z-bibliography.md#ref-16) gives the classification by type used
in [§13.7](#sec-13-7) and the literature on the anomalies, which Lai and
Sahni [[149]](Z-bibliography.md#ref-149) analyzed early on. Our deterministic
rounds follow the deterministic mode of
FiberSCIP [[18]](Z-bibliography.md#ref-18), and the SelfSplit is that of
Fischetti, Monaci and Salvagnin [[19]](Z-bibliography.md#ref-19). For the work
stealing we follow Blumofe and Leiserson [[20]](Z-bibliography.md#ref-20), with
the steal-half of Hendler and Shavit [[36]](Z-bibliography.md#ref-36) applied
to priority queues. The MultiQueue is that of Rihani, Sanders and
Dementiev [[37]](Z-bibliography.md#ref-37), whose use as a priority scheduler
Postnikova et al. [[38]](Z-bibliography.md#ref-38) studied. Finally, the farm
follows the farm with feedback of FastFlow [[12]](Z-bibliography.md#ref-12),
and we detect the end of the search over MPI by the four-counter method of
Mattern [[11]](Z-bibliography.md#ref-11).

With respect to the parallel B&B solvers of Mixed-Integer Programming, the
layer is a framework of node-level schemes, and it is behind them in what
concerns the problem: it has no cuts, no presolve, no branching rules and no
primal heuristics. It leaves to the problem the parallelism inside an
evaluation (type 1 of [[16]](Z-bibliography.md#ref-16)), and it provides
racing, i.e., the search of several trees with different settings (type 3),
only as the ramp-up of [§13.16](#sec-13-16), and the SelfSplit does its
sampling once instead of in each worker. On the other hand, each scheme runs,
with no change of the program, on any problem that models the concept and on
the three executors. Furthermore, the deterministic rounds and the SelfSplit
give repeatable runs under the stated conditions, the bound reported is valid
whatever the status but `aborted`, and the leaves of a search can seed the next
one. These
properties are checked by the tests of the library; however, we have not
measured their cost against a specific solver.

Our lazy children, modes and skeletons of [§13.14](#sec-13-14)
and [§13.15](#sec-13-15) follow the search skeletons of Archibald, Maier,
Stewart and
Trinder [[67]](Z-bibliography.md#ref-67) [[68]](Z-bibliography.md#ref-68).
Their library separates the search (optimization, decision, enumeration) from
the coordination (the depth-bounded, the budget, the stack-stealing and the
ordered skeletons), and its lazy node generators are our cursors
of [§13.14](#sec-13-14); the order of the ordered tasks by discrepancy, and the
bounds on the runtimes that it gives, are
from [[67]](Z-bibliography.md#ref-67). The racing ramp-up is that of the
Ubiquity Generator framework, which Shinano et
al. [[69]](Z-bibliography.md#ref-69) used to solve open instances of MIPLIB
with ParaSCIP on up to 80,000 cores. In turn, the master, the hubs and the
workers, with the balance of the quantity and of the quality of the work, are
those of ALPS [[70]](Z-bibliography.md#ref-70). Our intervals of leaves are the
Integer-Vector-Matrix of Mezmaz, Leroy, Melab and
Tuyttens [[71]](Z-bibliography.md#ref-71), whose work stealing of private
structures Gmys et al. [[72]](Z-bibliography.md#ref-72) studied on multi-core
processors, both on the permutation flowshop.

The example problems are classical: the coloring bound of the clique is that
of Tomita and Kameda [[74]](Z-bibliography.md#ref-74), computed on bitsets as
San Segundo, Rodríguez-Losada and Jiménez [[75]](Z-bibliography.md#ref-75) do,
and the bound of the common subgraph is that of
McSplit [[76]](Z-bibliography.md#ref-76). For the quadratic assignment we use
the bound of Gilmore [[77]](Z-bibliography.md#ref-77) and
Lawler [[166]](Z-bibliography.md#ref-166), on the instances of
QAPLIB [[78]](Z-bibliography.md#ref-78), and for the flowshop the bounds of
Lageweg, Lenstra and Rinnooy Kan [[79]](Z-bibliography.md#ref-79), on the
instances of Taillard [[80]](Z-bibliography.md#ref-80); the unbalanced tree
search is the benchmark of Olivier et al. [[73]](Z-bibliography.md#ref-73).
Since the bounds of the examples are the classical ones, we make no claim on
their speed w.r.t. the solvers dedicated to these problems.

## 13.23 Exercises {#sec-13-23}

**Exercise 13.1** (`ctest -R PBeFS.bb`). Run Algorithm 13.3 by hand on the
example of [Figure 13.1](#fig-13-1) with the breadth-first and the
best-estimate selections, and check the orders of [Figure 13.4](#fig-13-4).
Then prove that the value returned is the same for each selection, and explain
why the numbers of evaluations differ; the test checks the optimum of each
selection, in both senses, against the dynamic program.

**Exercise 13.2** (`ctest -R PBeFS.bb`). With `shared_incumbent` returning the
optimum, the sequential search returns the status `infeasible`, no node, a
bound at most the optimum, and as many evaluations as with `incumbent` set to
the optimum. Explain each of the four facts from Algorithm 13.3 and [Theorem
13.6](#thm-13-6), and explain what changes when the value returned by
`shared_incumbent` is worse than the optimum.

**Exercise 13.3** (`ctest -R PBeFS.bb-values`). Show that with an integer
`value_type` and bounds rounded toward the inside the test PRUNABLE prunes,
besides the nodes that the double values prune, those whose bound is within
less than 1 of the incumbent. Then explain why this does not imply that each
instance needs fewer evaluations with integer bounds (hint: the rounding
creates ties among the keys of best-first), and why the test compares the
evaluations summed over its instances.

**Exercise 13.4** (`ctest -R PBeFS.bb-shared-thread`). Suppose that in
Algorithm 13.7 a worker lowered `busy` right after PROCESS, outside the lock,
and pushed the children afterwards. Give an interleaving of two workers that
ends the search with a node still to be processed, and show which statement
of [Proposition 13.15](#prop-13-15) fails. The test checks the algorithm as
written: with 1 to 8 workers and each selection it ends with the optimum of the
dynamic program.

**Exercise 13.5** (`ctest -R PBeFS.bb-mq-thread`). In Algorithm 13.8, suppose
that $m$ were raised by $|K|$ after the pushes and lowered by 1 for the node
processed before them. Show that $m = 0$ could then be read while a node is in
a queue, and that the search could end with a suboptimal value. Our test checks
the algorithm as written, which ends with the optimum with 1 to 8 workers and
each selection.

**Exercise 13.6** (`ctest -R PBeFS.bb-det-thread`). In the test one checks
that, with rounds of 4 nodes, the outcome on the knapsack is the same with 1,
2, 3 and 8 workers and at each repetition; explain why by [Theorem
13.18](#thm-13-18), whose first assumption the knapsack satisfies. Then give an
evaluator whose outcome depends on the nodes its worker evaluated before (e.g.,
one that reuses the bound of its previous node when it is the parent), and show
on a "small" tree that the rounds then evaluate different nodes with $p = 1$
and $p = 2$, while each $p$ repeats exactly; this is the weaker form of the
theorem, which the test does not cover.

**Exercise 13.7** (`ctest -R PBeFS.bb-cutoff`). Explain why a worker of the
deterministic rounds must take the incumbent from `cutoff( z )` rather than
from a value it shares with the other workers, by an example in which the
relaxation of a node stops early against a value that another worker has just
found. The test checks, with workers that find infeasible each node whose bound
cannot exceed the $z$ they receive, that the rounds give the same value, bound
and numbers of evaluated and infeasible nodes with 1 to 8 workers.

**Exercise 13.8** (`ctest -R PBeFS.bb-split-thread`). Prove that the SelfSplit
with one worker evaluates exactly the nodes of the sequential search, and that
with $p$ workers and without `split_shared` two runs evaluate the same nodes;
the test checks both on the knapsack. Then show, on a tree in which the optimum
is in the subtree of the last worker, how many nodes the other workers evaluate
without the dive and with it (a question that the test does not cover).

**Exercise 13.9** (`ctest -R PBeFS.bb-scheme`). Write a program that reads the
name of a scheme from its command line and solves a knapsack by
`parallel_branch_and_bound()`, first from the root and then, with three
quarters of the capacity, from the leaves of a search carried out to the end on
the original capacity; explain, by [Proposition 13.24](#prop-13-24), which
leaves it has to give back and with which bounds. The test does both with each
named scheme, giving back all the leaves with an unknown bound.

**Exercise 13.10** (`ctest -R PBeFS.bb-steal-thread`). Show that the counter
$C$ of [Proposition 13.22](#prop-13-22) must count a thief from before its
exchange, by an interleaving in which a thief that entered $C$ after a
successful exchange lets another worker see $C = 0$ while the stolen nodes are
open. We test the scheme as written, which ends with the optimum with 1 to 8
workers and each selection.

**Exercise 13.11** (`ctest -R PBeFS.bb-modes`). Show that in the mode `decide`
the status `infeasible` of a search stopped by a node limit gives no
information on the existence of a value within the target, while the same
status without a limit does ([Proposition 13.29](#prop-13-29)). Then explain
why the mode `enumerate` counts each feasible node of the knapsack once with
each of the eleven named schemes, and why the SelfSplit must skip its dive in
that mode; the test checks the count against a recursion on `evaluate` and
`branch`.

**Exercise 13.12** (`ctest -R PBeFS.bb-cutoff`). The searches call `cutoff( z
)` with $+\infty$ in the modes `decide` and `enumerate`. Give an evaluator that
fences each node by the $z$ it receives, as the one of the test does, and show
that with the incumbent passed in the mode `enumerate` it would make the count
of [Proposition 13.29](#prop-13-29) depend on the order in which the feasible
nodes are found. The test checks the fencing in the mode `optimize` only.

**Exercise 13.13** (`ctest -R PBeFS.bb-skel-thread`). Give an interleaving of a
thief and of its victim in which the thief withdraws its request by a plain
store of "free", instead of the exchange from "requested by $j$", and the
answer of the victim is lost with its tasks in it; show which claim
of [Proposition 13.31](#prop-13-31) fails, and that $\pi$ never returns to 0.
Our test checks the protocol as written, with the four rules, with 1, 2, 3 and
8 workers and with `steal_all` for 3 workers.

**Exercise 13.14** (`ctest -R PBeFS.bb-skel-thread`). With tasks as paths and
an evaluator without `child( n , k )`, show that the rebuild of a task of depth
$l$ below the root adds $l$ to `recomputed`, and that a skeleton with
`depth_bounded` and spawn depth $d$ adds at most $\sum_{l = 1}^{d} l \, T_l$,
$T_l$ being the tasks of depth $l$. Then explain why on the tree of UTS, whose
evaluator gives `child( n , k )`, `recomputed` stays 0 and `evaluated` equals
the number of the nodes with paths too, as the test checks.

**Exercise 13.15** (`ctest -R PBeFS.bb-skel-thread`). Prove that `prune_level`
is valid for `MaxClique` ([Lemma 13.41](#lem-13-41)) and not for
`MaxCommonSubgraph`, by a node of the latter whose second child has a larger
bound than its first. In the test one checks, on a random graph of 60 vertices,
that the clique is the same with and without the option and that the option
builds fewer children.

**Exercise 13.16** (`ctest -R PBeFS.bb-race`). Show that with zero tolerances
the closed leaves of the winner of a race never lower the bound of line 8 of
Algorithm 13.17 below the final incumbent, and give a case with a positive
relative tolerance in which they do, so that the scheme started only from the
open leaves would report a bound that is not valid. The test checks, with zero
tolerances, that the bound is the optimum with budgets of 5, 50 and 100000
nodes before each named scheme.

**Exercise 13.17** (`ctest -R PBeFS.bb-checkpoint`). Suppose that a run is
stopped by the system while `bb_write_checkpoint()` writes its file. Show that
the next run starts from the checkpoint of the previous segment, and that
by [Proposition 13.35](#prop-13-35) it loses at most the evaluations of one
segment. Then explain why the counters of the resumed run are at least those of
the stopped one, as the test checks with segments of 6 evaluations and a node
limit of 20.

**Exercise 13.18** (`ctest -R PBeFS.bb-hub-mpi`). Show that with `need_work`
equal to 0 a donor with one node gets an order, donates nothing and reports,
and that the hub may pair it again at once; then prove that the messages
of [Proposition 13.36](#prop-13-36) are still finite once all the queues are
empty. The test runs clusters of 1, 2 and 4 processes with a `need_work` of
2 (the default) and of 6.

**Exercise 13.19** (`ctest -R PBeFS.bb-ivm-thread`). On the radix $(4, 3, 2,
1)$ of the permutations of four elements, compute by the arithmetic of [Lemma
13.37](#lem-13-37) the half of the interval $[N(0, 2, 1, 0), N(4, 0, 0, 0))$
and the first leaf of the second half; list the ancestors that the thief
recomputes, and check that each of them has its first leaf before the cut. The
test checks that, with the optimum given, the nodes evaluated with 1 to 8
workers are as many as with one ([Proposition 13.39](#prop-13-39)).

**Exercise 13.20** (`ctest -R PBeFS.bb-domains`). Prove that the two-machine
bound of the flowshop is at least the one-machine bound restricted to the two
machines $k$ and $l$, and give a flowshop of 3 jobs on 3 machines in which it
is larger. We test both bounds and the four branchings against the enumeration
of all the permutations, and the optimum 1278 of `ta001`.

**Exercise 13.21** (`ctest -R PBeFS.bb-domains`). Prove that the bound
of [Lemma 13.45](#lem-13-45) is the cost of the assignment when $d = n - 1$.
Then decide whether the bound of a child of `QAP` can be smaller than that of
its parent, and explain why line 20 of Algorithm 13.3, which keeps the larger
of the two, makes the answer irrelevant to the correctness. The test checks the
published optima of `chr12a`, `had12` and `nug12`.

**Exercise 13.22** (`ctest -R PBeFS.bb-values`). The checkpoints and the search
over MPI write the values as their bytes. Show that the type `Rational` of the
test satisfies the condition of `SerializableBranchAndBound` on the values, and
explain why its incumbent is read under the lock of `BBIncumbent` and why the
MultiQueue refuses it, which the test checks.

**Exercise 13.23** (`ctest -R PBeFS.bb-scheme`). The test reads back by
`bb_scheme()` the names of the first seven schemes only. Write the check of the
four names of the skeletons, and explain why a race before the scheme `ordered`
makes the worker 0 order the tasks below the open leaves of the winner rather
than below the root.

**Exercise 13.24** (`ctest -R PBeFS.bb-inc`). The test checks that a re-solve
after a batch with no event evaluates no node. Prove it from the proof of
[Theorem 13.27](#thm-13-27) for a search that ended with no limit, first with
zero tolerances and then with positive ones, and say which leaves a node limit
leaves in $S$.

## 13.24 Locality, the values of the children and the feeds {#sec-13-24}

We now consider an evaluator whose cost depends on the order of the nodes, as
one that keeps the state of the last node it evaluated (e.g., a model with the
changes along the path from the root, solved again from the solution of that
node): moving it from a node $a$ to a node $b$ undoes the changes from $a$ up
to their lowest common ancestor $\ell(a, b)$ and applies those down to $b$, and
these moves may cost as much as the evaluations themselves. The same evaluator
often evaluates the children of a node as soon as it generates them (the
*eager* evaluation), and the processing of the root may take a "large" part of
the whole search. This section describes what the library offers for the three
cases ([`BBLocality.h`][BBLocality.h] and
[`AffinityBranchAndBound.h`][AffinityBranchAndBound.h]), and what it preserves
of [§13.4](#sec-13-4). Each search keeps, when asked, the *trail* of a node (a
`BBTrail`, made by `bb_trail()`), i.e., a pointer to the trail of its parent
with the depth and the height $h(n)$, the sum of the costs of the edges from
the start of the search (each 1, unless the problem gives `move_cost( n )`, the
cost of the edge into $n$, which must be nonnegative), and the *move cost*
between two nodes is

$$
d(a, b) = h(a) + h(b) - 2 \, h(\ell(a, b)) ,
$$

which is the length of the path between them in the tree when the costs are 1
(`bb_distance()`). Each trail points also to the start of its chain and to an
ancestor, its *jump*, chosen by the rule of the skew-binary random-access lists
of Myers [[205]](Z-bibliography.md#ref-205): the jump of a child is the jump of
the jump of its parent if the parent is as far (in depth) from its jump as this
is from its own, and the parent otherwise. The ancestor of a given depth and
$\ell(a, b)$ (`bb_meet()`) are then found in $O(\log \delta)$ steps, $\delta$
being the depth, instead of the $O(d(a, b))$ steps of the walk along the
parents, which with deep trees (e.g., a 0-1 problem of 1000 variables) made
each move cost as expensive as an evaluation; $|h(a) - h(b)|$
(`bb_near_bound()`), computed in $O(1)$, bounds $d(a, b)$ from below, since
$d(a, b) - |h(a) - h(b)| = 2 (\min\{h(a), h(b)\} - h(\ell(a, b)))$ and the
heights do not decrease from a node to its descendants, and a candidate whose
bound is not below the best move cost found is not looked at further. A
negative cost would break the bound (and only the choice among the
candidates, not the correctness): since the next release `bb_trail()` rejects
it with `std::invalid_argument`. With `locality.count` the searches sum in
`BBStats::moved` the move costs between the nodes that each worker evaluates
one after the other; this is the measure of the counts below, which involves no
timing.

### The values of the children and the ties

An evaluator that evaluates a child when it generates it may find a feasible
value $v$ of the child on the way; it gives it with the child, by
`sink( c , e , v )` or in the member `feasible` of `BBChild`, and PROCESS
offers it to the incumbent before the test of line 26 of Algorithm 13.3.
Without it, the value reaches $z$ only when the child is extracted, and with
best-first this happens only after the nodes of smaller bound have been
extracted.
Since the value is a value of an element of $X(m)$, offering it earlier only
lowers $z$ earlier, and [Lemma 13.4](#lem-13-4) and the theorems that follow
hold unchanged; what changes is the number of evaluations, as the following
proposition shows.

<a id="prop-13-47"></a>**Proposition 13.47** (The delayed value of a child).
Assume best-first, no limit, and that the child $m$ of value $v$ is the one
that gives the final incumbent $z = v$. If its value is offered only at the extraction of $m$,
best-first evaluates, besides the nodes it evaluates when the value is offered
at the generation, the nodes $n$ extracted between the generation and the
extraction of $m$ with $\beta(n) \ge \theta(v)$ that the incumbent of the
moment does not prune, where $\theta$ is the threshold of [Lemma
13.3](#lem-13-3); all of them have $\beta(n) \le \beta(m)$.

*Proof.* With the value offered at the generation, from then on a node of
bound at least $\theta(v)$ is pruned at line 17 or line 26 without its
evaluation. With the value offered at the extraction, the incumbent stays above
$v$ until $m$ is extracted, which by best-first happens only after the open
nodes of bound less than $\beta(m)$ (and those of bound $\beta(m)$ before it
in the order of the ties); each of them that the incumbent of the moment does
not prune at line 17 is therefore evaluated.
$\square$

With zero tolerances and a child whose bound equals its value (e.g., a
relaxation whose solution is feasible) the band $[\theta(v), \beta(m)]$ holds
only the ties of $v$; with an absolute tolerance just below 1 on an integer
objective, as is typical, it holds the nodes of bound in $[v - 1 + \tau, v]$,
which may be "many". On an instance of a caller of the library with this
tolerance, the final incumbent was found by a child whose bound was larger than
the bounds of the 1228 nodes that the search evaluated in between, 2991
evaluations against the 1763 of the same caller's own best-first search, which
offered the value at once. The test `bb-local` checks the optimum with and
without the values, and that the values never increase the evaluations on the
random trees of [`RandomTree.h`][RandomTree.h].

The second difference from the textbook best-first search is the order of the
ties. Among the nodes of the same key, the queues of the library extract the
deeper first and then the last pushed (`ties_by_depth`, true by default),
which is the order of the textbook search that we compare with below; with
`ties_by_depth = false` they extract the last pushed first. When the children inherit the bound of their parent, the
two orders coincide, since the children are both the deepest and the last
pushed nodes of the least bound; they differ when the children have bounds of
their own, as with the eager evaluation, and then the deeper first goes on
toward the leaves and finds the feasible values earlier. On the cliques of
Table 13.6 with the eager evaluation, the order of the pushes alone evaluates
1794, 1655 and 2106 nodes, against the 1612, 1647 and 1836 of the order by
the depth, which are those of the textbook search.

### The selection by locality

With `locality.select` (the options `BBLocalOptions`), a worker extracts,
among the open nodes it can choose from whose bound is at most
$\underline\beta + w$, the one of least $d(\ell, \cdot)$, where $\ell$ is the
last node it evaluated, $\underline\beta$ the least of their bounds, and

$$
w = \max \{ \omega_a, \; \omega_r ( z - \underline\beta ) \}
$$

the *window*, with $\omega_a$ `abs` and $\omega_r$ `gap` (only $\omega_a$ while
$z = \infty$); the ties of $d$ go by the order of the queue, and at most
`scan` nodes, taken in that order, are looked at in a queue that only one
worker reads (in the local queue of the affinity below, its nodes in the
window, at most `batch`). In the queue of [§13.5](#sec-13-5) the candidates
are popped from the heap of the keys, the one chosen is removed and the others
are pushed back with their keys, which costs $O(s \log |Q| + s \log \delta)$
for $s$ candidates; `BBStats::scanned` counts them. In a queue under a lock
(the shared queue and the pool of the affinity) this cost is paid while the
other workers wait for the lock, and with nodes that cost about as much as a
few operations on the heap it serializes the search: on knapsacks of 1000
items, whose nodes cost about 6500 instructions each, the scan of 16
candidates in the shared queue added about 27500 instructions per extraction
under the lock with the walk along the parents, and still about 11500 with the
jumps, almost all of them in the pops and pushes of the heap (instructions of
one worker by `callgrind`, which do not depend on the load). Therefore
at most `locked_scan` nodes are looked at under a lock, 1 by default, i.e.,
the selection by locality applies there only when asked for; with
`locked_scan` above 1, the scan is made only by a worker that finds the lock
free (`try_lock`), and one that finds it held, which happens when the
extractions are frequent enough for the workers to meet at the lock, takes the
next node of the queue. Since [Lemma
13.4](#lem-13-4) holds whatever the order of the extractions, the selection
changes neither the correctness nor the bound reported, and we only have to
say what it costs in evaluations.

<a id="prop-13-48"></a>**Proposition 13.48** (The window of the locality).
Under the assumptions of [Proposition 13.7](#prop-13-7), best-first with the
selection by locality of window $w$ evaluates only nodes whose inherited bound
is at most $z^* + w$, where $w$ is the largest window of the extractions; in
particular, with $\omega_a = \omega_r = 0$ it evaluates only nodes whose
inherited bound is at most $z^*$, as best-first does.

*Proof.* As in part (ii) of [Proposition 13.7](#prop-13-7): while $z > z^*$
some open node $m$ holds an optimal element and $\beta(m) \le z^*$, and
therefore $\underline\beta \le z^*$ and the node extracted has a bound of at
most $\underline\beta + w \le z^* + w$; once $z = z^*$, a node extracted with
$\beta \ge z^*$ is pruned at line 17 before its evaluation. $\square$

The extra nodes are therefore those whose bound lies in $(z^*, z^* + w]$,
which with $\omega_r > 0$ shrinks as the gap closes. The work of the selection
is bounded too: an extraction computes at most $\max \{ s, c \}$ move costs
($s$ the scan, `locked_scan` under a lock, and $c$ the batch of the affinity),
each in $O(\log \delta)$ steps, and, with the defaults, none of them under a
lock; the test `bb-local` checks $\text{scanned} \le s$ times the extractions,
and `bb-affinity` the same bound with $\max \{ s, c \}$, and that the shared
queue looks at no node with `locked_scan = 1`. With $w = 0$ the
selection breaks only the ties of the bound, which, since the bounds of a
relaxation often tie (all the children of a node inherit its bound), already
removes part of the moves; Table 13.6 gives the moves with and without it.

### The affinity of the workers

The work stealing keeps each worker in its own part of the tree, with
"short" moves, but its selection is best-first within each queue only, and a
worker may evaluate nodes of a bound far above the best one while the best
nodes wait in the queue of a busy worker; with expensive nodes this makes the
number of evaluations, and with it the time, vary much from run to run. The
shared queue extracts nodes close to the sequential order, with the moves
of a random walk among them. The scheme `affinity`, Algorithm 13.20 (the
pseudocode of the Doxygen comment of
[`AffinityBranchAndBound.h`][AffinityBranchAndBound.h]), is in between: each
worker keeps at most `batch` of its children, those within the window of the
least bound it sees, in a local queue that no other worker reads, and hands
the others to a pool shared by all, from which it takes a node only when the
pool holds one whose bound is better than its own by more than the window.
With depth-first or plunging, DIVE chooses the child with the least bound
$b$ that the worker sees, as the shared queue does with the least bound of its
queue, and the worker evaluates it next only if its bound is at most $b + w$
at that moment (line 6), i.e., under the same test as the nodes it extracts;
otherwise the child goes to the pool (line 7), as line 12 would move it there.

**Algorithm 13.20** (The affinity).

```text
 1  procedure AFFINITY(R)
 2     Q ← R
 3     in parallel, on each worker i = 0, ..., p − 1 do
 4        d ← nil
 5        loop
 6           if d ≠ nil and its bound is at most b + w, b as at line 14,
                then n ← d
 7           else move d, if any, to Q;  n ← NEXT(i)
                if n = nil then return
 8           if a limit is reached then n is a leaf (open); stop; return
 9           K ← PROCESS(n);  ℓ_i ← n;  d ← DIVE(K)
10           put the nodes of K but d in L_i
11           b ← min(the least bound of L_i, the least bound of Q)
12           move to Q the nodes of L_i of bound above b + w, the
                farthest from ℓ_i beyond the first c, and the farthest
                half of L_i if a worker waits and Q = ∅
13  procedure NEXT(i)
14     b ← min(the least bound of L_i, the least bound of Q)
15     if L_i holds a node of bound at most b + w then
16        return the one of least d(ℓ_i, ·) among them, removed
17     if Q ≠ ∅ then return the one of least d(ℓ_i, ·) among the first
             of Q of bound at most b + w, removed
18     wait for Q ≠ ∅, or for the end (Q = ∅ and every L_j = ∅)
```

A worker counts as *busy* from the moment it takes a node from the pool until
its local queue and its dive are empty, and the counter changes under the lock
of the pool; the end, read under the lock, is $Q = \emptyset$ with no busy
worker, as in the shared queue of [§13.8](#sec-13-8).

<a id="prop-13-49"></a>**Proposition 13.49** (Correctness of the affinity).
Under (A1) to (A4) and with $\tau_r \le 1$, Algorithm 13.20 ends, and
[Theorem 13.5](#thm-13-5) and [Theorem 13.6](#thm-13-6) hold for it. Each node
it evaluates has a bound of at most $b + w$, where $b$ is the least bound of
the nodes that its worker sees at the extraction (its own and those of the
pool); a node out of the sight of a worker belongs to the local queue of
another worker and is within $w$ of the least bound of that queue, or is the
node that worker evaluates or dives into.

*Proof.* The open nodes are those of the pool, of the local queues, the dives
and the nodes being evaluated, and each of them is in one place at a time,
since a node moves between a local queue and the pool only under the lock;
hence, the invariant of [Lemma 13.4](#lem-13-4) holds over their union by the
same induction, PROCESS being that of Algorithm 13.3, and a dive moved to the
pool at line 7 only changes the place of an open node. A worker leaves the
count of the busy ones only when it holds no node, and joins it, under the
lock, when it takes one from the pool; therefore, $Q = \emptyset$ with no busy
worker means that no node is open, and the search ends only then, or when
every node of the pool and of a local queue can be pruned (lines 6 and 17 of
Algorithm 13.3, applied to each queue), or at a limit. Each iteration that
does not end processes one node, and the finiteness follows as in [Theorem
13.5](#thm-13-5). A node is evaluated after line 6, which takes the dive
only if its bound is at most $b + w$, or after NEXT, whose lines 15 and 17
apply the same test with the same $b$ (the dive, if any, being then in the
pool); and line 12 leaves in a local queue only nodes within $w$ of its least
bound. $\square$

With $w = 0$ and without the selection by locality, a worker keeps only the
ties of its least bound, and the order is that of the shared queue in which
each worker evaluates first the ties of its own subtree. With one worker every
open node is in its sight, $b$ is the least open bound, and [Proposition
13.48](#prop-13-48) holds for the affinity as it stands, the dives included;
the test `bb-affinity` checks the bound $b + w$ of the evaluations with
depth-first and plunging on the random trees, where a dive taken without the test of line 6 had a bound up to 10
above that of a node evaluated after it, with $w = 0$. With more workers the
bound $b + w$ is relative to the nodes in sight, which need not include the
one holding an optimal element (see below). With $w = 0$ a worker dives only
into a child that no node in its sight beats, so that plunging gives the order
of best-first with the ties broken toward the dive, whereas the sequential
search and the shared queue dive within the fraction `plunge_gap` of the gap.
The hand-over of half of the local queue to a waiting worker plays the role of
the steal, with the difference that the nodes handed over are the farthest
from the last node of the donor, and that they go to the pool, where the next
idle worker takes the best of them; the cost is the lock of the pool at each
extraction from it and at each hand-over, which the evaluation dominates when
it is expensive. The counter `sent` holds the nodes handed to the pool.
When a local queue is longer than $c$, line 12 computes the move cost of each
of its nodes once and sorts them by it, in $O(c \log \delta + c \log c)$.

The pool under one lock has the defect of the shared queue: the lock is taken
at each hand-over and at each extraction from the pool, and with nodes
evaluated in microseconds the workers wait for one another (in the reduced
campaign of the benchmark the affinity with 16 workers took about 12 times
the time of one worker on the knapsacks, as the shared queue did). Since the
next release the pool is by default a MultiQueue, as in [§13.8](#sec-13-8),
with $2p$ queues (one, exact, for $p = 1$). Three parts of Algorithm 13.20
change. First, the least bound of Q at lines 11 and 14 is the least of the
minima of its queues, which a worker reads without locks once in $s$
evaluations ($s$ the option `stickiness`) and lowers by the bounds of the
nodes it hands over in between; a read is $O(p)$ loads of lines that the
other workers write. Second, line 17 pops the better of the first nodes of
two queues, with no selection by locality in the pool, and puts it back if
the least local node is as good; a node popped is pruned if its bound cannot
improve the incumbent, as in the MultiQueue. Third, the end is told by an
atomic counter $m$ of the nodes in the pool, in the local queues, in the dives
and in evaluation, which a worker changes once per node evaluated (by the
children it keeps less the node, before any of them goes to the pool) and by
the nodes it prunes, the decrements possibly kept back (the option
`pending_batch` and the class `PendingShare` of [§13.8](#sec-13-8)); a move
between a local queue and the pool leaves $m$ unchanged. As in Proposition
13.16, $m$ is never below the number of the open nodes, a worker with no
local node that finds the pool empty applies its decrements and stops when
it reads $m = 0$, and Proposition 13.49 holds with its second part relative
to the minima read: with one worker the queue is exact and read before each
decision, and the test `bb-affinity` checks the bound $b + w$ of the
evaluations as above. The pool under the lock is kept for what the
MultiQueue cannot give: values that are not atomic without a lock, nodes that
are not default constructible, a feed, whose end is read under the lock with
the pool, `on_bound`, whose bound reads the pool and the nodes of the workers
at one instant, and the option `locked_pool`.

The affinity may evaluate more nodes than the shared queue, with and without
the selection by locality: a node of another worker within $w$ of the least
bound of its own queue is out of sight, and while the pool is empty a worker
evaluates its own nodes whatever their bound (line 18 would otherwise leave it
idle), so that the final incumbent may be found later. On the strongly
correlated knapsacks of 50 items of `BranchAndBoundCounts` with 16 workers
and 8 seeds, the median of the evaluations is that of the shared queue (8286
and 319770 on two instances, against 8287 to 8692 and 319770 to 319863 of the
affinity with and without the selection), but the largest is 1.6 times it, and
on an instance of 390 nodes it reaches 2408 with the selection and 3605
without; the extra evaluations are nodes of bound above $z^*$ made before the
incumbent reaches $z^*$, which happens after 2202 and 3457 evaluations
against 431 for the shared queue. The selection by locality does not add to
them (it lowers the median of the evaluations of the affinity on two of the
three instances), so that its cost is that of the selection itself, which
the bounds above limit.

### A bound shared by all the nodes and the feed of nodes

When the root is expensive (e.g., its relaxation tightened by rounds of
valid inequalities), the search may start while the caller is still working
on it. The option `shared_bound` is a function, read at each extraction, that
returns a bound valid for all the nodes of the search, e.g., the bound of the
root that the caller keeps raising; a node extracted takes it as its bound if
it is better, the termination test compares it with the incumbent, and the
bound of the Solution is at least it (when it is not above $z$), which is
correct since a bound valid for every element of $X(R)$ is a bound of each
subset. The *feed* `BBFeed` carries nodes to a running search: the caller
pushes them with their bounds and depths as soon as it has them (e.g., the
children of a branching of the root decided before its last round), states
with `pending( b )` a bound $b$ of the nodes still to come, and closes the
feed when no more will come. The sequential search, the shared queue and the
affinity take the feed by `set_feed()`, or `parallel_branch_and_bound()` with
its last argument; a search with a feed starts from its nodes (and from the
nodes given, but not from the root), takes the new ones at each extraction,
and waits for them when it has none. A call of `pending( b )` wakes a search
that waits, as a push does, so that it reads a pending bound that prunes at
once instead of at its next push or at the end of its wait.

<a id="prop-13-50"></a>**Proposition 13.50** (The feed). Let $F$ be the nodes
pushed in the feed before it is closed, and assume that their subsets, with
those of the nodes given, cover $X(R)$, and that the bound stated by `pending`
is at most the bound of every node pushed after it. Then a search with the
feed ends only after the feed is closed, or at a limit, or when every open
node and the pending bound can be pruned; [Theorem 13.5](#thm-13-5) holds with
$X(R)$ the union of the subsets of $F$ and of the nodes given, and [Theorem
13.6](#thm-13-6) holds whatever the status but `aborted`, the pending bound
counting as the
bound of a leaf while the feed is open.

*Proof.* While the feed is open the termination test of line 6 is made on
the least of the bounds of the open nodes and of the pending one, and a search
with no open node waits rather than ending; if the test prunes, every node
still to come has a bound of at least the pending one and can be pruned as
well. Hence, the invariant of [Lemma 13.4](#lem-13-4) holds with the nodes
still in the feed or to come counted as open, and the proofs of the two
theorems apply; at the end, the nodes left in the feed are leaves (open at a
limit, pruned otherwise) and the pending bound is noted as the bound of a
leaf. $\square$

### How a caller uses them

The following options and calls switch each of the four on, independently of
one another; none of them is on by default but `ties_by_depth`.

```cpp
PB::ParallelBBOptions o;                    // or BasicParallelBBOptions< V >
o.ties_by_depth = true;                     // the default
o.locality.count = true;                    // BBStats::moved
o.locality.select = true;                   // the selection by locality
o.locality.abs = 0;  o.locality.gap = 0.1;  // the window
o.locality.locked_scan = 1;                 // none looked at under a lock
o.batch = 16;                               // local nodes of a worker
o.shared_bound = [ & ] { return( root_bound.load() ); };
PB::BBFeed< Node > feed;                    // the root's children, later
auto s = PB::parallel_branch_and_bound( problem , PB::BBScheme::affinity ,
                                        o , std::nullopt , & feed );
```

where the problem gives `move_cost( n )` if the edges do not cost 1, its
evaluator calls `sink( c , e , v )` for a child of feasible value `v`, and
another thread of the caller pushes the nodes in `feed`, calls
`feed.pending( b )` with the bound of what is still to come and finally
`feed.close()`.

### The counts

Table 13.6 gives the evaluations and the moves of the textbook best-first
search, which updates the incumbent at each feasible value and breaks the ties
of the bound by the depth and then by the last push, and of the sequential
search of the library with and without the selection by locality, on the
problems of `BranchAndBoundCounts` (the tool of the counts, which takes no
time): 0-1 knapsacks of 40 items of the classes 1 and 2 of
[§13.2](#sec-13-2), cliques of random graphs of 90 vertices of density 0.5,
the flowshops `ta001` to `ta003` with the optimum as the initial incumbent,
and random trees of depth 18 with ties ([`RandomTree.h`][RandomTree.h]), each
with the lazy evaluation of the problem and with the eager one, in which the
problem is wrapped so that each child is evaluated when generated.

**Table 13.6.** The sequential searches by the counts of
`BranchAndBoundCounts`, each cell being the evaluations and, after the slash,
the moves, summed over the instances of the problem (6 knapsacks, 3 cliques,
3 flowshops and 9 random trees, of the three families given by default);
`textbook` is the textbook search (which, as the library, pushes the children
of a node in the reverse of the order of the problem), `pushes` the order of
the pushes alone
(`ties_by_depth = false`) with the values of the children offered at their
extraction, `library`
the sequential search with its defaults, and `w = 0` and `gap 0.25` the
selection by locality with $\omega_a = \omega_r = 0$ and with
$\omega_r = 0.25$.

| problem | evaluation | textbook | pushes | library | `w = 0` | `gap 0.25` |
|---|---|---:|---:|---:|---:|---:|
| knapsack | lazy | 2509 / 16723 | 2509 / 15761 | 2509 / 16723 | 2509 / 14079 | 2509 / 11255 |
| knapsack | eager | 2509 / 13964 | 2509 / 12680 | 2509 / 13964 | 2509 / 11322 | 2509 / 8364 |
| clique | lazy | 646 / 1867 | 668 / 1863 | 646 / 1867 | 645 / 1769 | 649 / 1641 |
| clique | eager | 5095 / 460 | 5555 / 503 | 5095 / 460 | 5980 / 562 | 6268 / 566 |
| flowshop | lazy | 80072 / 210681 | 80072 / 196251 | 80072 / 210681 | 80072 / 207172 | 80072 / 206514 |
| flowshop | eager | 551253 / 210681 | 551253 / 196251 | 551253 / 210681 | 551253 / 207172 | 551253 / 206514 |
| tree | lazy | 316 / 543 | 316 / 543 | 316 / 543 | 316 / 543 | 316 / 543 |
| tree | eager | 259 / 182 | 307 / 240 | 259 / 182 | 259 / 179 | 259 / 179 |

The library evaluates exactly the nodes of the textbook search, instance by
instance, once the ties go by the depth and the values of the children are
offered at their generation, whereas the order of the pushes with the values
at the extraction evaluates 9% more nodes on the cliques with the eager
evaluation and, on one of the random trees, 35 nodes against 13 (the moves
differ also because the order of the pushes alone keeps the dives that follow
the last child pushed, i.e., the first given). The selection
by locality with $w = 0$ removes 10% to 20% of the moves on the knapsacks and
leaves the evaluations unchanged there, while on the cliques with the eager
evaluation it evaluates 17% more nodes, since breaking the ties of the bound by
the distance rather than by the depth delays the feasible values (these are
the ties at $z^*$ of [Proposition 13.48](#prop-13-48)); with
$\omega_r = 0.25$ it removes 33% to 40% of the moves of the knapsacks at no
cost in evaluations, and costs 0.5% (lazy) to 23% (eager) more evaluations on
the cliques. The
parallel counts, with several seeds of the work stealing and of the affinity,
are written by the same tool with `--threads` and `--seeds`, and with
`--work` each evaluation first performs a loop of the given steps, so that
the parallel searches meet the order of "expensive" nodes.

### The hand-offs of the nodes between the workers

An evaluator that keeps the state of its last node, as the one at the start of
this section, loses it whenever a node that it produced is evaluated by another
worker, which then rebuilds the state of the parent of that node from its own
(e.g., it solves again the relaxation of the parent before applying the changes
of the child). Since the next release, such an evaluator may give
`share( n )`, which the parallel searches call just before they put the open
node `n` where another worker may take it, i.e., at a *hand-off*, and never
inside the recursion of a worker on its own nodes: the evaluator attaches to
`n`, in a member of its node type that the library never reads, what the
receiver needs (e.g., the basis of the relaxation of the parent), and the
`evaluate( n )` and `branch( n , sink )` of the receiver, which has no hook of
its own, find it in `n`. The call is detected as that of `cutoff( z )` is
(`detail::bb_share()`, [`BranchAndBound.h:1544`][BranchAndBound.h:1544]).
With the children given all at once the node shared is the child, while the
evaluator still stands on its parent, which it has just branched; with the
lazy children of [§13.14](#sec-13-14), and with the frames of the stack
stealing and of the budget skeletons of [§13.15](#sec-13-15), it is the parent,
which travels with the cursor of its children or whose children a thief takes
from its frame, and a lazy child that leaves without its parent (the last one
built) is shared itself. The evaluator lets the children see the attachment of
their parent, e.g., by giving each child, in `branch( n , sink )` or in the
cursor, a pointer to a slot of the parent that `share( n )` fills, which serves
the children built before the call as well as those built after it. The
contract is the following: (i) `share( n )` may change the counts and the
times of a search, never its correctness, since every bound stays valid, as
with `move_cost( n )`; (ii) a second call on the same node is harmless, the
evaluator finding its attachment there (this happens to the parent of lazy
children each time one of them leaves with it); (iii) it is never called with
one worker, nor by the sequential and the MPI searches, since an attachment
cannot cross the processes, and the deterministic search calls it only when
`share_deterministic` of `BasicParallelBBOptions` asks it (since the next
release, off by default), so that by default its outcome stays independent of
$p$ and of the schedule; (iv) what is
attached, and its memory, is the business of the evaluator. Table 13.7 lists
where each search calls it.

**Table 13.7.** The calls of `share( n )` by the searches with $p > 1$
workers: the hand-off, the node given to `share( n )` (the child that
travels, or the parent that travels with it or whose children are taken from
its frame) and the code that calls it.

| search | hand-off | node | code |
|---|---|---|---|
| shared | each child pushed in the queue, but the dive with depth-first | child | [`ParallelBranchAndBound.h:1002`][ParallelBranchAndBound.h:1002] |
| shared, lazy | each child pushed in the queue | parent if it goes with the child, else the child | [`ParallelBranchAndBound.h:925`][ParallelBranchAndBound.h:925] |
| distributed | each child sent to another owner | child | [`ParallelBranchAndBound.h:1530`][ParallelBranchAndBound.h:1530] |
| MultiQueue | each child pushed in the MultiQueue | child | [`MultiQueueBranchAndBound.h:358`][MultiQueueBranchAndBound.h:358] |
| affinity | each node moved from the local queue to the pool (locked or MultiQueue), not a push to the local queue | parent with the child (lazy), else the node | [`AffinityBranchAndBound.h:853`][AffinityBranchAndBound.h:853] |
| work stealing | each node of depth less than `share_depth` pushed in the queue of the worker | child, or parent (lazy) | [`StealingBranchAndBound.h:403`][StealingBranchAndBound.h:403], [`StealingBranchAndBound.h:451`][StealingBranchAndBound.h:451] |
| depth-bounded | each child of a node above `spawn_depth` spawned as a task | child | [`SkeletonBranchAndBound.h:661`][SkeletonBranchAndBound.h:661] |
| ordered | each task made by the worker 0 | child | [`SkeletonBranchAndBound.h:923`][SkeletonBranchAndBound.h:923] |
| stack stealing, budget | each frame of depth less than `share_depth`, before its children are built | parent | [`SkeletonBranchAndBound.h:656`][SkeletonBranchAndBound.h:656] |
| SelfSplit | each open node of the sampling that goes to a worker other than 0 | node | [`SelfSplitBranchAndBound.h:338`][SelfSplitBranchAndBound.h:338] |
| farm | each child that a worker returns to the master, but the dive | child | [`FarmBranchAndBound.h:382`][FarmBranchAndBound.h:382] |
| deterministic, with `share_deterministic` | each node of a round that goes to a worker other than its producer, before the round | node | [`DeterministicBranchAndBound.h:345`][DeterministicBranchAndBound.h:345] |
| sequential, deterministic, intervals, MPI, MPI hubs | never | | |

The evaluator stands on the parent of the node shared (on the node itself, for
a parent) in the shared, the distributed, the MultiQueue and the farm searches
and in the skeletons, but not in the hand-offs that come after its worker has
moved on: a local node of the affinity that leaves the window later, or goes
to an idle worker with the farthest half, the nodes of the split of the
SelfSplit, which are shared after the sampling and its dive, and a lazy child
that leaves alone from a parent that its worker received with a sibling. There
`share( n )` takes what it attaches from `n`, or from the state of the
evaluator if it can tell how far that is from `n` (e.g., by the trails of
[§13.24](#sec-13-24)). With plunging, the shared queue shares also the child
it may dive into, since the dive is decided under its lock and the calls are
made out of it. In the work stealing, and in the stack stealing and budget
skeletons, a node is pushed where only its worker takes it, and a steal moves
it later (half of a queue, or the children of the lowest frames of a stack),
when the worker stands elsewhere; hence, these searches share at the pushes of
the nodes (of the frames) of depth less than `share_depth` $k$ of
`BasicParallelBBOptions`, which are the largest pieces of work and the first
that the steals of the skeletons take, and with the default $k = 0$ nothing
changes. The search by intervals moves no node, since the thief rebuilds the
path to its leaf by `child( n , k )`, and likewise the indexed tasks of the
skeletons are paths that the worker that takes them rebuilds; the racing
ramp-up hands the open leaves of its winner to the scheme as starting nodes,
after the racers have ended; the incremental search calls `share( n )` through
the scheme it runs; the starting nodes and those of a feed are produced by no
worker and are never shared. In the deterministic search the node of the slot
$j$ of a round goes to the worker $j \bmod p$ ([§13.8](#sec-13-8)), and the
queue keeps with each child the worker that branched its parent; with
`share_deterministic`, after the merge each worker calls `share( n )`, in the
order of the slots, on the nodes that it produced and that go to another
worker, and the evaluations of the round start at a second barrier, once all
the calls have ended, since a call and the evaluation of the same node by its
receiver must not overlap. The evaluator has moved on since it produced the
node, as in the affinity; the calls are made at the same points of the
history of each worker at every run, so that the outcome is the same at each
run with the same $p$ and `round`, but, unlike the default, it may change with
them, since $p$ decides which nodes are handed off. The test `bb-share` runs
every search with 1 and 4 workers on random trees whose evaluator records the
producer of each node, and checks that every node evaluated by a worker other
than its producer finds an attachment (its own, or that of its parent), made
where the evaluator stood on the parent in the searches that promise it, that
there is no call with one worker, in the sequential search, in the
deterministic one without `share_deterministic` and with `share_depth` 0, that
with `share_depth` 3 only the nodes above depth 3 are shared, and that the
optimum is that of an evaluator without `share( n )`;
with `share_deterministic`, it also checks that the deterministic search with
4 workers calls it only by the producer of a node that another worker
evaluates, once per node, which then finds its attachment, and that 10 runs
give the same counts and calls;
`bb-share-mpi` checks that the MPI searches never call it.

## 13.25 Dominance between the nodes {#sec-13-25}

In many problems the subsets of two nodes of the tree can be compared without
exploring them: two nodes of the knapsack that fix the same $k$ items, the
first with a weight not larger and a profit not smaller than the second, are
such that each completion of the second fits in the first with a profit not
smaller, and the second can be discarded. This is the *dominance* of
Ibaraki [[222]](Z-bibliography.md#ref-222), and the principle on which the
algorithm of Pisinger for the knapsack [[221]](Z-bibliography.md#ref-221) keeps
only the undominated states of its dynamic programming. A
`DominatingBranchAndBound` (since the next release) gives `dominance_key( n
)`, which groups the nodes (two nodes of different keys are never compared),
`dominates( a , b )`, which tells that the node of the state `a` dominates the
node of the state `b`, and optionally `dominance_state( n )`, the state of a
node (e.g., the part of it that the test reads, so that the search does not
keep copies of whole nodes), the node itself if it gives none. With the
option `dominance`, Algorithm 13.3 changes in two places, with $S$ the set of
the states kept, empty at the start: at line 27, a child $m$ that survives
the test of line 26 is discarded if a state of $S$ with its key dominates it,
and otherwise its state enters $S$ and the states that it dominates leave it;
at line 7, a node extracted that is strictly dominated by a state of $S$ (it
dominates the node, and the node does not dominate it) is discarded. A node
discarded is a leaf of kind `pruned` that does not lower the bound (it is not
in `low`), it is counted in `dominated`, and it is not reported to the
observer; each test takes $O(s)$ comparisons for the $s$ states of $S$ with
the key of the node. The option is ignored in the mode `enumerate`, which
counts the nodes, and by the parallel searches, whose workers would have to
share $S$.

The search stays exact under three assumptions on the dominance, with $X(n)$
and $v$ as in [§13.4](#sec-13-4):

* (D1) if `dominates( a , b )`, then for every $x \in X(b)$ there is $y \in
  X(a)$ with $v(y) \le v(x)$, where $a$ and $b$ are also the nodes of the two
  states;
* (D2) `dominates` is a preorder, i.e., it is reflexive and transitive;
* (D3) there is a rank $\rho(n) \in \mathbb{N}$ of the nodes with $\rho(m) >
  \rho(n)$ for each child $m$ of $n$ (e.g., the depth), such that
  `dominates( a , b )` holds only if $\rho(a) = \rho(b)$.

Note that (D1) alone is not enough, since by (A1) a node "dominates" each of
its descendants in the sense of (D1) (take $y = x$), and discarding a child
because of its parent would lose the subset of the child; (D3) rules out
these pairs, and more generally every chain of discards that comes back to
where it started.

<a id="thm-13-51"></a>**Theorem 13.51** (Dominance keeps the search
exact). Under (A1) to (A4) and (D1) to (D3), and with $\tau_r \le 1$,
Algorithm 13.3 with the option `dominance` performs a finite number of
iterations. If no limit stops it, the conclusion of [Theorem
13.5](#thm-13-5) holds, and whatever the status but `aborted`, so does that of
[Theorem
13.6](#thm-13-6), the leaves discarded not being in $L$.

*Proof.* Each iteration still removes one node from the open ones and adds
only children of it, and hence the argument of [Theorem 13.5](#thm-13-5)
bounds the number of iterations. Let $N$ be the finite set of the nodes of $R$
and of those put in Q or in $d$ during the search, whose states are those that
enter $S$, and let $z^*(a) = \min \{ v(x) : x \in X(a) \}$ ($+\infty$ if $X(a)
= \emptyset$). We let $T = \theta(z)$, $z$ being the final incumbent, when no
limit stops the search, and $T = L$ otherwise, and we show that $z^*(a) \ge T$
for each $a \in N$; since $R \subseteq N$, this gives $z^*_R \ge \theta(z)$,
which is the claim of [Theorem 13.5](#thm-13-5), and $z^*_R \ge L$. For two
nodes $a, b \in N$ of the same rank we write $b \prec a$ if the state of $a$
strictly dominates that of $b$, or if the two states dominate each other and
that of $a$ entered $S$ before that of $b$; by (D2), $\prec$ is a strict order
on the finite set $N$. We proceed by induction, downward on the rank and, for
nodes of the same rank, downward on $\prec$, i.e., we assume $z^*(a') \ge T$
for each $a' \in N$ with $\rho(a') > \rho(a)$, or with $\rho(a') = \rho(a)$
and $a \prec a'$. The node $a$ has one of six fates.
(i) It is open when the search ends: then $\beta(a) \ge \theta(z)$ by the test
of line 6 if no limit stops the search, and $\beta(a) \ge L$ otherwise, since
$a$ is then a leaf of kind `open`; in both cases $z^*(a) \ge \beta(a) \ge T$
by (A2). (ii) It is pruned at line 17 or 22, with the incumbent $z' \ge z$:
then $\beta(a) \ge \theta(z') \ge \theta(z)$ by [Lemma 13.3](#lem-13-3), and
$\beta(a) \ge L$ since $a$ lowers the bound; again $z^*(a) \ge \beta(a) \ge
T$. (iii) It is infeasible, and $z^*(a) = +\infty$. (iv) It has no child, and
then $z^*(a) \ge v \ge z \ge T$ by (A3), where $v$ is its feasible value. (v)
It is discarded at line 7, being strictly dominated by the state of some $s
\in N$: then $\rho(s) = \rho(a)$ by (D3) and $a \prec s$, and hence $z^*(a)
\ge z^*(s) \ge T$ by (D1) and by the induction hypothesis. (vi) It is
branched: each $x \in X(a)$ belongs by (A1) to $X(m)$ for a child $m$ of $a$,
of rank $\rho(m) > \rho(a)$, which is pruned at line 26 (and then $v(x) \ge
\beta(m) \ge T$, as in (ii)), or is in $N$ (and then $v(x) \ge z^*(m) \ge T$
by the hypothesis), or is discarded at line 27, being dominated by the state
of some $s \in N$ with $\rho(s) = \rho(m) > \rho(a)$ (and then $v(x) \ge
z^*(m) \ge z^*(s) \ge T$ by (D1) and by the hypothesis); hence, $z^*(a) \ge
T$. $\square$

The witness $s$ of a discard need not be open: it may have been branched or
pruned long before, which is why $S$ keeps the states of all the nodes pushed
rather than those of the open ones, and why $S$ grows with the nodes pushed.
With the target of the mode `decide` in place of $\theta(z)$ the same argument
applies to that mode.

<a id="prop-13-52"></a>**Proposition 13.52** (The dominance of the
knapsack). The dominance of `BasicKnapsack`, by which the state $(k, W, P)$
dominates $(k', W', P')$ if $k = k'$, $W \le W'$ and $P \ge P'$, satisfies
(D1) to (D3), the values being read in the minimization of the negated
profits, with the binary tree and with `nary`, with or without
`explicit_children`.

*Proof.* (D1) Let $x \in X(b)$, i.e., $x$ agrees with the node $b$ on the
items $0, \ldots, k - 1$ and $W' + \sum_{j \ge k} w_j x_j \le C$. The vector
$y$ that agrees with $a$ on the first $k$ items and with $x$ on the others
weighs $W + \sum_{j \ge k} w_j x_j \le C$, and hence $y \in X(a)$; its profit
is $P + \sum_{j \ge k} p_j x_j \ge P' + \sum_{j \ge k} p_j x_j$, the profit of
$x$. (D2) The relation is the componentwise order of $(-W, P)$ on the states
of equal $k$, which is reflexive and transitive. (D3) The rank $\rho = k$
grows by one in the binary tree and from $k$ to $i + 1 > k$ with `nary`, and
the relation holds only if $k = k'$. $\square$

The key of the knapsack is that of $k$ and of the weight, so that the states
compared are those of equal weight (and those of a collision of the hash,
which the test compares exactly); hence, $S$ holds at most one state per pair
$(k, W)$, i.e., at most $n (C + 1)$ states, those of the dynamic programming
on the capacity. A node costs 24 bytes of `k`, weight and profit and a pointer
to its chain, and each item taken a cell of the chain, which the descendants
share, whereas a vector of $n$ bytes per node made several instances of
Pisinger with $n = 1000$ run out of 64 GB.

**Table 13.8.** The sequential best-first search of `BranchAndBoundBench`
(`--values long`, a limit of $10^9$ evaluations and 64 GB of memory) on the
instances 1 to 10 of the files of Pisinger with small coefficients of the
classes 3 (strongly correlated), 4 (inverse strongly correlated) and 5 (almost
strongly correlated), with $n \in \{50, 100, 200, 500, 1000\}$ and $R \in
\{10^3, 10^4\}$, i.e., 100 instances per class, without and with
`--dominance 1`: the instances solved, stopped by the limit and out of memory;
the evaluations summed over the instances that both solve; and, with the
dominance, the evaluations summed over all the instances, the largest of an
instance and the largest peak resident memory of an instance.

| class | without: solved / limit / memory | with: solved | evaluations, solved by both (without, with) | with: all | with: largest | with: memory |
|---|---|---:|---:|---:|---:|---:|
| 3 | 78 / 16 / 6 | 100 | 4620933722, 3612038 | 21819536 | 3054482 | 220 MB |
| 4 | 66 / 19 / 15 | 100 | 1896719768, 2842753 | 82747952 | 12499391 | 854 MB |
| 5 | 80 / 13 / 7 | 100 | 1576475190, 4876990 | 20748030 | 3450802 | 225 MB |

With the dominance every instance is solved, at the optimum given in its file,
and no instance solved without it evaluates more nodes with it; the ratio of
the evaluations goes from 1 to about $4 \cdot 10^4$, with a median of 2.2,
1.3 and 2.2 in the three classes, since most of the instances that were
already easy stay so and the gain is on the hard ones. The memory now grows
with the states of $S$, i.e., with the nodes pushed, rather than with the open
nodes, and stays below 1 GB. The chain of the node alone, without the
dominance, evaluates the same nodes as the vector, and halves the memory on
the instances with $n = 200$ (e.g., from 10.2 GB to 5.2 GB on the instance 9
of `knapPI_4_200_1000`, with $3.2 \cdot 10^7$ open nodes), while on 6 of the
instances that ran out of 64 GB (of the three classes, with $n = 500$ and
1000) it reaches the limit of $10^9$ evaluations with 8.8 GB to 29.7 GB,
i.e., about 200 bytes per open node, against more than $n$ bytes before.
These are counts, and the times are still to be taken on an idle machine;
we remark that the algorithm of Pisinger also solves a core problem first and
uses bounds stronger than that of Dantzig, which the search does not, and we
do not compare with it here.

<!-- the links to the sources, written by srclinks.py -->

[AffinityBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/AffinityBranchAndBound.h
[AffinityBranchAndBound.h:853]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/AffinityBranchAndBound.h#L853
[bb.cpp]: https://github.com/dmeoli/PBeFS/blob/main/test/bb.cpp
[BBCheckpoint.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BBCheckpoint.h
[BBLocality.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BBLocality.h
[BBModifications.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BBModifications.h
[bnb]: https://github.com/dmeoli/PBeFS/tree/main/include/PBeFS/bnb
[bnb.cpp]: https://github.com/dmeoli/PBeFS/blob/main/test/bnb.cpp
[BranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h
[BranchAndBound.h:1395]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L1395
[BranchAndBound.h:1544]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L1544
[BranchAndBound.h:160]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L160
[BranchAndBound.h:178]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L178
[BranchAndBound.h:1811]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L1811
[BranchAndBound.h:208]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L208
[BranchAndBound.h:2369]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L2369
[BranchAndBound.h:242]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L242
[BranchAndBound.h:253]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L253
[BranchAndBound.h:295]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L295
[BranchAndBound.h:366]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L366
[BranchAndBound.h:380]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L380
[BranchAndBound.h:389]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L389
[BranchAndBound.h:423]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L423
[BranchAndBound.h:570]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L570
[BranchAndBound.h:791]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L791
[BranchAndBound.h:857]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBound.h#L857
[BranchAndBoundBench.cpp]: https://github.com/dmeoli/PBeFS/blob/main/tools/BranchAndBoundBench.cpp
[BranchAndBoundScheme.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/BranchAndBoundScheme.h
[campaign.sh]: https://github.com/dmeoli/PBeFS/blob/main/tools/bench/campaign.sh
[DeterministicBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/DeterministicBranchAndBound.h
[DeterministicBranchAndBound.h:146]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/DeterministicBranchAndBound.h#L146
[DeterministicBranchAndBound.h:345]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/DeterministicBranchAndBound.h#L345
[Engine.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Engine.h
[FarmBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/FarmBranchAndBound.h
[FarmBranchAndBound.h:109]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/FarmBranchAndBound.h#L109
[FarmBranchAndBound.h:382]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/FarmBranchAndBound.h#L382
[Flowshop.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/Flowshop.h
[incbnb.cpp]: https://github.com/dmeoli/PBeFS/blob/main/test/incbnb.cpp
[IncrementalBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/IncrementalBranchAndBound.h
[Incumbent.h:109]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Incumbent.h#L109
[IntervalBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/IntervalBranchAndBound.h
[IntervalBranchAndBound.h:115]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/IntervalBranchAndBound.h#L115
[IntervalBranchAndBound.h:137]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/IntervalBranchAndBound.h#L137
[Knapsack.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/Knapsack.h
[MaxClique.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MaxClique.h
[MaxCommonSubgraph.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MaxCommonSubgraph.h
[ModelEvents.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/ModelEvents.h
[MPIBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MPIBranchAndBound.h
[MPIBranchAndBound.h:109]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MPIBranchAndBound.h#L109
[MPIBranchAndBound.h:214]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MPIBranchAndBound.h#L214
[MPIHubBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MPIHubBranchAndBound.h
[MPIHubBranchAndBound.h:128]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MPIHubBranchAndBound.h#L128
[MPIHubBranchAndBound.h:149]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MPIHubBranchAndBound.h#L149
[MultiQueueBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MultiQueueBranchAndBound.h
[MultiQueueBranchAndBound.h:112]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MultiQueueBranchAndBound.h#L112
[MultiQueueBranchAndBound.h:146]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MultiQueueBranchAndBound.h#L146
[MultiQueueBranchAndBound.h:358]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MultiQueueBranchAndBound.h#L358
[ParallelBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/ParallelBranchAndBound.h
[ParallelBranchAndBound.h:1002]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/ParallelBranchAndBound.h#L1002
[ParallelBranchAndBound.h:1211]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/ParallelBranchAndBound.h#L1211
[ParallelBranchAndBound.h:1530]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/ParallelBranchAndBound.h#L1530
[ParallelBranchAndBound.h:159]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/ParallelBranchAndBound.h#L159
[ParallelBranchAndBound.h:330]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/ParallelBranchAndBound.h#L330
[ParallelBranchAndBound.h:412]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/ParallelBranchAndBound.h#L412
[ParallelBranchAndBound.h:493]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/ParallelBranchAndBound.h#L493
[ParallelBranchAndBound.h:518]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/ParallelBranchAndBound.h#L518
[ParallelBranchAndBound.h:670]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/ParallelBranchAndBound.h#L670
[ParallelBranchAndBound.h:925]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/ParallelBranchAndBound.h#L925
[QAP.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/QAP.h
[RacingBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/RacingBranchAndBound.h
[RacingBranchAndBound.h:213-215]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/RacingBranchAndBound.h#L213-L215
[RandomTree.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/RandomTree.h
[SearchUtils.h:162]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/SearchUtils.h#L162
[SelfSplitBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/SelfSplitBranchAndBound.h
[SelfSplitBranchAndBound.h:138]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/SelfSplitBranchAndBound.h#L138
[SelfSplitBranchAndBound.h:338]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/SelfSplitBranchAndBound.h#L338
[SkeletonBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/SkeletonBranchAndBound.h
[SkeletonBranchAndBound.h:137]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/SkeletonBranchAndBound.h#L137
[SkeletonBranchAndBound.h:177]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/SkeletonBranchAndBound.h#L177
[SkeletonBranchAndBound.h:656]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/SkeletonBranchAndBound.h#L656
[SkeletonBranchAndBound.h:661]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/SkeletonBranchAndBound.h#L661
[SkeletonBranchAndBound.h:923]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/SkeletonBranchAndBound.h#L923
[StealingBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/StealingBranchAndBound.h
[StealingBranchAndBound.h:146]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/StealingBranchAndBound.h#L146
[StealingBranchAndBound.h:403]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/StealingBranchAndBound.h#L403
[StealingBranchAndBound.h:451]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/StealingBranchAndBound.h#L451
[SubgraphIsomorphism.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/SubgraphIsomorphism.h
[test.cpp]: https://github.com/dmeoli/PBeFS/blob/main/test/test.cpp
[TreePolicies.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/TreePolicies.h
[TreePolicies.h:457]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/TreePolicies.h#L457
[UTS.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/UTS.h
[Value.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Value.h
