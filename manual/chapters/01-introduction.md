# 1. Introduction and notation {#ch-1}

[Source: [`include/PBeFS/astar/Domain.h`][Domain.h] (the concepts of a
problem), [`include/PBeFS/astar/Solution.h`][Solution.h] (`Solution`,
`SearchStats`, `SearchOptions`),
[`include/PBeFS/astar/Node.h`][Node.h] (`cost_slack`,
`infinite_cost`), [`include/PBeFS/core/SearchUtils.h`][SearchUtils.h]
(`ParallelParams`,
`run_workers`, `pin_worker`),
[`include/PBeFS/core/Incumbent.h`][Incumbent.h] (`SharedIncumbent`,
`GoalRecord`), [`include/PBeFS/core/Pools.h`][Pools.h] (`WorkPool`,
`ChoosingPool`, `NoBound`, `MultiQueuePool`, `StealPool`, `PendingCount`),
[`include/PBeFS/astar/HDAStar.h`][HDAStar.h] (`ParallelOptions`)]

We are concerned with finding a path of least cost from an initial state
to a goal state of a graph that is far too "large" to be written down,
but whose states and edges can be generated on demand from a few rules
(the moves of a puzzle, the roads of a map, the actions of a plan). In
this chapter we fix the problem and the notation of the book
([§1.1](#sec-1-1)), we discuss what makes an instance of the problem "hard"
([§1.2](#sec-1-2)) and by which measures a search is judged
([§1.3](#sec-1-3)), and we list the conventions of the pseudocode
([§1.4](#sec-1-4)). We then describe how a problem is handed to the
library, i.e., the concept `Domain` and its refinements, and what a
search returns ([§1.5](#sec-1-5)); how the parallel searches are run on
threads, OpenMP, FastFlow or MPI ([§1.6](#sec-1-6)); and the plan of the
book ([§1.7](#sec-1-7)). We start the searches themselves in
[Chapter 2](02-best-first.md#ch-2), while the problems used as examples
are described in [Chapter 14](14-domains.md#ch-14).

## 1.1 The state-space problem {#sec-1-1}

We consider the *deterministic* model with *perfect information*: the
agent knows the state of the world, and an action applied to a state
leads to one state only, known in advance. Stochastic outcomes (Markov
decision processes), partial observations, adversaries (two-player
games) and the interleaving of planning with acting (real-time search)
are not treated; for them we refer to the textbook of Russell and Norvig
[[13]](Z-bibliography.md#ref-13). Our definitions follow Edelkamp and
Schrödl [[10]](Z-bibliography.md#ref-10) (chapter 1) and Russell and
Norvig [[13]](Z-bibliography.md#ref-13) (chapter 3).

<a id="def-1-1"></a>**Definition 1.1** (State-space problem). A
*state-space problem* is a tuple $P = (S, A, s_0, T, w)$, where $S$ is a
set of *states*, $s_0 \in S$ the *initial state*, $T \subseteq S$ the
set of *goal states*, and $A$ a set of *actions*. Each action $a \in A$
is a partial map $a : S \to S$ (defined on the states where $a$ is
applicable), and $w$ assigns to the application of $a$ to $s$ a cost
$w(s, a) \ge 0$. A *solution* is a sequence of actions $\pi = (a_1,
\ldots, a_k)$ such that the states $u_0 = s_0$ and $u_i = a_i(u_{i-1})$
are defined and $u_k \in T$; its *cost* is $\sum_{i=1}^k w(u_{i-1},
a_i)$. One asks for a solution of least cost. When each action costs 1
the problem is said to have *unit costs*, and the cost of a solution is
then its length.

In fact, the problem is a shortest-path problem. The *state-space graph*
of $P$ is the directed graph $G = (V, E)$ with $V = S$ and an edge $(u,
v) \in E$ whenever $v = a(u)$ for some action $a$ applicable to $u$,
with the cost $c(u, v)$ of the cheapest such action; a solution is then
a path from $s_0$ to a node of $T$, and its cost is the sum of the costs
of its edges. Since only the cheapest action between two states matters,
we state the problem on the graph from now on, and we use *state* and
*node* interchangeably when no confusion arises (the distinction is
made in [Chapter 2](02-best-first.md#ch-2), where a node is the record
that a search keeps for a state). Several actions, or several paths,
usually lead to the same state. Hence, the graph is not a tree in
general, and a search that does not recognize the states it has already
met (a *duplicate*) may do the same work many (possibly exponentially
many) times.

![Figure 1.1. A small state-space graph: the initial state $s_0$, two
goals $t$ and $t'$, the cost of each edge on it and the
estimate $h$ of the cost to the nearest goal above or below each state.
The path of least cost, $s_0, a, b, c, t$ (violet), costs
$2 + 1 + 2 + 3 = 8$, while the goal $t'$ is reached at best at cost
$3 + 7 = 10$.](../figures/introduction-graph.svg){#fig-1-1}

Of course, the graph of [Figure 1.1](#fig-1-1) is small enough to be stored as
a list of edges, or as an adjacency matrix of $|V|^2$ entries. However, the
graphs of interest are not. The 15-puzzle, e.g., has $16!/2 \approx 1.05 \cdot
10^{13}$ states reachable from any of its states (for a somewhat "small"
puzzle, see [§14.2](14-domains.md#sec-14-2)), whose adjacency matrix would have
more than $10^{26}$ entries, and a map of a video game, a routing problem or a
planning task are of the same kind. Such a graph is given *implicitly*.

<a id="def-1-2"></a>**Definition 1.2** (Implicit graph). An *implicit
state-space graph* is given by the initial state $s_0$, a predicate
$\mathrm{goal} : V \to \{\mathrm{false}, \mathrm{true}\}$ that recognizes
the goals, and an *expansion* procedure that, given a state $u$,
enumerates the successors $v$ of $u$, i.e., the states with $(u, v) \in
E$, each with the cost $c(u, v)$ of its edge. A state is *generated*
when it is first produced by an expansion (or when it is $s_0$), and
*expanded* when its successors are enumerated.

Hence, the searches of this book only see the graph through these three
objects, and the part of the graph that they hold in memory is the part
they have generated; the rest of $V$ is never built ([Figure
1.2](#fig-1-2)). We assume that the graph is *locally finite*, i.e.,
that each state has finitely many successors (while $V$ may be
infinite), and that the costs are nonnegative, $c(u, v) \ge 0$. Edges of
cost 0 are allowed (e.g., the moves of the player of Sokoban that push
no box). Negative costs are not, since with them the optimal cost may
not exist, and the searches that expand the states by a nondecreasing
priority are then not correct.

![Figure 1.2. An implicit graph. The search has generated $s_0$, $v$
and $u$; the expansion of $u$, i.e., the call
`for_each_successor( u , h( u ) , f )` of the `Domain`, generates $t_1$, $t_2$
and $t_3$, each passed to `f` with the cost of its edge and its heuristic
value. The successors of $t_1$, $t_2$ and $t_3$ (dotted) do not exist for the
search until these states are expanded in
turn.](../figures/introduction-implicit.svg){#fig-1-2}

### The cost functions

We denote by $g^*(u)$ the least cost of a path from $s_0$ to $u$, by
$h^*(u)$ the least cost of a path from $u$ to a goal ($+\infty$ if no
goal is reachable from $u$), and by $C^* = h^*(s_0)$ the optimal cost,
which is the value sought (in [Figure 1.1](#fig-1-1), $C^* = 8$). For
each state $u$ it has generated, a search keeps the cost $g(u)$ of the
best path from $s_0$ to $u$ found so far. This is the cost of an actual
path, and hence $g(u) \ge g^*(u)$ at any time. A search also keeps the
estimate $h(u)$ of $h^*(u)$ given by the problem (the *heuristic*);
their sum

$$
f(u) = g(u) + h(u)
$$

estimates the cost of a solution through $u$, and it is the priority of
A$^*$ [[9]](Z-bibliography.md#ref-9). Two properties of $h$ decide what
the searches can guarantee, and we define them here, since they are used
in all the chapters.

<a id="def-1-3"></a>**Definition 1.3** (Admissible and consistent
heuristics). A heuristic $h : V \to [0, +\infty]$ is *admissible* if
$h(u) \le h^*(u)$ for each state $u$, i.e., if it never overestimates
the cost of reaching a goal. It is *consistent* if $h(t) = 0$ for each
goal $t$ and

$$
h(u) \le c(u, v) + h(v) \qquad \text{for each edge } (u, v) \in E ,
$$

i.e., if $h$ satisfies the triangle inequality along each edge.

Note that consistency is stated edge by edge, and that the property that $f =
g + h$ does not decrease along a path (sometimes called *monotonicity*) is a
consequence of it; a consistent heuristic is admissible ([Lemma
2.4](02-best-first.md#lem-2-4)), while the converse does not hold. These facts,
and what each property guarantees to A$^*$, are proved in [Chapter
2](02-best-first.md#ch-2). In [Figure 1.3](#fig-1-3), the graph of the test
`reopen` of the library shows the gap between the two properties. Its $h$ is
admissible, since it is at most $h^*$ on each state, but it drops by 3 along an
edge of cost 1; hence, A$^*$ run on it closes $v_2$ through the "expensive"
edge before finding the "cheap" path through $v_1$ (the run is traced in
[Chapter 2](02-best-first.md#ch-2)).

![Figure 1.3. An admissible heuristic that is not consistent (the
graph of the test `reopen`, whose edges are arcs): $h \le h^*$ on every
state, but on the edge
$(v_1, v_2)$ the value of $h$ falls from 3 to 0 at the cost of 1, which
violates the inequality of [Definition 1.3](#def-1-3).
](../figures/introduction-inconsistent.svg){#fig-1-3}

## 1.2 What makes a problem hard {#sec-1-2}

The model of [§1.1](#sec-1-1) is somewhat simple, but it contains problems that
are NP-hard (e.g., the traveling salesperson problem of
[§14.7](14-domains.md#sec-14-7)) and even PSPACE-complete ones (e.g., Sokoban
and, in general, classical planning). Hence, the form of a problem is
(arguably) no indication of its difficulty, and one has to look at the
instance. We now list the features of an instance that typically decide how
hard it is for the searches of this book, in the order of section 2.3 of the
textbook of Jinnai on heuristic search [[164]](Z-bibliography.md#ref-164).

*The size of the state space.* The number of states reachable from $s_0$
bounds the work of a search that detects duplicates; it is $9!/2 =
181440$ for the 8-puzzle (which the test `astar` checks by a
breadth-first search of the space), $16!/2 \approx 1.05 \cdot 10^{13}$
for the 15-puzzle and $25!/2 \approx 7.8 \cdot 10^{24}$ for the
24-puzzle (these counts are proved in [§14.2](14-domains.md#sec-14-2)).
An infinite state space (e.g., one with a real-valued variable) is
allowed by [Definition 1.2](#def-1-2), but then a search may not stop
when no goal is reachable.

*The branching factor.* We call branching factor of a state the number of its
successors; that of a problem is either their maximum $b_{\max}$, which bounds
the growth of a search, or their mean over the states, which is (often, and
perhaps misleadingly) the quantity measured and estimated in the literature;
the two coincide on a problem whose states all have the same number of
successors. A search that expands all the states up to depth $d$ meets at most
$b_{\max}^d$ paths at depth $d$ ([Lemma 1.4](#lem-1-4) and [Figure
1.4](#fig-1-4)). A "large" branching factor is not in general a source of
difficulty (at least, not of the kind that the parallel searches suffer from),
since a dense graph also has short paths; yet, it multiplies the cost of each
level of the search. We derive the mean branching factors of the puzzles and of
the grids of the library exactly in [Chapter 14](14-domains.md#ch-14).

<a id="lem-1-4"></a>**Lemma 1.4** (Paths of a given length). If each
state has at most $b_{\max}$ successors, there are at most $b_{\max}^d$
paths of $d$ edges that start at $s_0$, and at most $\sum_{k=0}^{d}
b_{\max}^k$ states at distance at most $d$ edges from $s_0$.

*Proof.* By induction on $d$: there is one path of 0 edges, and each path
of $d + 1$ edges is a path of $d$ edges followed by one of the at most
$b_{\max}$ edges that leave its last state. Each state at distance $k
\le d$ is the last state of at least one path of $k$ edges, which gives
the second bound. $\square$

The bound is attained by a tree, while on a graph with duplicates the number of
distinct states is usually much (often exponentially) smaller than the number
of paths; for this reason, the searches of this book detect duplicates.

*Dead ends and irreversible actions.* A problem is *reversible* if each action
has an inverse of the same cost, as in the puzzles and the grids of unit costs;
one can then go back to $s_0$ from any state reached from $s_0$. In an
irreversible problem (e.g., Sokoban, where a box pushed into a corner cannot be
pulled back) the search may enter a region with no goal, a *dead end*. Hence,
the searches that keep all the generated states (all those of this book but the
depth-first ones) are usually favored there over local searches, which may
spend their budget in such a region.

*The existence of a solution.* When no goal is reachable, a search that detects
duplicates proves it on a finite graph by exhausting the states reachable from
$s_0$ (the status `unsolvable` of a `Solution`, see [§1.5](#sec-1-5)). This may
cost as much as the hardest solvable instance of the same size (or more, since
no goal stops the search early), while on an infinite graph the search does not
stop at all. In fact, the test `limits` checks the first behavior on a grid
split by a wall. The n-queens problem with $n = 2$ or $n = 3$, and the
missionaries and cannibals with four of each and a boat of two seats, are
(rather) small unsolvable instances ([§14.6](14-domains.md#sec-14-6)).

![Figure 1.4. The growth of a search tree with branching factor
$b = 2$: up to $b^d$ paths at depth $d$. A dead end (rust) is a state with
no successor or, more generally, one from which no goal is
reachable.](../figures/introduction-hardness.svg){#fig-1-4}

## 1.3 The measures of a search {#sec-1-3}

We judge a search by four properties, as in section 3.3 of
[[13]](Z-bibliography.md#ref-13). It is *complete* if it returns a
solution whenever one exists (and reports that none exists otherwise,
when the graph is finite), and *optimal* (or *admissible*) if the
solution it returns has cost $C^*$; its *time* and *space* are the
number of states it expands and the number of states it stores, as
functions of the instance. For the uninformed searches these are usually
given in terms of the branching factor $b$ (the maximum $b_{\max}$ of
[§1.2](#sec-1-2)), the depth $d$ of the shallowest goal, the maximum
depth $m$ of the state space and, with costs, $C^*$ and the least edge
cost $\varepsilon$. Table 1.1 transcribes figure 3.21 of
[[13]](Z-bibliography.md#ref-13), which assumes a tree, while the searches
themselves (breadth-first, the algorithm of Dijkstra as uniform-cost
search, depth-first, iterative deepening) are studied, with the proofs
of these properties, in [Chapter 2](02-best-first.md#ch-2) and
[Chapter 4](04-memory-bounded.md#ch-4), and the bidirectional search in
[Chapter 7](07-bidirectional.md#ch-7).

**Table 1.1.** Completeness, optimality, time and space of the
uninformed searches on a tree (from figure 3.21 of
[[13]](Z-bibliography.md#ref-13)), with $k = 1 + \lfloor C^* /
\varepsilon \rfloor$. The columns give whether the search is complete
and optimal, and the order of the states it expands (time) and stores
(space); the notes are: (a) complete if $b$ is finite, (b) complete if
every edge costs at least $\varepsilon > 0$, (c) optimal if the costs
are all equal, (d) with breadth-first search in both directions.

| search | complete | optimal | time | space |
|---|---|---|---|---|
| breadth-first | yes (a) | yes (c) | $O(b^d)$ | $O(b^d)$ |
| uniform-cost | yes (a, b) | yes | $O(b^k)$ | $O(b^k)$ |
| depth-first | no | no | $O(b^m)$ | $O(b m)$ |
| iterative deepening | yes (a) | yes (c) | $O(b^d)$ | $O(b d)$ |
| bidirectional | yes (a, d) | yes (c, d) | $O(b^{d/2})$ | $O(b^{d/2})$ |

We remark that the condition (b) is the right one on an infinite graph:
it is not enough that the graph has no cycle of nonpositive cost. In
fact, let $s_0$ have the successors $v_1$, at cost $1/2$, and a goal
$t$, at cost 2, and let each $v_i$ have the single successor $v_{i+1}$,
at cost $2^{-(i+1)}$. This graph has no cycle at all, but $g^*(v_i) = 1 -
2^{-i} < 1 < 2$ for each $i$; hence, a uniform-cost search, which always
expands a state of least $g$, expands $v_1, v_2, \ldots$ for ever
without reaching $t$. We now state what (b) gives instead.

<a id="lem-1-5"></a>**Lemma 1.5** (Finitely many cheap paths). On a
locally finite graph whose edges all cost at least $\varepsilon > 0$,
for every $C \ge 0$ only finitely many paths that start at $s_0$ cost
at most $C$.

*Proof.* A path of $k$ edges costs at least $k \varepsilon$, and hence a
path of cost at most $C$ has at most $\lfloor C / \varepsilon \rfloor$
edges. The paths of at most $\lfloor C / \varepsilon \rfloor$ edges that
start at $s_0$ are finitely many, by the induction of
[Lemma 1.4](#lem-1-4) with the finite number of successors of each of
the finitely many states met at each step in place of $b_{\max}$.
$\square$

Hence, a search that expands the states by nondecreasing $g$ (or by
nondecreasing $f$ with an admissible $h$) expands finitely many states
before it reaches a cost larger than $C^*$; this is the argument of the
termination theorems of [Chapter 2](02-best-first.md#ch-2).

### The counters of a run

In the library, a run is measured by the counters of `SearchStats`
([`Solution.h:117`][Solution.h:117]), which all the searches fill. They
are the expansions (`expanded`, including the `reexpanded` states, i.e.,
the expansions of a state already expanded with a larger $g$), the
generated successors (`generated`), those dropped as duplicates with a
$g$ not smaller than the known one (`duplicates`), the distinct states
stored at the end (`stored`) and the wall-clock time of the search
(`seconds`); [Chapter 4](04-memory-bounded.md#ch-4) redefines `stored`
for IDA$^*$, as the longest path held, and for the search on the disk,
as the states written to its closed files. Thus, the ratio `generated /
expanded` is the mean branching factor met by the search, usually
smaller than that of the problem when the search skips the move back to
the parent ([Lemma 1.8](#lem-1-8)). Furthermore, a parallel search with
$p$ workers (the threads or processes that run it, see
[§1.6](#sec-1-6)) records the expansions $E_i$ of each worker $i$
(`expanded_by`) and its stored states (`stored_by`), and it counts the
states sent to another worker (`sent`) and the messages that carry them
(`messages`); the searches fill these vectors by the same three members,
`one_worker()` for a search by one worker, `add_worker( w , kept )` for
the counters of a worker that stores `kept` states, and `add_iteration(
it )` for those of an iteration of an iterative-deepening search, whose
expansions add up and whose stored states are the most of an iteration.
Three searches keep their own sums, since they count something else:
the parallel greedy searches do not add the re-expansions, the parallel
multi-objective searches have counters of labels, and ePA$^*$SE counts
in `expanded_by` the evaluations of the edges besides the expansions.
From these, the methods `load_balance()` and
`communication_overhead()` of `SearchStats`
([`src/Solution.cpp:55`][Solution.cpp:55] and `:69`) compute the load
balance as Kishimoto, Fukunaga and Botea [[2]](Z-bibliography.md#ref-2)
define it (on the expansions of each worker), and the communication
overhead as Jinnai and Fukunaga [[5]](Z-bibliography.md#ref-5) define
it,
$$
\mathrm{LB} = \frac{\max_i E_i}{\frac{1}{p} \sum_{i=0}^{p-1} E_i} ,
\qquad
\mathrm{CO} = \frac{\mathrm{sent}}{\mathrm{generated}} ,
$$

with the conventions that $\mathrm{LB} = 1$ when no worker has expanded
anything or `expanded_by` is empty (a sequential search fills it with
one entry, which also gives $\mathrm{LB} = 1$), and $\mathrm{CO} = 0$
when no state has been generated.

<a id="prop-1-6"></a>**Proposition 1.6** (Range of the load balance).
For $p \ge 1$ workers, $1 \le \mathrm{LB} \le p$; $\mathrm{LB} = 1$ if
and only if all the workers expand the same number of states, and
$\mathrm{LB} = p$ if and only if a single worker expands all of them.

*Proof.* With $\Sigma = \sum_i E_i > 0$ and $M = \max_i E_i$, one has
$\Sigma / p \le M$, since the mean of nonnegative numbers is at most
their maximum, with equality if and only if they are all equal; and $M
\le \Sigma$, with equality if and only if all the other $E_i$ are 0.
Dividing by $\Sigma / p$ gives $1 \le \mathrm{LB} = p M / \Sigma \le p$,
and the conventions above give $\mathrm{LB} = 1$ when $\Sigma = 0$.
$\square$

We remark that no such bound holds in general for CO. It is at most 1
when each generated state is sent at most once, which is the case of the
distributions of HDA$^*$, but the definition does not require it. Also,
the third measure of [[5]](Z-bibliography.md#ref-5), the search
overhead, compares the expansions of the parallel search with those of
the sequential one, and it is therefore computed from two runs; these
measures and their use are the subject of
[Chapter 8](08-shared-memory.md#ch-8) and
[Chapter 9](09-hash-distributed.md#ch-9).

## 1.4 The conventions of the pseudocode {#sec-1-4}

Our pseudocode is that of the Doxygen comments of the
headers, and it follows the code of the library line by line. We use the
following conventions, the same for the graph searches and for
branch-and-bound.

* The lines are numbered, a block is given by its indentation, and the
  keywords are **procedure**, **while** ... **do**, **for each** ...
  **do**, **if** ... **then**, **else**, **loop**, **return**,
  **continue** and **break**; `▷` starts a comment.
* `x ← e` assigns, `∞` is the infinite cost and `∅` the empty set, and
  the relations are `=`, `≠`, `<`, `≤`, `≥`, `∈` and `∉`.
* OPEN is the set of the generated states not yet expanded, from which a
  search takes the next state to expand, and CLOSED the set of the expanded
  states (in the library, the table that holds the node of each generated
  state, see [Chapter 2](02-best-first.md#ch-2)); `s₀` is the initial state,
  and `g(u)`, `h(u)`, `f(u) = g(u) + h(u)` and `parent(u)` are the
  fields of the node of the state `u`, while `c(u, v)` is the cost of the
  edge $(u, v)$. Also, `z` is the *incumbent*, i.e., the cost of the best goal
  found so far (`∞` if none), and `p` is the number of workers, indexed by `i`
  from 0 to $p - 1$.
* `lock L` and `unlock L` take and release the lock `L`, and `send m to
  j` puts the message `m` in the outbox of the worker `j`, which may
  deliver it later, in a batch.
* The node limits, the counters of the statistics and the prefetches are
  left out, since they change neither the outcome nor the order of the
  search.

Table 1.2 collects the notation of the book (cf. Table 1.1 of
[[164]](Z-bibliography.md#ref-164)). Each symbol has one meaning in all
the chapters, but for the letter $z$, which a few chapters also use for
a key of Zobrist hashing (with a subscript or an argument, $z(s)$).

**Table 1.2.** The notation of the book: the symbol, its meaning, and
the method, field or header of the library that represents it (empty
when the quantity is not computed by the library).

| symbol | meaning | in the library |
|---|---|---|
| $G = (V, E)$ | the state-space graph | a `Domain` |
| $s_0$ | the initial state | `initial_state()` |
| $T$ | the goal states | `is_goal( s )` |
| $c(u, v)$ | the cost of the edge $(u, v)$ | `c` in `f( t , c , h_t )` |
| $u, v, t$ | states (nodes) | `state_type` |
| $g(u)$ | cost of the best path found to $u$ | the field `g` |
| $g^*(u)$ | least cost of a path to $u$ | |
| $h(u)$ | heuristic estimate | `heuristic( s )` |
| $h^*(u)$ | least cost from $u$ to a goal | |
| $f(u)$ | $g(u) + h(u)$, the priority of A$^*$ | the key of OPEN |
| $C^*$ | the optimal cost, $h^*(s_0)$ | `Solution::cost` |
| $z$ | the incumbent | the parallel searches |
| $b$, $d$ | branching factor, depth of a goal | |
| $p$, $i$ | number of workers, a worker | `threads` |
| OPEN | the generated, unexpanded states | [`OpenList.h`][OpenList.h] |
| CLOSED | the expanded states | [`NodeTable.h`][NodeTable.h] |
| $\pi$ | a solution, as a path | `Solution::path` |

As an example, Algorithm 1.1 is the procedure by which all the searches
of the library enumerate the successors of a state, i.e., the function
template `for_each_child` ([`Domain.h:1416`][Domain.h:1416]). Its argument
`o` is the *operator* by which `u` was generated (a "small" integer that
names the move, e.g., the cell left by the blank of a puzzle), and
`no_op` (the value 255, [`Domain.h:487`][Domain.h:487]) is the operator
of $s_0$, which no move generated. When the problem knows its operators
(the refinement `OperatorDomain` of [§1.5](#sec-1-5)), the procedure
passes to each successor its operator and skips the move back to the
parent.

**Algorithm 1.1** (The successors of a state).

```text
1  procedure CHILDREN(u, h(u), o, f)   ▷ o: the operator that generated u
2     if the Domain is an OperatorDomain then
3        for each successor v of u not reached by the inverse of o do
4           f(v, c(u, v), h(v), the operator of v)
5     else
6        for each successor v of u do
7           f(v, c(u, v), h(v), no_op)
```

The test of line 2 is resolved at compile time (`if constexpr`), and
hence it costs no time at run time; since the inverse of `no_op` leads
nowhere, at $s_0$ line 3 enumerates all the successors.
We justify the skip of line 3 by [Lemma 1.8](#lem-1-8) below.

## 1.5 The concepts of the library {#sec-1-5}

We split the headers in three layers, and each layer has a header that
includes all of it: [`core.h`][core.h] (the helpers and the parameters
of the parallel searches, in [`include/PBeFS/core`][core]),
[`include/PBeFS/astar.h`][include/PBeFS/astar.h] (the graph searches and
their domains, in [`include/PBeFS/astar`][astar]) and
[`bnb.h`][bnb.h] (the tree searches, in [`include/PBeFS/bnb`][bnb]).
Also, [`PBeFS.h`][PBeFS.h] includes the three of them, save the searches
over MPI.

All the searches of the library are class or function templates over the
problem, which is a type satisfying the C++20 concept `Domain` of
[`Domain.h:312`][Domain.h:312] or one of its refinements. Since all the
calls are resolved at compile time, the inner loop of a search pays no
virtual call, which is one of the choices of a "fast" implementation
recommended by Burns et al. [[4]](Z-bibliography.md#ref-4). A refinement
adds what a particular search, or a particular work distribution,
needs; hence, a problem implements only the methods required by the
searches it is meant for, and a search that needs more than the problem
gives is rejected at compile time. Both the concepts and the searches
that use them are drawn in [Figure 1.5](#fig-1-5).

### The concept Domain

A type `D` is a `Domain` ([`Domain.h:312`][Domain.h:312]) if it has

* a regular `state_type`, i.e., one that is copyable and compared with
  `==`, and an arithmetic `cost_type`, the type of $g$, $h$ and the edge
  costs (the aliases `state_t< D >` and `cost_t< D >` name them);
* the method `initial_state()`, which gives $s_0$, the goal test
  `is_goal( s )`, and `heuristic( s )`, the value $h(s)$;
* the method `hash( s )`, a hash of 64 bits of the state;
* the expansion `for_each_successor( s , h_s , f )` of
  [Definition 1.2](#def-1-2), which calls `f( t , c , h_t )` for each
  successor $t$ of $s$, with $c = c(s, t)$ and $h_t = h(t)$.

The value $h_s = h(s)$ is passed in so that one can compute $h(t)$
incrementally from it when the heuristic allows it (e.g., the Manhattan
distance of the sliding-tile puzzle, which changes by 1 at each move,
see [Proposition 14.5](14-domains.md#prop-14-5)). The successors are
given to a callable instead of being returned in a container, and
therefore no allocation is paid per expansion.

The hash is used by CLOSED and, mixed again with a seed, by the work
distribution of HDA$^*$ that hashes the complete state ([Chapter
9](09-hash-distributed.md#ch-9)). With the default data structures,
CLOSED takes the slot of a state from the high bits of the product of
its hash by $\lfloor 2^{64} / \phi \rfloor$, where $\phi = (1 +
\sqrt5)/2$ is the golden ratio, i.e., by Fibonacci hashing
([Chapter 3](03-data-structures.md#ch-3)). Hence, the hash must be
"well spread", i.e., close to uniform in all its bits on the states met
by a search, and no worse than that in its high bits. In fact, the domains of
the library obtain it by passing an integer image of the state to the mixing
function of SplitMix64 (the addition of the constant $\lfloor 2^{64} /
\phi \rfloor$ followed by the finalizer, i.e., two rounds of an
exclusive or with a right shift and a multiplication by an odd constant,
and a last exclusive or with a shift). That this function spreads the
bits well is an empirical property, measured by its authors, which
cannot be proved in this sense; we can only prove that it loses no information.

<a id="lem-1-7"></a>**Lemma 1.7** (The mixer is a bijection). The
mixing function of SplitMix64 is a bijection of the words of 64 bits.
Hence, on a domain whose hash is the mixer applied to the state, a word
of 64 bits, two distinct states have distinct hashes; among the domains
of [Chapter 14](14-domains.md#ch-14), these are the grids, the explicit
graphs (the map of Romania and the road graphs of DIMACS), the
sliding-tile puzzles of at most 16 cells, the
vacuum world, the water jugs, the missionaries and cannibals, the
traveling salesperson problem, the Towers of Hanoi and the navigation of
the square robot.

*Proof.* The function is a composition of maps of the words of 64 bits
into themselves, each of which has an inverse: the addition of a
constant modulo $2^{64}$ (inverted by its subtraction), the
multiplication by an odd constant modulo $2^{64}$ (inverted by the
multiplication by its inverse modulo $2^{64}$, which exists since the
constant is coprime with 2), and $x \mapsto x \oplus (x \gg k)$ with $1
\le k < 64$. For the latter, the $k$ highest bits of $y = x \oplus (x
\gg k)$ are those of $x$, and each lower bit $x_j = y_j \oplus x_{j+k}$
follows from a higher bit of $x$ already known, from the top down.
$\square$

Of course, distinct hashes may still fall in the same slot of CLOSED, whose
size is usually much smaller than $2^{64}$; the lemma only states that the
state loses no information on its way to the hash. Also, the other domains
(`NQueens`, the puzzles of more than 16 cells, the pancakes, TopSpin, Rubik's
cube and the planning tasks) chain the mixer over the words of a state of
several words, and for them the lemma gives no such guarantee. Note that the
concept requires no more than the methods above; in particular, it does not
require the heuristic to be admissible or consistent, which no compiler can
check: the searches state in their documentation which property they need for
which guarantee, and the domains of the library state which property their
heuristic has ([Chapter 14](14-domains.md#ch-14) proves each one).

### Declaring a domain and running a search

We compile and run the example below by the tester of the library (in
the case `manual`, `ctest -R PBeFS.manual`). It declares a domain whose
states are the integers from 0 to $n$, with the moves $s \to s + 1$ at
cost 1 and $s \to s + 3$ at cost 2 and the goal $n$, and it checks by a
`static_assert` that the type satisfies the concept. It then calls the
function `astar( domain , open , options )` of
[`AStar.h`][blob/main/include/PBeFS/astar/AStar.h], i.e., the sequential
A$^*$ of [Chapter 2](02-best-first.md#ch-2), with the default OPEN list
(the bucket queue for integer costs and the heap otherwise, [Chapter
3](03-data-structures.md#ch-3)) and the default options. Finally, it
reads the `Solution` returned, whose fields are described below.

```cpp
--8<-- "snippets/introduction-usage-domain.cpp"
```

```cpp
--8<-- "snippets/introduction-usage.cpp"
```

In the example, the heuristic is the least cost of covering the distance
$n - s$ with steps of 3 at cost 2 and of 1 at cost 1, i.e., $2\lfloor
(n - s)/3 \rfloor + (n - s) \bmod 3$. This is $h^*$, since a step of 3
is cheaper per unit and no move may pass the goal, and it is therefore
consistent ($h^*$ satisfies the inequality of
[Definition 1.3](#def-1-3) by the definition of a least cost). The
tester checks that the cost is 7 (three steps of 3 and one of 1), that
the path goes from 0 to 10, and that A$^*$ with $h = 0$ gives the same
cost.

### The refinements

![Figure 1.5. The concept `Domain`, its refinements (an arrow goes
from a concept to one that requires it) and, in violet, the searches or the
work distributions of HDA$^*$ that need each one. `DiskDomain` (in
[`DDDAStar.h`][DDDAStar.h]) is a `Domain` with integer costs and trivially
copyable states. The refinements read by the sequential searches are
listed in Table 1.3.](../figures/introduction-concepts.svg){#fig-1-5}

Each refinement of `Domain` adds a few methods, which serve the parallel
searches of the later chapters. We name each search here with one
clause, and the chapter cited gives it in full. Hash Distributed A$^*$
(HDA$^*$, [Chapter 9](09-hash-distributed.md#ch-9)) gives each state an
*owner*, a worker chosen by a function of the state (its *work
distribution*), and it sends each generated state to its owner. We
write the distributions as HDA$^*$[Z] for Zobrist hashing, HDA$^*$[AZ] for
Abstract Zobrist hashing, HDA$^*$[P] for the perfect hash modulo $p$, and
AHDA$^*$ for the abstraction of the state. Also, the Safe Parallel
Best-NBlock-First search ([Chapter 11](11-safepbnf.md#ch-11)) partitions
the states into *nblocks*, and PA$^*$SE ([Chapter
8](08-shared-memory.md#ch-8)) expands in parallel the states that a
pairwise heuristic proves independent. In the order of
[Figure 1.5](#fig-1-5), the refinements are the following.

* `FeatureDomain` ([`Domain.h:336`][Domain.h:336]) describes a state as a set
  of propositions taken from a universe of `num_features()` features, and
  `for_each_feature( s , f )` calls `f( i )` for each feature $i$ that
  holds in $s$; the Zobrist hashing of HDA$^*$[Z] needs no more than this
  [[2]](Z-bibliography.md#ref-2).
* `IncrementalFeatureDomain` ([`Domain.h:352`][Domain.h:352]) also gives, by
  `for_each_feature_change( s , t , f )`, the features that hold in
  exactly one of $s$ and its successor $t$; the Zobrist key of $t$ is then
  computed from that of $s$ in as many lookups as the features that the
  move changes ([Proposition 9.15](09-hash-distributed.md#prop-9-15)).
* `AbstractFeatureDomain` ([`Domain.h:364`][Domain.h:364]) adds a projection
  `abstract_feature( i )` of the features onto `num_abstract_features()`
  abstract ones, the projection of the Abstract Zobrist hashing of
  HDA$^*$[AZ] [[5]](Z-bibliography.md#ref-5).
* `AbstractStateDomain` ([`Domain.h:410`][Domain.h:410]) maps a state to an
  abstract state, coded as an integer by `abstract_state( s )`, which AHDA$^*$
  uses to keep the successors of a state on the same worker
  [[3]](Z-bibliography.md#ref-3).
* `NBlockDomain` ([`Domain.h:424`][Domain.h:424]) partitions the state space by
  an abstraction into `num_nblocks()` nblocks, `nblock( s )` being the
  nblock of $s$, and enumerates by `for_each_nblock_successor( b , f )` the
  abstract successors of the nblock $b$, i.e., its duplicate detection
  scope in the Parallel Best-NBlock-First search
  [[3]](Z-bibliography.md#ref-3); the two conditions that the
  abstraction must satisfy are those of
  [Definition 11.1](11-safepbnf.md#def-11-1).
* `PairwiseDomain` ([`Domain.h:438`][Domain.h:438]) gives a heuristic
  `pairwise_heuristic( s , t )` between any two states, which must be
  forward-backward consistent, as PA$^*$SE
  [[6]](Z-bibliography.md#ref-6) requires.
* `OperatorDomain` ([`Domain.h:503`][Domain.h:503]) knows the operator by which
  a state was generated: its second `for_each_successor( s , h_s , op , f )`
  skips the successor reached by the inverse of `op`, and passes to `f` the
  operator of each successor ([Lemma 1.8](#lem-1-8)).
* `PerfectHashDomain` ([`Domain.h:594`][Domain.h:594]) gives an injective map
  `perfect_hash( s )` of the states into the integers, which the work
  distribution HDA$^*$[P] of Burns et al. [[3]](Z-bibliography.md#ref-3)
  reduces modulo $p$ (see [Chapter 3](03-data-structures.md#ch-3) for
  perfect hashing and [Chapter 9](09-hash-distributed.md#ch-9) for its
  defects as a distribution).

In the searches, the operator is stored in each node, and in each
message of HDA$^*$, through the type `OperatorOf< D >`
([`Domain.h:1249`][Domain.h:1249]), which is an empty type when `D` is not
an `OperatorDomain`. With `ADS_NO_UNIQUE_ADDRESS` on it (the attribute
`[[no_unique_address]]`, or `[[msvc::no_unique_address]]` where the standard
one has no effect, as under the ABI of MSVC), a node or a message of a problem
without operators does not grow by a single byte.

Next, the incremental Zobrist key of `IncrementalFeatureDomain` rests on an
identity of the exclusive or, which [Proposition
9.15](09-hash-distributed.md#prop-9-15) states and proves. A Zobrist key
assigns to each feature $i$ a random word $R_i$ of 64 bits, and to a
state $s$ the exclusive or $z(s) = \bigoplus_{i \in F(s)} R_i$ of the
words of the set $F(s)$ of its features [[2]](Z-bibliography.md#ref-2).
Then $z(t) = z(s) \oplus \bigoplus_{i \in \Delta} R_i$, where $\Delta$
is the set of the features that hold in exactly one of $s$ and $t$,
since the words of the features common to both appear twice and cancel.
On the sliding-tile puzzle a move changes two features (a tile leaves a
cell and enters another, [Figure 1.6](#fig-1-6)); hence, the key of a
successor costs two lookups instead of one per tile, and the test
`hda-thread` checks, on random walks of the three puzzles, that the keys
and the owners computed from the parent coincide with those computed
from scratch.

![Figure 1.6. The incremental Zobrist key on the 8-puzzle. A feature
$(k, c)$ is "tile $k$ is in cell $c$"; the move of tile 5 from cell 5 to
cell 4 changes the two features in rust, and the key of $t$ follows from
that of $s$ by two exclusive ors
([Proposition 9.15](09-hash-distributed.md#prop-9-15)).
](../figures/introduction-zobrist.svg){#fig-1-6}

Another refinement with a statement on which the searches rely is
`OperatorDomain`, whose skip of the parent is one of the optimizations
of Burns et al. [[4]](Z-bibliography.md#ref-4). We prove it once for
the searches of the library, sequential and parallel, and
[Proposition 2.16](02-best-first.md#prop-2-16) is its instance for
A$^*$.

<a id="lem-1-8"></a>**Lemma 1.8** (Skipping the parent). Let an operator
generate $u$ from $v$, and let its inverse lead from $u$ back to $v$, at
any nonnegative cost $c(u, v)$. In a search where the cost $g$ of a
stored state never increases, and where $v$ stays stored once it has
been expanded, assume that the current $g(u)$, and the operator stored
with it, were set when $u$ was generated from $v$, i.e., that $g(u) =
g(v) + c(v, u)$ for the value $g(v)$ of that moment. Then the generation
of $v$ from $u$ would give $v$ a cost not smaller than its current one,
i.e., it would be a duplicate that the search drops.

*Proof.* At the expansion of $u$, the current cost $g'(v)$ of $v$ is not
larger than the value $g(v)$ it had when $u$ was generated, since $g$
never increases; hence, $g(u) + c(u, v) = g(v) + c(v, u) + c(u, v) \ge
g(v) \ge g'(v)$, the costs being nonnegative. A generated state whose cost is
not smaller than the known one is a duplicate: the search only counts
it, and changes neither OPEN nor CLOSED. Hence, not generating it changes
neither the outcome nor the order of the expansions. $\square$

The searches of the library that keep CLOSED never increase a $g$ (a
node is reopened only with a smaller one) and never drop an expanded
state; therefore, the lemma applies to all of them, including the
parallel ones, where the cost of $v$ known at its owner is at most the
cost with which $v$ generated $u$. No hypothesis on the cost of the
inverse is needed, but the inverse must lead back to the state that
generated $u$: the concept does not check it, and the searches keep it true
by storing the operator together with each $g$ they set
(cf. [Exercise 1.3](#sec-1-9)). A domain can be tested for it state by state
with `inverse_leads_back( d , s )`, which expands each successor $t$ of $s$
with and without the operator of $t$ and is true if what the operator skips
is $s$ alone; the test `domains` runs it on all the states of the 8-puzzle,
and on a line whose operators skip the wrong neighbor, where it fails.
Among the domains of the library, the
sliding-tile puzzles have operators (the operator is the cell left by
the blank, [Figure 1.7](#fig-1-7)), and so do the grids, the pancakes,
Rubik's cube, Top Spin, the Towers of Hanoi, the permutation puzzles and
the planning tasks ([Chapter 14](14-domains.md#ch-14)). IDA$^*$, which
has no CLOSED, prunes the parent on the other domains by comparing a
successor with the state two places back on its path
([Chapter 4](04-memory-bounded.md#ch-4)).

![Figure 1.7. Skipping the parent on the 8-puzzle. The state $u$ was
generated from $v$ by moving the blank from cell 4 to cell 5, and its
operator is therefore 4; of the three moves of the blank of $u$, the one
back to cell 4 would regenerate $v$ at a larger cost, and
`for_each_successor( u , h , 4 , f )` does not generate it
([Lemma 1.8](#lem-1-8)).](../figures/introduction-operator.svg){#fig-1-7}

### The refinements of the sequential searches

[Figure 1.5](#fig-1-5) draws the refinements by which the parallel
searches distribute their work; the sequential searches read other
refinements, which Table 1.3 lists with the searches that read them. As
above, a refinement only adds methods to `Domain` (or to `FeatureDomain`
or `OperatorDomain`, which it then requires), and a search that does not
read it compiles and runs unchanged on a problem that offers it.

**Table 1.3.** The refinements of `Domain` read by the sequential
searches ([`Domain.h`][Domain.h]): the concept, the methods it adds to
those it requires, and the searches that read it, with the section or
the chapter that describes each one.

| concept | adds | read by |
|---|---|---|
| `TreeOperatorDomain` | `for_each_tree_successor( s , h , op , f )` | IDA$^*$ ([§4.4](04-memory-bounded.md#sec-4-4)) |
| `PartialExpansionDomain` | `for_each_successor_delta( s , h , op , δ , f )` | EPEA$^*$ ([§4.9](04-memory-bounded.md#sec-4-9)) |
| `MultiHeuristicDomain` | `num_heuristics()`, `heuristic( s , i )` | the greedy searches ([§2.12](02-best-first.md#sec-2-12)) |
| `PreferredDomain` | `preferences( s )` | the greedy searches, EHC ([§2.12](02-best-first.md#sec-2-12), [§2.13](02-best-first.md#sec-2-13)) |
| `DeferredDomain` | `for_each_successor_state( s , f )` | A$^*$ ([§2.3](02-best-first.md#sec-2-3)), lazy GBFS ([§2.12](02-best-first.md#sec-2-12)) |
| `DeferredOperatorDomain` | `for_each_successor_state( s , op , f )` | the same, skipping the move back ([§2.9](02-best-first.md#sec-2-9)) |
| `DeadEndDomain` | `heuristic_or_dead( s )` | the same ([§2.3](02-best-first.md#sec-2-3)); `CostPartitionDomain` and `DeadEndPruningDomain` make any domain one ([§5.17](05-heuristics.md#sec-5-17)) |
| `CheapHeuristicDomain` | `cheap_heuristic( s )` | the lazy A$^*$ ([§2.3](02-best-first.md#sec-2-3)) |
| `ExactCheapHeuristicDomain` | `cheap_estimate( s )` | the lazy A$^*$ ([§2.3](02-best-first.md#sec-2-3)) |
| `ConsistencyDomain` | `consistent_heuristic()` | the searches with `drop_duplicates` ([Chapter 6](06-bounded-suboptimal.md#ch-6)) |
| `OrderedDomain` | `order( s )` | A$^*$, batch A$^*$, HDA$^*$, the farm ([§2.16](02-best-first.md#sec-2-16)) |
| `DominatingDomain` | `dominators( s , out )` | A$^*$, batch A$^*$ ([§2.16](02-best-first.md#sec-2-16)) |
| `BudgetDomain` | `for_each_successor( s , b , f )` | A$^*$, batch A$^*$, HDA$^*$, the farm ([§2.16](02-best-first.md#sec-2-16)) |
| `WorkerDomain` | `for_each_successor( s , w , f )` | A$^*$, batch A$^*$, HDA$^*$ and the parallel searches of [§2.16](02-best-first.md#sec-2-16) |
| `WorkerBudgetDomain` | `for_each_successor( s , w , b , f )` | the same as `WorkerDomain` ([§2.16](02-best-first.md#sec-2-16)) |
| `PruningDomain` | `operator_type`, `pruning()`, `applicable_operators( s , v )`, `for_each_successor_of( s , op , ops , f )` or `for_each_successor_of( s , ops , f )` | every search that expands by `for_each_child` or `for_each_deferred_child` ([§16.3](16-planning.md#sec-16-3)) |
| `GoalFeatureDomain` | `for_each_goal_feature( f )` | SIW, BFWS ([§2.15](02-best-first.md#sec-2-15)) |
| `RelevantFeatureDomain` | `for_each_relevant_feature( s , f )` | BFWS ([§2.15](02-best-first.md#sec-2-15)) |
| `DistanceDomain` | `distance( s )` | the focal searches ([Chapter 6](06-bounded-suboptimal.md#ch-6)) |

We now describe them in the order of the table.

*  `TreeOperatorDomain` is an `OperatorDomain` whose `for_each_tree_successor(
  s , h , op , f )` gives the successors of `for_each_successor( s , h , op , f
  )` but some more. It skips those of the pairs of moves (`op`, then the move
  to the successor) that the domain declares redundant, because another pair
  that it keeps reaches the same state at a cost not larger; two turns of the
  same face of Rubik's cube, and two moves of the same disk of the Towers of
  Hanoi, are the examples of Korf [[59]](Z-bibliography.md#ref-59). The
  function template `for_each_tree_child` calls it, and falls back on
  `for_each_child` (Algorithm 1.1) for the other domains. Note that the
  contract of the concept, which the compiler cannot check, is that each path
  is matched by one with the same ends, a cost not larger, and only moves that
  are kept. On the domains of the library a pruned pair is of one of two kinds.
  Either its two moves compose into one move or none (two turns of a face, two
  moves of a disk), and replacing them shortens the path; or they commute and
  come in the order that the domain does not keep (two turns of opposite faces
  of the cube, two commuting reversals of Top Spin), and swapping them keeps
  the length and lowers the number of pairs out of order. Induction on the
  length, and then on that number, proves the contract for them. Hence, a
  search of the tree of the paths, which detects no duplicates, stays complete
  and optimal, and IDA$^*$ reads the concept
  ([§4.4](04-memory-bounded.md#sec-4-4)). Yet, the searches with CLOSED do not,
  since the kept pair may go through a state closed with another operator,
  whose successors would then be pruned for good. Rubik's cube, the Towers of
  Hanoi, Top Spin and the permutation puzzles of the pattern databases
  implement it ([Chapter 14](14-domains.md#ch-14)).
*  `PartialExpansionDomain` is an `OperatorDomain` whose
  `for_each_successor_delta( s , h_s , op , δ , f )` calls `f( t , c , h_t ,
  op_t )` only for the successors $t$ of $s$, but the parent, whose $\Delta f =
  c + h_t - h_s$ equals $\delta$. It returns the least $\Delta f$ larger than
  $\delta$ among the others, or `infinite_cost()` if there is none. This is the
  operator selection function of Enhanced Partial Expansion A$^*$, which never
  generates a successor that it does not put in OPEN
  ([§4.9](04-memory-bounded.md#sec-4-9)); with real costs, $\Delta f$ equals
  $\delta$ up to the slack of `cost_slack` (see below). The sliding-tile
  puzzles and the grids implement it.
*  `MultiHeuristicDomain` gives $m = $ `num_heuristics()` $\ge 1$ heuristics,
  `heuristic( s , i )` being $h_i(s)$ and $h_0$ the `heuristic( s )` of
  `Domain`. For any domain, `heuristics_of( d )` and `heuristic_of( d , s , i
  )` give $m$ and $h_i(s)$, with $m = 1$ and $h_0 = h$ on a domain that is not
  a `MultiHeuristicDomain`; hence, the searches need not distinguish the two
  cases. The greedy searches alternate their queues over the heuristics, break
  the ties of one by another, or keep the Pareto front of their vectors
  [[98]](Z-bibliography.md#ref-98) ([§2.12](02-best-first.md#sec-2-12)). On the
  sliding-tile puzzles $h_0$ is the Manhattan distance and $h_1$ the number of
  misplaced tiles.
*  `PreferredDomain` gives, by `preferences( s )`, a predicate $p$ computed
  once per expansion of $s$, where $p(t)$ is true if the successor $t$ of $s$
  is *preferred*: e.g., the helpful actions of the planner FF
  [[101]](Z-bibliography.md#ref-101), or the preferred operators of a heuristic
  [[97]](Z-bibliography.md#ref-97). The greedy searches put the preferred
  successors in separate queues, while enforced hill-climbing may expand them
  alone or first ([§2.13](02-best-first.md#sec-2-13)). On the sliding-tile
  puzzles a move is preferred if the tile that it moves gets closer to its goal
  cell, i.e., if it lowers the Manhattan distance, and on the grids if it
  lowers the distance to the goal.
*  `DeferredDomain` gives, by `for_each_successor_state( s , f )`, the
  successors $t$ of $s$ with the costs of their edges, as `f( t , c )`, without
  computing $h(t)$. GBFS with deferred (lazy) evaluation then computes $h$ only
  for the states that it selects [[97]](Z-bibliography.md#ref-97), and A$^*$
  only for the states that it has not yet stored
  ([§2.3](02-best-first.md#sec-2-3)), which pays when the heuristic costs far more than a move, as in planning
  (since the next release). A `DeferredOperatorDomain` also gives, by
  `for_each_successor_state( s , op , f )`, the successors with their
  operators, as `f( t , c , op_t )`, without the move back to the parent
  ([§2.9](02-best-first.md#sec-2-9)), and a `DeadEndDomain` gives by
  `heuristic_or_dead( s )` the heuristic, or `infinite_cost()` when it proves
  that no goal is reachable from $s$, which the searches that evaluate the
  successors themselves then drop. The planning domain of
  [Chapter 16](16-planning.md#ch-16) is all three; no other domain of the
  library is, since their heuristics cost no more than a move, and the test
  `gbfs` wraps the 15-puzzle in a `DeferredDomain` to count the evaluations.
  A `CheapHeuristicDomain` gives by `cheap_heuristic( s )` a second
  admissible heuristic, weaker and cheaper than `heuristic( s )`, by which
  the lazy A$^*$ orders a state until it selects it
  ([§2.3](02-best-first.md#sec-2-3); since the next release). An
  `ExactCheapHeuristicDomain` gives by `cheap_estimate( s )` the same value
  in a `CheapEstimate`, with a flag `exact` that tells when it is
  `heuristic_or_dead( s )` itself, e.g., when a cheap test settles the
  value, so that the lazy A$^*$ does not compute it again (since the next
  release); `DeadEndPruningDomain` forwards it, as it forwards
  `heuristic_batch()` of a `BatchHeuristicDomain`. A
  `ConsistencyDomain` tells by `consistent_heuristic()` whether the searches
  may take its heuristic as consistent; if not, those that would drop the
  duplicates reopen them ([Chapter 6](06-bounded-suboptimal.md#ch-6);
  since the next release). A domain that is not a `ConsistencyDomain` is
  taken as consistent.
*  The next five concepts (since the next release) serve the graphs whose
  expansions are expensive ([§2.16](02-best-first.md#sec-2-16)). An
  `OrderedDomain` gives by `order( s )` a key of a totally ordered type, by
  which A$^*$, batch A$^*$, HDA$^*$ and the farm choose among the parents of
  the same $g$, so that the path returned does not depend on the order of
  the expansions; a `DominatingDomain` lists by `dominators( s , out )` the
  states that may dominate $s$, and A$^*$ and batch A$^*$ drop $s$ when one
  of them is stored with a $g$ not larger. The last three are variants of
  `for_each_successor` that take, wrapped in a type of their own so that no
  call can mistake them for $h(s)$, the budget `SuccessorBudget< cost_type
  >` of the expansion (`BudgetDomain`), the index `WorkerIndex` of the
  worker that expands $s$ (`WorkerDomain`), or both
  (`WorkerBudgetDomain`); the domain may then skip the successors beyond
  the budget and keep a scratch space per worker.
*  `PruningDomain` (since the next release) has operators of its own type
  `operator_type` (an index, a pair, a pointer), and gives, by `pruning()`,
  a pointer to its pruning object, or `nullptr` if it has none (e.g., when
  an option turns it off), by `applicable_operators( s , v )` the operators
  applicable in $s$, appended to the vector `v` in the order of the
  successors, and the successors of $s$ by the operators of a span `ops` of
  them alone, without computing $h(t)$: by `for_each_successor_of( s , op ,
  ops , f )`, as `f( t , c , op_t )` and without the move back to the
  parent, or, on a domain without the codes of the operators, by
  `for_each_successor_of( s , ops , f )`, as `f( t , c )`. The pruning
  object is a `SuccessorPruning` of the domain: its `select( d , s , app ,
  out )` either fills `out` with operators applicable in $s$, the only ones
  whose successors are then generated, and returns true, or returns false,
  and then all the successors of $s$ are generated; its `stats()` gives a
  `PruningStats` (the states counted, their operators applicable and kept,
  and whether the pruning has been given up). The argument `app` is an
  `ApplicableOperators`, a view whose `get()` calls `applicable_operators`
  at its first call only: a pruning that needs the applicable operators
  takes them from it, and when it then keeps all of them the search applies
  those of the view, so that they are generated once per expansion, while a
  pruning that computes its set by itself never calls it and costs no
  generation at all. The switch-off belongs to the pruning object, not to
  the search: a `PruningSwitchOff`, which the object updates by `record( a
  , k )` after a state with $a$ applicable operators of which it keeps $k$,
  and asks by `off()` and `counting()`, gives the pruning up for good when,
  after the first `after` states, the fraction $1 - \sum k / \sum a$ pruned
  is at most `min_pruned` (by default 1000 states and 0.2, the rule of the
  planners with stubborn sets [[220]](Z-bibliography.md#ref-220)), or below
  it when `strict`. A state with no applicable operator is not recorded:
  it counts neither among the `after` states nor in the fraction, which is
  thus defined at the decision. The function templates
  `for_each_child`, `for_each_deferred_child` and
  `for_each_expanded_successor` (the latter giving `f( t , c , h_t )` as
  `for_each_successor` does) ask the pruning object at each expansion and
  compile to the former code on any other domain. Hence, A$^*$, IDA$^*$, the
  greedy and the bounded suboptimal searches, HDA$^*$, SPA$^*$, MQA$^*$, the
  farm, Safe PBNF, PSDD and the other searches that expand through them use
  the pruning; the successors that the domain gives by itself, which
  `path_cost` reads, are all of them. The bidirectional searches, whose
  backward side sees all the edges, expand their forward side by
  `for_each_unpruned_child`, and the incremental searches, which repair
  their tree through the predecessors, generate all the successors too;
  neither uses the pruning.
  The searches stay exact under a contract that the compiler cannot check:
  the pruning must be *strongly safe* in the sense of Wehrle and Helmert
  [[219]](Z-bibliography.md#ref-219), i.e., in each state $s$ that is not a
  goal and from which a goal is reachable, the operators kept hold the first
  operator of an optimal plan from $s$ with the fewest operators of cost 0,
  and what is kept depends on $s$ alone, or turns from pruned to all, as the
  switch-off does. The pruned graph then keeps the distance to a goal of
  every state, and every search that sees the state space only through the
  successors of the states it expands finds a path as cheap as without the
  pruning (their Theorem 1): with duplicate detection or without it, with
  the duplicates reopened or dropped, and within the same bound $w C^*$ for
  a bounded suboptimal search. The orbit space search, whose states are the
  canonical ones of their orbits, stays optimal too when the pruning is
  evaluated on the canonical state expanded, as Wehrle et al. prove (Theorem
  1 of [[229]](Z-bibliography.md#ref-229)), which is how the two compose in
  the planning domain. Of course, a pruning that depends on the path to $s$,
  as the sleep sets do, is not of this kind, and the interface does not
  support it, since `select` sees $s$ alone. The strong stubborn sets are
  the pruning object of the planning domain
  ([§16.3](16-planning.md#sec-16-3)). No other domain of the library has
  one: on the puzzles, the operators that interfere with a move (those that
  change a variable it reads or writes) close over all the moves (every
  move of the blank changes its cell, and the faces of Rubik's cube that
  share a cubie with a face reach all six), so that a stubborn set would
  keep every applicable move, and the commuting moves (two turns of
  opposite faces, two commuting reversals of Top Spin) are already pruned
  along the path by `TreeOperatorDomain`. The case `pruning-search` checks
  the concept on a toy domain of $n$ independent flags, where the operator
  of the first false flag, taken from the view of the applicable ones, is a
  strong stubborn set and A$^*$ expands $n$ states instead of $2^n - 1$,
  generating the applicable operators once per expansion; it checks the
  switch-off with and without `strict` on a share pruned equal to
  `min_pruned`, and that a state with no applicable operator is not
  recorded.
*  `GoalFeatureDomain` is a `FeatureDomain` whose goal is a conjunction of
  features, enumerated by `for_each_goal_feature( f )`: a state is a goal if
  and only if it has all of them. The serialized width search achieves them one
  at a time, and the best-first width search orders the states by the number
  $\#g$ of those not yet achieved [[104]](Z-bibliography.md#ref-104),
  [[105]](Z-bibliography.md#ref-105) ([§2.15](02-best-first.md#sec-2-15)). On
  the sliding-tile puzzles the goal features are the tiles in their goal cells,
  and on the grids the column and the row of the goal.
*  `RelevantFeatureDomain` is a `FeatureDomain` whose
  `for_each_relevant_feature( s , f )` enumerates the features of a relaxed
  plan from $s$. In the best-first width search, $\#r$ counts the features of
  this set that are reached on the path to a state
  [[105]](Z-bibliography.md#ref-105). No domain of the library implements it,
  and the search then takes $\#r = 0$.
*  `DistanceDomain` gives, by `distance( s )`, an estimate $d(s)$ of the number
  of edges of a cheapest path from $s$ to a goal, which need not be admissible;
  it is $h$ when each edge costs 1, as on the sliding-tile puzzles. By it, the
  focal searches of [Chapter 6](06-bounded-suboptimal.md#ch-6) prefer the nodes
  closer to a goal in edges, instead of in cost
  [[52]](Z-bibliography.md#ref-52). On the grids, whose moves cost differently,
  $d$ is the number of moves to the goal on a grid without obstacles, i.e., the
  Manhattan distance with 4 moves and the larger of the two differences of the
  coordinates with 8.

Each of the other refinements of [`Domain.h`][Domain.h] belongs to
searches that have a chapter, which describes it.
`BidirectionalDomain`, `BackwardOperatorDomain` and `MinCostDomain` (whose
`min_edge_cost()` is the $\varepsilon$ of the bounds of the bidirectional
searches) are in [Chapter 7](07-bidirectional.md#ch-7).
`PredecessorDomain` and `EventSource`, with the events `EdgeCostChanged`
and `GoalChanged` of the incremental searches, are in
[Chapter 6](06-bounded-suboptimal.md#ch-6), and so is
`BatchHeuristicDomain`, which A$^*$ and HDA$^*$ also read with the option
`batch_heuristic` ([§2.3](02-best-first.md#sec-2-3)). `EdgeDomain`,
`LazyEdgeDomain` and
`HeterogeneousEdgeDomain`, whose `expensive_edge( s , a )` lets GePA$^*$SE
evaluate the "cheap" edges of a state together and each "expensive" one apart
[[122]](Z-bibliography.md#ref-122), are in
[Chapter 8](08-shared-memory.md#ch-8). Last, `FeatureGroupDomain` and
`FeatureTransitionDomain` are in
[Chapter 10](10-auto-distributions.md#ch-10), and `LevelDomain` in
[Chapter 15](15-msa-instances.md#ch-15).

### Real costs

A `cost_type` may be a floating-point type, as on the grids whose
diagonal moves cost $\sqrt 2$ times the cost of a cell. Two sums of the
same edge costs taken in another order may then differ in their last
bits, and a search that compared for equality the $f$ of two nodes
reached along such paths would take them for different values. Hence,
the searches that compare costs for equality, or test an inequality that
a rounding could reverse, allow the slack `cost_slack( x , τ )` of
[`Node.h`][Node.h]. It is 0 for an integer `cost_type` and $\tau
\max\{1, |x|\}$ for a real one, where $\tau$ is `real_cost_tolerance` $=
10^{-9}$ by default; two values $x$ and $y$ are taken as equal when
$|x - y| \le$ `cost_slack( x )`. Since the next release $\tau$ is the option
`cost_tolerance` of `SearchOptions`, whose default is `real_cost_tolerance`,
and the searches pass it to `cheaper()` and `cost_slack()` in each of their
comparisons, so that a caller who needs a path cheaper by less than $10^{-9}$
to win gives $\tau = 0$; a negative $\tau$ is refused. The slack is relative, since the
rounding error of a sum grows with its value, and it is at least $\tau$,
since a cost near 0 has (arguably) no relative error to speak of. PEA$^*$ and
EPEA$^*$ use it, through the option `tolerance` of their
`PartialOptions`, and so do the selection function of the grids
([§4.9](04-memory-bounded.md#sec-4-9)) and the test of independence of
PA$^*$SE ([Chapter 8](08-shared-memory.md#ch-8)). Also, the largest
value of a `cost_type`, `infinite_cost()` (the infinity of a real type,
the largest integer otherwise), stands for "no path" and, as a heuristic
value, for a dead end.

We now show that the tolerance covers the paths of any practical length for the
type `double`, whose unit roundoff is $u = 2^{-53} \approx 1.1 \cdot 10^{-16}$.
Let $x_1, \ldots, x_n \ge 0$ be the costs of the edges of a path, and $S =
\sum_i x_i$. Adding them from left to right gives $\hat S = \sum_i x_i
\prod_{j} (1 + \delta_j)$, with $|\delta_j| \le u$, where the product is over
the at most $n - 1$ additions that follow the term $x_i$. Each product lies in
$[1 - \gamma_{n-1}, 1 + \gamma_{n-1}]$, with $\gamma_k = k u / (1 - k u)$ for
$k u < 1$ (Higham [[170]](Z-bibliography.md#ref-170), chapters 3 and 4), and
the terms are nonnegative; hence, $|\hat S - S| \le \gamma_{n-1} S$. Two orders
of the same terms thus give sums that differ by at most $2 \gamma_{n-1} S$,
which is less than $\tau \max\{1, S\}$ as long as $2 \gamma_{n-1} < \tau$,
i.e., for paths of fewer than $4 \cdot 10^6$ edges with $\tau = 10^{-9}$. (The
code compares with the computed sum, instead of with $S$, which changes the
bound by a factor $1 + \gamma_{n-1}$ only.) Conversely, two costs that differ
by less than the slack are taken as equal. We do not claim that this is
quite harmless: a domain whose distinct path costs may be that close should use
integer costs, or a smaller tolerance where the search takes one (cf. the
option `tolerance` above).

### What a search returns

Each graph search returns a `Solution< State , Cost >`
([`Solution.h:312`][Solution.h:312]), whose fields are those of
Table 1.4, and whose method `solved()` is true if and only if the status
is `solved`. `Status` is the name, for the searches of a domain, of the
enumeration `Outcome` of [`Result.h`][Result.h], which the B&B of
[Chapter 13](13-branch-and-bound.md#ch-13) names `BBStatus`, so that the
searches of both families end in one kind of outcome. Its values are
`solved` (a path was found, optimal under the conditions on $h$ stated by
the search; `optimal` is the same value under the name of the B&B),
`unsolvable` (OPEN emptied without reaching a goal; `infeasible` in the
B&B), `bound_held` (the exhaustive search found no path cheaper than the
upper bound given, [§2.16](02-best-first.md#sec-2-16); since the next
release), `bound_optimal` (the search in the proving mode found no path
cheaper than the upper bound, the cost of a path that the caller holds,
which is thus optimal, [§2.16](02-best-first.md#sec-2-16); since the next
release), `node_limit` (the limit of `SearchOptions` was reached first, see
below), `time_limit` (the time limit of `SearchOptions` was reached first,
or another thread stopped the search, see below; since the next release),
`disk_limit` (the limit on the bytes written to the disk was reached first,
which only the external searches of [Chapter 4](04-memory-bounded.md#ch-4)
have) and `aborted` (an evaluation of the B&B failed,
[§13.1](13-branch-and-bound.md#sec-13-1)), in this order: first those that
are proved, for which `proved( o )` is true, then the limits, for which
`resumable( o )` is true, since a search that keeps its state resumes from
there when it is called again, then `aborted` (an error thrown is an
exception, never an outcome); `status_name( o )` gives the name that the
tools print. Then, the
field `bound` is a lower bound on $C^*$ that the search has proven,
i.e., the cost when the path is optimal, and less than it for
the searches that only bound the suboptimality of their path. Also,
`improvements` lists the paths that an anytime search found on its way,
with their costs, their bounds, the expansions and the time at which
each was found; both fields are described with those searches in
[Chapter 6](06-bounded-suboptimal.md#ch-6).

**Table 1.4.** The fields of `Solution` ([`Solution.h:312`][Solution.h:312]):
the name, the type, the meaning and the default of each field;
`path.front()` is $s_0$ and `path.back()` the goal, and the path is
empty unless the status is `solved`.

| field | type | meaning | default |
|---|---|---|---|
| `status` | `Status` | how the search ended | `unsolvable` |
| `cost` | `Cost` | the cost of the path | `Cost{}` (0) |
| `bound` | `Cost` | a proven lower bound on $C^*$ | `Cost{}` (0) |
| `path` | `vector< State >` | $s_0$ to the goal, if solved | empty |
| `improvements` | `vector< Improvement >` | the paths of an anytime search | empty |
| `stats` | `SearchStats` | the counters of [§1.3](#sec-1-3) | all 0 |

Next, the options shared by all the searches are those of `SearchOptions`
([`Solution.h:353`][Solution.h:353]), in Table 1.5. The first is a limit on the
stored states (per worker, in a parallel search), after which the search stops
with the status `node_limit`; IDA$^*$, which stores only a path, applies it to
the expansions instead, and the search on the disk to the states written to its
closed files ([Chapter 4](04-memory-bounded.md#ch-4)). The second is a limit on
the seconds of the search, measured from its start, after which it stops with
the status `time_limit` (since the next release); every search also takes, by
its member `set_stop()`, a flag `std::atomic< bool >` of the caller, by which
another thread stops it with the same status (the branch-and-bound searches of
[Chapter 13](13-branch-and-bound.md#ch-13) take such a flag as well, and end
with the status `aborted`). The clock and the flag are
read where the node limit is tested, once every 256 tests (by each worker, in
a parallel search), since reading the clock costs as much as a fraction of a
cheap expansion; the search may thus run some hundreds of expansions per worker
past the limit, and with no time limit and no flag the test is that of the node
limit alone, so that the counters of the search do not change. The third is the
number
of states the search is expected to store, by which a sequential search sizes
CLOSED at the start (otherwise CLOSED is doubled, and rehashed, as it fills).
`AStar` reads it, and so do most of the other sequential searches (the greedy
and width-based searches of [Chapter 2](02-best-first.md#ch-2), and those of
[Chapter 4](04-memory-bounded.md#ch-4) that keep a table of the states), while
the parallel searches size their tables otherwise. The next four options of the
table are read by the searches that they concern: the weight $w$ of the
heuristic orders OPEN by $g + w h$ in the searches of [Chapter
6](06-bounded-suboptimal.md#ch-6) and in the greedy searches of
[§2.12](02-best-first.md#sec-2-12), and the dropping of the duplicates and the
anytime search apply with a weight above 1 ([Chapter
6](06-bounded-suboptimal.md#ch-6)). Finally, A$^*$ makes the goal test at the
generation of a state with the guarantees of
[§2.11](02-best-first.md#sec-2-11), and by the greedy searches as in
[§2.12](02-best-first.md#sec-2-12).

A search returns, as `cost`, the cost of the path that it found. This is
the $g$ of the goal when the parents of the nodes of the path have not
changed since the goal was generated; when they have (a node of the path
reached later by a cheaper path, with its parent changed), the path that
the parents give is cheaper than that $g$. The function template
`path_cost( d , path )` of [`Domain.h`][Domain.h] gives the cost of a
path, each step taken by the cheapest edge between its two states (0 for
an empty path), and `AStar` returns the least of the two values. For
each search that the tester runs, the function `check_path` of
[`test/test.h`][test.h] verifies that the path goes from $s_0$ to a goal
along edges of the domain, and that its cost, so computed, is the one
returned.

**Table 1.5.** The fields of `SearchOptions`
([`Solution.h:353`][Solution.h:353]) and of `ParallelParams`
([`SearchUtils.h:122`][SearchUtils.h:122]): the name, the type, the
meaning and the default of each field. In the first three, 0 means "no
limit" or "unknown"; the node limit holds per worker in a parallel
search, the time limit for the whole search, and `expected_nodes` is
read by the searches that keep a table of the states of their own (by each
worker, in those that distribute the states).

| field | type | meaning | default |
|---|---|---|---|
| `node_limit` | `size_t` | stop after this many states | 0 |
| `time_limit` | `double` | stop after these seconds | 0 |
| `expected_nodes` | `size_t` | the states CLOSED is sized for | 0 |
| `weight` | `double` | the weight $w$ of $h$ in $g + w h$ | 1 |
| `drop_duplicates` | `bool` | reopen only beyond what $w$ allows | `false` |
| `anytime` | `bool` | go on after the first goal | `false` |
| `goal_at_generation` | `bool` | test the goal when generated | `false` |
| `cost_tolerance` | `double` | $\tau$ of the real costs | $10^{-9}$ |
| `threads` | `unsigned` | the number $p$ of workers | 1 |
| `batch` | `size_t` | the states in a message | 64 |
| `flush_period` | `unsigned` | steps between two flushes | 64 |
| `seed` | `uint64_t` | the seed of the random draws | 1 |

### The model of a search

A search of either family sees its problem through a model, the concept
`SearchModel` of [`SearchModel.h`][SearchModel.h]: the type of the nodes that
OPEN holds, of the children that an expansion produces and of the values,
ordered in the sense of the model; the evaluator of each worker, which owns its
scratch state; and the nodes of the first solve. A `GraphModel` also tells
its states apart by their hash, since a state may be reached by several
paths, while a `TreeModel` has no duplicates and its children are nodes;
an `ObservableModel` tells its changes through a subject of ADS (Chapter
6 and Chapter 13). The model states the problem and nothing else: the
open and closed nodes, the incumbent and the counters belong to the
search. `DomainModel< D >` of [`DomainModel.h`][DomainModel.h] is the view of a
domain as a graph model and `ProblemModel< P >` of
[`ProblemModel.h`][ProblemModel.h] that of a B&B problem as a tree model; each
holds a reference to the user type, reads it without copies, and is observable
exactly when the type tells its changes and is not const (`ModelEventsOf`). The
test `models` checks that every example domain and problem is a model.

## 1.6 Workers, executors and options of the parallel searches {#sec-1-6}

A parallel search of the library runs $p$ *workers*, indexed by $i = 0, \ldots,
p - 1$; in shared memory each worker is a thread, and with MPI each one is a
process. In shared memory, the searches are templates over the *executor* that
runs their workers, i.e., a type that offers `run( p , body )`, which calls
`body( i )` for $i = 0, \ldots, p - 1$ at once, each call on a separate thread,
and returns when all of them have returned. We provide three executors: a pool
of C++ threads (`ThreadPool`, the default), an executor on OpenMP
(`OpenMPExecutor`) and one on FastFlow [[12]](Z-bibliography.md#ref-12)
(`FastFlowExecutor`). OpenMP and FastFlow are optional dependencies, and a
program can use an executor only if the library was built with its runtime.
Since the executor is a template parameter, one can compare the
same search across runtimes, and the same runtime across searches, as the
benchmarks of [Chapter 8](08-shared-memory.md#ch-8) and [Chapter
9](09-hash-distributed.md#ch-9) do.

![Figure 1.8. How the workers are run. A shared-memory search calls
`run_workers`, which runs the function of a worker for $i = 0, \ldots,
p - 1$ on the chosen executor, one thread per worker; a search over MPI
is started by `mpirun` as $p$ processes, one worker each, which exchange
the states in batches of messages.
](../figures/introduction-executors.svg){#fig-1-8}

Each search starts its workers through the function
`run_workers( ex , p , f )` ([`SearchUtils.h:251`][SearchUtils.h:251]),
which is Algorithm 1.2 ([Figure 1.8](#fig-1-8)).

**Algorithm 1.2** (Running the workers).

```text
1  procedure RUNWORKERS(ex, p, f)
2     body ← the procedure that, given i,
3        pins its thread to the i-th CPU, unless it runs on the caller
4        calls f(i)
5     if ex ≠ ∅ then
6        ex.run(p, body)          ▷ the executor given by the program
7     else
8        E ← a new executor of p threads
9        E.run(p, body)           ▷ E is destroyed on return
```

Line 3 is the function `pin_worker( i )`
([`SearchUtils.h:98`][SearchUtils.h:98]). If the environment variable
`PBEFS_PIN` is set to a nonempty value other than `0`, it binds the
thread to the $i$-th CPU (modulo their number) of the affinity mask of
the process, where the system allows it, and otherwise it does nothing
(on a machine with several sockets, the binding is usually needed for
the timings to be repeatable). One of the calls may run on the thread of
the caller, which is left where it is. Since `run( p , body )` returns
when all the calls have returned, RUNWORKERS returns if and only if each
$f(i)$ does; hence, the termination of a parallel search is that of its
workers, which we prove search by search in the later chapters. A
program that runs many searches can give each of them a common executor
by `set_executor( ex )`, which saves the start of the threads at each
search (the benchmarks of the library do not use it, and their times
include that start).

Since the workers of a parallel search wait for each other (for the nodes that
another one sends, at a barrier, for the termination), the $p$ calls of
`run( p , body )` must all run at the same time, and an executor that runs
some of them only after others have returned leaves a worker waiting for one
that never starts. Every executor of ADS gives this guarantee for any $p$ up
to its `concurrency()`: `ThreadPool`, `OpenMPExecutor` and
`FastFlowExecutor` run each call on a thread of their own, and the one on
oneTBB makes the call 0 on the caller and each other call on a thread of its
own outside its arena, so that the calls run at once whatever the threads
free in the arena (e.g., with more workers than the cores, or with other
arenas or a limit on the threads of the process). The concept
`ConcurrentExecutor` ([`SearchUtils.h:241`][SearchUtils.h:241]) states this
requirement, and every parallel scheme takes its executor by this concept,
as `run_workers()` and `run_turns()` do.

A worker may throw (e.g., an evaluation of the problem that fails), and
then the others must end too, or a search whose workers wait for each other
would never return. The overload `run_workers( ex , p , f , stop )` runs the
workers as Algorithm 1.2 does, catches the exception of a call, keeps the
first one and calls `stop()` once under a lock, and throws that exception
again after all the calls have returned; `stop()` is what ends the search
as a limit would (the flag `done` and the wake of the workers that wait,
or the stop of the mailbox), and the overload `run_turns( ex , p , turn ,
stop )` does the same for the searches written as turns. The rule is the
same in every parallel search, i.e., any callback of the Domain, of the
problem or of the observer may throw (an expansion, a heuristic, a goal
test, an evaluation, an event of the observer), and `solve()` throws the
first exception again once every worker has returned, neither waiting
forever nor ending the program; the other exceptions are dropped, and the
solution of that run is lost. HDA$^*$, TDS, HDGBFS, SPA$^*$, MQA$^*$, the
parallel GBFS, the portfolio `MultiAStar`, PA$^*$SE, ePA$^*$SE, PwA$^*$, MPLP,
PSDD, PBNF, the parallel bidirectional searches, the parallel
multi-objective ones and the shared-memory schemes of the branch-and-bound
([§13.7](13-branch-and-bound.md#sec-13-7)) run their workers by them (since
the next release for TDS, HDGBFS, the parallel GBFS, MPLP, PSDD, the
bidirectional and the multi-objective searches, which before left the
others waiting). HD-LPA$^*$ ([§6.9](06-bounded-suboptimal.md#sec-6-9)), whose
workers meet at barriers, keeps the exception of a stage, stops the mailbox
and ends the episode at the next barrier, so that no worker is left there
(an exception of the inline start, which runs on the calling thread, ends
the episode at once); since the repair was cut halfway, the search is then
to be built again. The
farms ([§8.7](08-shared-memory.md#sec-8-7),
[§13.7](13-branch-and-bound.md#sec-13-7)) are stopped by the farm of the
executor, which throws the first exception again, and in the searches whose
workers do not wait for each other (the external-memory ones, the images of
the symbolic search, the parallel generation of `BatchAStar`) the executor
throws it again once all the workers have returned. The searches that hash
the states they receive do it after the poll of the mailbox, not inside its
handler, so that a hash that throws leaves the mailbox as it is.

The parallel searches of both families that share one incumbent among their
workers keep it in a `SharedIncumbent`
([`Incumbent.h:120`][Incumbent.h:120]), i.e., the value $z$ (the least known,
in the minimization) together with what goes with it, which is the node of
the incumbent in the branch-and-bound (whose `BBIncumbent` derives from it,
[§13.7](13-branch-and-bound.md#sec-13-7)) and a `GoalRecord`
([`Incumbent.h:80`][Incumbent.h:80]) in the searches of a Domain, i.e., the
best goal and, for an anytime search, the incumbents in the order in which
they were found. When the type of the values has a lock-free `std::atomic`
(as `lock_free_value< V >` tells), a worker reads $z$ by one load with
relaxed order at each pruning test, which is safe because $z$ only decreases,
so that a value read late prunes a subset of what the current one prunes
([Lemma 13.12](13-branch-and-bound.md#lem-13-12) gives the proof for both
families). An improvement
(`improve( v , f )`, [`Incumbent.h:157`][Incumbent.h:157]) first compares $v$
with that load and returns at once if it is not smaller, then takes a mutex,
compares again, stores $v$ and calls `f` on what goes with the value under
the mutex (the goal recorded, the callback of the observer or of the options
called); it is compiled out of line, since a goal is rare and the expansion
that tests it would otherwise grow past what the compiler inlines (the
branch-and-bound, which may offer a feasible value at each evaluation, makes
the first comparison inline in `BBIncumbent`), and `locked( f )`
([`Incumbent.h:208`][Incumbent.h:208]) calls `f` under the same mutex without
an improvement (the incumbent of an iteration of ARPBNF, the first goal of
TDS). For another type of the values (e.g., the rationals of an exact
arithmetic) the value is read under the mutex too. The value has a line of
cache to itself, and the mutex and what goes with the value start the next one,
so that an improvement, which writes them, does not invalidate the line that
every worker reads at each pruning test; the order of the values is a parameter
(`std::less` by default). Under ThreadSanitizer (`ADS_SANITIZE_THREAD`, which
the build of ADS defines when the sanitizer is on) the destructor tells the
sanitizer that the mutex ends, which a `std::mutex` does not do by itself, so
that the mutex of an executor built later at the same address of the stack is
not taken for it (the sanitizer then joined the incumbents and the executors
of successive searches in a cycle of the order of the locks that no search
had). HDA$^*$, SPA$^*$, MQA$^*$, PBNF, TDS, PSDD and the
parallel schemes of the branch-and-bound share their incumbent in this way,
whereas PA$^*$SE and ePA$^*$SE, which hold all their shared data under one
lock, and `FarmAStar`, whose master alone writes the incumbent, keep a plain
value.

The schemes whose open nodes are in one pool shared by the workers reach it
through the concept `WorkPool` ([`Pools.h`][Pools.h]), i.e., through
`push( w , k , b , x )`, which puts in the item $x$ of key $k$ and bound $b$
(the key orders the pool, the bound prunes, and they differ in the
branch-and-bound except in best-first), `pop( w )`, which may find nothing,
`min_bound( w )`, the least bound that the worker $w$ sees if the pool knows
it, `size()`, `drain( w , f )`, which takes out the entries of $w$ that the
incumbent prunes (each the entry of the queue of ADS beneath, with the key,
the item and the bound, the bound being an empty `NoBound` in a pool that
keeps none), and `leftovers( f )`, which gives the entries left once the
workers have returned, so that a search stopped by a limit keeps them as
open leaves. The index $w$ is that of the worker, and the index $p$ that of
the caller outside the workers, which puts the first nodes in. A pool that
lets the caller choose at a pop (among the best entries, or among the
workers to rob) models the capability `ChoosingPool`, which a scheme reads
with `if constexpr`. The library has two pools: `MultiQueuePool`, the
MultiQueue of [§8.6](08-shared-memory.md#sec-8-6) with the handles of the
workers kept inside, whose entries are a key and an item (a pop moves the
item once, and the branch-and-bound keeps the bound of a node in the item),
and `StealPool`, the queues with steals of
[§13.9](13-branch-and-bound.md#sec-13-9). A pool that does not tell when the
search is over (the MultiQueue) leaves it to a `PendingCount` of the scheme,
i.e., the number of the nodes in the pool or held by a worker, which a
worker that makes $k$ nodes of the one it processed changes by $k - 1$ in
one atomic addition before pushing them (`replace( k )`, nothing when
$k = 1$), and which ends the search when it is zero and a pop finds nothing;
MQA$^*$ and the MultiQueue of the branch-and-bound share both, and the
skeletons of [§13.15](13-branch-and-bound.md#sec-13-15) count their tasks
in one, raised by `add( k )` when they are made or given away and lowered by
`drop()` when they are done.

We give the parameters of the parallel searches in `ParallelParams`
([`SearchUtils.h:122`][SearchUtils.h:122], Table 1.5). Besides the number of
workers, the searches that send their states to an owner read the number of
states packed in a message and the number of steps (expansions or evaluations)
between two flushes of an outbox that is not full. Also, the seed is that of
the random draws of the searches that make some (the queues of the MultiQueue
A$^*$ and of several branch-and-bound schemes), while a work distribution of
HDA$^*$ takes a separate seed in its constructor. In turn, the options of the
parallel graph searches are `ParallelOptions`
([`HDAStar.h:197`][HDAStar.h:197]), which derives from both `SearchOptions` and
`ParallelParams` and adds no field; hence, a node limit is per worker (the
expected number of states is not used by the parallel searches), and the
searches with further parameters derive their options from it (`PBNFOptions` in
[`SafePBNF.h`][SafePBNF.h], `PASEOptions` in [`PASE.h`][PASE.h]). Note that the
defaults of `ParallelParams`, 64 states per message flushed every 64 steps, are
those of HDA$^*$, and each search sets different ones where needed. Also, the
method `normalize()` of `ParallelParams`, which each search calls at its
construction, turns `threads`, `batch` or `flush_period` left at 0 into 1.
Finally, the searches over MPI (`HDAStarMPI` and the branch-and-bound of
[`MPIBranchAndBound.h`][MPIBranchAndBound.h]) take the number of workers from
the number of processes, one worker per process; their termination detection,
which must count the messages in flight, is described in [Chapter
9](09-hash-distributed.md#ch-9).

Two more helpers of [`SearchUtils.h`][SearchUtils.h] serve the
reproducibility of the experiments. First, `random_unit`
([`SearchUtils.h:433`][SearchUtils.h:433]) and `random_below`
([`SearchUtils.h:442`][SearchUtils.h:442]) draw a real number in $[0,
1)$ and an integer in $[0, n)$ directly from the words of
`std::mt19937_64`, whose sequence the C++ standard fixes, instead of
through the distributions of `<random>`, which differ between standard
libraries. Hence, a random grid, a set of random cities or a random
knapsack generated from a seed is the same on all platforms. If $x$ is
the word drawn, the first returns $\lfloor x / 2^{11} \rfloor \cdot
2^{-53}$ and the second $x \bmod n$; the next lemma states what they
give when the words are uniform (an assumption on the generator, which
is only empirical).

<a id="lem-1-9"></a>**Lemma 1.9** (The two draws). Let $x$ be uniform
on $\{0, \ldots, 2^{64} - 1\}$. Then $\lfloor x / 2^{11} \rfloor \cdot
2^{-53}$ is uniform on the $2^{53}$ multiples of $2^{-53}$ in $[0, 1)$,
all exactly representable in double precision; and, for $1 \le n \le
2^{64}$, the probability that $x \bmod n = k$ differs from $1/n$ by less
than $2^{-64}$ for each $k \in \{0, \ldots, n - 1\}$.

*Proof.* The map $x \mapsto \lfloor x / 2^{11} \rfloor$ takes exactly
$2^{11}$ words to each of the integers $0, \ldots, 2^{53} - 1$, and an
integer below $2^{53}$ times a power of 2 is a double, which gives the
first claim. For the second, write $2^{64} = q n + r$ with $0 \le r <
n$: the residue $k$ has $q + 1$ preimages if $k < r$ and $q$ otherwise,
and hence a probability $(q + 1)/2^{64}$ or $q/2^{64}$; both differ
from $1/n = (q + r/n)/2^{64}$ by at most $\max(r/n, 1 - r/n)/2^{64} <
2^{-64}$. $\square$

Hence, the relative bias of the second draw is less than $n \cdot
2^{-64}$ (Lemire [[151]](Z-bibliography.md#ref-151) removes it at the
price of a rejection). This is (quite) negligible for the values of $n$ with
which the library draws, i.e., the costs of the cells of a grid (at most
255), the weights and the profits of a random knapsack, and the worker
to which a node is sent, unless the range of a knapsack is chosen close
to $2^{64}$. Finally, `Stopwatch`
([`SearchUtils.h:467`][SearchUtils.h:467]) is the wall clock
(`std::chrono::steady_clock`) by which the searches measure their
`seconds`.

### Searches and parameters by name

A program can also choose a search, and set its options, by names read at run
time ([`Factory.h`][Factory.h] and [`Params.h`][Params.h]). Each options type
`O` has a table of its parameters, `params< O >`, i.e., of the members that
hold a value, each given by `param( name , &O::member , description )` as a
`Param` (a
number, a flag, a value of an enumeration such as `Selection`, whose names are
those of `enum_names< E >`, or an optional value, written `none` when it is
absent), the parameters of its bases included (thus `ParallelOptions` has
those of `SearchOptions` and of `ParallelParams`); the callbacks and the
vectors of settings, such as the schedule of PBNF or the racers of
[§13.16](13-branch-and-bound.md#sec-13-16), are not parameters, and are set by
the program. `set_param( o , name , value )` sets one of them from its text,
`for_each_param( o , f )` passes each one to `f` with its value and its
description, `write_params( o , out )` writes all of them, one line `name value # what it
is` each, and `read_params( o , file )` reads such a file onto the defaults of
the options, i.e., those of `O{}` (the tables hold no default of their own). A
file whose first line is `*b +` is read onto the parameters of the
file `b` (in the same directory), and its other lines change only what they
name, so that a variant of a setting is written as the few lines in which it
differs. A name that is not a parameter of the options is an error, unless the
file has the line `relaxed`, as a file shared by searches of different options
must; the names are compared in lower case and without spaces, hyphens and
underscores (`normalize_name()`), so that `node-limit`, `NodeLimit` and
`node_limit` are the same.

The searches of a `Domain` are entries, each with its name and its options
type (`AStarEntry`, `BreadthFirstEntry`, `IDAStarEntry`, `RBFSEntry`,
`FringeEntry`, `HDAStarEntry`, `SPAStarEntry`, `MQAStarEntry`,
`SafePBNFEntry` and `TDSEntry`, named `astar`, `bfs`, `ida`, `rbfs`,
`fringe`, `hda`, `spa`, `mqa`, `safepbnf` and `tds`, `safepbnf` only for an
`NBlockDomain`), and those of a `BranchAndBound` problem are the schemes of
[§13.10](13-branch-and-bound.md#sec-13-10).
`search_by_name< M , X , Observer , L >( m , name , params , k )` builds the
search of the given name on the model `m`, on the executor type `X` and with
the observer type `Observer` (the searches whose class takes no observer are
built without it), and calls `k( s )` on it, since the type of the search
depends on the name: `k` may give it an observer or an executor before it
calls `s.solve()`. Since every search of the list `L` is compiled for the
type `M`, a program that names only a few of them gives the list of those,
e.g., `searches< IDAStarEntry , SPAStarEntry >`, and compiles no other; the
default is `domain_searches`, all of them, and the schemes of a problem do
not depend on `L`. The options come from a `ParamSource`, i.e., a
file of parameters, read onto the defaults, and then a list of pairs (name,
value) set in their order, which is how a tool passes its flags, each under
the name of the parameter of which it is an alias. `run_by_name( m , name ,
params )` (with the list as its third template argument) is the call whose
continuation only solves, and returns a `Solution`
for a `Domain` and a `BBSolution` for a problem; `search_names< M >()` lists the names, which
are also in the message of an unknown name, and the tools print them in their
help. Finally, `read_search_map( file )` reads a file of lines `model search
[parameters]`, i.e., the search and the file of parameters chosen for each
kind of model (a `SearchChoice` per model), so that a program that solves models of several kinds takes
both choices from a file rather than from its code. The tools use the same names:
`TraceSearch` and `PDBBench` take by `--algo` the searches of the list (and
the schemes, for the knapsack), and in `AStarBench` and `BranchAndBoundBench`
the flags of the options are aliases of their parameters (e.g., `--flush` of
`flush_period`), read after the file of `--params`, so that a run is described
by a file of parameters and the flags that differ from it.

### Workers in turns

The workers of HDA$^*$ are written as *turns*: a worker is the loop of
Algorithm 9.1, and a turn is one iteration of it (the messages received
inserted, then at most one expansion), which returns false when the
worker has ended. The function `run_turns( ex , p , turn )` of
[`SearchUtils.h`][SearchUtils.h] runs such workers; on an executor of
threads it is RUNWORKERS of Algorithm 1.2 with the body
`while turn(i) do nothing`, so that the search is the same as before,
while on an `InterleavedExecutor` it starts no thread at all: the workers
that have not ended take the calling thread in the order of their
indices, `slice` turns each, until all of them have ended. Hence, the run
of the $p$ workers is the same at every execution, on a machine of one
core and where no thread can be started (the WebAssembly of the browsers,
on which the notebooks of the library run, see below), and the counters
of a parallel search can be compared across executions and platforms. In
turns, a worker whose outboxes are held, or that has nothing to expand,
ends its turn instead of waiting, and the yields to a worker without a
core are skipped. The concept `InterleavesTurns< E >` tells whether
the turns are interleaved on `E`; `InterleavedExecutor::run( p , f )`
takes one worker only, as a search whose workers are not written as
turns cannot share the thread. With a slice of 1 the workers advance
together, one expansion each per round, so that their loads are equal
whenever all of them have work; with larger slices a worker runs ahead
of the others, as a thread does when it gets a core first.

### Observing a search

The searches take an *observer* as their last template parameter,
`NullObserver` by default, given to a search by `set_observer( o )` as
the executor is by `set_executor( ex )`
([`SearchObserver.h`][SearchObserver.h]). A search calls the hooks of its
observer at its events, each with the index of the worker: the expansion
of a state with its $g$, its $h$, the key of OPEN and the state of its
parent along the path of $g$ (computed by `with_parent_state` of
[`Node.h`][Node.h] for the nodes without the pointer), its generation, a
duplicate, a push in OPEN or a pop from it with the size of OPEN, the
nodes handed to another worker, the threshold of an iteration of IDA$^*$,
a goal that lowers the incumbent, the right-hand side set by a step of
the repair of LPA$^*$, D$^*$ Lite, HD-LPA$^*$ and HD-D$^*$ Lite, and for
the branch-and-bound the evaluation, the branching and the pruning of a
node. The bidirectional searches, the one on two workers included,
report the forward direction as the worker 0 and the backward one as the
worker 1; the branch-and-bound schemes whose queues are private to their
workers (stealing, multiqueue, deterministic, the skeletons) report the
evaluations, the branchings (but the skeletons, which take the children
one at a time) and the prunings, not their queues, and the self-splitting
one gives its observer to the search of each worker through a
`NestedObserver`, which passes it every hook but `on_start()` and
`on_finish()`. The hooks of
`NullObserver` are empty, and a search holds it in an `ObserverSlot` that
takes no room, so that a search without an observer costs what it did
before the hooks; `observes< O >` and `observer_ref< O >` are the type
traits with which a search keeps its observer.

`TraceRecorder` ([`TraceRecorder.h`][TraceRecorder.h]) is the observer
that records the events (`TraceRecord`, of the kinds of `TraceEvent`) in
a buffer per worker, so that it takes no lock, with a cap on their
number, a mask of their kinds (`trace_bit`, `trace_all`, `trace_name`)
and a sampling period, and writes them as JSON lines; the time of an
event is its index among those of its worker, so that the trace of a
sequential search is the same at every run, and the states are written by
an id given by a function of the recorder (`TraceNoId` gives none).
[`tools/TraceSearch`][TraceSearch] records the trace of a search chosen on the
puzzles, a grid, the queens, Rubik's cube, the Towers of Hanoi, the pancakes,
TopSpin or the knapsack (with h1 or h2 on the 8-puzzle, the Manhattan
distance or the tables 5-5-5 on the 15-puzzle, and the tables of Korf on
Rubik's cube); it writes as themselves the states that fit in a word (the
boards of the puzzles, the cells of a grid) and the others by their hash,
and it closes the trace with a line that gives the result, the path, the
counters and the instance, e.g., `TraceSearch --domain 15puzzle --algo hda
--threads 4 --cap 100000 --out hda.jsonl`, where `--cap` bounds the events
recorded. Since the OPEN lists of `AStar` and `HDAStar`
are of the nodes of `search_node_t< D >`, a program that names the
observer of one of them names its OPEN list too, `search_open_t< D >`.

The Python package `pbefs` (in the directory python of the repository)
is a binding of the library by nanobind: it runs A$^*$ (weighted, or
Dijkstra's algorithm with the heuristic zero), IDA$^*$, GBFS and
HDA$^*$ on the sliding-tile
puzzles (with the pattern databases 5-5-5 and 6-6-3 of the 15-puzzle) and
on grid maps, HDA$^*$ with the distributions Z, A, H and P and those that
`make_distribution()` builds on a sample of the search (among them the
code CZ of `coded_kernel()`, see
[§10.8](10-auto-distributions.md#sec-10-8)), and returns the result of a
search with the events of its `TraceRecorder` as NumPy arrays, and with
the communication overhead and the load balance of its
`SearchStats`; its `GraphReplanner` keeps an
incremental search on a `DynamicGraph` (`LPAStar`, `DStarLite` and, where
threads can be started, `HDLPAStar` and `HDDStarLite`) between the changes
of the costs of the arcs, of the blocked nodes, of the cells of a grid
(`DynamicGraph::grid()` and `set_cell()`) and of the place of a robot, or
runs A$^*$ from scratch at each of them, and the trace of each solve holds
the right-hand sides set by the repair (the events `update`); its
`branch_and_bound()` runs the branch-and-bound of a 0-1 knapsack
(`BasicKnapsack`) by a scheme of `parallel_branch_and_bound()` and a
selection, the events `evaluate`, `branch`, `prune` and `solution` naming a
node by its index in the binary tree of the decisions, and its
`KnapsackReplanner` keeps an `IncrementalBranchAndBound` between the changes
of the capacity and of the profits, each solve giving also the counters of
the repair and the leaves of the kept tree. The
notebooks (in the directory
notebooks) replay those traces with widgets, all laid out alike (a panel
per search under its name, the counters of the step and of the run under
each panel, a bar per search of the run so far, the legend, and a last
frame that sums the run up in the same rows); they run in Jupyter with a native
wheel, on Binder, on Colab, and in the browser through JupyterLite, where
the library is compiled to WebAssembly and HDA$^*$ runs its workers on an
`InterleavedExecutor` (the directory lite builds the site). The widgets
are those of ipywidgets. The notebook search-8puzzle compares A$^*$,
IDA$^*$ and HDA$^*$ with 4 workers on the 8-puzzle of figure 3.28 of
Russell and Norvig [[13]](Z-bibliography.md#ref-13), the notebook
search-grid Dijkstra's algorithm, A$^*$, weighted A$^*$, GBFS and IDA$^*$
on grid maps and on a maze, and the notebook search-15puzzle the
heuristics of the 15-puzzle up to the pattern databases 5-5-5 and 6-6-3;
the notebook hda-distributions draws the owners of the cells of a grid by five
distributions, CZ among them, the cells that each worker expands, the
nodes sent from each worker to each other one, and the communication
overhead and the load balance of each distribution with 4 to 16 workers;
the notebook search-fog walks a robot that sees only the cells near it, replanning
with D$^*$ Lite (HD-D$^*$ Lite where threads can be started) and with
A$^*$ from scratch, and lets one add walls by a
click, which LPA$^*$ repairs, and the notebook search-traffic finds the
route of a car again after each change of the traffic of a city, by
LPA$^*$ (HD-LPA$^*$ where threads can be started), by D$^*$ Lite for a
car that drives and by A$^*$ from scratch
(see [§6.8](06-bounded-suboptimal.md#sec-6-8)), and the notebook
search-knapsack draws the tree of the branch-and-bound of a knapsack by
three selections, by three parallel schemes on 4 workers (only the
sequential search runs in WebAssembly, where the others are replayed from
a recorded trace) and by the incremental branch-and-bound after each change
of the data, against the search from scratch (see
[§13.12](13-branch-and-bound.md#sec-13-12)), and the notebook search-hanoi
solves the Towers of Hanoi with four pegs by A$^*$, blind and with the
additive tables of ranges of disks
([§5.16](05-heuristics.md#sec-5-16)), and compares the bytes of A$^*$
with the wide and the compact layout
([§3.7](03-data-structures.md#sec-3-7)) and of the sorted DDD-A$^*$
([§4.6](04-memory-bounded.md#sec-4-6)), whose layers $f$ below the
optimum are those of A$^*$. The notebook search-rubik solves a scramble of
Rubik's cube of 12 moves by IDA$^*$ with the corners alone and with two
sets of 4 or 6 edges, each iteration counted, turns the cube along the
solution (in three.js by anywidget, or as SVG), compares the encodings of
the tables of Korf (their bytes against the nodes generated) and runs
PIDA$^*$ on 4 workers; the tables are built natively and kept in a cache,
and in WebAssembly a recorded day is replayed (see
[§5.16](05-heuristics.md#sec-5-16)).

## 1.7 The plan of the book {#sec-1-7}

We draw the chapters of the book and their dependencies in
[Figure 1.9](#fig-1-9).

* [Chapter 2](02-best-first.md#ch-2) gives the best-first search, its
  instances (breadth-first, depth-first, Dijkstra, A$^*$), the reopening
  of the closed nodes, and the properties of A$^*$ with their proofs, i.e.,
  completeness, optimality with an admissible heuristic, no reopening
  with a consistent one, and optimal efficiency, together with the goal
  test at the generation of a state; then the searches that give up the
  optimality for speed, i.e., greedy best-first search with the OPEN lists
  of the satisficing planners, enforced hill-climbing, the iterated
  searches of LAMA and the width-based searches.
* [Chapter 3](03-data-structures.md#ch-3) treats the data structures of
  the searches: OPEN as a heap or as buckets, the breaking of ties,
  CLOSED as a hash table, perfect hashing, the arena of the nodes, and
  immediate against delayed duplicate detection.
* [Chapter 4](04-memory-bounded.md#ch-4) treats the searches with bounded
  memory: beam search, depth-first branch-and-bound, iterative deepening,
  IDA$^*$ and its controlled reexpansion, transposition tables, recursive
  best-first search, external search with delayed duplicate detection on
  the disk, the symbolic and novelty-based searches, partial expansion
  (PEA$^*$ and EPEA$^*$), fringe search, the real-time searches and the
  hierarchical path-finding on grids.
* [Chapter 5](05-heuristics.md#ch-5) treats the heuristics, from the
  relaxations to the pattern databases with their compressions, and what
  to do when a heuristic does not work.
* [Chapter 6](06-bounded-suboptimal.md#ch-6) gives the bounded-suboptimal
  searches (weighted A$^*$ in any order of expansion, the duplicate
  dropping, the optimistic, focal and potential searches, the batch
  weighted A$^*$), the anytime searches (AWA$^*$, ARA$^*$ and the anytime
  parallel searches), and the incremental searches LPA$^*$, D$^*$ Lite and
  their hash-distributed versions.
* [Chapter 7](07-bidirectional.md#ch-7) gives the front-to-end
  bidirectional searches (the bidirectional Dijkstra, MM, fMM, BAE$^*$, BS$^*$,
  NBS, DVCBS, GBFHS), the two directions on two workers, and the parallel
  searches on external memory.
* [Chapter 8](08-shared-memory.md#ch-8) gives the parallel searches on a
  shared OPEN (SPA$^*$, the MultiQueue A$^*$, the farm and PA$^*$SE).
* [Chapter 9](09-hash-distributed.md#ch-9) gives HDA$^*$, its work
  distributions and the measures of [§1.3](#sec-1-3), on threads and over
  MPI.
* [Chapter 10](10-auto-distributions.md#ch-10) gives the distributions of
  HDA$^*$ built from a sample of the instance, their estimates and the
  automatic choice among them.
* [Chapter 11](11-safepbnf.md#ch-11) gives the Safe Parallel
  Best-NBlock-First search.
* [Chapter 12](12-more-parallel-schemes.md#ch-12) gives the further
  parallel schemes: PSDD and its variants, KBFS, the portfolio of A$^*$,
  PRA$^*$, TDS, the parallel IDA$^*$ and the parallel greedy searches.
* [Chapter 13](13-branch-and-bound.md#ch-13) gives branch-and-bound as a
  best-first search with an incumbent, and its parallel schemes.
* [Chapter 14](14-domains.md#ch-14) describes the example domains of the
  library, with the proofs of the properties of their heuristics.
* [Chapter 15](15-msa-instances.md#ch-15) gives the multiple sequence
  alignment, its hyperplane work distribution, and the sets of instances
  of the repository.
* [Chapter 16](16-planning.md#ch-16) gives classical planning as a domain
  of the library: the SAS$^+$ tasks, their heuristics and the searches on
  them.
* [Chapter 17](17-multi-objective.md#ch-17) gives the searches whose
  edges cost a vector, which return the Pareto front of the paths, and
  their parallel versions.

![Figure 1.9. The chapters of the book; an arrow goes from a chapter
to one that builds upon it. Every chapter uses the notation of this one and the domains of
[Chapter 14](14-domains.md#ch-14).
](../figures/introduction-roadmap.svg){#fig-1-9}

## 1.8 Notes and references {#sec-1-8}

The formulation of [§1.1](#sec-1-1) is that of Edelkamp and Schrödl
[[10]](Z-bibliography.md#ref-10) (chapter 1), whose book is the
reference on heuristic search, and of Russell and Norvig
[[13]](Z-bibliography.md#ref-13) (chapter 3), from which the measures of
[§1.3](#sec-1-3) and Table 1.1 are taken. The classical treatment of
A$^*$ is that of Nilsson [[8]](Z-bibliography.md#ref-8), after the paper
of Hart, Nilsson and Raphael [[9]](Z-bibliography.md#ref-9) that
introduced it, and the textbook of Jinnai
[[164]](Z-bibliography.md#ref-164) covers the same ground (its chapters 1
to 3) with the notation that Table 1.2 adapts. Our parallel searches
follow the survey of Fukunaga et al. [[1]](Z-bibliography.md#ref-1), and
the measures LB and CO are those of Kishimoto, Fukunaga and Botea
[[2]](Z-bibliography.md#ref-2) and of Jinnai and Fukunaga
[[5]](Z-bibliography.md#ref-5). Burns et al.
[[4]](Z-bibliography.md#ref-4) list the choices that make a search code
"fast" (templates instead of virtual calls, a packed state, an incremental
heuristic, the pruning of the parent, and so on); the concepts of
[§1.5](#sec-1-5) are the way in which the library makes them available
to any problem, instead of a single puzzle.

We remark that the interface of the library is narrower than that of a
general planner. A `Domain` exposes successors, not actions with
preconditions and effects, and therefore the domain-independent
heuristics of classical planning cannot be computed from it (this is the
subject of [Chapter 16](16-planning.md#ch-16)). Also, a concept checks
the signatures of the methods, not their semantics: an inadmissible
heuristic, a hash with poorly spread bits or an "inverse" operator that
costs less than the operator all compile, and they then void the
guarantees of the searches; the tests of the library check the domains
that it ships ([Chapter 14](14-domains.md#ch-14)).

## 1.9 Exercises {#sec-1-9}

**Exercise 1.1** (`ctest -R PBeFS.reopen`). On the graph of
[Figure 1.3](#fig-1-3), compute $h^*$ and verify that $h$ is admissible;
find each edge on which the inequality of consistency fails. Then run
A$^*$ on it by hand, with the ties broken in favor of the larger $g$, and
show that $v_2$ is expanded twice, the second time with $g(v_2) = 2$. The
test checks that the cost found is 4 and that `reexpanded` is positive.

**Exercise 1.2** (`ctest -R PBeFS.hda-thread`). Prove the analogue of
the identity of [Proposition 9.15](09-hash-distributed.md#prop-9-15) for
the Abstract Zobrist key, in which the words are indexed by the abstract
features, $z_A(s) = \bigoplus_{i \in F(s)} R_{A(i)}$: show that the key
of a successor follows from the abstract features of the features of
$\Delta$, and that two features of $\Delta$ with the same abstract
feature cancel. The test checks both keys against those computed from
scratch on random walks of the 8-, 15- and 24-puzzle.

**Exercise 1.3** (`ctest -R PBeFS.idastar`). Show that [Lemma
1.8](#lem-1-8) holds whatever the costs of an operator and of its inverse,
as long as they are nonnegative, and give a graph on which skipping a
successor that is not the state that generated $u$ (an operator stored
without the $g$ it came with) loses the optimal path; then explain why
comparing a successor with the state
two places back on the path (as IDA$^*$ does on the domains without
operators) is safe on any graph with nonnegative costs. The test runs
IDA$^*$ on the grids and on the map of Romania, which has no operators,
and checks the optimal costs.

**Exercise 1.4** (`ctest -R PBeFS.limits`). Describe the `Solution`
returned by a search stopped by a node limit (its status, its cost and
its path), and the one returned on an instance with no reachable goal.
Then show that A$^*$ on a grid of $50 \times 50$ cells whose column 25 is
blocked expands the 1250 cells on the side of the start before it
reports `unsolvable`, as the test checks.

**Exercise 1.5** (`ctest -R PBeFS.grid`). Write a wrapper `Blind< D >`
that satisfies `Domain` whenever `D` does and has $h = 0$, which makes
A$^*$ on it the algorithm of Dijkstra (see the class `Blind` of
[`test/test.cpp`][test.cpp]); explain why it does not satisfy `OperatorDomain`
even when `D` does, and what is lost by that. The test compares A$^*$ with
and without the heuristic on random grids.

**Exercise 1.6** (`ctest -R PBeFS.astar`). Using the counters of
[§1.3](#sec-1-3), estimate the mean branching factor of the 8-puzzle met
by A$^*$ on the instance of figure 3.28 of
[[13]](Z-bibliography.md#ref-13), and explain why `generated / expanded`
is smaller than the mean number of moves of a state (which is derived in
[Proposition 14.4](14-domains.md#prop-14-4)). Finally, show that $9!/2$
states are reachable from the goal. The test checks this count by a
breadth-first search of the complete space, and A$^*$ against the
breadth-first distances of 200 of these states. The estimate of the
branching factor is left to the reader, who can read the counters of the
runs.

**Exercise 1.7** (`ctest -R PBeFS.rubik`). The `TreeOperatorDomain` of
Rubik's cube prunes, after a turn of a face, the turns of the same face
and, when that face is the second of its pair of opposite faces, the
turns of the first one. Show that a turn has 15 successors in the tree
after a turn of the first face of a pair and 12 after one of the second,
and derive the numbers 18, 243 and 3240 of the nodes at depths 1, 2 and 3
of the tree; then prove that the pruning keeps, for every path, a path
with the same ends and at most the same number of turns. The test counts
the tree to depth 5 against table 1 of Korf
[[59]](Z-bibliography.md#ref-59).

**Exercise 1.8** (`ctest -R PBeFS.gbfs`). The test wraps the 15-puzzle
in a `DeferredDomain` that counts the calls of its heuristic. Explain why
the greedy search with lazy evaluation on it evaluates exactly the
states that it selects and finds new (and therefore `evaluated` equals
the calls counted), and why this number is smaller than `generated`.
Finally, say what the same search would count on the puzzle, which is
not a `DeferredDomain`.

**Exercise 1.9** (`ctest -R PBeFS.classic`). On a grid with 8 moves and
cells of real costs, give two paths from $s_0$ to the same cell made of
the same moves in another order, and show that their costs computed in
`double` may differ; bound the difference as in the argument on the real
costs of [§1.5](#sec-1-5), and check that `cost_slack` covers it for any
path of the grids of the test. The test checks that EPEA$^*$, whose
selection function compares the values of $\Delta f$ up to the slack,
returns the cost of A$^*$ on such grids.

<!-- the links to the sources, written by srclinks.py -->

[astar]: https://github.com/dmeoli/PBeFS/tree/main/include/PBeFS/astar
[blob/main/include/PBeFS/astar/AStar.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AStar.h
[bnb]: https://github.com/dmeoli/PBeFS/tree/main/include/PBeFS/bnb
[bnb.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb.h
[core]: https://github.com/dmeoli/PBeFS/tree/main/include/PBeFS/core
[core.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core.h
[DDDAStar.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/DDDAStar.h
[Domain.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h
[Domain.h:1249]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L1249
[Domain.h:1416]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L1416
[Domain.h:312]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L312
[Domain.h:336]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L336
[Domain.h:352]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L352
[Domain.h:364]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L364
[Domain.h:410]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L410
[Domain.h:424]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L424
[Domain.h:438]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L438
[Domain.h:487]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L487
[Domain.h:503]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L503
[Domain.h:594]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L594
[DomainModel.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/DomainModel.h
[Factory.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/Factory.h
[HDAStar.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/HDAStar.h
[HDAStar.h:197]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/HDAStar.h#L197
[include/PBeFS/astar.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar.h
[Incumbent.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Incumbent.h
[Incumbent.h:120]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Incumbent.h#L120
[Incumbent.h:157]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Incumbent.h#L157
[Incumbent.h:208]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Incumbent.h#L208
[Incumbent.h:80]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Incumbent.h#L80
[MPIBranchAndBound.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/MPIBranchAndBound.h
[Node.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Node.h
[NodeTable.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/NodeTable.h
[OpenList.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/OpenList.h
[Params.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Params.h
[PASE.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PASE.h
[PBeFS.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/PBeFS.h
[Pools.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Pools.h
[ProblemModel.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/bnb/ProblemModel.h
[Result.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Result.h
[SafePBNF.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/SafePBNF.h
[SearchModel.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/SearchModel.h
[SearchObserver.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/SearchObserver.h
[SearchUtils.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/SearchUtils.h
[SearchUtils.h:122]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/SearchUtils.h#L122
[SearchUtils.h:241]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/SearchUtils.h#L241
[SearchUtils.h:251]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/SearchUtils.h#L251
[SearchUtils.h:433]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/SearchUtils.h#L433
[SearchUtils.h:442]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/SearchUtils.h#L442
[SearchUtils.h:467]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/SearchUtils.h#L467
[SearchUtils.h:98]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/SearchUtils.h#L98
[Solution.cpp:55]: https://github.com/dmeoli/PBeFS/blob/main/src/Solution.cpp#L55
[Solution.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Solution.h
[Solution.h:117]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Solution.h#L117
[Solution.h:312]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Solution.h#L312
[Solution.h:353]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Solution.h#L353
[test.cpp]: https://github.com/dmeoli/PBeFS/blob/main/test/test.cpp
[test.h]: https://github.com/dmeoli/PBeFS/blob/main/test/test.h
[TraceRecorder.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/TraceRecorder.h
[TraceSearch]: https://github.com/dmeoli/PBeFS/blob/main/tools/TraceSearch.cpp
