# 2. Best-first search and A* {#ch-2}

[Source: [`include/PBeFS/astar/AStar.h`][AStar.h] (`AStar`, `astar`),
[`include/PBeFS/astar/AStarScheme.h`][AStarScheme.h] (`AStarScheme`,
`AStarFeature`, `AStarSchemeSearch`, `run_astar_scheme`, `astar_scheme`,
`astar_scheme_name`, `astar_scheme_supports`, `astar_scheme_runs_on`),
[`include/PBeFS/astar/Node.h`][Node.h] (`Node`, `trace_path`),
[`include/PBeFS/astar/Solution.h`][Solution.h] (`Solution`, `SearchStats`,
`SearchOptions`, `Status`), [`include/PBeFS/astar/Domain.h`][Domain.h]
(`OperatorDomain`, `for_each_child`),
[`include/PBeFS/astar/ExplicitGraph.h`][ExplicitGraph.h];
[`include/PBeFS/astar/GreedySearch.h`][GreedySearch.h] (`GreedySearch`,
`GreedyOptions`, `GreedyNode`, `GreedyOpen`, `HeuristicCache`,
`QueueSpec`, `gbfs`),
[`include/PBeFS/astar/EnforcedHillClimbing.h`][EnforcedHillClimbing.h]
(`EnforcedHillClimbing`, `EHCOptions`, `ehc`),
[`include/PBeFS/astar/IteratedSearch.h`][IteratedSearch.h]
(`IteratedSearch`, `IteratedOptions`, `lama_phases`),
[`include/PBeFS/astar/PortfolioSearch.h`][PortfolioSearch.h]
(`PortfolioSearch`, `PortfolioStep`, `greedy_step`, `iterated_step`,
`scheme_step`),
[`include/PBeFS/astar/WidthSearch.h`][WidthSearch.h] (`NoveltyTable`,
`IteratedWidth`, `SerializedWidth`, `BestFirstWidth`, `WidthOptions`,
`iw`, `siw`, `bfws`, `features_of`, `added_features`); the tests `astar`,
`grid`, `graph`, `limits` and `reopen` of [`test/test.cpp`][test.cpp], and
`gbfs`, `gbfs-queues`, `ehc`, `iterated`, `width`, `planning`, `bound-prove`,
`exact-cheap` and `portfolio`]

We are concerned in this chapter with the sequential best-first search of the
graph of a `Domain` (cf. [Chapter 1](01-introduction.md#ch-1), whose notation
we use throughout), and in particular with A$^*$
[[9]](Z-bibliography.md#ref-9), on which the other searches of the library are
built. We first describe the generic best-first search, the difference between
a search of the tree of the paths and a search of the graph, and the priorities
that give breadth-first search, depth-first search, the algorithm of Dijkstra
and A$^*$. Then we state A$^*$ as the library implements it, and we prove its
correctness under an admissible heuristic and its stronger properties under a
consistent one. The last sections of this first part discuss the reopening of
the closed nodes, the breaking of the ties, the pruning of the move back to the
parent and the counters by which a search is measured. We only point to the
data structures of OPEN and CLOSED, whose operations and their cost are the
subject of [Chapter 3](03-data-structures.md#ch-3); also, the searches that
hold less than CLOSED in memory (IDA$^*$ and the search with delayed duplicate
detection on the disk) are those of [Chapter 4](04-memory-bounded.md#ch-4), and
the heuristics themselves are those of [Chapter 5](05-heuristics.md#ch-5).

The second part of the chapter, from [§2.11](02-best-first.md#sec-2-11) to
[§2.16](02-best-first.md#sec-2-16), opens with the goal test at the generation
of a state, by which A$^*$ saves the expansions of its last layer while keeping
its guarantees ([§2.11](02-best-first.md#sec-2-11)). We then turn to the
searches that give up the optimality of the path for speed, as the satisficing
planners do: greedy best-first search with the OPEN lists of the planners
([§2.12](02-best-first.md#sec-2-12)), enforced hill-climbing
([§2.13](02-best-first.md#sec-2-13)), the iterated searches of LAMA
([§2.14](02-best-first.md#sec-2-14)) and the width-based searches
([§2.15](02-best-first.md#sec-2-15)); the parallel greedy searches are those of
[Chapter 12](12-more-parallel-schemes.md#ch-12). We return to A$^*$ for the
graphs whose expansions are expensive, with the exhaustive termination within a
tolerance of an upper bound, the canonical parent, the budget of an expansion,
the dominance, the batches on the threads of an executor, the same additions
in HDA$^*$ and in the farm, and the choice of a search by its name
([§2.16](02-best-first.md#sec-2-16)). The benchmark, the notes and the
exercises of both parts close the chapter
([§2.17](02-best-first.md#sec-2-17) to [§2.19](02-best-first.md#sec-2-19)).

Throughout the chapter we assume that the costs of the edges are nonnegative,
$c(u, v) \ge 0$, and that so is the heuristic, $h(u) \ge 0$, as in all the
domains of the library. The second assumption is used only to have $h(t) \le
h^*(t) = 0$ imply $h(t) = 0$ at a goal $t$; in fact, a heuristic that is
positive at a goal may make A$^*$ return a path that is not optimal (cf.
[Exercise 2.6](02-best-first.md#sec-2-19)).

## 2.1 Searching a tree and searching a graph {#sec-2-1}

We call best-first a search that keeps the nodes it knows in two sets: OPEN,
the *frontier*, i.e., the nodes generated but still unexpanded, and CLOSED, the
nodes already expanded. At each iteration it removes from OPEN a node of least
priority $f(u)$ and tests whether it is a goal; if it is not, the search
*expands* it, i.e., it generates its successors by the domain (which are then
*generated*) and puts them in OPEN. Thus, a state is at any time in one of
three conditions: not generated yet, generated and waiting in OPEN, or expanded
and in CLOSED (the figures of this chapter tell the three apart by the fill of
the state, and list the expanded ones under CLOSED).

In its simplest form, a search of this kind does not look at what it has
already seen, and it puts each successor in OPEN as a new node, even if its
state has been generated before. We call such a search a *tree search*: it
explores the *tree of the paths* from $s_0$, in which a state typically appears
many times (once for each path that reaches it). [Figure
2.1](02-best-first.md#fig-2-1) shows a graph in which two paths reach $c$, and
the tree that a tree search explores on it: $c$ and $t$ appear twice, and so
does everything below them. On a graph with many short cycles (e.g., a grid)
the paths of length $d$ are exponentially many in $d$, while the states within
distance $d$ are only polynomially many; furthermore, a tree search may even
fail to terminate on a finite graph, since a cycle gives paths of any length
(cf. section 3.1 of [[10]](Z-bibliography.md#ref-10)).

![Figure 2.1. A graph in which two paths reach $c$ (left), and the
tree of its paths from $s_0$, which a tree search explores (right): the
second copies of $c$ and $t$, in rust, are the *duplicates* that a
graph search detects in CLOSED and drops, since their $g$ is not
smaller than that of the first
copies.](../figures/best-first-tree-graph.svg){#fig-2-1}

A *graph search*, as we call it, keeps instead one node per state: it looks
each successor up among the states already generated (the *duplicate
detection*), and it drops the successor if its state is known with a $g$ that
is not larger. This needs CLOSED to be a dictionary of the generated states
(the library keeps one, the `NodeTable` of [Chapter
3](03-data-structures.md#ch-3)), but it bounds the nodes by the states. One
case remains, that of a successor $v$ whose state is known, but which has now
been reached through a cheaper path. If $v$ is still in OPEN, its $g$ is
lowered, and its priority with it; if $v$ has already been expanded, it is
*reopened*, i.e., moved from CLOSED back to OPEN with the new $g$, and hence
the cheaper path reaches its successors when $v$ is expanded again. Whether a
search must reopen depends on the priority and, for A$^*$, on the heuristic
(see [§2.6](02-best-first.md#sec-2-6) and [§2.7](02-best-first.md#sec-2-7)).
One can drop a duplicate without comparing the values of $g$ only when the
first copy of a state is known to be reached through a path of least cost
(e.g., in a breadth-first search with unit costs), or when an optimal path is
not required.

**Algorithm 2.1** (best-first graph search with a priority $f$).

```text
 1  procedure BEST-FIRST(s₀, f)
 2     CLOSED ← {s₀}, with g(s₀) ← 0 and parent(s₀) ← nil
 3     OPEN ← {s₀}
 4     while OPEN ≠ ∅ do
 5        u ← a node of OPEN of least f(u); remove it from OPEN
 6        if u is a goal then return the path to u, of cost g(u)
 7        mark u as expanded
 8        for each successor v of u do
 9           g' ← g(u) + c(u, v)
10           if v ∉ CLOSED then         ▷ a new state
11              add v to CLOSED, with g(v) ← g' and parent(v) ← u
12              put v in OPEN
13           else if g' < g(v) then     ▷ a cheaper path to v
14              g(v) ← g';  parent(v) ← u
15              put v in OPEN, whether it was expanded or not
16     return unsolvable
```

As in the library, we let CLOSED hold all the generated states, each with a
flag that records whether it has been expanded (line 7); the closed list of the
textbooks is the subset of CLOSED with the flag set, and OPEN is a queue of the
others. At line 6 the path is rebuilt by following the pointers `parent` from
the goal back to $s_0$ (the function `trace_path` of
[`Node.h:340`][Node.h:334]). Note that the goal test is done when a node is
*selected* at line 5, and not when it is generated at line 10. Indeed, a goal
generated through a path of cost $g$ is not necessarily reached optimally,
since a node of OPEN of smaller priority may still lead to a cheaper one; only
the test at the selection gives the guarantee of [Theorem
2.9](02-best-first.md#thm-2-9) (we return to the test at the generation in
[§2.11](02-best-first.md#sec-2-11)).

## 2.2 The priority {#sec-2-2}

Algorithm 2.1 is a family of searches, one for each priority $f$. With $d(u)$
the number of edges of the path found to $u$, the classical ones are the
following (cf. chapter 3 of [[13]](Z-bibliography.md#ref-13) and chapter 2 of
[[10]](Z-bibliography.md#ref-10)).

* *Breadth-first search* (BrFS), $f(u) = d(u)$, with the ties broken
  first in, first out: the nodes are expanded by layers of depth, and
  the first goal selected is one with the fewest edges, which is
  optimal when all the costs are equal.
* *Depth-first search* (DFS), $f(u) = -d(u)$, with the ties broken last
  in, first out: the search follows one path as deep as it goes and
  backtracks only at a dead end; OPEN then behaves as a stack, and the
  recursive formulation does without it altogether, keeping only the
  current path (which is the basis of the memory-bounded searches of
  [Chapter 4](04-memory-bounded.md#ch-4)).
* *The algorithm of Dijkstra*, also called uniform-cost search,
  $f(u) = g(u)$: the nodes are expanded by nondecreasing cost from
  $s_0$, and the first goal selected is optimal for any nonnegative
  costs.
* *A$^*$*, $f(u) = g(u) + h(u)$, with $h$ the heuristic of the domain:
  $f(u)$ estimates the cost of a solution through $u$, and with an
  admissible $h$ the first goal selected is optimal
  ([§2.5](02-best-first.md#sec-2-5)). With $h = 0$, A$^*$ is the
  algorithm of Dijkstra.
* *Greedy best-first search*, $f(u) = h(u)$, which goes toward the
  goal that looks closest and is not optimal in general, and *weighted
  A$^*$*, $f(u) = g(u) + w\,h(u)$ with $w \ge 1$, which returns a path
  of cost at most $w\,C^*$ when $h$ is admissible.

We consider a graph with branching factor $b$ (the largest number of successors
of a state), an optimal solution of $d$ edges and cost $C^*$ (the optimal cost
of Table 1.2 of [§1.4](01-introduction.md#sec-1-4)), costs of at least
$\varepsilon > 0$, and largest depth $m$ of a state. For the first four
searches one then has the following properties, where the time and the space
are measured in nodes generated.

| search | complete | optimal | time and space |
|---|---|---|---|
| breadth-first | finite $b$ | equal costs | $O(b^{d+1})$ |
| depth-first, graph | finite graphs | no | $O(b^{m})$ |
| Dijkstra | finite $b$, $c\ge\varepsilon$ | yes | $O(b^{1+D})$ |
| A$^*$ | as Dijkstra | $h$ admissible | see the text |

In the table, the column *complete* gives the condition under which the search
returns a path whenever one exists, *optimal* the condition under which that
path is optimal ("no" if there is none), and *time and space* the bound on the
nodes generated, with $D = \lfloor C^* / \varepsilon \rfloor$; we give the cost
of A$^*$ in [Proposition 2.19](02-best-first.md#prop-2-19). The rows of
breadth-first search and of the algorithm of Dijkstra are [Proposition
2.20](02-best-first.md#prop-2-20), which derives them from the theorems on
A$^*$ with $h = 0$. The bound of breadth-first search has the exponent $d + 1$
because the goal is tested when it is selected; with the test at the
generation, as in section 3.4 of [[13]](Z-bibliography.md#ref-13), it would be
$d$. We take the row of the depth-first search of a graph, which the library
does not implement, from the same section of [[13]](Z-bibliography.md#ref-13):
this search terminates on a finite graph since it expands each state at most
once, and it is not optimal since it returns the first goal that it reaches,
whatever the cost of its path.

With a consistent heuristic, the nodes expanded by A$^*$ are a subset of those
expanded by the algorithm of Dijkstra, but for the ties of the last layer. In
fact, by [Theorem 2.14](02-best-first.md#thm-2-14) A$^*$ expands only nodes
with $g^*(u) + h(u) \le C^*$, and hence with $g^*(u) \le C^*$, while the
algorithm of Dijkstra expands all those with $g^*(u) < C^*$ ([Theorem
2.15](02-best-first.md#thm-2-15) with $h_1 = 0$ gives the same conclusion when
$h$ is positive on the states that are not goals). Note also that the
depth-first search of a tree needs only $O(b\,m)$ memory (the current path and
the siblings of its nodes), which is the reason for its use in [Chapter
4](04-memory-bounded.md#ch-4), while the depth-first search of a graph keeps
CLOSED and needs as much memory as the states it visits.

As an example, consider the graph of five states $s_0, a, b, c, t$ drawn in
[Figure 2.2](02-best-first.md#fig-2-2), whose seven edges $(s_0, a)$, $(s_0,
b)$, $(a, b)$, $(a, c)$, $(b, c)$, $(b, t)$ and $(c, t)$ carry their costs, and
whose optimal path $s_0, a, b, c, t$ costs 7 (the figure is read in
[§2.3](02-best-first.md#sec-2-3)). Breadth-first search expands $s_0, a, b, c$
and $t$, and it returns the path $s_0, b, t$ of two edges and cost 10.
Depth-first search (with the successors pushed in the order $a, b$) expands
$s_0, b, t$ and returns the same path, while the algorithm of Dijkstra and
A$^*$ both expand $s_0, a, b, c, t$ and return the optimal path. That A$^*$
expands no fewer nodes than Dijkstra there is due to the rather "small" size of
the example. On the grid of [Figure 2.6](02-best-first.md#fig-2-6), a map of $9
\times 7$ cells with 4 moves of unit cost and a wall between $s_0$ and $t$ (the
figure is read in [§2.6](02-best-first.md#sec-2-6)), a run of Algorithm 2.2
with $h = 0$ and the ties broken first in, first out expands 56 cells. With the
Manhattan distance, and the ties broken in favor of the larger $g$ and last in,
first out among equal $f$ and $g$ (the rule of the bucket queue of the
library), A$^*$ expands 26 of them, i.e., somewhat less than half. We remark
that these counts come from a separate simulation of Algorithm 2.2 with these
rules of the ties, not from a run of the library, whose heap breaks the ties
among equal $f$ and $g$ in no fixed order.

Of these searches, we implement A$^*$ ([`AStar.h`][AStar.h]), and it gets the
algorithm of Dijkstra from it with a domain whose heuristic is zero. A wrapper
of a `Domain` that returns 0 from `heuristic` and passes 0 as the heuristic of
each successor is all that one needs; the tests use one (`Blind`,
[`test/test.h:445`][test.h:445]) to check A$^*$ on the grids against the costs
of Dijkstra (test `grid`). On a domain with unit costs the same wrapper gives a
breadth-first search, up to the order of the ties within a layer. Also, the
library has a breadth-first search as a search of its own, `BreadthFirst`, with
the baselines of [§4.14](04-memory-bounded.md#sec-4-14). Greedy best-first
search is `GreedySearch` ([§2.12](02-best-first.md#sec-2-12)), and weighted
A$^*$ is `AStar` with the weight of `SearchOptions`, the subject of [Chapter
6](06-bounded-suboptimal.md#ch-6) (a wrapper of the domain whose heuristic is
$w\,h$ gives it too, cf. [Exercise 2.7](02-best-first.md#sec-2-19)).

> **Status — planned.** The library has no depth-first search of a
> graph as a search of its own. The depth-first searches of a tree are
> those of [Chapter 4](04-memory-bounded.md#ch-4).

## 2.3 A* in the library {#sec-2-3}

### The interface

A search of the library takes a type `D` that models the concept `Domain` of
[`Domain.h:301`][Domain.h:301]. Such a type has the type `state_type` (a
copyable value compared with `==`), the arithmetic type `cost_type` of $g$, $h$
and the costs, and the members `initial_state()`, `is_goal( s )`, `heuristic( s
)`, `hash( s )` (a well spread hash of 64 bits, used by CLOSED) and
`for_each_successor( s , h_s , f )`. The last one calls `f( t , c , h_t )` for
each successor $t$ of $s$, with $c = c(s, t)$ and $h_t = h(t)$; since the value
$h(s)$ is passed in, the domain can (often) compute $h(t)$ incrementally, as
the sliding-tile puzzles do with the Manhattan distance (cf. [Chapter
1](01-introduction.md#ch-1) and [Chapter 14](14-domains.md#ch-14)).

The class template `AStar< D , Open >` ([`AStar.h:694`][AStar.h:694]) is
constructed from the domain, which must outlive it, and from the
`SearchOptions` of [`Solution.h:321`][Solution.h:321]. The three options that
concern A$^*$ itself are `node_limit`, the number of stored nodes at which the
search gives up and returns `Status::node_limit` (0, the default, for no limit;
[Proposition 2.17](02-best-first.md#prop-2-17) states when the test is made),
`time_limit`, the seconds after which it returns `Status::time_limit`, read
with the node limit every 256 tests ([§1.5](01-introduction.md#sec-1-5); since
the next release), and `expected_nodes`, the number of nodes for which CLOSED
is sized at the start, instead of growing by doublings as it fills (0, the
default, for a small initial table). The others (`weight`, `drop_duplicates`
and `anytime`) are those of [Chapter 6](06-bounded-suboptimal.md#ch-6),
`goal_at_generation` is that of [§2.11](02-best-first.md#sec-2-11),
`lazy_heuristic` and `batch_heuristic` are described below, and
`tie_gap_abs`, `tie_gap_rel` and `upper_bound`, which make the termination
exhaustive (since the next release), are those of
[§2.16](02-best-first.md#sec-2-16), with the status `bound_held`, as is
`bound_mode`, whose proving mode ends with the status `bound_optimal` (since
the next release). Then `solve()` runs the search and returns a `Solution`
([`Solution.h:280`][Solution.h:280]), i.e., the `Status` (`solved`,
`unsolvable`, `node_limit` or `time_limit`), the `cost` of the path, the `path`
itself as the sequence of its states from $s_0$ to the goal (empty unless the
status is `solved`), and the counters `stats` of
[§2.10](02-best-first.md#sec-2-10). Its other fields, the lower bound `bound`
on $C^*$ and the list `improvements` of the paths of an anytime search, are
also those of [Chapter 6](06-bounded-suboptimal.md#ch-6) (as is the status
`disk_limit` for the search on the disk of [Chapter
4](04-memory-bounded.md#ch-4)), and `solved()` is true if and only if the
status is `solved`.

The OPEN list `Open` defaults to the bucket queue (`BucketOpenList`) for
integer costs and to the heap (`HeapOpenList`) otherwise, whose keys are then
rounded to the multiples of $2^{-24}$ so that the ties of $f$ up to the rounding
go to the larger $g$ (`QuantizedOpenList`, [§3.5](03-data-structures.md#sec-3-5);
since the next release). The function `astar( domain , open , options )`
([`AStar.h:959`][AStar.h:959]) chooses it at run time by an `OpenKind`, i.e.,
`automatic` (the default of the class), `heap` (with real costs, the keys
compared as they are), `buckets`, `heap_low_g` (the heap whose ties go to the
smaller $g$, of [Chapter 6](06-bounded-suboptimal.md#ch-6)) or `heap_qkey` (the
heap with the rounded keys); for a domain whose costs are not integers, the
choice `buckets` runs the heap with the rounded keys, since the bucket queue
needs integer keys. Both lists are described in [Chapter
3](03-data-structures.md#ch-3). We quote their declarations by hand, since in
the header they come with their bodies.

```cpp
template< Domain D , class Open = /* buckets if cost_t< D > is integral,
                                     else the heap with rounded keys */ >
class AStar {
 public:
 explicit AStar( const D & domain , const SearchOptions & options = {} );
 [[nodiscard]] Solution< state_t< D > , cost_t< D > > solve( void ) const;
 [[nodiscard]] Solution< state_t< D > , cost_t< D > > search( void );
 void reset( void );
 void set_domain( const D & domain );
 void set_options( const SearchOptions & options );
 };

template< Domain D >
[[nodiscard]] Solution< state_t< D > , cost_t< D > >
astar( const D & domain , OpenKind open = OpenKind::automatic ,
       const SearchOptions & options = {} );
```

The following example, from the test case `manual` of the library (`ctest -R
PBeFS.manual`), solves an instance of the 8-puzzle with the Manhattan distance
by both lists, and then with a node limit.

```cpp
--8<-- "snippets/best-first-usage.cpp"
```

The examples of the repository ([`examples/`][examples]) do the same on all the
domains of the library.

`solve()` builds CLOSED, the arena of the nodes and OPEN at its start and frees
them at its end, which a search of a few expansions repeated many times (e.g.,
a heuristic computed by a search, or the subproblems of a branch and bound)
pays at each call: with the default 1024 slots of CLOSED, the zeroing of its
slots and about a dozen allocations cost much more than the expansions
themselves. The member `search()` (since the next release) runs the same
search, with the same `Solution`, its counters included, on structures that
the object keeps from one call to the next, and `set_domain( domain )` gives
the domain of the next calls, of the same type `D`, and `set_options( options
)` their options (e.g., the upper bound and the tie gaps of
[§2.16](02-best-first.md#sec-2-16), which may change from one call to the next;
since the next release), checked as the constructor checks them, which throws
the same `std::invalid_argument` and leaves the object as it was. Each call but
the first
empties the structures by `reset()`, which keeps their memory: OPEN is emptied
with its capacity, the arena is rewound to its first block, and CLOSED, which
records the hashes of the nodes it inserts as long as they are at most a
sixteenth of its slots, empties only the slots of those nodes (all of them if
more were inserted) and is built again with its initial slots if it has grown,
so that `bytes_closed` is that of a new table ([`NodeTable.h`][NodeTable.h],
[§3.3](03-data-structures.md#sec-3-3)). The nodes of a search, and the
pointers to them, die at the next call; the `Solution` holds none. The function
`astar()` keeps building a new object at each call.

### The algorithm

In the library, we implement the search as Algorithm 1 of the survey of
Fukunaga et al. [[1]](Z-bibliography.md#ref-1), i.e., Algorithm 2.1 with $f(u)
= g(u) + h(u)$. Two choices on the data structures change its form somewhat,
though not its outcome. First, OPEN holds *entries* $(f, g, u)$ instead of
nodes, ordered by increasing $f$ and, for equal $f$, by decreasing $g$
([§2.8](02-best-first.md#sec-2-8)). Second, neither OPEN list of the library
can lower the key of an entry: a node reached through a cheaper path is pushed
again with its new $g$, and the old entry, which records the $g$ of its push,
becomes *stale*, i.e., its node is closed or has a different $g$. A stale entry
is dropped when it reaches the top of OPEN. We give the pseudocode of the
Doxygen comment of [`AStar.h`][AStar.h].

**Algorithm 2.2** (A$^*$).

```text
 1  procedure A*(s₀)
 2     CLOSED ← {s₀}, with g(s₀) ← 0 and parent(s₀) ← nil
 3     OPEN ← {(f(s₀), g(s₀), s₀)}
 4     while OPEN ≠ ∅ do
 5        (f, g, u) ← the first entry of OPEN; remove it from OPEN
 6        if u is closed or g ≠ g(u) then continue      ▷ a stale entry
 7        close u
 8        if u is a goal then return the path to u, of cost g(u)
 9        for each successor v of u do
10           g' ← g(u) + c(u, v)
11           if v ∉ CLOSED then
12              add v to CLOSED, with g(v) ← g' and parent(v) ← u
13              push (g' + h(v), g', v) in OPEN
14           else if g' < g(v) then           ▷ a cheaper path: reopen v
15              g(v) ← g';  parent(v) ← u;  v is not closed
16              push (g' + h(v), g', v) in OPEN
17     return unsolvable
```

We now comment on the lines that are (perhaps) not obvious. Line 6 drops the
stale entries. In fact, an entry whose node is closed was pushed before the
node was expanded with a smaller (or equal) $g$, and an entry whose $g$ differs
from that of the node was overtaken by a cheaper path, whose entry is in OPEN
with a smaller $f$. In fact, the flag *closed* of line 7 records that the node
has been expanded *with its current $g$*, and line 15 clears it when a cheaper
path is found, whether the node was waiting in OPEN or already expanded (this
is the reopening of [§2.7](02-best-first.md#sec-2-7)). Also, the node keeps a
second flag, *expanded*, which is never cleared and by which the expansions of
a node already expanded are counted ([`Node.h:99`][Node.h:93]). With a
consistent heuristic, the branch at lines 14 to 16 is taken only for nodes
still in OPEN ([Theorem 2.13](02-best-first.md#thm-2-13)).

As all the pseudocode of the book ([§1.4](01-introduction.md#sec-1-4)),
Algorithm 2.2 leaves out the counters, the node limit and the prefetches. Since
the claims of [§2.10](02-best-first.md#sec-2-10) are about the counters, we
also give the loop that `AStar::solve()` runs (the step of
[`Engine.h:245-285`][Engine.h:245-285] with the policies of
[`GraphPolicies.h`][GraphPolicies.h]) with all of them. Its expansion is split in two passes. The first one obtains from the
domain all the successors of $u$, computes the hash of each one and
*prefetches* the slot of CLOSED where the lookup of that successor will start,
i.e., it has the processor start loading that slot into its cache; the second
pass does the lookups, whose cache misses thus (mostly) overlap instead of
being paid one after the other ([§3.8](03-data-structures.md#sec-3-8)).

**Algorithm 2.3** (A$^*$ as `AStar::solve()` runs it, with a node
limit $L$, $L = 0$ meaning none).

```text
 1  procedure SOLVE(s₀, L)
 2     CLOSED ← {s₀}, with g(s₀) ← 0, h(s₀) and parent(s₀) ← nil
 3     OPEN ← {(h(s₀), 0, s₀)}
 4     while OPEN ≠ ∅ do
 5        (f, g, u) ← the first entry of OPEN; remove it from OPEN
 6        if u is closed or g ≠ g(u) then continue      ▷ a stale entry
 7        close u;  expanded ← expanded + 1
 8        if u was expanded before then reexpanded ← reexpanded + 1
 9        mark u as expanded
10        if u is a goal then return (solved, g(u), the path to u)
11        K ← ∅                              ▷ pass 1: the successors
12        for each (v, c(u, v), h(v), o) of CHILDREN(u, h(u), op(u)) do
13           compute the hash of v and prefetch its slot of CLOSED
14           append (v, c(u, v), h(v), o) to K
15        generated ← generated + |K|
16        for each (v, c, h(v), o) of K, in order do  ▷ pass 2: lookups
17           g' ← g(u) + c
18           if v ∉ CLOSED then
19              add v to CLOSED, with g(v) ← g', parent(v) ← u, op(v) ← o
20              push (g' + h(v), g', v) in OPEN
21           else if g' < g(v) then
22              g(v) ← g';  parent(v) ← u;  op(v) ← o;  v is not closed
23              push (g' + h(v), g', v) in OPEN
24           else duplicates ← duplicates + 1
25        if L > 0 and |CLOSED| ≥ L then return (node_limit)
26     return (unsolvable)
```

Here we denote by CHILDREN Algorithm 1.1 of [§1.4](01-introduction.md#sec-1-4),
which passes the operator $o$ of each successor and, in a domain that knows its
operators, skips the move back to the parent
([§2.9](02-best-first.md#sec-2-9)); `op(u)` is the operator stored in the node,
`no_op` for $s_0$. Line 19 is the lookup and the insertion of CLOSED
(`find_or_insert` of `NodeTable`, which builds the node only when the state is
new), and `stored` is $|$CLOSED$|$ when the search ends, since CLOSED keeps one
node per state. Line 7 sets the flag *closed* of [`Node.h:99`][Node.h:93] and
line 9 the flag *expanded* of [`Node.h:99`][Node.h:93]; the path of line 10 is
rebuilt by `trace_path` ([`Node.h:340`][Node.h:334]). [Proposition
2.17](02-best-first.md#prop-2-17) proves that Algorithm 2.3 does what Algorithm
2.2 does, and what the node limit changes.

On a `DeferredDomain` ([§1.5](01-introduction.md#sec-1-5)), pass 1 takes the
successors from `for_each_successor_state`, without their $h$ (through
`for_each_deferred_child`, which passes the operator of each successor when
the domain is a `DeferredOperatorDomain` and `no_op` otherwise), and line 19
computes $h(v)$ when it builds the node, i.e., only for a state not yet in
CLOSED (since the next release); the counter `evaluated` counts these
computations, one per node stored but $s_0$, instead of one per successor
generated. A state that the heuristic proves a dead end (a `DeadEndDomain`)
is stored closed, with $h = \infty$, and is neither pushed nor counted in
`generated`, which are thus those of a domain whose `for_each_successor` drops
it. The expansions do not change, since each node receives the same $h$ at the
same point of the search; what changes is the number of evaluations, which
matters when the heuristic costs far more than a move (e.g., LM-cut on the
planning tasks of [Chapter 16](16-planning.md#ch-16)).

The *lazy* A$^*$ of Tolpin et al. [[216]](Z-bibliography.md#ref-216)
(`SearchOptions::lazy_heuristic`, since the next release) goes one step
further on a `DeferredDomain`: line 19 stores a new state $v$ with the lower
bound $h_c(v) = \max\{ h_0(v) , f(u) - g(v) \}$ instead of $h(v)$, where
$h_0$ is the cheap heuristic of a `CheapHeuristicDomain` (0 otherwise) and
$u$ is the parent, and marks the node. When a marked node is selected at line
5, $h$ is computed and the mark cleared; if $h$ exceeds the bound, the node
goes back to OPEN with its new key instead of being expanded (a dead end is
closed). The bound is admissible, since $f(u) \le g(u) + h^*(u) \le g(v) +
h^*(v)$ for an admissible $h$, and the key of a node can only grow; hence the
order of the expansions is that of an A$^*$ with the admissible heuristic
$\max\{ h , h_c \}$, and the path is optimal. The gain is the evaluations of
the states that are still in OPEN when the goal is selected, which are often
most of those generated; of course, a state whose $h$ raises its key is
pushed twice. If the domain is an `ExactCheapHeuristicDomain` and marks the
cheap value of $v$ as exact, i.e., equal to $h(v)$ (infinite on a dead end),
line 19 stores $v$ with $\max\{ h(v) , f(u) - g(v) \}$ and does not mark it,
so that its selection costs no evaluation (since the next release). The
search is still the A$^*$ with the heuristic $\max\{ h , h_c \}$ (only the
order of the ties may change, since $v$ enters OPEN once with its final
key), and a dead end so marked is closed at once and not counted as
generated. The other searches ignore the option.

With `SearchOptions::batch_heuristic` (since the next release), on a domain
that is also a `BatchHeuristicDomain` ([§6.7](06-bounded-suboptimal.md#sec-6-7))
and without the lazy A$^*$, the successors of $u$ are first looked up in
CLOSED, and the states that it does not hold (each once, and without those
that the proving mode cuts by their $g$ alone) are evaluated in one call of
`heuristic_batch()` before line 19 runs for any of them; a duplicate takes the
$h$ of its node, the $h$ given with the successors is ignored, and a dead end
of the batch is generated but not stored (on a `DeferredDomain`, stored closed
and not generated, as above). A heuristic whose cost per state falls with the
number of states (e.g., a learned one on an accelerator, or a linear program
solved for several right-hand sides at once) thus pays one call per expansion.
The first pass changes nothing in CLOSED, and nothing that decides which states
are new changes before line 19; hence, when the batch gives the values of $h$,
the expansions, their order, the path and the counters are those without the
option, `evaluated` counting on a `DeferredDomain` the states of the batches.
The test `batch-children` checks it, each call holding the new successors of
one expansion. The option is off by default, so that a domain that models the
concept but passes $h = 0$ with its successors (as the batch A$^*$ allows) is
searched as before.

### One engine for both families

The loop of Algorithm 2.3 is not written in `AStar` itself: it is the step
of `BestFirstEngine` of [`Engine.h`][Engine.h], the same step that the
branch-and-bound of [Chapter 13](13-branch-and-bound.md#ch-13) runs, in which
every difference between the two families is a *policy*, i.e., a type chosen by
the search. The step is: absorb the nodes handed over while the search runs
(none for A$^*$), drop the stale entries at the top once an incumbent is known,
end when OPEN is empty or no entry can improve the incumbent, test the
limits that come before the selection, select an entry and drop it if
stale, decide what happens to the selected node (`Eval`: A$^*$ closes it,
counts its expansion and tests the goal, which ends the search, or drops it
before any expansion, the *skip* of the engine, on which no limit is tested,
as on a stale entry: a node that the lazy A$^*$ pushes again, a dominated
one, a goal that the exhaustive search records), generate
and admit its children (`Children`, with the lookups in CLOSED of
`Closed`), and test the limits that come after the expansion. A$^*$ is the
engine with the policies of [`GraphPolicies.h`][GraphPolicies.h]: `GraphOpen`
over the OPEN list of the search, `TableClosed` over the `NodePool` and the
table of CLOSED, the eager `GraphEval`, the two-phase `GraphChildren`, the rule
of the weight with the limit $L$ and the cut of the proving mode of
[§2.16](02-best-first.md#sec-2-16) (`GraphRule`), the goal as incumbent, and
the best goal of the exhaustive search (`GraphIncumbent`), and the node limit
on the stored nodes, the time limit and the stop flag after the expansion
(`GraphLimits`). The policies hold by reference the structures of the search
(`GraphWork`: the nodes, CLOSED, OPEN and the buffers of an expansion, whose
successors are `GraphKid`s with their state, edge cost, $h$, hash and
operator), so
that `AStar::search()` keeps them from one search to the next. A
policy that does nothing (`NoFeed`, `NoShared`, `NoReport`, `NoKeep`) is an
empty type, so that A$^*$ pays nothing for what the branch-and-bound needs,
and every policy is built in place from a `GraphConfig` (the domain, the
options, the rule, the observer, the structures, the clock, the stop flag
and the worker); the engine expands the
same nodes in the same order as the loop it replaces, and every counter of
the searches of this chapter is unchanged. The loop of `run()` may be compiled
with every call of the step inlined (the attribute `flatten`), so that the
choice of what to inline, which otherwise changes with the compiler and with
the OPEN list, never leaves a call of the queue or of CLOSED out of line: on
the 15-puzzle, the grids and the knapsack of
[§13.3](13-branch-and-bound.md#sec-13-3) the step then executes 16 to 33% fewer
instructions. The code of the domain is inlined too, and each instantiation of
the loop then costs the compiler much more memory and time, the more so the
larger that code (a heuristic made of many abstractions, an LP solved at each
node, as in the branch-and-bound): a domain, or a problem of the
branch-and-bound, asks for it by declaring
`static constexpr bool flatten_search = true` (`flattens_search_v` of
[`SearchModel.h`][SearchModel.h]), a domain that wraps another, such as
`DeadEndPruningDomain`, has the value of the one it wraps, and the default is
the choice of the compiler. The benchmarks of `tools` compiled with
`PBEFS_FLATTEN_SEARCH` (an option of CMake, or `make FLATTEN=1`) ask for it
for every domain, as their timed runs do; the tests and the examples do not.
The model of the search is `DomainModel< const D >`
([§1.5](01-introduction.md#sec-1-5)).

### A trace

[Figure 2.2](02-best-first.md#fig-2-2) and [Figure
2.3](02-best-first.md#fig-2-3) follow Algorithm 2.2 on the graph of five states
of [§2.2](02-best-first.md#sec-2-2), with a consistent heuristic (the values
$g/h$ are written next to each state, in rust where they change, and the
entries of OPEN are listed in the order of the queue, the new ones in rust and
the stale ones struck out). In step (3) the expansion of $a$ finds a path to
$b$ of cost 3, cheaper than the edge of cost 4 from $s_0$; since $b$ is still
in OPEN, its entry $(8, 4, b)$ becomes stale. In step (4) the goal $t$ is
generated with $g = 9$, but it is not tested, and in step (5) the expansion of
$c$ lowers its $g$ to 7. In step (6) $t$ is selected and the path $s_0, a, b,
c, t$ of cost 7 is returned, while three stale entries are still in OPEN and
are never popped.

![Figure 2.2. Algorithm 2.2 on a graph of five states, steps (1) to (3),
the initial state $s_0$ being labeled $s$:
the node being expanded is violet, the closed ones are listed under
CLOSED, and $g/h$ is written next to each state generated, in rust where
it changes. The entries $(f, g, u)$ of OPEN are in the order of the
queue, the new ones in rust, the stale ones struck out.
](../figures/best-first-trace-a.svg){#fig-2-2}

![Figure 2.3. Algorithm 2.2 on the graph of Figure 2.2, steps (4)
to (6): the goal is generated in step (4) with $g = 9$, improved in
step (5) to $g = 7$, and returned when it is selected in step (6); the
optimal path is drawn in violet.](../figures/best-first-trace-b.svg){#fig-2-3}

## 2.4 Admissible and consistent heuristics {#sec-2-4}

Much of the behavior of A$^*$ depends on two properties of $h$, which we now
restate from [Definition 1.3](01-introduction.md#def-1-3) with the numbering of
this chapter (the heuristics of the library, and how they are obtained, are
discussed in [Chapter 5](05-heuristics.md#ch-5)). Let $h^*(u)$ be the least
cost of a path from $u$ to a goal ($+\infty$ if there is none), and $k(u, v)$
the least cost of a path from $u$ to $v$ ($+\infty$ if there is none).

<a id="def-2-1"></a>**Definition 2.1** (Admissible heuristic). A
heuristic $h$ is *admissible* if $h(u) \le h^*(u)$ for each state $u$.

<a id="def-2-2"></a>**Definition 2.2** (Consistent heuristic). A
heuristic $h$ is *consistent* if $h(t) = 0$ for each goal $t$ and
$h(u) \le c(u, v) + h(v)$ for each edge $(u, v)$.

Note that the inequality of Definition 2.2 is the triangle inequality of $h$
along the edges ([Figure 2.4](02-best-first.md#fig-2-4)): the estimate from $u$
is never larger than the cost of an edge plus the estimate from its head. Some
textbooks define consistency over all the pairs of states, with $k(u, v)$ in
place of $c(u, v)$, and call the edgewise property *monotonicity*. The next
lemma shows that the two are equivalent, while the property of $f$ along a path
that is sometimes also called monotonicity is a consequence of either ([Lemma
2.12](02-best-first.md#lem-2-12)).

<a id="lem-2-3"></a>**Lemma 2.3** (Edgewise and pairwise consistency).
A heuristic satisfies $h(u) \le c(u, v) + h(v)$ for each edge
$(u, v)$ if and only if it satisfies $h(u) \le k(u, v) + h(v)$ for each
pair of states $u, v$.

*Proof.* Since $k(u, v) \le c(u, v)$ for each edge, the pairwise
inequality implies the edgewise one. Conversely, if $v$ is not
reachable from $u$, then $k(u, v) = +\infty$ and there is nothing to
prove; otherwise, let $u = w_0, w_1, \ldots, w_q = v$ be a path of
least cost. Summing the edgewise inequalities
$h(w_{i-1}) - h(w_i) \le c(w_{i-1}, w_i)$ for $i = 1, \ldots, q$, the
left-hand side telescopes to $h(u) - h(v)$ and the right-hand side is
$k(u, v)$. $\square$

<a id="lem-2-4"></a>**Lemma 2.4** (Consistency implies
admissibility). A consistent heuristic is admissible.

*Proof.* If no goal is reachable from $u$, then $h^*(u) = +\infty$.
Otherwise, let $t$ be a goal with $k(u, t) = h^*(u)$; by
[Lemma 2.3](02-best-first.md#lem-2-3),
$h(u) \le k(u, t) + h(t) = h^*(u)$, since $h(t) = 0$. $\square$

Of course, the converse does not hold. Consider the graph of [Figure
2.7](02-best-first.md#fig-2-7) (read in [§2.7](02-best-first.md#sec-2-7)),
whose states $v_0, \ldots, v_4$ are joined by the arcs $(v_0, v_1)$, $(v_1,
v_2)$, $(v_2, v_3)$ and $(v_3, v_4)$ of cost 1 and by the arc $(v_0, v_2)$ of
cost 3, each directed from the state of the smaller index to that of the larger
one (the figure draws them as lines), with $s_0 = v_0$ and the goal $v_4$. On
it the heuristic $h = (0, 3, 0, 1, 0)$ is admissible, since $h^* = (4, 3, 2, 1,
0)$, but $h(v_1) = 3 > c(v_1, v_2) + h(v_2) = 1$. Furthermore, the sequence
score of Nilsson ([`SequenceScore.h`][SequenceScore.h], used by the example
`8Puzzle`) is a heuristic of the sliding-tile puzzles that is not even
admissible: with it A$^*$ usually expands fewer nodes, but it may return a path
that is not optimal ([`SequenceScore.h:50`][SequenceScore.h:50]).

![Figure 2.4. Consistency (left): the estimate $h(u)$ is at most
the cost of the edge $(u, v)$ plus the estimate $h(v)$, i.e., $h$
satisfies the triangle inequality along the edges. Its consequence
(right): $f = g + h$ does not decrease along a path, which is
Lemma 2.12.](../figures/best-first-consistency.svg){#fig-2-4}

Both properties are preserved by the maximum of heuristics (as one can easily
check), which is used by the pattern databases of [Chapter
5](05-heuristics.md#ch-5) (the maximum with the reflection of a table) and, in
general, to combine several heuristics of a domain.

<a id="lem-2-5"></a>**Lemma 2.5** (The maximum of heuristics). Let
$h_1, \ldots, h_m$ be heuristics and $h(u) = \max_i h_i(u)$. If all the
$h_i$ are admissible, so is $h$; if all are consistent, so is
$h$.

*Proof.* The first claim is immediate, since $h_i(u) \le h^*(u)$ for
each $i$. For the second, $h(t) = \max_i h_i(t) = 0$ at a goal; for an
edge $(u, v)$, let $i$ be an index with $h(u) = h_i(u)$: then
$h(u) = h_i(u) \le c(u, v) + h_i(v) \le c(u, v) + h(v)$. $\square$

We say that a heuristic $h_2$ is *more informed* than $h_1$ if $h_2(u) >
h_1(u)$ for each state $u$ that is not a goal. [Theorem
2.15](02-best-first.md#thm-2-15) below shows that, between two consistent
heuristics, the more informed one never makes A$^*$ expand a node that the
other does not expand.

## 2.5 The correctness of A* {#sec-2-5}

We now prove that A$^*$ with an admissible heuristic returns an optimal path,
and that it terminates. Our argument rests on one invariant on OPEN (cf. Lemma
1 of [[9]](Z-bibliography.md#ref-9) and section 2.1 of
[[1]](Z-bibliography.md#ref-1)), which we state for any state $w$, a goal being
a special case, since [§2.6](02-best-first.md#sec-2-6) needs it in that form.
Let $g^*(w)$ be the least cost of a path from $s_0$ to $w$, and recall that
$C^* = h^*(s_0)$.

<a id="lem-2-6"></a>**Lemma 2.6** (Values of $g$). At any time of
Algorithm 2.2, $g(u)$ is the cost of a path from $s_0$ to $u$, and
hence $g(u) \ge g^*(u)$, for each node $u$ in CLOSED.

*Proof.* By induction on the assignments to $g$: $g(s_0) = 0$ is the
cost of the empty path, and lines 12 and 15 set $g(v) = g(u) + c(u, v)$,
the cost of the path to $u$ of value $g(u)$ followed by the edge
$(u, v)$. $\square$

<a id="lem-2-7"></a>**Lemma 2.7** (The invariant of OPEN). Let $w$ be a
state reachable from $s_0$ that, at the start of an iteration of the
loop at line 4, is not closed with $g(w) = g^*(w)$. Then each path of
least cost $P$ from $s_0$ to $w$ has a node $u$ that is not closed, has
$g(u) = g^*(u)$ and has in OPEN the entry $(g^*(u) + h(u), g^*(u), u)$,
which is not stale.

*Proof.* Let $u$ be the first node of $P$ that is not closed with its optimal
$g$; it exists, since $w$ is such a node. If $u = s_0$, then $s_0$ has not been
expanded yet, and it is in OPEN with $g = 0$ by line 3. Otherwise, the
predecessor $p$ of $u$ on $P$ is closed with $g(p) = g^*(p)$, and since the
prefix of $P$ to $u$ is a path of least cost, $g^*(u) = g^*(p) + c(p, u)$. When
$p$ was last expanded, with $g(p) = g^*(p)$, line 10 computed $g' = g^*(u)$ for
$u$. Then either $u$ was new, or it had $g(u) > g'$, or it already had $g(u)
\le g' = g^*(u)$. In the first two cases lines 12 to 16 set $g(u) = g^*(u)$ and
pushed the entry $(g^*(u) + h(u), g^*(u), u)$; in the third case $g(u) =
g^*(u)$ by [Lemma 2.6](02-best-first.md#lem-2-6), and such an entry had been
pushed when $g(u)$ took that value. Indeed, since $g(u)$ cannot fall below
$g^*(u)$, it has not changed since then, and by the choice of $u$ the node has
not been closed with it; hence, the entry is still in OPEN, and it is valid.
$\square$

In other words ([Figure 2.5](02-best-first.md#fig-2-5)), the expanded prefix of
an optimal path is followed by one node of OPEN that carries its optimal $g$,
and the expansion of this node generates the next node of the path with its
optimal $g$, which takes its place. Note that the proof needs the reopening of
lines 14 to 16: the next node might have been closed before with a larger $g$,
and without the reopening it would never be put back in OPEN.

![Figure 2.5. The invariant of OPEN (Lemma 2.7): on an optimal path
from $s_0$ to a goal, the nodes before $u$ are closed with their
optimal $g$, and $u$ is in OPEN with $g(u) = g^*(u)$; if $h$ is
admissible, $f(u) \le C^*$.](../figures/best-first-invariant.svg){#fig-2-5}

<a id="lem-2-8"></a>**Lemma 2.8** (Every selected node has
$f \le C^*$). If $h$ is admissible and a goal is reachable from $s_0$,
each entry $(f, g, u)$ that is selected at line 5 and is not stale,
before a goal is returned, has $f \le C^*$, and therefore
$g^*(u) + h(u) \le C^*$.

*Proof.* Let $t^*$ be a goal with $g^*(t^*) = C^*$. Before the search returns,
$t^*$ is not closed with $g(t^*) = C^*$ (closing it would end the search at
line 8), and by [Lemma 2.7](02-best-first.md#lem-2-7) an optimal path to $t^*$
has a node $u'$ with an entry of key $f' = g^*(u') + h(u') \le g^*(u') +
h^*(u') = C^*$ in OPEN, where the inequality is the admissibility of $h$ and
the equality the optimality of the path through $u'$. The entry selected at
line 5 has the least key in OPEN, and hence $f \le f' \le C^*$. Finally,
$g^*(u) + h(u) \le g(u) + h(u) = f$ by [Lemma 2.6](02-best-first.md#lem-2-6),
since a selected entry that is not stale has $g = g(u)$. $\square$

<a id="thm-2-9"></a>**Theorem 2.9** (Admissibility of A$^*$). If $h$
is admissible and A$^*$ returns a path, the path is optimal, i.e., its
cost is $C^*$.

*Proof.* Let the search return at line 8 with the goal $t$ selected from a
non-stale entry $(f, g(t), t)$. Since $h(t) \le h^*(t) = 0$ and $h \ge 0$, one
has $h(t) = 0$ and $f = g(t)$; by [Lemma 2.8](02-best-first.md#lem-2-8), $g(t)
\le C^*$, and by [Lemma 2.6](02-best-first.md#lem-2-6), $g(t)$ is the cost of a
path from $s_0$ to $t$, and therefore $g(t) \ge C^*$. $\square$

It remains for us to prove that A$^*$ terminates. On a finite graph this holds
for any heuristic, admissible or not; on an infinite graph it needs a positive
lower bound on the costs, since (as we show after the theorem) the absence of
cycles of nonpositive cost is not enough.

<a id="lem-2-10"></a>**Lemma 2.10** (The parent pointers form a tree).
At any time of Algorithm 2.2, the pointers `parent` of the nodes of
CLOSED form a tree rooted at $s_0$, and
$g(\mathrm{parent}(v)) + c(\mathrm{parent}(v), v) \le g(v)$ for each
node $v \ne s_0$.

*Proof.* The inequality holds when `parent(v)` is set, with equality, and it is
preserved afterwards, since $g$ never increases and a later change of
`parent(v)` sets it again. Suppose that the pointers form a cycle $v_1, \ldots,
v_q$, with $v_{i-1}$ the parent of $v_i$ (indices modulo $q$), and let $v_j$ be
the node of the cycle whose pointer was set last, at line 15, to $u = v_{j-1}$.
Just before that assignment the other pointers of the cycle were already in
place, and the inequality along the path $v_j, v_{j+1}, \ldots, v_{j-1} = u$
gives $g(u) \ge g(v_j)$, the costs being nonnegative. The new value $g(u) +
c(u, v_j)$ is then not smaller than the old $g(v_j)$, while line 14 requires it
to be strictly smaller. Hence, there is no cycle, and since each node but $s_0$
has a parent, the pointers form a tree rooted at $s_0$. $\square$

<a id="thm-2-11"></a>**Theorem 2.11** (Termination of A$^*$). Algorithm
2.2 terminates (i) on any finite graph, and (ii) on any graph with
finite branching whose costs are at least some $\varepsilon > 0$,
provided that $h$ is admissible and that a goal is reachable from $s_0$.

*Proof.* Each iteration either drops a stale entry or closes a node, and the
entries are pushed only by lines 3, 13 and 16, once per value taken by $g$ of a
node. Hence, it suffices to show that the pairs $(v, g(v))$ taken by the nodes
are finitely many. (i) By [Lemma 2.6](02-best-first.md#lem-2-6), each value of
$g(v)$ is the cost of a path from $s_0$ to $v$, and the successive values of
$g(v)$ are strictly decreasing. A path decomposes into a simple path and a
multiset of simple cycles, whose costs are nonnegative. Since the simple paths
and the simple cycles of a finite graph are finitely many, there is an $\eta >
0$ not larger than the cost of each simple cycle of positive cost, and a path
whose cost is at most the first value of $g(v)$ contains at most that value
over $\eta$ cycles of positive cost. Thus, the costs of such paths are finitely
many, and so are the values of $g(v)$. (ii) By [Lemma
2.8](02-best-first.md#lem-2-8), each node $u$ expanded before the end has $g(u)
\le f \le C^*$, and by [Lemma 2.10](02-best-first.md#lem-2-10) $g(u)$ is at
least the cost of the path of the tree from $s_0$ to $u$, which therefore has
at most $C^* / \varepsilon$ edges. Under a finite branching, the paths of at
most $C^* / \varepsilon$ edges are finitely many, and so are the nodes that may
be expanded and their successors; the values of $g$ are then finitely many by
(i), applied to the finite subgraph that these nodes span. $\square$

We remark that the condition of (ii) cannot be weakened to the absence of
cycles of nonpositive cost. Consider an infinite chain $s_0, w_1, w_2, \ldots$
whose $i$-th edge costs $2^{-i}$, with a goal reached from $s_0$ by one edge of
cost 1 and $h = 0$: each node of the chain has $g < 1$ and is selected before
the goal, and hence the search never ends. On a finite graph without a
reachable goal, A$^*$ ends with OPEN empty and returns `Status::unsolvable`
(the test `limits` checks it on a grid split by a wall), while on an infinite
graph it may end only by the node limit.

## 2.6 Consistent heuristics {#sec-2-6}

With a consistent heuristic A$^*$ has stronger properties, which we now prove:
(i) the values of $f$ do not decrease along a path, and the nodes are selected
by nondecreasing $f$; (ii) each node is closed with its optimal $g$ and never
reopened; and (iii) the set of the expanded nodes is determined by $C^*$, up to
the ties on the last value of $f$.

<a id="lem-2-12"></a>**Lemma 2.12** (Monotonicity of $f$). If $h$ is
consistent and $v$ is a successor of $u$ with
$g(v) = g(u) + c(u, v)$, then $f(v) \ge f(u)$.

*Proof.* $f(v) = g(u) + c(u, v) + h(v) \ge g(u) + h(u) = f(u)$, by
Definition 2.2. $\square$

<a id="thm-2-13"></a>**Theorem 2.13** (No reopening). If $h$ is
consistent, each node is closed by Algorithm 2.2 with
$g(u) = g^*(u)$; hence no closed node is ever reopened, each state is
expanded at most once, and the keys of the selected non-stale entries
are nondecreasing.

*Proof.* Suppose that a node $u$ is selected from a non-stale entry with
$g(u) > g^*(u)$. By [Lemma 2.7](02-best-first.md#lem-2-7) applied to $w = u$,
an
optimal path to $u$ has a node $w'$ with an entry of key $g^*(w') + h(w')$ in
OPEN, and $w' \ne u$, since $g(u) \ne g^*(u)$. Now, by [Lemma
2.3](02-best-first.md#lem-2-3), $h(w') \le k(w', u) + h(u)$, and $g^*(w') +
k(w', u) = g^*(u)$ since $w'$ is on an optimal path to $u$; hence, $g^*(w') +
h(w') \le g^*(u) + h(u) < g(u) + h(u)$. Thus, the entry of $w'$ has a smaller
key than that of $u$, and $u$ would not have been selected. Indeed, each node
is therefore closed with its optimal $g$, which no path can improve, and line
14 never holds for a closed node; a state is then expanded only when its node
is closed, i.e., once. Finally, when $u$ is expanded with key $f(u)$, all the
keys in OPEN are at least $f(u)$, and by [Lemma
2.12](02-best-first.md#lem-2-12) so are the keys pushed by the expansion;
hence, the next selected key is not smaller. $\square$

Thus, the keys of the selected entries grow by layers of equal $f$, and $C^*$
is the last layer. Equivalently, A$^*$ is the algorithm of Dijkstra on the
reduced costs $c'(u, v) = c(u, v) - h(u) + h(v)$, which consistency makes
nonnegative. Indeed, along any path $s_0 = w_0, \ldots, w_q = u$ the reduced
costs telescope to $\sum_i c(w_{i-1}, w_i) + h(u) - h(s_0)$, i.e., the reduced
cost of a path is its cost plus $h(u) - h(s_0)$, which depends only on its
ends. Hence, one can see that the least reduced cost from $s_0$ to $u$ is
$g^*(u) + h(u) - h(s_0)$, and the key $g(u) + h(u)$ of A$^*$ is the key of the
algorithm of Dijkstra on $c'$ plus the constant $h(s_0)$, which orders the
entries in the same way. The next two results characterize the nodes that A$^*$
expands ([Figure 2.6](02-best-first.md#fig-2-6)); the first part holds for any
admissible heuristic, and it is [Lemma 2.8](02-best-first.md#lem-2-8) again.

<a id="thm-2-14"></a>**Theorem 2.14** (Necessary and sufficient
conditions of expansion). Let $h$ be admissible and a goal be
reachable. (i) Every node $u$ expanded by Algorithm 2.2 before the goal
it returns has $g^*(u) + h(u) \le C^*$. (ii) If $h$ is consistent,
each node $u$ with $g^*(u) + h(u) < C^*$ is expanded before the search
returns.

*Proof.* (i) is [Lemma 2.8](02-best-first.md#lem-2-8). (ii) Suppose that the
search returns, selecting a goal $t$ with key $C^*$ (by [Theorem
2.9](02-best-first.md#thm-2-9)), while $u$ has not been expanded. By [Lemma
2.7](02-best-first.md#lem-2-7), an optimal path to $u$ then has a node $w$ with
an entry of key $g^*(w) + h(w)$ in OPEN. As in the proof of [Theorem
2.13](02-best-first.md#thm-2-13), this key is at most $g^*(u) + h(u) < C^*$,
and $t$, of key $C^*$, would not have been selected before it. $\square$

Hence, A$^*$ with a consistent heuristic expands all the nodes with $f^*(u) =
g^*(u) + h(u) < C^*$, none with $f^*(u) > C^*$, and some of those with $f^*(u)
= C^*$, which ones depending on the order of the ties
([§2.8](02-best-first.md#sec-2-8)). We now compare two heuristics.

<a id="thm-2-15"></a>**Theorem 2.15** (A more informed heuristic
expands no more nodes). Let $h_1$ and $h_2$ be consistent, and $h_2$
more informed than $h_1$. Every node expanded by A$^*$ with $h_2$, but
the goal it returns, is expanded by A$^*$ with $h_1$.

*Proof.* Let $u$ be a node that is not a goal and is expanded with $h_2$. By
[Theorem 2.14](02-best-first.md#thm-2-14) (i), $g^*(u) + h_2(u) \le C^*$, and
since $h_1(u) < h_2(u)$, $g^*(u) + h_1(u) < C^*$; by [Theorem
2.14](02-best-first.md#thm-2-14) (ii), $u$ is expanded with $h_1$. $\square$

If $h_2$ only dominates $h_1$, i.e., $h_2(u) \ge h_1(u)$, the same argument
covers the nodes with $g^*(u) + h_2(u) < C^*$, while the nodes of the last
layer may differ by the ties (cf. section 2.1 of
[[1]](Z-bibliography.md#ref-1)). Theorem 2 of [[9]](Z-bibliography.md#ref-9)
also shows that A$^*$ is optimal, in the number of expanded nodes, among the
admissible searches that use the same information; the precise sense of that
claim, which depends on the ties, is discussed in chapter 2 of
[[10]](Z-bibliography.md#ref-10).

![Figure 2.6. The cells expanded on a grid with 4 moves of unit cost,
from $s_0$ to $t$ around a wall, by (a) the algorithm of Dijkstra (A$^*$
with $h = 0$, the ties broken first in, first out), and by A$^*$ with
the Manhattan distance, breaking the ties of $f$ (b) in favor of the
larger $g$ and (c) in favor of the smaller one. The colors classify the
expanded cells
by $f^* = g^* + h$, with $h$ the Manhattan distance ($C^* = 12$): both
runs of A$^*$ expand the 18 cells with $f^* < C^*$ and none with $f^* >
C^*$, but (b) expands 8 of the 31 cells with $f^* = C^*$, and (c) all of
them; the path returned is the line from $s_0$ to $t$.
](../figures/best-first-layers.svg){#fig-2-6}

## 2.7 Reopening with an inconsistent heuristic {#sec-2-7}

When $h$ is admissible but not consistent, [Theorem
2.13](02-best-first.md#thm-2-13) fails: a node may be closed with a $g$ larger
than $g^*$, and it is then reopened when a cheaper path to it is found, as line
14 of Algorithm 2.2 allows. [Figure 2.7](02-best-first.md#fig-2-7) shows the
graph of the test `reopen` ([`test/files.cpp:623`][files.cpp:623]), in which
$h(v_1) = 3$ makes $v_1$ look expensive. After $v_0$, A$^*$ expands $v_2$ (key
3) with $g(v_2) = 3$, through the edge of cost 3, and then $v_1$ (key 4), which
finds the path of cost 2 to $v_2$ and reopens it. Then $v_2$ is expanded a
second time with key 2, smaller than the key 4 of the previous expansion (the
keys of the selected entries are thus not monotone), and the search returns the
path $v_0, v_1, v_2, v_3, v_4$ of cost 4, which is optimal, as [Theorem
2.9](02-best-first.md#thm-2-9) guarantees. The test checks the cost, and that
the counter `reexpanded` is positive.

![Figure 2.7. A$^*$ with the admissible but inconsistent heuristic
$h = (0, 3, 0, 1, 0)$ on the graph of the test `reopen`, whose arcs go from
left to right. (a) $v_2$ is closed with $g = 3$; (b) the expansion of
$v_1$ finds $g(v_2) = 2$ and reopens $v_2$ (rust); (c) $v_2$ is
expanded again and lowers $g(v_3)$, making the old entry of $v_3$
stale.](../figures/best-first-reopen.svg){#fig-2-7}

Reopening keeps A$^*$ optimal, but it may cost a great deal, since with an
inconsistent heuristic the number of expansions may (in the worst case) grow
much faster than the number of states (a family of graphs on which it grows
exponentially in the number of states is discussed in chapter 2 of
[[10]](Z-bibliography.md#ref-10), and we do not reproduce it here). We refer to
the analysis of Felner et al. [[31]](Z-bibliography.md#ref-31) for when
inconsistent heuristics are nevertheless useful (typically, in the depth-first
searches, cf. [§2.18](02-best-first.md#sec-2-18)). In the library a domain does
not declare whether its heuristic is consistent, and `AStar` always reopens.
The counter `reexpanded` of the `SearchStats` reports how many expansions were
of nodes already expanded; it is zero when the heuristic is consistent (by
[Theorem 2.13](02-best-first.md#thm-2-13)), and it is usually the first
quantity to look at when a search is slower than expected (cf. [Chapter
5](05-heuristics.md#ch-5)). For instance, the pattern databases with the blank
minimized are admissible but not consistent, and A$^*$ reopens nodes on them.
Note that a search that cannot reopen, such as the search with delayed
duplicate detection of [Chapter 4](04-memory-bounded.md#ch-4), refuses a
successor whose $f$ is smaller than that of its parent.

## 2.8 The ties within the last layer {#sec-2-8}

[Theorem 2.14](02-best-first.md#thm-2-14) leaves free the order of the nodes
with the same $f$, and this order matters on the domains with few distinct
values of $f$, where the last layer $f = C^*$ may hold a "large" part of the
nodes generated. Both OPEN lists of the library, as we have seen in
[§2.3](02-best-first.md#sec-2-3), break the ties in favor of the larger $g$,
i.e., of the node with the smaller $h$, which is closer to a goal if the
heuristic is "informative". On the domains with unit costs the search then
usually reaches a goal after expanding a small part of the last layer; however,
this is an empirical observation, made in the experiments of Burns et al.
[[4]](Z-bibliography.md#ref-4), and an adversarial order of the successors can
make either rule expand the whole layer. On the grid of [Figure
2.6](02-best-first.md#fig-2-6), the simulation of
[§2.2](02-best-first.md#sec-2-2) expands 26 cells with the ties in favor of the
larger $g$, against 49 with the ties in favor of the smaller one, and the
difference is entirely in the layer $f^* = C^*$ (8 of its 31 cells against all
of them), as [Theorem 2.14](02-best-first.md#thm-2-14) requires. Among the
entries with the same $f$ and $g$, the bucket queue takes the last one pushed,
which typically follows one path down the layer, while the heap takes any.
Also, the library can be built with one of three *sets of data structures*,
i.e., three implementations of OPEN, CLOSED and the arena of the nodes chosen
at compile time ([`Structures.h`][Structures.h],
[§3.12](03-data-structures.md#sec-3-12)). These break the last ties
differently, and hence they may expand different nodes of the last layer, while
by [Theorem 2.14](02-best-first.md#thm-2-14) they expand the same nodes below
it when $h$ is consistent.

## 2.9 Pruning the move back to the parent {#sec-2-9}

On a domain whose moves are reversible at the same cost, such as the
sliding-tile puzzles and the grids with symmetric costs, each expansion
generates the parent of the node it expands. Such a successor is a duplicate
that CLOSED would drop, since it is reached with a $g$ larger than that of the
parent; yet, detecting it costs a hash and a lookup, i.e., one of the about $b$
lookups of each expansion. A domain that models the concept `OperatorDomain`
([`Domain.h:491`][Domain.h:488]) avoids it. Its `for_each_successor( s , h_s ,
op , f )` receives the operator `op` that generated $s$ (`no_op` at the root),
skips the successor that the inverse of `op` leads to, and passes to `f` the
operator of each successor it generates, which the node stores in its field
`op` ([Figure 2.8](02-best-first.md#fig-2-8), left). The function
`for_each_child` ([`Domain.h:1385`][Domain.h:1331]) calls this form when the
domain has it and the plain one otherwise, and all the searches of the library
go through it.

<a id="prop-2-16"></a>**Proposition 2.16** (Parent pruning changes no
outcome). If the inverse of each operator has the same cost, skipping
the successor that the inverse of the operator of $u$ leads to changes
neither the path returned by Algorithm 2.2 nor the order of its
expansions; it changes only the counters `generated` and `duplicates`
of [§2.10](02-best-first.md#sec-2-10), each by the number of the
successors skipped.

*Proof.* Let $p = \mathrm{parent}(u)$ be the state skipped, and hence $g(u) \ge
g(p) + c(p, u)$ by [Lemma 2.10](02-best-first.md#lem-2-10). The skipped
successor would have $g' = g(u) + c(u, p) \ge g(p) + 2\,c(p, u) \ge g(p)$, and
$p$ is in CLOSED; hence, line 14 would not hold, and the successor would only
be counted as a duplicate, without any push. $\square$

This is the instance for A$^*$ of [Lemma 1.8](01-introduction.md#lem-1-8). A
search that keeps no CLOSED, such as IDA$^*$, cannot detect the duplicate at
all, and without the pruning it would walk back and forth along each edge; on a
domain without operators it compares each successor with the state two places
back on its path ([Figure 2.8](02-best-first.md#fig-2-8), right, and [Chapter
4](04-memory-bounded.md#ch-4)). The pruning by operator and its use in the fast
implementations of A$^*$ are discussed by Burns et al.
[[4]](Z-bibliography.md#ref-4).

![Figure 2.8. Parent pruning. (a) In an `OperatorDomain`, $u$
records the operator that generated it (here the blank moved down),
and its expansion does not generate the inverse move, so that $p$ is
never looked up. (b) Without operators, a search that keeps only the
current path skips the successor equal to the state before $u$ on the
path.](../figures/best-first-pruning.svg){#fig-2-8}

## 2.10 The cost of a search and its counters {#sec-2-10}

We read what a search did in the `SearchStats` of its `Solution`
([`Solution.h:117`][Solution.h:117]). For `AStar` the counters are the
following, each written by the lines of Algorithm 2.3 given in parentheses.

* `expanded`, the expansions, the reexpansions included (line 7; an
  iteration that drops a stale entry is not an expansion);
* `reexpanded`, the expansions of nodes already expanded before
  (line 8, [§2.7](02-best-first.md#sec-2-7));
* `generated`, the successors generated, after the parent pruning
  (line 15);
* `duplicates`, the successors whose state was already in CLOSED with
  a $g$ not larger, and which were dropped (line 24);
* `stored`, the distinct nodes stored at the end, i.e., the states
  generated and the root, which measure the memory;
* `seconds`, the wall-clock time of `solve()`, from its first line to
  its return ([§2.17](02-best-first.md#sec-2-17)).

Of the other fields of `SearchStats`, four are for the parallel searches:
`sent` and `messages` count the nodes and the batches of nodes sent to another
worker, and `expanded_by` and `stored_by` hold the expansions and the nodes of
each worker, from which `load_balance()` and `communication_overhead()` compute
the load balance and the communication overhead ([Chapter
8](08-shared-memory.md#ch-8) and [Chapter 9](09-hash-distributed.md#ch-9)). The
remaining ones (e.g., `evaluated` and `iterations`, and the counters of the
incremental searches) are filled by the searches that they name,
`goals_generated` is that of [§2.11](02-best-first.md#sec-2-11), and
`dominated` is that of [§2.16](02-best-first.md#sec-2-16). Two
counters measure the memory in bytes rather than in nodes: `bytes`, written by
`AStar` and `HDAStar`, adds the bytes of the arena of the nodes, those of
CLOSED and those of the entries of OPEN at the largest size that OPEN reached,
an entry taking the bytes that `open_entry_bytes` gives for the OPEN list
(those of an `OpenEntry` unless the list states its own), and gives the three
apart in `bytes_nodes`, `bytes_closed` and `bytes_open` (since the next
release), and `sent_bytes`, written by `HDAStar`, adds the bytes of the nodes
sent to another worker ([Chapter 9](09-hash-distributed.md#ch-9)). Finally,
`prefetch` (since the next release) says whether the prefetches of the search
were issued, i.e., whether ADS was built with Google Highway, without which
`ADS::prefetch` does nothing ([§3.8](03-data-structures.md#sec-3-8)): it is the
constant `prefetch_live` of `SearchUtils.h`, and a comparison of times holds
only between runs with the same value. For
`AStar`, `sent` and `messages` are 0, and the two vectors have the single
entries `expanded` and `stored`. We first prove that Algorithm 2.3, from
which these counters are read, is Algorithm 2.2, and then the relations
between them.

<a id="prop-2-17"></a>**Proposition 2.17** (Algorithm 2.3 is Algorithm
2.2). Let both algorithms run with the same OPEN list and the domain
enumerate the successors of each state in the same order. (i) With
$L = 0$, Algorithm 2.3 pops the same entries, closes the same nodes in
the same order and returns the same status, cost and path as Algorithm
2.2. (ii) With $L > 0$, it does the same until the first expansion after
which $|\mathrm{CLOSED}| \ge L$, and then returns `node_limit`; at that
moment $L \le |\mathrm{CLOSED}| \le \max(L - 1, 1) + b$, with $b$ the
largest number of successors of a state, and a goal that is selected is
always returned, since the test of line 10 precedes that of line 25.

*Proof.* (i) The counters and the hashes are written but never read by the
search, and a prefetch changes the content of the cache, not that of CLOSED or
of OPEN. Pass 1 calls only the domain, which reads neither list; hence, $K$ is
the sequence of the successors that Algorithm 2.2 visits at its line 9, in the
same order. During pass 2, $g(u)$ does not change, since an improvement of $u$
through one of its own successors would need $g(u) + c(u, u) < g(u)$, i.e., a
negative cost. Thus, each iteration of lines 16 to 24 does, on the same CLOSED,
what lines 10 to 16 of Algorithm 2.2 do for the same successor (a state that
occurs twice in $K$ is found at its second occurrence where the first left it,
in both algorithms). Lines 19 and 22 also store the operator, which only
CHILDREN reads, and it reads it to skip a successor that Algorithm 2.2 would
treat as a duplicate ([Proposition 2.16](02-best-first.md#prop-2-16)). By
induction on the iterations, the two algorithms go through the same states of
CLOSED and OPEN. (ii) The test of line 25 is made only after an expansion, and
before it the two algorithms agree by (i). When the search stops, either the
last expansion was the first one, made with $|\mathrm{CLOSED}| = 1$, or the
test failed after the expansion before it, with $|\mathrm{CLOSED}| \le L - 1$
(the iterations that drop a stale entry add no node); and an expansion adds at
most $b$ nodes. $\square$

Note that a search that stops at the limit may have found no goal only because
it stopped, and that a search whose OPEN would have become empty at the same
iteration returns `node_limit` instead of `unsolvable`.

<a id="prop-2-18"></a>**Proposition 2.18** (The counters of A$^*$). Let
$I$ be the number of the improvements of $g$ at line 22 of Algorithm
2.3. When `solve()` returns, (i) `generated` $=$ (`stored` $- 1$) $+ I
+$ `duplicates`; (ii) the entries pushed in OPEN are `stored` $+ I$, at
most $I$ of them are dropped as stale, and the iterations of the loop at
line 4 are at most `stored` $+ I$; (iii) `expanded` $-$ `reexpanded` is
the number of the distinct states expanded, which is at most `stored`;
(iv) if $h$ is consistent, `reexpanded` $= 0$ and the $I$ improvements
are all of nodes in OPEN.

*Proof.* (i) Each element of $K$ goes through exactly one of the branches of
lines 18, 21 and 24: the first adds a node to CLOSED, which starts with $s_0$
and never loses a node, the second is an improvement and the third a duplicate.
(ii) The entries are pushed by lines 3, 20 and 23, i.e., $1 +
(\mathtt{stored} - 1) + I$ times. Let $v$ be a node improved $I_v$ times, which
then has $1 +
I_v$ entries, pushed with strictly decreasing values of $g$ (line 21), and call
*latest* the entry pushed last at a given time, the only one whose $g$ equals
$g(v)$. The flag *closed* of $v$ is set only by the pop of its latest entry
(line 7, after the test of line 6), and it is cleared by each later push (line
22); hence, the latest entry is never popped while $v$ is closed, and its pop
is not stale. A stale pop of $v$ is thus the pop of an entry that is no longer
the latest, and there are at most $I_v$ of these, since the last entry pushed
is always the latest. Summing over the nodes, at most $I$ entries are stale;
each iteration pops one entry, and an entry is popped once. (iii) Line 7 counts
each expansion and line 8 those of the nodes whose flag *expanded*, never
cleared, was already set; their difference is the number of the nodes on which
the flag is set, i.e., of the states expanded at least once, which are in
CLOSED. (iv) By [Theorem 2.13](02-best-first.md#thm-2-13), no closed node is
reopened, i.e., line 21 holds only for nodes that are not closed, and each
state is expanded at most once. $\square$

For instance, one can check that a search whose initial state is a goal returns
at line 10 of its first iteration, with `expanded` $= 1$, `generated` $= 0$ and
`stored` $= 1$, a path of one state and the cost 0 (the edge cases checked by
`check_astar_edges`, [`test/test.h:606`][test.h:606]). From the counters one
can derive the *effective branching factor* `generated / expanded`, the
fraction of the successors that are duplicates and the rate of expansions per
second; the number $I$ of the improvements is not counted on its own, but it
follows from (i).

The time of a best-first search is thus (roughly) the number of its expansions
times the time of an expansion, which is made of (i) the extraction of an entry
from OPEN, (ii) the generation of the successors by the domain, (iii) the
evaluation of their heuristic, (iv) the duplicate detection in CLOSED and (v)
the insertions in CLOSED and OPEN. We state the cost of `AStar` with the costs
of the data structures of [Chapter 3](03-data-structures.md#ch-3) as
parameters.

<a id="prop-2-19"></a>**Proposition 2.19** (The cost of A$^*$). Let
$X$, $\Gamma$ and $N$ be the values of `expanded`, `generated` and
`stored` at the end of a search, $I$ the improvements, $b$ the largest
number of successors of a state and $t_D$ a bound on the time that the
domain takes to generate one successor, with its heuristic and its hash.
Then Algorithm 2.3 takes time
$$
O\bigl(X + \Gamma\, t_D\bigr) + \Gamma\, t_{\mathrm{look}} +
(N + I)\,(t_{\mathrm{push}} + t_{\mathrm{pop}}) + O(N),
$$
with $t_{\mathrm{look}}$, $t_{\mathrm{push}}$ and $t_{\mathrm{pop}}$ the times
of a lookup or insertion of CLOSED and of a push and a pop of OPEN, and the
last term the rebuilding of the path; the search holds $N$ nodes, at most $N +
I$ entries of OPEN, the slots of CLOSED and $b$ successors at a time. In
particular: (i) with the heap of $d = 4$ children ([Proposition
3.3](03-data-structures.md#prop-3-3)) the term of OPEN is $O((N + I) \log (N +
I))$; (ii) with the bucket queue, integer costs and a consistent $h$
([Proposition 3.5](03-data-structures.md#prop-3-5), under its hypotheses) it is
$O(N + I + f_{\max})$, with $f_{\max}$ the largest key pushed; (iii) with
uniform hashing and the load factor of CLOSED at most $7/10$ ([Proposition
3.11](03-data-structures.md#prop-3-11)) the expected value of
$t_{\mathrm{look}}$ is $O(1)$, amortized over the doublings; (iv) if $h$ is
consistent and a goal is reachable, $I \le \Gamma$, $X$ is at most the number
of the states $u$ with $g^*(u) + h(u) \le C^*$, and $N \le 1 + \Gamma \le 1 +
b\,X$.

*Proof.* Each iteration of the loop pops one entry, and those that are not
stale run lines 7 to 25 once. Lines 11 to 15 call the domain once per
successor, i.e., $\Gamma$ times overall, besides an $O(1)$ work per expansion,
and lines 16 to 24 make one lookup per successor and one push per new node or
improvement. The pops are at most the pushes, which are $N + I$ by [Proposition
2.18](02-best-first.md#prop-2-18) (ii), and the path of line 10 has at most $N$
states, since the pointers `parent` form a tree on CLOSED ([Lemma
2.10](02-best-first.md#lem-2-10)). The memory follows in the same way, the
entries in OPEN at any time being at most those pushed. Then (i), (ii) and
(iii) are the propositions quoted. For (iv), $I \le \Gamma$ by [Proposition
2.18](02-best-first.md#prop-2-18) (i); by [Theorem
2.13](02-best-first.md#thm-2-13) each state is expanded at most once, and by
[Theorem 2.14](02-best-first.md#thm-2-14) (i) only if $g^*(u) + h(u) \le C^*$;
finally, $N - 1 \le \Gamma \le b\,X$ by [Proposition
2.18](02-best-first.md#prop-2-18) (i). $\square$

On the sliding-tile puzzles and on the grids, $t_D$ is typically a few
instructions (the Manhattan distance of a successor is that of its parent plus
or minus one), and the time usually goes mostly to the data structures, i.e.,
to $t_{\mathrm{look}}$, $t_{\mathrm{push}}$ and $t_{\mathrm{pop}}$. With a
"costly" heuristic, such as a pattern database whose tables do not fit in the
cache, $t_D$ may dominate instead ([Chapter 5](05-heuristics.md#ch-5)). Also,
A$^*$ stores each state that it generates, i.e., $N \ge X$; whether a search
runs out of memory before it runs out of time depends on the domain and on the
machine, and the bounds above do not decide it.

The uninformed searches of [§2.2](02-best-first.md#sec-2-2) are A$^*$ with $h =
0$, and we now derive their properties from the results of this chapter.

<a id="prop-2-20"></a>**Proposition 2.20** (The uninformed searches).
Let $h = 0$, so that Algorithm 2.2 is the algorithm of Dijkstra, and the
costs be nonnegative. (i) If it returns a path, the path is optimal; it
terminates on a finite graph, and on a graph of finite branching with
costs at least $\varepsilon > 0$ and a reachable goal. (ii) In the
latter case it expands each state at most once, only states with $g^*(u)
\le C^*$, and at most $\sum_{i = 0}^{D} b^i$ of them, $D = \lfloor C^* /
\varepsilon \rfloor$; it thus generates and stores
$O(b^{1 + D})$ nodes. (iii) With unit costs, the key $g(u)$ of a node
selected from a non-stale entry is the least number of edges of a path
from $s_0$ to $u$, the search is a breadth-first search up to the order
of the ties among the nodes of equal depth, and it generates and stores
$O(b^{d + 1})$ nodes, with $d = C^*$ the number of edges of an optimal
path.

*Proof.* The heuristic $h = 0$ is consistent (Definition 2.2: $0 \le c(u, v) +
0$, and 0 at the goals), and hence admissible by [Lemma
2.4](02-best-first.md#lem-2-4). (i) is [Theorem 2.9](02-best-first.md#thm-2-9)
and [Theorem 2.11](02-best-first.md#thm-2-11). (ii) By [Theorem
2.13](02-best-first.md#thm-2-13) each state is expanded at most once, with
$g(u) = g^*(u)$, and by [Theorem 2.14](02-best-first.md#thm-2-14) (i) only if
$g^*(u) \le C^*$. By [Lemma 2.10](02-best-first.md#lem-2-10) the path of the
tree of the pointers `parent` from $s_0$ to $u$ costs at most $g(u) \le C^*$,
and since each of its edges costs at least $\varepsilon$ it has at most $D$
edges. A node has at most $b$ children in that tree, and hence the nodes at
depth $i$ of the tree are at most $b^i$; the expanded ones are thus at most
$\sum_{i \le D} b^i$, each generates at most $b$ successors, and the stored
nodes are at most one more than the successors generated ([Proposition
2.18](02-best-first.md#prop-2-18) (i)). (iii) With unit costs, $g^*(u)$ is the
least number of edges of a path to $u$, which is the key of $u$ when it is
selected (by [Theorem 2.13](02-best-first.md#thm-2-13)), and the keys selected
are nondecreasing: the nodes are expanded by layers of depth, which is
breadth-first search up to the order within a layer. The bound is (ii) with
$\varepsilon = 1$ and $C^* = d$. $\square$

## 2.11 The goal test at generation {#sec-2-11}

Algorithm 2.2 tests the goal when a node is selected, which makes the first
goal selected an optimal one, while a goal generated earlier, at the expansion
of its parent, waits in OPEN until no node of smaller $f$ is left. The option
`goal_at_generation` of `SearchOptions` (off by default) has `AStar` keep the
best goal generated so far and stop as soon as OPEN can no longer improve it.
In fact, this saves the expansions of the nodes of $f = C^*$ that come before a
goal in the order of the ties, and all of the last layer of $f$ when the parent
of an optimal goal has a smaller $f$ (e.g., with the blind heuristic and
positive costs, the case of the planning tasks of [Chapter
16](16-planning.md#ch-16)). Thus, the search keeps the *incumbent* $\hat u$,
the goal of least $g$ among those that it has generated with $h = 0$, and it
precedes line 5 of Algorithm 2.2 with the line 4' of the Doxygen comment of
[`AStar.h`][AStar.h].

**Algorithm 2.4** (The line 4' of A$^*$ with the goal test at
generation; the stale entries at the top of OPEN are dropped before the
test).

```text
 4' if û exists and no entry of OPEN has f < g(û) then
       return the path to û, of cost g(û)
```

We update the incumbent after each successor $v$ that lines 11 to 16 put in
OPEN, i.e., that is new or reached through a cheaper path: if $h(v) = 0$, $v$
is a goal and $\hat u$ does not exist or has $g(\hat u) > g(v)$, then $\hat u
\leftarrow v$, and the counter `goals_generated` of `SearchStats` counts these
updates. Since a goal has $h = 0$ under an admissible heuristic, each goal
generated is a candidate (e.g., all of them with the blind heuristic); with an
inadmissible heuristic a goal of positive $h$ is never the incumbent, and it is
still found by line 8. The test is made only on a successor with $h = 0$, and
hence a domain whose heuristic is "informative" pays a single comparison per
successor; the goal test of line 8 is kept, and a goal selected there also ends
the search. Furthermore, the incumbent is a node of CLOSED, and a later
improvement of its $g$ (the node reached by a cheaper path, lines 14 to 16)
lowers $g(\hat u)$ with it. With a weight $w$ of the heuristic ([Chapter
6](06-bounded-suboptimal.md#ch-6)), the keys of OPEN are $f' = g + w h$, and
line 4' compares the least key with $g(\hat u)$ on the scale of the keys (the
method `live` of `Weight`).

<a id="thm-2-21"></a>**Theorem 2.21** (The goal test at generation
keeps the guarantees). Let $h$ be admissible and a goal be reachable.
Then Algorithm 2.2 with line 4' returns a path of cost $C^*$; with the
priority $f' = g + w h$, $w \ge 1$, it returns a path of cost at most $w
C^*$.

*Proof.* If the search returns at line 8, the claim is [Theorem
2.9](02-best-first.md#thm-2-9) (and, with the weight, the bound of [Exercise
2.7](02-best-first.md#sec-2-19)), since line 4' only adds a way of returning,
and it changes neither OPEN nor CLOSED otherwise (the stale entries that it
drops are those that line 6 would drop). Let the search return at line 4' with
the incumbent $\hat u$. Since $g(\hat u)$ is the cost of a path from $s_0$ to
the goal $\hat u$ ([Lemma 2.6](02-best-first.md#lem-2-6)), $g(\hat u) \ge C^*$,
and it suffices to prove $g(\hat u) \le C^*$. Let $t^*$ be a goal with
$g^*(t^*) = C^*$. At the start of the iteration $t^*$ is not closed with
$g(t^*) = C^*$, since closing it would have ended the search at line 8, and by
[Lemma 2.7](02-best-first.md#lem-2-7) an optimal path to $t^*$ has a node $u'$
whose entry $(g^*(u') + h(u'), g^*(u'), u')$ is in OPEN and is not stale. Its
key is at most $g^*(u') + h^*(u') = C^*$, by admissibility, and line 4' returns
only if no live entry has a key smaller than $g(\hat u)$; hence, $g(\hat u) \le
g^*(u') + h(u') \le C^*$. With the priority $f'$, the key of the entry of $u'$
is $g^*(u') + w h(u') \le w (g^*(u') + h^*(u')) = w C^*$, and the same argument
gives $g(\hat u) \le w C^*$. $\square$

As that of [Theorem 2.9](02-best-first.md#thm-2-9), the proof needs the
reopening of lines 14 to 16 through [Lemma 2.7](02-best-first.md#lem-2-7), and
it does not need a consistent heuristic. Next, we state what the test saves,
and that it never costs an expansion.

<a id="prop-2-22"></a>**Proposition 2.22** (The expansions with the
goal test at generation). Let both searches run on the same domain with
the same OPEN list. (i) The sequence of the nodes expanded by Algorithm
2.2 with line 4' is a prefix of that of Algorithm 2.2 without it. (ii)
If $h$ is consistent, $s_0$ is not a goal, and some optimal path from
$s_0$ to a goal $t$ has $g^*(p) + h(p) < C^*$ at the predecessor $p$ of
$t$, the search with
line 4' expands exactly the nodes $u$ with $g^*(u) + h(u) < C^*$, each
once.

*Proof.* (i) Line 4' reads OPEN and drops only stale entries, which the search
without it drops at line 6 without expanding anything, and the incumbent is
written but not read by lines 5 to 16. Hence, the two searches pop the same
live entries in the same order until the first one returns, and the one with
line 4' returns either at the same time (line 8) or earlier (line 4'). (ii) By
[Theorem 2.13](02-best-first.md#thm-2-13), the keys of the selected entries are
nondecreasing and each node is closed with its optimal $g$, and by [Theorem
2.14](02-best-first.md#thm-2-14) (ii) each node of $g^* + h < C^*$ is expanded;
hence, all of them are expanded before any node of key at least $C^*$, $p$
among them, with $g(p) = g^*(p)$. The expansion of $p$ generates $t$ with $g =
g^*(p) + c(p, t) = C^*$, and $h(t) = 0$. Thus, when the first entry of key at
least $C^*$ reaches the top of OPEN, the incumbent exists and has $g(\hat u) =
C^*$ (it cannot be smaller, by [Theorem 2.21](#thm-2-21)), and line 4' returns.
Each node expanded before has key, i.e., $g^* + h$, smaller than $C^*$, and it
is expanded once by [Theorem 2.13](02-best-first.md#thm-2-13). $\square$

Without line 4', A$^*$ also expands the nodes of $f = C^*$ that precede the
first goal in the order of the ties, i.e., between none and all of them
([§2.8](02-best-first.md#sec-2-8)); with the blind heuristic and unit costs
these are the states at distance $C^*$ from $s_0$, the last and usually the
largest layer of the breadth-first search. We remark that the hypothesis on $p$
of (ii) fails when the optimal goals are reached only from nodes of $f = C^*$
(e.g., with the perfect heuristic $h = h^*$, where each node of an optimal path
has $f = C^*$), and then line 4' saves only the ties that come after the
incumbent. On the planning tasks of the library, with the blind heuristic, the
test `planning` checks that the search with the test at generation expands
exactly the states closer to $s_0$ than the optimal cost, that it counts at
least one goal in `goals_generated`, and that it finds the cost of the search
without it, which counts none and expands no fewer states. Of course, the
greedy searches of [§2.12](#sec-2-12) read the same option, with another
meaning: with eager evaluation they return a goal as soon as it is generated,
and the bound of [Theorem 2.24](#thm-2-24) is then lost.

## 2.12 Greedy best-first search {#sec-2-12}

The searches that we study in the rest of the chapter give up the optimality of
the path for speed, as the planners typically do when any plan will serve (the
*satisficing* planners, cf. [Chapter 16](16-planning.md#ch-16)). Greedy
best-first search (GBFS) is the best-first search of Algorithm 2.1 with the
priority $h$, i.e., it expands the node that the heuristic places "closest" to
a goal, whatever its $g$. It goes back to the Graph Traverser of Doran and
Michie [[96]](Z-bibliography.md#ref-96), and it is the limit $w \to \infty$ of
the order by $g + w h$ of weighted A$^*$ [[46]](Z-bibliography.md#ref-46),
which the same class runs with a finite weight (e.g., $w = 5$ in the second
phase of LAMA, cf. [§2.14](#sec-2-14)). In [`GreedySearch.h`][GreedySearch.h],
the class template `GreedySearch` implements GBFS with the OPEN lists of the
satisficing planners of the last two decades as options that compose: the
deferred evaluation of the heuristic, several queues alternated over several
heuristics, the queues of the preferred successors and their boosting, the
type-based exploration, the epsilon-greedy selection, the Pareto queues and the
breaking of the ties.

### The interface

The kinds of evaluation, of breaking of the ties and of queue, and the
description of a queue, are the following declarations of
[`GreedySearch.h`][GreedySearch.h].

```cpp
--8<-- "snippets/best-first-sig-greedy-kinds.cpp"
```

We now describe the kinds of queue. A queue of kind `best` orders by the first
heuristic of its list `heuristics`, with the ties broken by the second, if
there is one, and then by the `TieBreak`. A queue of kind `type` takes its
types from the first heuristic (and from $g$), one of kind `epsilon` takes the
best node by the first heuristic or a random one, and one of kind `pareto`
looks at the vector of all its heuristics. With `preferred_only`, a queue
receives only the preferred successors of a `PreferredDomain`
([§1.5](01-introduction.md#sec-1-5)). The heuristics are indices in $[0, m)$,
where $m$ is `heuristics_of( d )`, i.e., the number of heuristics of a
`MultiHeuristicDomain` (1 for any other domain). The options are

```cpp
struct GreedyOptions : public SearchOptions {
 GreedyOptions( void );          // weight = +infinity, i.e., GBFS
 GreedyEvaluation evaluation = GreedyEvaluation::eager;
 std::vector< QueueSpec > queues = { QueueSpec{} };
 TieBreak tie = TieBreak::fifo;
 int boost = 0;
 double epsilon = 0.2;
 bool type_with_g = true;
 bool reopen = false;
 bool improve_open = true;
 double bound = std::numeric_limits< double >::infinity();
 bool prune_by_f = false;
 bool preferred_first = false;
 bool randomize_successors = false;
 std::uint64_t seed = 1;
 };
```

i.e., those of `SearchOptions` and the following ones, with their defaults in
parentheses: the evaluation (eager), the list of the queues (one queue of kind
`best` on $h_0$), the breaking of the ties (FIFO), the boost of the queues of
the preferred successors (0, none), the probability $\epsilon$ of the queues of
kind `epsilon` (0.2), and whether a type includes $g$ (`type_with_g`, true).
Then come whether a closed node reached through a cheaper path is reopened
(`reopen`, false), and whether a node in OPEN so reached takes the cheaper path
(`improve_open`, true); with `improve_open` false a node keeps the first path
found, as in the parallel greedy searches of [Chapter
12](12-more-parallel-schemes.md#ch-12). Last, `bound` prunes the successors
with $g \ge$ `bound` (or $g + h \ge$ `bound` with `prune_by_f`), and the
iterated searches of [§2.14](#sec-2-14) set it, while `preferred_first` puts
the preferred successors in OPEN before the others, `randomize_successors` puts
the successors in OPEN in a random order, and `seed` seeds the random choices.

Note that the constructor of `GreedyOptions` sets the `weight` of
`SearchOptions` to $+\infty$, which is GBFS; a finite weight $w \ge 0$ makes
the key of a node $g + w h$, and a negative one is refused. Of the other
options of `SearchOptions`, `goal_at_generation` makes the search with eager
evaluation return a goal as soon as it is generated, while `node_limit` and
`expected_nodes` are those of `AStar`. We quote the options by hand, since
their constructor has a body, and so the search and its function, which in the
header come with their bodies.

```cpp
template< Domain D >
class GreedySearch {
 public:
 explicit GreedySearch( const D & domain , const GreedyOptions & options = {} );
 void set_cache( HeuristicCache< D > * cache ) noexcept;
 [[nodiscard]] Solution< state_t< D > , cost_t< D > > solve( void ) const;
 };

template< Domain D >
[[nodiscard]] Solution< state_t< D > , cost_t< D > >
gbfs( const D & domain , const GreedyOptions & options = {} );
```

The constructor throws `std::invalid_argument` if the options name no queue, a
queue with no heuristic, a heuristic out of $[0, m)$, or a negative weight. By
`set_cache` the search is given a `HeuristicCache` (described below), which
must outlive it, and `gbfs( d , o )` is `GreedySearch< D >( d , o ).solve()`. A
node is a `GreedyNode`, i.e., the `Node` of [Chapter
3](03-data-structures.md#ch-3) with the index of the node in place of the key
of the owner; the first heuristic is the field `h`, and the index finds the
others in an array of the search. OPEN is a `GreedyOpen< P >`, whose interface
is

```cpp
template< class P >
class GreedyOpen {
 public:
 GreedyOpen( const GreedyOptions & o , std::size_t m );
 template< class Cost >
 void push( const P & p , const Cost * hv , Cost g , bool preferred );
 bool pop( P & p );
 void boost( void );
 [[nodiscard]] bool empty( void ) const;
 [[nodiscard]] std::size_t size( void ) const;
 };
```

where `push` inserts the payload `p` into each queue that takes it. The payload
is a node of the eager search or the index of a record of the lazy one, and it
comes with the $m$ values `hv` of the heuristics that make its keys, its $g$
and its preference. Then `pop` removes the first entry of the nonempty queue of
least priority (and returns false if all are empty), `boost` lowers the
priorities of the queues of the preferred successors, and `size` counts the
entries of all the queues, the stale ones included. We keep the keys as
`double`, which is exact for the integers below $2^{53}$.

### The algorithm

We give the pseudocode of the Doxygen comment of
[`GreedySearch.h`][GreedySearch.h], where $Q_1, \ldots, Q_q$ are the queues of
OPEN, each with a priority $\pi_j$ (initially 0), $h_0, \ldots, h_{m-1}$ the
heuristics, $h = h_0$, and $\mathit{best}_i$ the least value of $h_i$ seen so
far.

**Algorithm 2.5** (GBFS with eager evaluation, and its lazy variant).

```text
 1  procedure GBFS(s₀)
 2     CLOSED ← {s₀}, with g(s₀) ← 0, parent(s₀) ← nil, and the values
         h_i(s₀) of the heuristics;  best_i ← h_i(s₀) for each i
 3     push s₀ in each Q_j that is not for the preferred successors only
 4     loop
 5        j ← a nonempty queue of least π_j;  π_j ← π_j + 1
 6        if there is none then return unsolvable
 7        u ← the first node of Q_j, removed
 8        if u is closed or its g changed since it was pushed then
             continue
 9        close u;  if u is a goal then return the path to u
10        P ← the preferred successors of u
11        for each successor v of u do
12           g' ← g(u) + c(u, v);  if g' ≥ bound then continue
13           if v ∉ CLOSED then
14              add v to CLOSED, with g(v) ← g', parent(v) ← u and the
                  values h_i(v);  if h(v) = ∞ then continue  ▷ dead end
15              if h_i(v) < best_i for some i then
16                 best_i ← h_i(v);  π_j ← π_j − boost for each queue of
                     preferred successors
17              push v in each Q_j, those of the preferred successors
                  only if v ∈ P
18           else if g' < g(v) and (v is not closed or reopening) then
19              g(v) ← g';  parent(v) ← u;  v is not closed;  push v
                  again as at line 17
20     ▷ with lazy evaluation, the entries are the pairs (u, v) pushed
         with the keys of u, and v is looked up, evaluated and expanded
         when its entry is selected, if it is not in CLOSED
```

Lines 5 and 6 are the method `pop` of `GreedyOpen`, which in fact first looks
for a nonempty queue and then raises its priority. Line 8 drops the stale
entries, as line 6 of Algorithm 2.2 does; since an entry may lie in several
queues, the copies that surface after its node has been expanded are stale. In
a queue of kind `best` or `epsilon`, the key of a node is $h$ with the infinite
weight and $g + w h$ with a finite one. "Reopening" at line 18 is the option
`reopen` for a closed $v$, and `improve_open` for a $v$ in OPEN. Three details
of the code complete the pseudocode: (i) with `prune_by_f`, line 12 tests $g' +
h(v) \ge$ `bound` instead; (ii) a dead end, i.e., a state with $h(v) = $
`infinite_cost()`, is closed at once and never expanded, nor improved at line
18; and (iii) line 15 does not boost when $\mathit{best}_i$ was still $\infty$,
and hence the evaluation of $s_0$ boosts no queue. With `goal_at_generation`
and eager evaluation, the goal test moves from line 9 to the generation of a
new state, after line 14 (and to $s_0$, before line 3).

With *lazy* (deferred) evaluation [[97]](Z-bibliography.md#ref-97), the
expansion of $u$ does not evaluate its successors: for each successor $v$ that
the bound does not prune by $g$, it pushes a *record* $(u, v, g')$, whose keys
are the values of the heuristics of $u$, its parent. When a record is selected,
$v$ is looked up. A new $v$ is added to CLOSED, evaluated (the pruning by $g +
h$ is made here) and expanded at once, its goal test included, while a known
$v$ is expanded again only if $g' < g(v)$ and `reopen` holds, and it is
otherwise a duplicate. Thus, each node of CLOSED has been expanded with its
current $g$, unless it is a dead end or a state pruned by $g + h$. In fact, the
heuristic is computed once per new state selected instead of once per state
generated; the price is a key that lags by one move, together with the records
of the states already expanded, which are dropped only when they surface. On a
`DeferredDomain` the successors come from `for_each_successor_state`, without
their $h$. On any other domain they come from `for_each_successor`, and the
record keeps the $h$ that it passes: indeed, the domain pays the evaluation
anyway, and the search only avoids that of the heuristics beyond the first. The
progress of line 15, and the boost, are tested when a state is expanded.

### The queues of OPEN

We alternate the queues as Röger and Helmert [[98]](Z-bibliography.md#ref-98)
do: `pop` takes the nonempty queue of least priority, the first one among the
ties, and raises its priority by 1, and hence each queue counts the entries
taken from it. While each queue is nonempty and there is no boost, the queues
are therefore taken in turn. Note that a queue that stays empty for a while
keeps its low priority, and when it receives entries again it is taken
(possibly many) times in a row, until its count catches up. One queue may order
by a heuristic and break its ties by another (the second index of its list),
which is the lexicographic combination of two heuristics, while two queues on
two heuristics alternate them.

The queues with `preferred_only` hold (by design) only the successors that the
`PreferredDomain` marks as preferred, by the predicate `preferences( u )`
computed once per expansion of $u$, and their entries are therefore also in the
other queues. When some heuristic $h_i$ reaches a value smaller than all those
seen so far (line 15), `boost` lowers the priorities of these queues by
`boost`, and they are then taken about `boost` times in a row. This is the
boosting of the preferred operators of Richter and Helmert
[[97]](Z-bibliography.md#ref-97), and `boost` $= 1000$ is the value of LAMA
[[102]](Z-bibliography.md#ref-102). The root is pushed only in the queues that
are not of the preferred successors (line 3); hence, one can see that an eager
search whose queues are all of the preferred successors expands no state, while
a lazy one, which expands $s_0$ before it pushes anything, follows the
preferred successors only.

A queue of kind `type` implements the type-based exploration of Xie et al.
[[99]](Z-bibliography.md#ref-99). The *type* of a node is the pair $(h, g)$ of
its first heuristic and its $g$ (or $h$ alone without `type_with_g`), and the
queue keeps a bucket for each type; `pop` draws a nonempty bucket uniformly at
random, and then a node of it uniformly at random. We hash a type to 64 bits by
the mixer of SplitMix64 ([§1.5](01-introduction.md#sec-1-5)) applied to the
bits of $h$ and of $g$; two types whose hashes collide therefore share a
bucket, which changes only the probabilities of the draw. Such a queue is meant
to be alternated with a queue of kind `best`, as in the test `gbfs-queues`, and
its types are made of the values of the heuristic and of $g$, not of the key
$g + w h$.

A queue of kind `epsilon` is the epsilon-greedy selection of Valenzano et al.
[[100]](Z-bibliography.md#ref-100): with probability $\epsilon$, `pop` takes an
entry uniformly at random among those of the queue, and otherwise the entry of
least key, as a queue of kind `best` does. With $\epsilon = 0$ it is a queue of
kind `best`, and with $\epsilon = 1$ a random walk on OPEN. A queue of kind
`pareto` is the Pareto queue of Röger and Helmert
[[98]](Z-bibliography.md#ref-98), which groups its entries by the vector
$(h_{i_1}, \ldots, h_{i_r})$ of the values of its heuristics. Its `pop` draws
uniformly at random a vector that no other vector of the queue *dominates*
(i.e., none is at most as large in each component and smaller in one), and then
takes the first entry of that vector (the last with the tie `lifo`). We compute
the set of the undominated vectors again, by comparing each pair of vectors,
whenever a vector appears in the queue or leaves it; this costs $O(V^2 r)$ for
$V$ distinct vectors, which is somewhat acceptable when the heuristics take few
values, as is often the case in planning, and (possibly much) costlier
otherwise.

Last, we apply the `TieBreak` to the ties of the keys in the queues of kind
`best` and `epsilon`. With `fifo` and `lifo` the order of insertion decides,
with `low_g` and `high_g` the value of $g$ and then the order, with
`high_g_lifo` the larger $g$ and then the last pushed, and with `random` a
random word of 64 bits drawn at the insertion. A queue of kind `best` is an
implicit $d$-ary heap of the default data structures ([Chapter
3](03-data-structures.md#ch-3)), which compares its entries by the key, the
second heuristic, $g$ (with `low_g` or `high_g`) and the order. All the random
choices are drawn from one generator seeded by `seed`, and a search is
therefore reproducible, as the test `gbfs-queues` checks for each kind.

### The cache of the heuristic values

A search that restarts, as the iterated searches of [§2.14](#sec-2-14) do,
typically evaluates again many of the states of the searches before it. The
class template `HeuristicCache< D >` keeps the $m$ values of the heuristics of
each state that a search evaluated, in a table of the states of the kind of
CLOSED. Hence, a search that is given the cache by `set_cache` evaluates a
state once over all the searches that share it, and this makes the restarts of
Richter, Thayer and Ruml (rather) "cheap" [[103]](Z-bibliography.md#ref-103).
Its interface is

```cpp
template< Domain D >
class HeuristicCache {
 public:
 explicit HeuristicCache( const D & domain );
 cost_t< D > * find_or_insert( const state_t< D > & s , std::uint64_t hash ,
                               bool & fresh );
 [[nodiscard]] std::uint64_t hits( void ) const noexcept;
 [[nodiscard]] std::uint64_t misses( void ) const noexcept;
 };
```

where `find_or_insert` returns the slot of the $m$ values of $s$ and sets
`fresh` to true if $s$ was not there, in which case the search evaluates $s$
and fills the slot; `hits` and `misses` count the lookups of the two kinds. The
counter `evaluated` of a greedy search counts the states whose heuristics it
computed, those found in the cache excluded. Without a `DeferredDomain`, the
lazy search counts only the states that it selects, although the domain
computes $h$ for all the successors that it generates.

### Analysis

We now prove what the code guarantees: the searches are complete on a finite
graph under three conditions on the options and one on the heuristic, whatever
the queues, the ties and the weight, and the weighted search keeps the bound of
weighted A$^*$ with eager evaluation and a weaker one with lazy evaluation. We
assume, as in the rest of the chapter, nonnegative costs and a nonnegative
heuristic.

<a id="prop-2-23"></a>**Proposition 2.23** (Termination and
completeness of `GreedySearch`). On a finite graph, (i) `solve()`
terminates, with either evaluation and any options. (ii) If at least one
queue is not of the preferred successors only, the bound is $+\infty$,
there is no node limit, and $h_0(u) = \infty$ only for states $u$ from
which no goal is reachable, then the search returns a path whenever a
goal is reachable from $s_0$.

*Proof.* (i) With eager evaluation, an entry is pushed when a node is created,
at most once per state, or when its $g$ decreases (line 19). The successive
values of the $g$ of a node are costs of distinct paths, of which only finitely
many are smaller than the first value, as in the proof of [Theorem
2.11](02-best-first.md#thm-2-11) (i); hence, the entries pushed, each in at
most $q$ queues, are finitely many, each iteration removes one, and the loop
ends at the latest when the queues are empty. With lazy evaluation, the records
are pushed by the expansions, at most $b$ each, and a state is expanded when it
enters CLOSED or when its $g$ decreases, i.e., finitely many times for the same
reason. (ii) We first show that each node of CLOSED that is not a dead end is
expanded before the queues become empty. With eager evaluation, consider the
entry of a node $v$ pushed last, whose $g$ is the current $g(v)$. It lies in a
queue that is not of the preferred successors only, since all the entries enter
those queues, and it is removed from it before the queues are empty; at its
removal either $v$ is not closed, and it is expanded (line 9), or it is closed,
and it was then expanded with its current $g$, since only the expansion closes
a node. With lazy evaluation, each node of CLOSED but the dead ends was
expanded when it entered CLOSED. Now let $s_0 = u_0, u_1, \ldots, u_k$ be a
path to a goal, and suppose that the search ends with the queues empty. No
$u_j$ is a dead end, by the hypothesis on $h_0$, and none is pruned. The root
is expanded, and if $u_j$ is expanded, its successor $u_{j+1}$ enters CLOSED
(eager) or gets a record that is selected before the queues are empty and that
puts it in CLOSED (lazy), and it is therefore expanded. Hence, $u_k$ is
expanded, and the search returns at its goal test (or earlier, at another goal,
or at the generation of a goal with `goal_at_generation`), a contradiction.
$\square$

We remark that the conditions of (ii) are necessary: a search with the queues
of the preferred successors only drops the other successors for good, a finite
bound prunes the paths that reach it, a node limit stops the search, and a
heuristic that declares a dead end where a goal is reachable removes that
state. On an infinite graph, GBFS need not terminate even when a goal is
reachable, since it may follow forever a path along which $h$ does not increase
(cf. [Exercise 2.12](02-best-first.md#sec-2-19)); A$^*$ avoids this by the
growth of $g$ ([Theorem 2.11](02-best-first.md#thm-2-11) (ii)).

<a id="thm-2-24"></a>**Theorem 2.24** (The bound of the weighted
search). Let $h_0$ be admissible, a goal be reachable, and the search run
with eager evaluation, a finite weight $w \ge 0$, the single queue of
kind `best` on $h_0$ of the default options (with any `TieBreak`),
`reopen` and `improve_open`, no `goal_at_generation`, and the bound
$+\infty$. Then the path returned costs at most $\max\{1, w\}\, C^*$; in
particular it is optimal for $w \le 1$.

*Proof.* With these options Algorithm 2.5 is Algorithm 2.2 with the priority
$g + w h_0$, the ties broken by the `TieBreak` instead of the larger $g$, and
the
dead ends never pushed; in particular, line 18 reopens a node, closed or not,
whenever its $g$ decreases, as lines 14 to 16 of Algorithm 2.2 do. A dead end
has $h_0 = \infty$, which by admissibility means that no goal is reachable from
it, and hence it lies on no path to a goal. Thus, the proof of [Lemma
2.7](02-best-first.md#lem-2-7) applies unchanged, the order of the ties playing
no part in it: at the start of each iteration before the return, an optimal
path to a goal has a node $u'$ with a live entry of $g = g^*(u')$, whose key is
$g^*(u') + w h_0(u')$. If $w \ge 1$, this is at most $w (g^*(u') + h^*(u')) = w
C^*$, and if $w \le 1$, it is at most $g^*(u') + h^*(u') = C^*$. The goal $t$
returned at line 9 was selected from a live entry of least key, whose key is
$g(t) + w h_0(t) = g(t)$, since $0 \le h_0(t) \le h^*(t) = 0$; hence, $g(t) \le
\max\{1, w\}\, C^*$, and the cost of the path that the parents give is at most
$g(t)$, by the inequality of [Lemma 2.10](02-best-first.md#lem-2-10). $\square$

The bound is that of Pohl [[46]](Z-bibliography.md#ref-46). The test `gbfs`
checks, on 200 states of the 8-puzzle, that $w = 1$ returns the optimal cost
and $w = 2$ a cost at most $2 C^*$, and, on instances of the 15-puzzle of Korf,
the bound with $w = 3$. Note that without `improve_open` a node of OPEN keeps
its first path and the bound is lost, and with `goal_at_generation` the first
goal generated is returned, whatever its $g$. With lazy evaluation the key of a
record is the $g$ of the successor with the $h$ of its parent, and one can only
prove the bound up to the cost of one edge.

<a id="prop-2-25"></a>**Proposition 2.25** (The bound of the lazy
search). Under the hypotheses of [Theorem 2.24](#thm-2-24) but with lazy
evaluation, the path returned costs at most $\max\{1, w\}\, C^* +
\bar c$, where $\bar c$ is the largest cost of an edge of an optimal path.
With $w = 1$ the
search may return a path that is not optimal.

*Proof.* Let $P = (s_0 = u_0, \ldots, u_k)$ be an optimal path. Before the
search returns, let $j + 1$ be the least index such that $u_{j+1}$ has not been
expanded with $g = g^*(u_{j+1})$; it exists, since the goal $u_k$ expanded
would have ended the search, and $j + 1 \ge 1$, since the root is expanded
first with $g = 0$. When $u_j$ was expanded with $g^*(u_j)$, it pushed the
record $R = (u_j, u_{j+1}, g^*(u_{j+1}))$, with the key $g^*(u_{j+1}) + w
h_0(u_j)$. If $R$ had been selected, $u_{j+1}$ would have been expanded with
$g^*(u_{j+1})$: as a new state, since it is not a dead end and the bound prunes
nothing, and as a known state whose $g$ is larger, by `reopen`; also, a known
state whose $g$ is not larger has $g = g^*(u_{j+1})$ and was expanded with it,
since a node of CLOSED takes its $g$ only when it is expanded. Hence, $R$ is
still in the queue, and the record of the goal $t$, selected with the least
key, has the key $g(t) + w h_0(p) \ge g(t)$ (with $p$ the parent of $t$), which
is at most that of $R$, and hence at most $g^*(u_j) + c(u_j, u_{j+1}) + w
h^*(u_j)$ by admissibility. For $w \ge 1$ this is $w C^* + c(u_j, u_{j+1}) -
(w - 1) g^*(u_j) \le w C^* + \bar c$, since $g^*(u_j) + h^*(u_j) = C^*$, and
for
$w < 1$ it is at most $C^* + c(u_j, u_{j+1})$. For the second claim, let $s_0$
have the successors $a$, at cost 1, and the goal $t$, at cost 10, and let $a$
reach $t$ at cost 5, with $h(s_0) = 0$, $h(a) = 5$ and $h(t) = 0$, which is
admissible (and consistent), and hence $C^* = 6$. With $w = 1$, the expansion
of $s_0$ pushes $(s_0, a)$ with the key 1 and $(s_0, t)$ with the key 10, and
the expansion of $a$ pushes $(a, t)$ with the key $6 + 5 = 11$; the record
$(s_0, t)$, of key 10, is selected first and returns the path of cost 10,
within the bound $6 + 5 = 11$. $\square$

GBFS itself bounds no cost, but the states that it may expand are characterized
by the analysis of Heusner, Keller and Helmert
[[112]](Z-bibliography.md#ref-112), on which the parallel greedy searches of
[Chapter 12](12-more-parallel-schemes.md#ch-12) build. The *high-water mark* of
a state $s$ is
$$\mathrm{hwm}(s) = \min_{p} \max_{s' \in p} h(s'),$$
where the minimum is over the paths $p$ from $s$ to a goal ($+\infty$ if there
is none), i.e., it is the largest $h$ that a search must accept on its way from
$s$ to a goal; a state $s$ is a *progress state* if $\mathrm{hwm}(s) > \min_{t}
\mathrm{hwm}(t)$ over its successors $t$ (and so is a goal). The *bench* of a
progress state $s$ has (i) the level $\ell = \min_t \mathrm{hwm}(t)$, (ii) the
inner states reachable from $s$ through states that are not progress states and
have $h \le \ell$, and (iii) the exits, i.e., the progress states of $h = \ell$
among the successors of $s$ and of its inner states. The *bench transition
system* (BTS) is the set of the benches reached from that of $s_0$ through
their exits that are not goals, and Theorem 1 of
[[112]](Z-bibliography.md#ref-112) states that a state is expanded by GBFS with
some breaking of the ties if and only if it lies in a bench of the BTS (we do
not reproduce its proof). We prove the two facts below, which are the part of
this analysis that the library uses.

<a id="lem-2-26"></a>**Lemma 2.26** (The recurrence of the high-water
mark). For a goal $s$, $\mathrm{hwm}(s) = h(s)$; for any other state,
$\mathrm{hwm}(s) = \max\{h(s), \min_t \mathrm{hwm}(t)\}$, the minimum
being over the successors $t$ of $s$. Hence, on a finite graph, the
high-water marks are the values of a shortest-path problem in which a
path costs the largest $h$ along it, solved by the algorithm of Dijkstra
run backwards from the goals with $\max$ in place of $+$.

*Proof.* A path from a goal $s$ may stop at $s$, and its value is then $h(s)$,
while any other path from $s$ contains $s$ and has a value of at least $h(s)$.
A path from a state $s$ that is not a goal goes through some successor $t$, and
its value is the larger of $h(s)$ and of the value of its suffix from $t$,
whose least value is $\mathrm{hwm}(t)$. The operation $\max$ is monotone and
$\max\{a, x\} \ge x$; these are the two properties of $+$ with nonnegative
costs on which the correctness of the algorithm of Dijkstra rests, i.e., a
state is settled at its final value when it is the least among those not yet
settled, since any later candidate is at least as large. $\square$

<a id="prop-2-27"></a>**Proposition 2.27** (GBFS stays below the
high-water mark). Let the search be GBFS, i.e., run with the infinite
weight, eager evaluation and the single queue of kind `best` on $h_0 =
h$, with any `TieBreak`, any `reopen` and `improve_open`, the bound
$+\infty$, and $h = \infty$ only on dead ends. If a goal is reachable,
each state expanded before the search returns has $h \le
\mathrm{hwm}(s_0)$.

*Proof.* Let $P = (s_0 = u_0, \ldots, u_k)$ be a path to a goal with $\max_j
h(u_j) = \mathrm{hwm}(s_0)$. Before the search returns, the goal $u_k$ has not
been expanded; let $u_j$ be the first state of $P$ never expanded. If $j = 0$,
the entry of $s_0$ is in the queue, since its $g$ stays 0. Otherwise, $u_{j-1}$
was expanded and generated $u_j$, which entered CLOSED and, not being a dead
end, the queue; the entry of $u_j$ pushed last is not stale, since $u_j$ has
never been closed, and it has not been removed, since its removal would have
expanded $u_j$. Thus, the queue holds a live entry of key $h(u_j) \le
\mathrm{hwm}(s_0)$, and the live entry selected, whose key is the $h$ of its
node, has a key not larger. $\square$

We check this in the test `pgbfs-rounds`, which computes the high-water marks
of random graphs by the algorithm of [Lemma 2.26](#lem-2-26) and builds the BTS
from them. Then, before using the BTS on the parallel searches, it checks on 60
random graphs that GBFS with the FIFO and the LIFO breaking of the ties (run as
the parallel greedy search with one worker, which the same test shows to be
GBFS) expands only states of the BTS.

## 2.13 Enforced hill-climbing {#sec-2-13}

Enforced hill-climbing (EHC) is the local search of the planner FF of Hoffmann
and Nebel [[101]](Z-bibliography.md#ref-101). From the current state $s$, a
breadth-first search looks for a state of heuristic value smaller than $h(s)$,
which becomes the current state, and the path to it is appended to the plan.
The search ends at a goal, and it fails if a breadth-first search exhausts the
states reachable from $s$ without finding a better one. Its options, in
[`EnforcedHillClimbing.h`][EnforcedHillClimbing.h], are

```cpp
--8<-- "snippets/best-first-sig-ehc-options.cpp"
```

i.e., the use of the preferred successors of a `PreferredDomain` (the helpful
actions of FF), and a fallback. The preferred successors are treated as the
others with `ignore`, generated alone with `prune`, and visited before the
others with `first`. If the search fails and `fallback` holds, a `GreedySearch`
from $s_0$ runs with the options `greedy`, whose node limit and expected nodes
are replaced by those of the `EHCOptions` (FF does the same when its search
with the helpful actions fails). The search and its function are declared as

```cpp
template< Domain D >
class EnforcedHillClimbing {
 public:
 explicit EnforcedHillClimbing( const D & domain ,
                                const EHCOptions & options = {} );
 [[nodiscard]] Solution< state_t< D > , cost_t< D > > solve( void ) const;
 };

template< Domain D >
[[nodiscard]] Solution< state_t< D > , cost_t< D > >
ehc( const D & domain , const EHCOptions & options = {} );
```

and the pseudocode of the Doxygen comment of the header is the following.

**Algorithm 2.6** (Enforced hill-climbing).

```text
 1  procedure EHC(s₀)
 2     s ← s₀;  plan ← ⟨s₀⟩
 3     while s is not a goal do
 4        Q ← ⟨s⟩;  visited ← {s}
 5        loop
 6           if Q = ∅ then return failure      ▷ or a complete search
 7           u ← the first state of Q, removed
 8           for each successor v ∉ visited of u (the preferred ones
               only, or first, if so asked) do
 9              visited ← visited ∪ {v};  parent(v) ← u
10              if v is a goal or h(v) < h(s) then
11                 append the path from s to v to plan;  s ← v
12                 continue at line 3
13              append v to Q
14     return plan
```

We call each iteration of the loop at line 3 a *phase*. We keep the values of
$h$ over the whole search, in a table of the states, and hence a state is
evaluated once even if several phases meet it; a phase marks the states that it
visits by its number, instead of clearing a set. A successor of $h = $
`infinite_cost()` is a dead end, marked as visited but not appended to $Q$. In
the `Solution`, the path is the plan, i.e., the concatenation of the paths of
the phases, and its cost is the sum of their costs, each of which is the $g$ of
the better state in the breadth-first search of its phase. The counters are
summed over the phases (and the fallback, if it runs): `evaluated` counts each
state once and `expanded` a state once per phase that expands it, while the
node limit bounds the states evaluated, i.e., those of the table, and a search
stopped by it returns `node_limit` and runs no fallback.

<a id="prop-2-28"></a>**Proposition 2.28** (Termination and
completeness of EHC). On a finite graph, (i) `solve()` terminates, after
at most as many phases as the distinct values of $h$ on the states
reachable from $s_0$. (ii) If `preferred` is `ignore`, a goal is
reachable from each state reachable from $s_0$, and $h$ is finite on
these states, it returns a plan. (iii) Otherwise it may fail without the
fallback; with the fallback, and without a node limit, it is as complete
as `GreedySearch` with the options `greedy`
([Proposition 2.23](#prop-2-23)). The plan is a path from $s_0$ to a
goal, which may visit a state more than once, and its cost is not
bounded in terms of $C^*$.

*Proof.* (i) A phase is a breadth-first search in which each state is appended
to $Q$ at most once, and it ends on a finite graph. A phase that does not fail
moves $s$ to a goal, which ends the search, or to a state of strictly smaller
$h$, and the values of $h$ of the successive current states are therefore
distinct. (ii) Let $s$ be the current state of a phase. A goal $t$ is reachable
from $s$ by a path $s = v_0, \ldots, v_r = t$, $r \ge 1$, and since there is no
pruning of the preferred successors and no dead end here, the breadth-first
search from $s$ visits all the states reachable from $s$ unless it stops
before; in particular, it visits $t$, at which line 10 stops it. Hence, no
phase fails, and the search ends at a goal by (i). (iii) With `prune`, a goal
may be reachable only through a successor that is not preferred, and a phase
fails if all the states that it reaches from $s$ through preferred successors
have $h \ge h(s)$. The plan is a path since each phase appends a path of the
breadth-first tree from $s$, and a state of a phase, of $h \ge h(s)$, may well
be visited again by a later phase, whose current state has a smaller $h$.
Finally, a phase stops at the first better state in the order of the
breadth-first search, i.e., by the number of edges, whatever the cost of the
path to it and of the rest of the plan. $\square$

The test `ehc` checks, with each use of the preferred successors and the
fallback, that the search solves 200 states of the 8-puzzle and two instances
of Korf, and that it crosses a plateau of $h = 5$ on a graph of four states. It
also checks that the search fails on a graph where the only successor of $s_0$
has a larger $h$ and leads to no goal.

## 2.14 Iterated searches {#sec-2-14}

A satisficing planner with time to spare usually does not stop at its first
plan. LAMA [[102]](Z-bibliography.md#ref-102) and the other planners of its
kind run a sequence of greedy and weighted searches, each bounded by the cost
of the best plan that those before it found, and hence each new plan is
cheaper. For instance, Restarting Weighted A$^*$ of Richter, Thayer and Ruml
[[103]](Z-bibliography.md#ref-103) restarts in the same way with smaller and
smaller weights; its authors report that the restarts, which forget OPEN and
CLOSED but keep the values of the heuristic, often find the better plans sooner
than a search that keeps them. In [`IteratedSearch.h`][IteratedSearch.h], the
class template `IteratedSearch` runs such a sequence of `GreedySearch`es, its
*phases*, with the options

```cpp
--8<-- "snippets/best-first-sig-iterated-options.cpp"
```

i.e., the `GreedyOptions` of each phase, in order, where the node limit of each
phase holds for that phase only. With `pass_bound`, each phase is bounded by
the cost $c$ of the incumbent through its `bound`, which prunes the successors
with $g \ge c$ or, with `prune_by_f`, with $g + h \ge c$ (for an admissible
$h$). With `repeat_last`, the last phase is repeated as long as it finds a
cheaper path. Once a path is known, a phase that finds none ends the search,
unless `continue_on_fail` holds, while before that the search always goes on.
With `share_cache` (the default), the phases share a `HeuristicCache`, and a
state is evaluated once over the whole sequence. Last, `max_phases` bounds the
phases run, the repetitions included (0 for no limit), and `bound` is the cost
of a path known before the first phase, which bounds the phases from the
start (infinite by default; since the next release), and `time_limit` the
seconds of all the phases together (0 for no limit): each phase runs with at
most the time left, as its own `time_limit`, and none starts once the time is
out or the flag of `set_stop()` is set (since the next release). The class is

```cpp
template< Domain D >
class IteratedSearch {
 public:
 struct Phase {
  cost_t< D > cost;
  SearchStats stats;
  };
 IteratedSearch( const D & domain , const IteratedOptions & options );
 void set_stop( const std::atomic< bool > * stop ) noexcept;
 [[nodiscard]] Solution< state_t< D > , cost_t< D > > solve( void );
 [[nodiscard]] const std::vector< Phase > & phases( void ) const noexcept;
 };

[[nodiscard]] IteratedOptions lama_phases( std::size_t m , bool preferred );
```

whose constructor throws `std::invalid_argument` if there is no phase. Then
`solve()` returns the best path with the counters summed over the phases,
`evaluated` being the misses of the shared cache when the phases share one, and
its status is `node_limit` if no path was found and some phase hit its limit.
For each phase run by the last `solve()`, `phases()` gives the cost
(`infinite_cost()` if it found no path) and the counters. The pseudocode of the
header is the following.

**Algorithm 2.7** (The iterated searches).

```text
 1  procedure ITERATED(phases)
 2     c ← ∞;  best ← none
 3     for each phase P (the last one again while it improves, if so
         asked) do
 4        π ← the path found by P with the bound c, if any
 5        if π exists then c ← cost(π);  best ← π
 6        else if a path is known and failing ends the search then stop
 7     return best
```

The function `lama_phases( m , preferred )` returns the phases of LAMA
[[102]](Z-bibliography.md#ref-102) on a domain with $m$ heuristics: a lazy
GBFS, and then lazy searches ordered by $g + w h$ with $w = 5, 3, 2, 1$, each
reopening the closed nodes, with `repeat_last` and `continue_on_fail`. Each
phase alternates a queue of kind `best` on each heuristic and, if `preferred`,
a queue of the preferred successors on each heuristic, boosted by 1000, with
the preferred successors entering OPEN first.

<a id="thm-2-29"></a>**Theorem 2.29** (The iterated searches). (i) With
`pass_bound`, the costs of the paths found by the successive phases
decrease strictly. (ii) Let the graph be finite, $h_0 = \infty$ only on
the states from which no goal is reachable, and $h_0$ admissible if
`prune_by_f`; let the last phase reopen the closed nodes (with eager
evaluation, also `improve_open`), have a queue that is not of the
preferred successors only, and hit no node limit; and let `pass_bound`,
`repeat_last` and `continue_on_fail` hold and `max_phases` be 0. If some
phase finds a path,
the path returned is optimal.

*Proof.* (i) A phase run with the bound $c$ prunes the successors with $g \ge
c$ (with `prune_by_f`, $g + h \ge c$, which prunes more), and a goal that it
returns was generated, or pushed in a record, with $g < c$; hence, its cost,
the $g$ of the goal, is smaller than $c$. (ii) We first show that a phase as
the last one, run with a bound $c$ on a graph that has a path $P = (s_0 = u_0,
\ldots, u_k)$ of cost smaller than $c$ to a goal, returns a path. Let
$g_P(u_j)$ be the cost of the prefix of $P$ to $u_j$. The states $u_0, \ldots,
u_k$ are not dead ends, by the hypothesis on $h_0$, and they are not pruned,
since $g_P(u_j) \le \mathrm{cost}(P) < c$ and, with `prune_by_f`, $g_P(u_j) +
h_0(u_j) \le g_P(u_j) + h^*(u_j) \le \mathrm{cost}(P) < c$ by admissibility;
the same holds for any $g \le g_P(u_j)$. We prove by induction on $j$ that,
unless the phase returns before, $u_j$ is expanded with some $g(u_j) \le
g_P(u_j)$. The root is expanded with $g = 0$. When $u_j$ is expanded with
$g(u_j) \le g_P(u_j)$, its successor $u_{j+1}$ is generated with $g' \le
g_P(u_{j+1})$, which is not pruned; then either $u_{j+1}$ is new, or it is
known with a larger $g$ and the reopening (and `improve_open`) gives it $g'$,
or it is known with $g(u_{j+1}) \le g'$. In each case, by the argument of the
proof of [Proposition 2.23](#prop-2-23) (ii), $u_{j+1}$ is expanded with its
current $g$, which is at most $g_P(u_{j+1})$, before the queues become empty.
Hence, $u_k$ is expanded, and the phase returns a path, of cost smaller than
$c$ by (i), at the latest then. Now, with `continue_on_fail` no phase that
fails ends the search, and hence all the phases are run; with `repeat_last` and
no limit on the phases, the search ends only when the last phase, run with the
cost $c$ of the incumbent as its bound, finds no cheaper path. By (i) this
happens after finitely many repetitions, the costs of the paths below the first
$c$ being finitely many on a finite graph. By the claim above, no path of cost
smaller than $c$ exists, i.e., $c \le C^*$, and $c \ge C^*$, since $c$ is the
$g$ of a goal, i.e., the cost of a path. Hence, $c = C^*$, and the path
returned, whose cost is at most $c$, is optimal. $\square$

One can check that the phases of `lama_phases` satisfy the hypotheses of (ii)
on the options: the last phase is lazy, of weight 1, reopens the closed nodes
and has a queue of kind `best` on each heuristic, and the phases are repeated
while they improve. Thus, LAMA as the library runs it ends with an optimal path
on a finite graph when it is given the time, which is the anytime behavior that
Richter and Westphal describe [[102]](Z-bibliography.md#ref-102). The test
`iterated` checks it on 20 states of the 8-puzzle, together with the strict
decrease of (i) phase by phase; it also runs three phases on an instance of
Korf with and without the shared cache, and it checks that the cache changes no
path and lowers `evaluated`.

Note that the cost of a phase is the $g$ of its goal, which may exceed the cost
of the path that the parents give when a node of that path was reopened after
the goal was generated. The bound passed to the next phase is then larger than
necessary, and that phase may return a path that is not cheaper than the one
before; however, the conclusion of (ii) does not change, since its proof uses
only that $c$ is at least the cost of a path.

## 2.15 Width-based search {#sec-2-15}

The width-based searches of Lipovetzky and Geffner
[[104]](Z-bibliography.md#ref-104), [[105]](Z-bibliography.md#ref-105) need no
heuristic: they prune, or postpone, the states that make no new tuple of
features true, in terms of the features of a `FeatureDomain`
([§1.5](01-introduction.md#sec-1-5)). Let $F(s)$ be the set of the features of
a state $s$, and call a *tuple* a set of features. The *novelty* $w(s)$ of a
state $s$, generated after the states $s_1, \ldots, s_n$, is the size of the
smallest tuple $T \subseteq F(s)$ such that $T \not\subseteq F(s_i)$ for each
$i$, i.e., of the smallest tuple that is true in $s$ and in none of the states
generated before it; $w(s) = +\infty$ if there is no such tuple, i.e., if $F(s)
\subseteq F(s_i)$ for some $i$. Of course, the search IW$(i)$ is stated in
[§4.8](04-memory-bounded.md#sec-4-8) in terms of the atoms of a factored state,
with a bound on its size. Here we describe the classes of
[`WidthSearch.h`][WidthSearch.h], whose header gives no pseudocode, and we
prove what they guarantee.

### The novelty table

We keep the tuples of at most $k$ features seen so far, out of $n$ features, in
the class `NoveltyTable`, which gives $\min\{w(s), k + 1\}$:

```cpp
class NoveltyTable {
 public:
 NoveltyTable( std::size_t n , unsigned k );
 [[nodiscard]] unsigned width( void ) const noexcept;
 unsigned record( const std::vector< std::size_t > & F ,
                  const std::vector< std::size_t > & N );
 void clear( void );
 };
```

In the table, the tuples of one feature are the bits of a vector of $n$ bits,
and those of two the bits of a triangle of $n (n - 1) / 2$ bits. Those of $m >
2$ features are the codes $\sum_j i_j n^j$ of their sorted features, in a hash
set for each $m$, which requires $n^k < 2^{64}$; hence, the constructor throws
`std::invalid_argument` for $k = 0$ or $n^k \ge 2^{64}$. The method `record( F
, N )` takes the sorted features $F = F(s)$ of a state and a sorted subset $N
\subseteq F$. It records the tuples of at most $k$ features of $F$ that contain
at least one feature of $N$, and it returns the size of the smallest of them
that was not recorded before, or $k + 1$ if none was; `clear` forgets all the
tuples. Two functions prepare the arguments: `features_of( d , s , F )` writes
the sorted features of $s$ into $F$, and `added_features( d , s , t , Fs , F ,
N )` writes into $N$ the features of the successor $t$ (sorted in $F$) that its
parent $s$ (with the features $F_s$) does not have. On an
`IncrementalFeatureDomain` the latter takes them from the changes of the move,
without scanning $F_s$, and on any other `FeatureDomain` it takes the
difference $F \setminus F_s$.

<a id="lem-2-30"></a>**Lemma 2.30** (The incremental novelty is
exact). Let the table hold all the tuples of at most $k$ features of the
states $s_1, \ldots, s_n$, and nothing else, and let $s$ be a state, $t$
a successor of $s$, and $s$ one of the $s_i$. Then `record( F(t) , N )`
with $N \supseteq F(t) \setminus F(s)$ returns $\min\{w(t), k + 1\}$,
where the novelty is taken with respect to $s_1, \ldots, s_n$, and
afterwards the
table holds all the tuples of at most $k$ features of $s_1, \ldots, s_n, t$.

*Proof.* A tuple $T \subseteq F(t)$ that contains no feature of $N$ is
contained in $F(t) \setminus N \subseteq F(s)$, and it is therefore in the
table already. Those that `record` visits are exactly the others, i.e., the
single features of $N$, the pairs of a feature of $N$ with another feature of
$F$, and the tuples of $m \ge 3$ features of $F$ with at least one in $N$.
Hence, after the call, all the tuples of $t$ of at most $k$ features are in the
table, and a tuple of $t$ is new, i.e., contained in no $F(s_i)$, if and only
if `record` inserts it; the size of the smallest such tuple is $w(t)$ when
$w(t) \le k$, and `record` returns $k + 1$ otherwise. $\square$

With $N = F(t)$ the lemma needs no parent, and the searches below call `record(
F , F )` on the root. Their invariant is that each state that they keep has all
its tuples in the table, while a state pruned by its novelty has all its tuples
of at most $k$ features in the table already, and recording it changes no bit
of the table. In the test `width`, `record( F , F )` is checked against a
brute-force enumeration of all the tuples, for $k = 1, 2, 3$, on 300 random
sets of 12 features.

### Iterated width

`IteratedWidth< D >` is IW$(k)$ on a `FeatureDomain` $D$, i.e., the
breadth-first search that prunes each generated state of novelty larger than
$k$. It is the IW$(i)$ of [§4.8](04-memory-bounded.md#sec-4-8) with three
choices of the code: (i) the goal test is done when a state is generated (and
at $s_0$); (ii) a state already generated is a duplicate, which is dropped
without being evaluated again; and (iii) the novelty of a successor is computed
from the features that the move adds, by Lemma 2.30. The options of the
width-based searches are

```cpp
--8<-- "snippets/best-first-sig-width-options.cpp"
```

i.e., those of `SearchOptions` and the width $k$ (2 by default), which is the
$k$ of IW, the largest width of SIW and the width of the novelty of BFWS, with
three options of BFWS that we describe below. We quote by hand the classes and
their functions.

```cpp
template< FeatureDomain D >
class IteratedWidth {
 public:
 explicit IteratedWidth( const D & domain , const WidthOptions & options = {} );
 [[nodiscard]] Solution< state_t< D > , cost_t< D > > solve( void );
 template< class Target >
 [[nodiscard]] Solution< state_t< D > , cost_t< D > >
 search( const state_t< D > & s0 , unsigned k , Target && target );
 [[nodiscard]] std::uint64_t pruned( void ) const noexcept;
 };

template< GoalFeatureDomain D >
class SerializedWidth {
 public:
 explicit SerializedWidth( const D & domain , const WidthOptions & options = {} );
 [[nodiscard]] Solution< state_t< D > , cost_t< D > > solve( void );
 [[nodiscard]] std::size_t calls( void ) const noexcept;
 [[nodiscard]] unsigned max_width( void ) const noexcept;
 };

template< FeatureDomain D >
class BestFirstWidth {
 public:
 explicit BestFirstWidth( const D & domain , const WidthOptions & options = {} );
 [[nodiscard]] Solution< state_t< D > , cost_t< D > > solve( void ) const;
 };

template< FeatureDomain D >
[[nodiscard]] Solution< state_t< D > , cost_t< D > >
iw( const D & domain , const WidthOptions & options = {} );
// siw( domain , options ) on a GoalFeatureDomain, bfws( domain , options )
// on a FeatureDomain, with the same signature
```

`IteratedWidth::search( s0 , k , target )` runs IW$(k)$ from the state `s0` to
the first state $t$, of sorted features $F$, with `target( t , F )`, and
`solve()` is `search` from $s_0$ to a goal with the width of the options;
`pruned()` gives the number of states that the last search pruned by their
novelty. The `Solution` has the status `unsolvable` when the search ends
without reaching a target, whether or not it pruned a state, and `node_limit`
when the stored states reach the limit. In the counters, `evaluated` counts the
novelty tests, one per state that is not a duplicate, the root included.

The guarantee of IW$(k)$ rests on the width of a problem, which we define on
the paths of the graph, as Lipovetzky and Geffner define it on the plans of a
planning problem [[104]](Z-bibliography.md#ref-104). A tuple $T$ is *true* in
$s$ if $T \subseteq F(s)$; a path *for* $T$ is a path from $s_0$ to a state in
which $T$ is true, and it is *optimal for* $T$ if it has the least number of
edges among them.

<a id="def-2-31"></a>**Definition 2.31** (Width). The width of a
problem is the least $k$ for which there is a sequence of tuples $T_0,
T_1, \ldots, T_m$ of at most $k$ features each such that (i) $T_0$ is true
in $s_0$; (ii) every path optimal for $T_i$ can be extended by one edge
into a path optimal for $T_{i+1}$, for each $i < m$; and (iii) every path
optimal
for $T_m$ is a path of least number of edges to a goal.

<a id="thm-2-32"></a>**Theorem 2.32** (IW$(k)$ finds an optimal path on
a problem of width at most $k$). If the width of a problem is at most $k$
and there is no node limit, IW$(k)$ returns a path to a goal with the
least number of edges; with unit costs, an optimal one.

*Proof.* Let $T_0, \ldots, T_m$ be the sequence of Definition 2.31 and $d_i$
the number of edges of a path optimal for $T_i$, and hence $d_{i+1} = d_i + 1$
by (ii). The search generates the states by nondecreasing depth, since the
queue is FIFO and a successor is one edge deeper than its parent, and the path
that the parents give to a kept state has as many edges as its depth. We claim
that, for each $i$, unless the search returns before, it keeps a state of depth
$d_i$ in which $T_i$ is true. For $i = 0$, the root is kept, at depth $0 =
d_0$. Let $s$ be a kept state of depth $d_i$ with $T_i$ true. Its path is
optimal for $T_i$, and by (ii) some successor $s'$ of $s$ has $T_{i+1}$ true,
and its path is optimal for $T_{i+1}$ (the successor is not the parent of $s$,
which has depth $d_i - 1 < d_{i+1}$ and therefore $T_{i+1}$ false, and hence
the skip of the parent does not remove it). The expansion of $s$ generates
$s'$, unless the search returns before. Consider the first state $s''$
generated, in the order of the search, in which $T_{i+1}$ is true: it has depth
at most $d_{i+1}$, since $s'$ is generated (as a new state or as a duplicate of
one generated before), and at least $d_{i+1}$, since its path has $T_{i+1}$
true at its end. The tuple $T_{i+1}$ is true in none of the states generated
before $s''$, and hence $w(s'') \le |T_{i+1}| \le k$, and $s''$ is kept, by
Lemma 2.30 and the invariant of the table; this proves the claim. For $i = m$,
the kept state of depth $d_m$ with $T_m$ true has a path optimal for $T_m$,
which by (iii) leads to a goal with the least number of edges; the goal test at
its generation returns it, unless the search has returned before at another
goal, generated before it and thus not deeper. $\square$

Our proof follows that of Theorem 4 of [[104]](Z-bibliography.md#ref-104), with
the goal test at the generation and the duplicates of the code. We remark that
it needs the novelty to be taken with respect to all the states generated
before, the pruned ones included, which the table gives, since a pruned state
adds no tuple. The size of IW$(k)$ is that of [Proposition
4.22](04-memory-bounded.md#prop-4-22), which we restate in terms of features.

<a id="prop-2-33"></a>**Proposition 2.33** (The size of IW$(k)$). With
$n$ features, IW$(k)$ keeps at most $1 + \sum_{j=1}^{k} \binom{n}{j}$
states, and expands at most as many; for a fixed $k$ this is $O(n^k)$.

*Proof.* Each state kept after the root has novelty at most $k$, and its
recording adds at least one tuple of at most $k$ features to the table,
which never loses one; the tuples of $j$ features are $\binom{n}{j}$.
An expanded state is a kept one. $\square$

For instance, on a grid whose features are the column and the row of a cell,
each cell is a distinct tuple of two features. Hence, IW$(2)$ prunes no cell,
and it is a breadth-first search with duplicate detection, which is optimal
with unit costs; the test `width` checks it against A$^*$ on three random grids
of $50 \times 50$ cells. The same test checks that IW$(1)$, which keeps only
the cells of a new row or of a new column, either fails or finds a path not
cheaper.

### Serialized iterated width

`SerializedWidth< D >` (SIW) runs on a `GoalFeatureDomain`, whose goal is the
conjunction of the goal features $G$ ([§1.5](01-introduction.md#sec-1-5)), and
it achieves them one at a time [[104]](Z-bibliography.md#ref-104). From the
current state $s$, with $A = F(s) \cap G$ the goal features that it has, it
runs IW$(1)$, IW$(2)$, ..., IW$(k)$ from $s$, with $k$ the `width` of the
options, until one reaches a target, i.e., a goal or a state that has all the
features of $A$ and at least one more goal feature; the target becomes the
current state, and the path to it is appended to the plan. SIW fails when
IW$(k)$ reaches no target, or when an IW$(j)$ that pruned no state reaches none
(then no target is reachable from $s$, and the larger widths are not tried).
The counters are summed over the calls of IW (`stored` is the largest of their
values), the path is the concatenation of their paths and the cost the sum of
their costs, and `calls()` and `max_width()` give the calls of IW and the
largest width used by the last search.

<a id="prop-2-34"></a>**Proposition 2.34** (SIW). On a finite graph and
without a node limit, SIW terminates after at most $|G|$ calls of
`search` that succeed, and it returns a path from $s_0$ to a goal or
fails; it may fail although a goal is reachable.

*Proof.* Each successful call moves $s$ to a goal, which ends the search, or to
a state with all the goal features of $s$ and one more. The number of goal
features of the current state thus increases strictly, and it is at most $|G|$,
since a state with all of them is a goal. Each call is a breadth-first search
on a finite graph, and at most $k$ calls are made from the same current state;
also, each call appends a path from the current state, and the plan is
therefore a path. SIW may fail, for instance, when each path from $s$ that
keeps the features of $A$ leads to no state with more goal features, while a
goal is reachable only by undoing a feature of $A$, as on the sliding-tile
puzzles, where a tile in its goal cell must often (but not always) be moved
away. $\square$

In the test `width`, SIW runs with $k = 2$ on the random grids and with $k = 8$
on an instance of the 8-puzzle, and the test checks the paths.

### Best-first width search

`BestFirstWidth< D >` (BFWS) is the best-first search of Lipovetzky and Geffner
[[105]](Z-bibliography.md#ref-105), in the variant BFWS($f_5$) of that paper,
which uses the novelty to order the states instead of pruning them. It orders
OPEN by the triple $(w, \#g, g)$, with the ties broken by the order of
insertion, where $\#g$ is the number of goal features that a state does not
have. The novelty $w$ is computed in a separate `NoveltyTable` of width $k$ for
each value of the pair $(\#g, \#r)$, where $\#r$ counts the features of a
relaxed plan reached on the path to the state. More precisely, if the domain is
a `RelevantFeatureDomain` and the option `relevant` holds (the default), the
relevant features of a node are those of `for_each_relevant_feature` at the
nearest ancestor where $\#g$ decreased (or at the root), computed when that
ancestor is expanded, and $\#r$ counts those added on the path from it;
otherwise, $\#r = 0$. With `use_heuristic`, or on a domain that is not a
`GoalFeatureDomain`, the heuristic $h$ replaces $\#g$ both in the order and in
the partition of the novelty, and a successor of $h = $ `infinite_cost()` is a
dead end. With `prune`, the states of novelty larger than $k$ are pruned
(k-BFWS).

In BFWS, we evaluate each successor generated, and its novelty is recorded in
the table of its pair, from the features that the move adds when the pair is
that of its parent and from all its features otherwise; hence, the invariant of
[Lemma 2.30](#lem-2-30) holds in each table. Then we look the successor up. A
state already generated is a duplicate, unless its $g$ decreases and it is not
closed, in which case it is pushed again with the smaller of its two novelties.
The closed nodes are never reopened, and the goal test is done at the
expansion.

<a id="prop-2-35"></a>**Proposition 2.35** (BFWS). On a finite graph,
without `prune` and without a node limit, BFWS returns a path whenever a
goal is reachable through states that are not dead ends; with `prune` it
may fail.

*Proof.* Without `prune` each successor that is not a dead end is kept: a new
state is pushed, and a known one is either pushed again with a smaller $g$ or
dropped, having been pushed when it was new. Each entry is removed before OPEN
is empty, and the entry pushed last of a node is stale only if the node is
closed, i.e., expanded; hence, each node of CLOSED is expanded before OPEN is
empty, and the induction along a path to a goal of the proof of [Proposition
2.23](#prop-2-23) (ii) applies. Finally, the entries are finitely many, since a
node is pushed again only when its $g$ decreases. With `prune`, a state on each
path to a goal may have novelty larger than $k$, which removes it. $\square$

The test `width` runs BFWS on $\#g$ and on $h$ on the random grids and on two
instances of the 15-puzzle of Korf, and k-BFWS with $k = 2$ on the same
instances, and it checks that the latter either fails or returns a path not
cheaper than the optimal one. It is worth noting that no domain of the library
is a `RelevantFeatureDomain`, and therefore $\#r = 0$ in all the runs of the
tests, i.e., the tester does not exercise the computation of the relevant
features.

## 2.16 Searches whose expansions are expensive {#sec-2-16}

We are concerned here with the graphs in which the generation of each
successor costs the solution of a subproblem (e.g., an optimization over the
resources that a state holds), so that the time of a search is that of its
expansions and not that of OPEN and CLOSED, and in which the caller often knows,
before the search starts, an upper bound $U$ on the cost of the paths that
matter to it, e.g., the cost of a path that it already has. Since the next
release, `AStar` and `BatchAStar` take five additions for this case, each turned
on by an option or by a concept that the domain models ([`Domain.h`][Domain.h]):
(i) the exhaustive termination with a tolerance, by the options `tie_gap_abs`,
`tie_gap_rel` and `upper_bound` of `SearchOptions`
([`Solution.h`][Solution.h]); (ii) the canonical parent of an `OrderedDomain`;
(iii) the budget of the expansion of a `BudgetDomain`; (iv) the dominance of a
`DominatingDomain`; and (v) the index of the worker of a `WorkerDomain`, by
which `BatchAStar` runs the expansions of a batch on the threads of an
`Executor` of ADS. A sixth one, the proving mode of the option `bound_mode`,
in which $U$ is the cost of a path that the caller holds and the search either
improves it or proves it optimal, is described with the parallel searches
below. With the default options and a domain that models none of
the concepts both searches are those of [§2.3](02-best-first.md#sec-2-3) and
[§6.7](06-bounded-suboptimal.md#sec-6-7), expansion by expansion. The interface
is the following, where each concept is a requirement that the domain may meet
or not.

```cpp
struct SearchOptions {
  // ...
  double tie_gap_abs = 0;       // the absolute tolerance
  double tie_gap_rel = 0;       // the relative tolerance
  double upper_bound = inf;     // U
  BoundMode bound_mode = BoundMode::enumerate;  // or BoundMode::prove
  };
template< class Cost > struct SuccessorBudget { Cost value; };
struct WorkerIndex { std::size_t value = 0; };

{ d.order( s ) } -> std::totally_ordered;                      // OrderedDomain
d.dominators( s , out );       // std::vector< state_type > &, DominatingDomain
d.for_each_successor( s , SuccessorBudget< cost_type >{ b } , f );
                                                                // BudgetDomain
d.for_each_successor( s , WorkerIndex{ w } , f );                // WorkerDomain
d.for_each_successor( s , WorkerIndex{ w } ,
                      SuccessorBudget< cost_type >{ b } , f );
                                                          // WorkerBudgetDomain
```

### The exhaustive termination

Let $z$ be the cost of the best goal found so far ($z = \infty$ before the
first), $B = \min\{U, z\}$, $\epsilon = \epsilon_a + \epsilon_r |B|$ with
$\epsilon_a$ = `tie_gap_abs` and $\epsilon_r$ = `tie_gap_rel` ($\epsilon = 0$
if $B = \infty$), and $L = B + \epsilon$, computed again whenever $z$ improves
(`TieGapLimit` in [`AStar.h`][AStar.h]). The search is *exhaustive* as soon as
one of the three options is not at its default, and then Algorithm 2.2 changes
as follows.

**Algorithm 2.8** (The exhaustive termination of A$^*$; the stale entries at
the top of OPEN are dropped before the test of line 4).

```text
 4  while OPEN has an entry of f ≤ L do
 8     if u is a goal then z ← min(z, g(u)), recording u;  continue
13,16  push (g' + h(v), g', v) in OPEN only if g' + h(v) ≤ L
17  if a goal was recorded and z < U then return the path to it, of cost z
18  if U < ∞ then return "bound held";  return unsolvable
```

Hence, a node is dropped only if its $f$ exceeds $L$ strictly, so that a node of
$f = L$ is expanded, and a goal selected lowers $z$ and $L$ instead of ending the
search; it is counted among the expansions, but its successors are not
generated. A successor of $f > L$ is stored in CLOSED without its entry, and it
is pushed if a cheaper path brings it within $L$; with the keys rounded of
`QuantizedOpenList` ([§3.5](03-data-structures.md#sec-3-5)) the comparisons
with $L$ are made on the keys, which keeps more nodes and never fewer. With
`goal_at_generation` ([§2.11](02-best-first.md#sec-2-11)) a goal generated
within $L$ lowers $z$ as well, and line 4' gives way to line 4 above; $z$ is
kept apart from the $g$ of the node of its goal, so that a cheaper path to the
goal already recorded (e.g., to the only goal state) lowers $z$ and $L$ as
soon as it is generated. The
weight of [Chapter 6](06-bounded-suboptimal.md#ch-6) is refused (the
constructors throw `std::invalid_argument`), and so are a negative tolerance and
a bound that is not a number.

We take an upper bound given without a path to mean that the caller has a path
of cost $U$, or that no path of larger cost matters to it: the search returns a
path only if it is cheaper than $U$ (by more than the slack of the real costs,
[§2.8](02-best-first.md#sec-2-8)), and otherwise it ends with the status
`bound_held`, an empty path and, in `bound`, the lower bound on $C^*$ that it
has proven, i.e., $z$ if it has recorded a goal and $L$ otherwise. The next
proposition says why these are the right answers.

<a id="prop-2-36"></a>**Proposition 2.36** (The exhaustive termination).
Let $h$ be consistent, let the exhaustive A$^*$ end without the node limit, and
let $L_\infty$ be the value of $L$ at its end. (i) Each node $v$ with $g^*(v) +
h(v) \le L_\infty$, reached from $s_0$ by a path of least cost whose inner nodes
are not goals, is expanded, once, with $g(v) = g^*(v)$. (ii) If the search
records a goal, then $z = C^*$, and if it records none, then $C^* > L_\infty$.
(iii) The search returns a path if and only if $C^* < U$, and the path is then
optimal; otherwise it ends with `bound_held` if $U < \infty$ and with
`unsolvable` if no goal is reachable.

*Proof.* (i) The value $L$ never grows, since $U$ is fixed and $z$ only
decreases. Let $P$ be a path of least cost from $s_0$ to $v$ whose inner nodes
are not goals. By consistency each node $u$ of $P$ has $g^*(u) + h(u) \le g^*(v)
+ h(v) \le L_\infty \le L$ at any time, so that lines 13 and 16 never withhold
the entry of $u$ with $g(u) = g^*(u)$, and no node of $P$ before $v$ is a goal,
which line 8 would not expand. Hence the invariant of [Lemma
2.7](02-best-first.md#lem-2-7) holds for $v$, i.e., as long as $v$ is not closed
with $g(v) = g^*(v)$, OPEN has a live entry of key at most $g^*(v) + h(v) \le
L_\infty \le L$, and line 4 does not end the search; by [Theorem
2.13](02-best-first.md#thm-2-13), whose proof does not depend on the entries
withheld, $v$ is closed once, with $g^*(v)$. (ii) A goal $t$ is recorded with
$g(t) \ge C^*$ ([Lemma 2.6](02-best-first.md#lem-2-6)) and $g(t) \le L$ at that
time; if $z \le U$, then $L_\infty \ge z \ge C^*$, and if $z > U$, then $B = U$
from the start and $z \le U + \epsilon = L_\infty$. In both cases $C^* \le
L_\infty$, and the first goal of a path of least cost to a goal, of cost $C^*$
since the costs are nonnegative, is recorded with $g = C^*$ by (i), whence $z =
C^*$. The same argument proves that if $C^* \le L_\infty$ a goal is recorded,
which is the second claim. (iii) If $C^* < U$, then $L_\infty \ge \min\{U, z\}
\ge C^*$, a goal is recorded by (ii), with $z = C^*$, and line 17 returns its
path, of cost $z$ by [Lemma 2.6](02-best-first.md#lem-2-6); if $C^* \ge U$, line
17 does not return, since $z \ge C^* \ge U$. $\square$

We remark that the hypothesis of (i) on the inner nodes is needed only because a
goal is not expanded, and that with $U = \infty$ and without
`goal_at_generation` the keys of the selected entries are nondecreasing
([Theorem 2.13](02-best-first.md#thm-2-13)), the first goal selected has key
$C^*$, and $L = L_\infty$ from then on; hence, every node expanded has $g^* + h
\le L_\infty$, and with (i) the nodes expanded are exactly those of $g^* + h \le
(1 + \epsilon_r) C^* + \epsilon_a$ when no goal is inside an optimal path. On
the contrary, `BatchAStar` with $K > 1$ may expand, in the batch of the first
goal, nodes of larger $f$, as in [§6.7](06-bounded-suboptimal.md#sec-6-7).

### The canonical parent

An `OrderedDomain` gives a key `order( s )` of a totally ordered type, the same
for the same state at every call. When an edge $(u, v)$ reaches $v$ with $g(u)
+ c(u, v) = g(v)$, i.e., with neither of the two cheaper than the other
([§2.8](02-best-first.md#sec-2-8)), the searches make $u$ the parent of $v$ if
`order( u )` is smaller than the order of the parent of $v$, and they do not
reopen $v$ if it is closed; among the goals of the same $g$, they keep the one
of the smaller order. The edges of cost 0 must not close a cycle, which the
parents would then follow, and a domain without `order()` keeps the first
parent of the least $g$, as before. `HDAStar` ([Chapter
9](09-hash-distributed.md#ch-9)) makes the same choice on the owner of $v$, when
the message of $(u, v)$ arrives, and `FarmAStar`
([§8.7](08-shared-memory.md#sec-8-7)) on its master (since the next release). Since the next release, the OPEN lists by default of `AStar`
and `BatchAStar` (and the automatic one of `astar()`) on an `OrderedDomain` are
the heap `OrderedOpenList` of [`OpenList.h`][OpenList.h], whose ties of $f$
and $g$ go to the smaller `order()` (with the keys rounded of
`QuantizedOpenList` for real costs in `AStar`), so that the order of the
expansions depends on the states and not on the order in which the domain
gives the successors; a domain without `order()` keeps its lists, with the same
nodes and the same counts.

<a id="cor-2-37"></a>**Corollary 2.37** (The canonical path). Under the
hypotheses of [Proposition 2.36](#prop-2-36), let the domain be an
`OrderedDomain`, no goal be an inner node of a path of least cost, and $C^* <
U$. Then the path returned by the exhaustive `AStar`, and by the exhaustive
`BatchAStar` for any $K$, is the canonical one, i.e., the path from $s_0$ to the
goal of least order among those of cost $C^*$ in which the predecessor of each
node $v$ is the one of least order among the states $u$ with $g^*(u) + c(u, v)
= g^*(v)$; it does not depend on the order of the expansions.

*Proof.* Let $v$ be a node of the canonical path and $u$ a predecessor with
$g^*(u) + c(u, v) = g^*(v)$. By consistency $g^*(u) + h(u) \le g^*(v) + h(v) \le
C^* \le L_\infty$, and by [Proposition 2.36](#prop-2-36) (i) $u$ is expanded
with $g(u) = g^*(u)$, while $g(v)$ never goes below $g^*(v)$ ([Lemma
2.6](02-best-first.md#lem-2-6)). Hence, the last time that $g(v)$ decreases it
reaches $g^*(v)$, and every such $u$ is compared with the parent of $v$ at its
expansion, before or after that time: the parent left is the $u$ of least
order. The goals of cost $C^*$ are all selected by (i), and the one of least
order is kept. $\square$

### The budget and the worker

A `BudgetDomain` takes, in its variant of `for_each_successor`, the budget $b =
L - g(s)$ of the expansion of $s$, on $c(s, t) + h(t)$, i.e., on $f(t) - g(s)$:
it may skip a successor $t$ of $c(s, t) + h(t) > b$, strictly, and stop early
the work that would produce only such successors, but it must give every
successor within the budget. The budget is infinite (the largest value of the
cost type) unless the search is exhaustive and $B$ is finite, and with real
costs it is widened by the slack of $L$. The successors skipped are exactly
those that Algorithm 2.8 would store without their entry, since $L$ only
decreases; such a successor that a cheaper path reaches later is generated by
that path, and therefore the expansions of the search, in their order, are
those without the budget. A `WorkerDomain` takes in its variant the index $w$
of the worker that expands $s$: 0 in the sequential searches, and in $[0, p)$
in a search of $p$ workers, two calls with the same index never overlapping, so
that the domain can keep a scratch space per worker. Also, no state is expanded
by two workers at once in `AStar`, `BatchAStar` (whose batch holds each node
once) and `FarmAStar`, whose master, since the next release, puts aside a node
reopened by a cheaper path while its expansion is out at a worker, and sends
it again only when that task is back; and neither in `HDAStar` when `outsource`
is 0 and the distribution gives each state one owner, since only the owner of a
state expands it. With `outsource` above 0 the owner may expand again, reached
by a cheaper path, a node that it has lent and that the borrower is still
expanding, and the other parallel searches make no such promise; a domain that
keeps data per state must then protect it. `AStar`, `BatchAStar`,
`HDAStar`, SafePBNF, SPA$^*$, TDS, PA*SE and the parallel greedy searches pass
it, and so do the farm, MQA$^*$, PSDD and BFPSDD since the next release; a
domain with both variants and also the joint one, a `WorkerBudgetDomain`, gets
both, and one without the joint variant gets the worker only. The variants are
called by the function template `for_each_child` with the worker and the
budget, for a domain that is not an `OperatorDomain` and whose pruning
([§16.3](16-planning.md#sec-16-3)) does not apply to $s$; otherwise the search
expands as before.

### The dominance

A `DominatingDomain` lists, by `dominators( s , out )`, the states that may
dominate $s$, in an order that depends on $s$ alone. When `AStar` selects $s$
at line 5 (and `BatchAStar` when it takes $s$ from OPEN into a batch), the
candidates are looked up in CLOSED in that order, and $s$ is dropped (closed and
not expanded, counted in `dominated` of `SearchStats`) if one of them is stored
with a $g$ not larger than $g(s)$ and has not been dropped itself; a candidate
equal to $s$ is ignored. The relation is the contract of the domain, as that of
a `TreeOperatorDomain` ([§1.5](01-introduction.md#sec-1-5)), and the next
proposition gives a condition under which it is sound. The sequential B&B of
[Chapter 13](13-branch-and-bound.md#ch-13) has the same notion on its nodes
(`DominatingBranchAndBound`), which it groups by a key and compares in pairs,
since a B&B has no CLOSED in which to look a state up.

<a id="prop-2-38"></a>**Proposition 2.38** (The dominance keeps the
optimality). Let $h$ be admissible, let a rank $r$ of the states grow strictly
along every edge, and let each candidate $a$ of each state $s$ have $r(a) =
r(s)$ and $h^*(a) \le h^*(s)$, which holds if every path from $s$ to a goal has
a counterpart from $a$ to a goal of no larger cost. Then A$^*$ with the
dominance returns a path of cost $C^*$ whenever a goal is reachable, and so does
the exhaustive A$^*$ when $C^* < U$.

*Proof.* We first show that each dropped node $s$ has, at any time, a node $b$
that is stored, not dropped, of rank $r(s)$, with $g(b) \le g(s)$ and $h^*(b)
\le h^*(s)$. When $s$ is dropped, its candidate $a$ has these properties; if
later $a$ is dropped, by the candidate $a'$, then $a'$ has them for $a$, and
hence for $s$, since the three relations compose; a decrease of $g(b)$ keeps
them, and $s$ stops being dropped only if a cheaper path reopens it. Now, as
long as the search has not selected a goal of cost $C^*$, let $x$ be a stored
node, not dropped, with $g(x) + h^*(x) = C^*$, of largest rank (the root, with
$g = 0$, is one such node unless it is dropped, in which case its $b$ is). If
$x$ were closed, i.e., expanded with its current $g$, the successor $y$ of $x$
on a path of least cost from $x$ to a goal would have been generated with $g(y)
\le g(x) + c(x, y)$, whence $g(y) + h^*(y) = C^*$ and $r(y) > r(x)$; then $y$,
if not dropped, or its node $b$, if dropped, would contradict the choice of $x$.
Hence $x$ is not closed, and it has in OPEN a live entry of key $g(x) + h(x) \le
C^*$ (an entry withheld by Algorithm 2.8 has key larger than $L \ge C^*$).
Therefore, the search neither empties OPEN nor selects a goal of cost larger
than $C^*$ before one of cost $C^*$, nor, when exhaustive, ends at line 4 with
$C^* \le L$. $\square$

The rank is what excludes a dominator from the paths of $s$ to the goals: on a
domain where $a$ dominates $s$ and an edge of cost 0 leads from $a$ to $s$, the
two would be dropped in turn and the goal lost. The layered graphs, whose rank
is the depth, and the graphs whose states carry a strictly increasing time or a
resource consumed at every move, are the typical cases. The dominance and the
canonical parent are independent, and a domain with both gets a path of cost
$C^*$ that need not be the canonical one, since a dropped state is no longer a
parent.

### The batches on an Executor

`BatchAStar` ([§6.7](06-bounded-suboptimal.md#sec-6-7)) takes an `Executor` of
ADS by `set_executor( ex )`, and the function `batch_astar( domain , options ,
ex )` passes it; the executor belongs to the caller, and it can serve any
number of searches, none of which starts a thread. With $p$ the
`concurrency()` of the executor, i.e., the caller and $p - 1$ threads, the
successors of the nodes of a batch that are not goals are generated at once by
at most $p$ workers, each with its index in $[0, p)$; then, in the order of the
batch, the goals are recorded and the successors merged into CLOSED, a node
whose $g$, operator or budget an earlier node of the same batch has changed
being generated again. The merge is therefore that of the search that generates
the successors one node after the other, whatever $p$: the path, $z$ and the
counters are those of the search without the executor, which is the search of
[§6.7](06-bounded-suboptimal.md#sec-6-7) when the executor is null. Of course,
the domain must allow concurrent calls of its expansion, one per worker index,
and a pruning that adapts to the states it has seen (the switch-off of
[§16.3](16-planning.md#sec-16-3)) may decide differently with $p$.

### The parallel searches

Since the next release, `HDAStar` ([Chapter 9](09-hash-distributed.md#ch-9))
and `FarmAStar` ([§8.7](08-shared-memory.md#sec-8-7)) take the exhaustive
termination, the budget and the index of the worker, the farm both when it is
asynchronous and when it runs by the synchronous rounds of KBFS
([§12.3](12-more-parallel-schemes.md#sec-12-3)). On an `OrderedDomain` they
also keep the canonical parent and, among the goals of cost $z$, the one of
smaller order. In HDA$^*$ each worker computes $L$ again from the value of $z$
that it reads in the shared incumbent, and it tests $f \le L$ where Algorithm
9.1 tests $f < z$ (at the selection, at the generation and at the insertion).
In the farm only the master holds $z$ and $L$, and each node that it sends to a
worker carries the budget $L - g$ of that moment. Since the next release, with
`goal_at_generation` the three searches lower $z$ when they generate a goal
within $L$ (of $h = 0$), and not only when they select one, so that $L$ and the
budgets tighten as soon as a goal is generated. `BatchAStar` tests the goals
when it merges the successors of a batch, in the order of the batch, which
keeps its search the same for every $p$. In HDA$^*$ the worker that generates
the goal lowers the shared incumbent by a compare and swap that never raises
it (on a `DeferredDomain`, the owner, which computes $h$); in the asynchronous
farm $z$ becomes an atomic value shared by the master and the workers, lowered
in the same way by the worker that generates the goal, which also takes the
budget of each node of its task down to that of the $L$ it reads, while the
master computes $L$ again at each task back; in the rounds of KBFS the master
tests the goals when it inserts the successors, in the order of the tasks, so
that each round stays the same search at every run. In all of them a goal is
recorded only when it is selected, and compared with the $g$ of the goal
recorded before, which may now be above $z$. Since $z$ never increases, a value
of $L$ read late is at least the current one, and a worker that uses it keeps
(or expands) more nodes, never fewer; we now show that this is all the
termination needs, i.e., that the condition of
[§8.3](08-shared-memory.md#sec-8-3) still holds with $f \le L$ in place of $f
< z$.

<a id="prop-2-39"></a>**Proposition 2.39** (The exhaustive termination of
the parallel searches). Let $h$ be consistent, let the exhaustive `HDAStar`
or `FarmAStar` end without the node limit, on any number of workers, and let
$L_\infty$ be the value of $L$ computed from the final $z$. Then the claims
of [Proposition 2.36](#prop-2-36) hold, (i) in the form that each node $v$
with $g^*(v) + h(v) \le L_\infty$, reached from $s_0$ by a path of least cost
whose inner nodes are not goals, is expanded (at least once) with $g(v) =
g^*(v)$.

*Proof.* Each value of $L$ used by a worker, or by the master, is computed from
a value that $z$ has had, and $z$ only decreases; hence, each such value is at
least $L_\infty$, and a node pruned, or left in OPEN, because its $f$ exceeds
the $L$ of that moment has $f > L_\infty$. The search ends when no worker has
in OPEN a node of $f \le L$, for the $L$ it has read, and no node is in
transit: in HDA$^*$ this is the condition that the mailbox detects
([§9.3](09-hash-distributed.md#sec-9-3)), since a worker becomes passive only
when its OPEN holds no such node and a message makes it active again, and in
the farm it is the test of line 5 of Algorithm 8.6, which is exact since the
master alone changes OPEN and CLOSED and, with `goal_at_generation`, no worker
changes $z$ while no task is out. Let $P$ be a path of least cost from
$s_0$ to $v$ whose inner nodes are not goals, and suppose that some node of $P$
is never expanded with $g = g^*$; let $u$ be the first one, and $t$ its
predecessor on $P$ ($u \ne s_0$, which is inserted with $g = 0$ and, by
consistency, $h(s_0) \le g^*(v) + h(v) \le L_\infty$). Then $t$, which is not a
goal, is expanded with $g^*(t)$, and $u$ is generated with $g = g^*(u)$ and, by
consistency, $f \le g^*(v) + h(v) \le L_\infty$; it is therefore pruned neither
at its generation nor at its insertion, and it enters the OPEN list of its
owner (of the master) with $g^*(u)$ unless it is already closed with that
value. In both cases $u$ is expanded with $g^*(u)$, since otherwise an entry of
$f \le L_\infty$ would be left at the end, which contradicts the choice of $u$.
The claims (ii) and (iii) follow from (i) as in the proof of [Proposition
2.36](#prop-2-36), whose argument on $z$ and $U$ does not depend on the order
of the expansions. With `goal_at_generation`, $z$ is also lowered to the cost
$g$ of a path generated into a goal $t$ with $f = g \le L$; the final value
$z_\infty$ is then the cost of such a path or of a goal selected, and in the
first case the node of $t$ with $g = z_\infty$, of $f = z_\infty \le
L_\infty$, is pruned at no time, reaches the OPEN list of its owner (of the
master) unless $t$ is already stored with a $g$ not larger, and is selected,
since otherwise an entry of $f \le L_\infty$ would be left at the end. Hence,
a goal of cost $z_\infty$ is recorded, and the argument of (ii) applies to it.
$\square$

<a id="cor-2-40"></a>**Corollary 2.40** (The canonical path of the parallel
searches). Under the hypotheses of [Corollary 2.37](#cor-2-37), the
exhaustive `HDAStar` and `FarmAStar` return the canonical path, whatever the
number of the workers and the order in which they run.

*Proof.* Let $v$ be a node of the canonical path and $u$ a predecessor with
$g^*(u) + c(u, v) = g^*(v)$. By [Proposition 2.39](#prop-2-39) (i), $u$ is
expanded with $g^*(u)$, and the node of $v$ with $g^*(v)$ and the parent $u$
reaches the owner of $v$ (the master), which alone writes the node of $v$
and handles its messages one at a time. Since $g(v)$ never goes below
$g^*(v)$, the first such message to arrive sets $g(v) = g^*(v)$, unless $g(v)$
already has that value, and each later one is compared with the parent of
$v$; a message of a larger $g$ changes nothing, and the parent that a message
of $g(v) = g^*(v)$ brings is itself a predecessor of this kind, since $g(u')
\ge g^*(u')$ and $g^*(u') + c(u', v) \ge g^*(v)$. Hence, the parent left is
the predecessor of least order. The goals of cost $C^*$ are all selected, by
(i), and the one of least order is kept, under the lock of the goal in
HDA$^*$ and by the master in the farm. $\square$

We can now say what each parallel search guarantees. All of them return a path
of cost $C^*$, whatever the number $p$ of their workers and their schedule
(with $h$ admissible, and consistent for the exhaustive termination).
`BatchAStar` returns the path, $z$ and the counters of the sequential search
for every $p$ (see the batches above). The exhaustive `HDAStar` and `FarmAStar`
return the canonical path on an `OrderedDomain` (Corollary 2.40); however,
their counters (the expansions, the nodes generated and stored, the messages)
usually change from run to run, since the order of the expansions does. Without
the exhaustive termination they stop at the first proof that $z$ is optimal,
and their path is one of the paths of cost $C^*$, possibly a different one at
each run. The rounds of KBFS are the same search at every run for a given $p$,
counters included, since the master inserts the successors of a round in the
order in which it sent the tasks; they change with $p$, which fixes the number
$K$ of the nodes of a round ($\mathrm{batch}$ times the number of the workers).
Finally, `SPAStar`, `MQAStar`, `MultiAStar`, `SafePBNF`, PSDD, BFPSDD, `PASE`
and `EPASE` (at their default options) return a path of cost $C^*$, possibly a
different one at each run, with counters that may change from run to run, and
they do not take the exhaustive termination.

### The proving mode

A caller that already holds a path of cost $U$, e.g., one found by a greedy
search (see the portfolio below), needs from an optimal search either a
cheaper path or the proof that there is none, and nothing of the last layer of
$f = U$, which the exhaustive termination expands. Since the next release, the
option `bound_mode` of `SearchOptions` set to `BoundMode::prove` (the default,
`BoundMode::enumerate`, is the exhaustive termination above) gives
`upper_bound` this meaning, and `AStar`, `BatchAStar`, `HDAStar` and
`FarmAStar` then prune every node whose $f$ reaches $U$. A value $x$ reaches
$U$ when it is not cheaper than $U$ in the sense of
[§2.8](02-best-first.md#sec-2-8), i.e., when $x \ge U'$, with $U' = U - \tau
\max\{1, |U|\}$ for real costs, $\tau$ being `cost_tolerance`, and $U' =
\lceil U \rceil$ for integer ones (`TieGapLimit::cuts()` in
[`AStar.h`][AStar.h]). The search is not exhaustive, and the tie gaps, which
belong to the exhaustive termination, are refused (the constructors throw
`std::invalid_argument`); an infinite $U$ prunes nothing, and the search is
then that of the default options, counters included. Algorithm 2.2 changes as
follows.

**Algorithm 2.9** (A$^*$ in the proving mode).

```text
 3  OPEN ← {(f(s₀), g(s₀), s₀)} only if h(s₀) < U'
11     if g' ≥ U', or h(v) is known and g' + h(v) ≥ U', then continue
13,16  push (g' + h(v), g', v) in OPEN only if g' + h(v) < U'
17  if U < ∞ then return "bound optimal", of cost U;  return unsolvable
```

Line 11 drops a successor before it is looked up in CLOSED, so that it takes
no memory. On a `DeferredDomain` the test of $g'$ alone comes before $h(v)$ is
computed, and a node of $g' + h(v) \ge U'$ is stored without its entry (and
pushed if a cheaper path brings it below $U'$), as is, with the lazy A$^*$ of
[§2.3](02-best-first.md#sec-2-3), a node whose heuristic computed at its
selection gives $f \ge U'$; hence, no heuristic is computed for a state of $g
\ge U'$. A goal selected ends the search as in Algorithm 2.2, and its path is
cheaper than $U'$; with no goal, line 17 returns the status `bound_optimal`,
an empty path (the caller has its own) and `cost` and `bound` equal to $U$,
rounded up with integer costs. In `HDAStar` and `FarmAStar` the incumbent $z$
starts at $U'$ instead of $\infty$, so that their tests $f < z$ (Algorithm 9.1
and Algorithm 8.6) are those of lines 13 and 16, and `BatchAStar` starts with
$z = U'$ at line 2 of its algorithm, dropping at line 8 the successors of $g'
\ge U'$; a `BudgetDomain` receives the budget $L - g(u)$ of $L = \min\{U,
z\}$. `AStar` takes a weight $w > 1$ as well: it prunes by $g + h$ and orders
OPEN by $g + wh$, so that its path is cheaper than $U'$ and costs at most
$wC^*$, and it refuses the duplicate dropping, since a closed node that is not
reopened may hide a path cheaper than $U'$; the other three take the weight 1
only.

<a id="prop-2-41"></a>**Proposition 2.41** (The proving mode). Let $h$ be
admissible, let $U$ be finite, and let `AStar` (with the weight 1),
`BatchAStar`, `HDAStar` or `FarmAStar` in the proving mode end without the
node limit. (i) If it returns a path, the path is optimal and $C^* < U'$.
(ii) If it returns `bound_optimal`, then $C^* \ge U'$, so that a path of cost
$U$ is optimal up to the slack of the real costs. (iii) No node $v$ of
$g^*(v) + h(v) \ge U'$ is expanded, and if $h$ is consistent every node $v$
of $g^*(v) + h(v) < \min\{U', C^*\}$ is expanded.

*Proof.* Let $P$ be a path from $s_0$ to a goal of cost $C < U'$. As long as
the search runs and no goal of $P$ is selected, OPEN (of some worker, or a
message in transit, in the parallel searches) holds a node $v$ of $P$ whose
$g(v)$ is not above the cost $g_P(v)$ of the prefix of $P$ up to $v$
([Lemma 2.7](02-best-first.md#lem-2-7)), and $g(v) + h(v) \le g_P(v) +
h^*(v) \le C < U'$ since $h$ is admissible; hence, neither line 11 nor lines
13 and 16 withhold its entry, and the search cannot end with its OPEN lists
empty, which is (ii) by contraposition. For (i), a goal $t$ is selected only
with $g(t) = f(t) < U'$, and if a path cheaper than $U'$ exists the argument
above, applied to an optimal path, gives a node of key at most $C^*$ in OPEN
whenever a goal is selected, whence $g(t) \le C^*$ in `AStar` as in the proof
of [Theorem 2.9](02-best-first.md#thm-2-9), and in the other three by their
stopping criterion ([Theorem 8.6](08-shared-memory.md#thm-8-6)), whose proof
uses only that every entry pruned or left in OPEN has $f \ge z$, which holds
with the initial value $z = U'$. For (iii), a
node is expanded only with $g + h < U'$ and $g \ge g^*$, and with a consistent
$h$ the nodes of a path of least cost to $v$ have $g^* + h \le g^*(v) + h(v) <
U'$, so that the argument of (i) of [Proposition 2.36](#prop-2-36) holds with
$U'$ in place of $L$ for as long as no goal is selected, i.e., for every $v$
of $g^*(v) + h(v) < C^*$. $\square$

We remark that `bound_optimal` says only that no path is cheaper than $U$; the
search does not see the path of the caller, and a $U$ below $C^*$ is reported
in the same way, which is why the status leaves the path empty. With a
consistent $h$ the proving mode therefore expands exactly the nodes of $f <
U'$ when $U \le C^*$, i.e., at most the nodes of $f < C^*$, which every A$^*$
expands, and none of the last layer
$f = C^*$, which on the planning tasks of [Chapter 16](16-planning.md#ch-16)
may hold most of the expansions; if $h(s_0) \ge U'$ the search expands nothing.
The parallel searches keep their guarantees: the path or the status is the
same at every run, and `BatchAStar` makes the search without the executor for
every $p$.

### A portfolio of searches

The proving mode is meant to follow a search that finds a path quickly, and
[`PortfolioSearch.h`][PortfolioSearch.h] (since the next release) runs such
a sequence: the class template `PortfolioSearch< State , Cost >` takes a list
of *steps*, each a search of a *view* of the same graph, i.e., of a `Domain`
with the same states, costs and goals but possibly another heuristic or other
concepts (e.g., a cheap heuristic for a greedy step and a deferred one for
A$^*$), and it gives each step the cost $U$ of the best path found by those
before it. A step is a `PortfolioStep`, i.e., a name, a function that runs
the search given $U$, a time limit in seconds and a flag of the caller that
stops it, a flag `optimal` and the seconds `seconds` of the step (0 for no
limit); the three functions

```cpp
template< Domain V >
[[nodiscard]] PortfolioStep< state_t< V > , cost_t< V > > greedy_step(
 const V & v , const GreedyOptions & o , std::string name = "greedy" );
template< Domain V >
[[nodiscard]] PortfolioStep< state_t< V > , cost_t< V > > iterated_step(
 const V & v , const IteratedOptions & o , std::string name = "iterated" );
template< Domain V , ADS::WorkerExecutor Executor = ADS::ThreadPool >
[[nodiscard]] PortfolioStep< state_t< V > , cost_t< V > > scheme_step(
 AStarScheme s , const V & v , const ParallelOptions & o = {} ,
 Executor * ex = nullptr );
```

build a step from the options of a `GreedySearch` (GBFS, or the weighted A$^*$
of a finite weight), of an `IteratedSearch` ([§2.14](#sec-2-14)) or of a
scheme ([`run_astar_scheme()`][AStarScheme.h]), the view $v$ having to
outlive the search. The first two lower their `bound` to $U$ (that of
`IteratedOptions`, the cost of a path known before the first phase, is
infinite by default), so that they return a cheaper path or none; the third
sets `bound_mode` to `BoundMode::prove` and lowers `upper_bound` to $U$, and
it is optimal if its weight is 1. `scheme_step()` throws
`std::invalid_argument` for a scheme without the proving mode, for a tie gap
and for the options that the scheme refuses, and `iterated_step()` for
options without phases or without `pass_bound`. Each step keeps its own node
limit, and runs within the smaller of its `seconds` and of the time left of
the limit of the portfolio, if any, which the three functions give to the
search as its `time_limit` (lowering that of the options); a step that ends
at its time limit is followed by the next one, with the $U$ held, as one that
ends at its node limit, and no step starts once the time of the portfolio is
out or the flag of `set_stop()` is set (since the next release). The class is

```cpp
template< class State , class Cost >
class PortfolioSearch {
 public:
 struct Outcome {
  Status status;
  Cost cost;
  SearchStats stats;
  };
 explicit PortfolioSearch( std::vector< PortfolioStep< State , Cost > > steps ,
                           double upper_bound = infinity ,
                           double time_limit = 0 );
 void set_stop( const std::atomic< bool > * stop ) noexcept;
 [[nodiscard]] Solution< State , Cost > solve( void );
 [[nodiscard]] const std::vector< Outcome > & outcomes( void ) const noexcept;
 };
```

whose constructor takes the steps, the cost of a path that the caller
already holds (infinite if none) and the seconds of all the steps (0 for no
limit), and throws `std::invalid_argument` if there
is no step or a step has no search. The pseudocode of the header is the
following.

**Algorithm 2.10** (A portfolio of searches).

```text
 1  procedure PORTFOLIO(steps, U)
 2     best ← none
 3     for each step S do
 4        x ← the outcome of S given U
 5        if x is a path cheaper than U then U ← cost(x);  best ← x
 6        if x proves that no path is cheaper than U, or S is optimal
            and x is a path or no path exists, then stop: best is
            optimal
 7     return best
```

Then `solve()` returns the cheapest path with the status `solved`, and with
`bound` equal to its cost if a step proved it optimal (0 otherwise); with no
path, the status is `bound_optimal` if a step proved that no path is cheaper
than the $U$ given to the constructor, `unsolvable` if an optimal step proved
that no path exists or no step hit its node limit or its time limit, and
otherwise the status of the last step that did, `node_limit` or
`time_limit`. The counters are summed over the steps (`add_counters()` in
[`Solution.h`][Solution.h], which `IteratedSearch` uses as well), and
`outcomes()` gives the status, the cost and the counters of each step run by
the last `solve()`. By (i) and (ii) of [Proposition 2.41](#prop-2-41), a
portfolio whose last step is an optimal scheme step that ends without its
node limit returns an optimal path, or none if no path exists, and the
scheme expands no node of $f \ge U'$, $U$ being the cost of the best path of
the steps before it. A typical portfolio is thus

```cpp
PortfolioSearch< state_t< D > , cost_t< D > > p( {
 greedy_step( d , GreedyOptions() ) ,
 scheme_step( AStarScheme::astar , d ) } );
```

i.e., GBFS and then A$^*$ in the proving mode, whose last layer the path of
GBFS removes when it is optimal.

### The searches by name

The optimal best-first searches of a `Domain` can be chosen at run time by a
value of the enumeration `AStarScheme`, or by its name, read, e.g., from a file
of parameters ([`AStarScheme.h`][AStarScheme.h], since the next release), as
the B&B of [Chapter 13](13-branch-and-bound.md#ch-13) by `BBScheme`. The
enumeration is

```cpp
--8<-- "snippets/astar-scheme-sig-scheme.cpp"
```

and its names are those of the enumerators, in the array
`astar_scheme_names`. The additions of this section that each scheme takes
are the features of the enumeration `AStarFeature`, named in
`astar_feature_names`,

```cpp
--8<-- "snippets/astar-scheme-sig-feature.cpp"
```

where *ordered* means that, on an `OrderedDomain`, the exhaustive search
returns the canonical path whatever the schedule of its workers ([Corollary
2.37](#cor-2-37) and [Corollary 2.40](#cor-2-40)), *exhaustive* that the
scheme takes the options `tie_gap_abs`, `tie_gap_rel` and `upper_bound`,
*generation* that its exhaustive search lowers $z$ when it generates a goal,
with `goal_at_generation` (see the parallel searches above),
*budget*, *dominance* and *worker* that it passes the budget, drops the
dominated states and passes the index of the worker, *executor* that it runs on
an `Executor` of the caller, *reusable* that its repeated searches run on
the structures that it keeps (`AStar::search()`), and *prove* that it takes
the proving mode (since the next release). The constexpr function
`astar_scheme_supports( s , f )` reads the following table, in which the
mark is that of a feature that the scheme takes.

| scheme | class | ordered | exhaustive | generation | budget | dominance | worker | executor | reusable | prove |
|---|---|---|---|---|---|---|---|---|---|---|
| `astar` | `AStar` | yes | yes | yes | yes | yes | yes | | yes | yes |
| `batch` | `BatchAStar` | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| `hda` | `HDAStar` | yes | yes | yes | yes | | yes | yes | | yes |
| `farm` | `FarmAStar` | yes | yes | yes | yes | | yes | yes | | yes |
| `kbfs` | `FarmAStar`, `synchronous` | yes | yes | yes | yes | | yes | yes | | yes |
| `spastar` | `SPAStar` | | | | | | yes | yes | | |
| `mqastar` | `MQAStar` | | | | | | yes | yes | | |
| `multiastar` | `MultiAStar` | | | | | | | yes | | |
| `safepbnf` | `SafePBNF` | | | | | | yes | yes | | |
| `psdd` | `PSDD` | | | | | | yes | yes | | |
| `bfpsdd` | `BFPSDD` | | | | | | yes | yes | | |
| `pase` | `PASE` | | | | | | yes | yes | | |
| `epase` | `EPASE` | | | | | | | yes | | |

The dominance needs a lookup of the candidates in a CLOSED list that holds
them, which only the sequential searches have, and the workers of
`MultiAStar` and `EPASE` expand through views of the domain (a random order of
the successors, the edges one at a time) that do not take the index. The
schemes `safepbnf`, `psdd` and `bfpsdd` need an `NBlockDomain`, `pase` a
`PairwiseDomain`, and `epase` a `PairwiseDomain` that is an `EdgeDomain`; the
constexpr function `astar_scheme_runs_on< D >( s )` is true when `D` has what
the scheme `s` needs. The functions
are declared as follows (without their bodies; the template head of
`astar_scheme_runs_on()` has the domain type `D`, and that of
`run_astar_scheme()` has also, as its second parameter, the executor, by
default `ADS::ThreadPool`):

```cpp
[[nodiscard]] inline std::string_view astar_scheme_name( AStarScheme s );
[[nodiscard]] inline std::string_view astar_feature_name( AStarFeature f );
[[nodiscard]] inline AStarScheme astar_scheme( std::string_view name );
[[nodiscard]] constexpr bool astar_scheme_supports( AStarScheme s ,
                                                    AStarFeature f );
[[nodiscard]] constexpr bool astar_scheme_runs_on( AStarScheme s );
[[nodiscard]] Solution< state_t< D > , cost_t< D > > run_astar_scheme(
 AStarScheme s , const D & domain , const ParallelOptions & o = {} ,
 Executor * ex = nullptr );
template< Domain D , ADS::WorkerExecutor Executor = ADS::ThreadPool >
class AStarSchemeSearch {
 public:
  AStarSchemeSearch( AStarScheme s , const D & domain ,
                     const ParallelOptions & o = {} ,
                     Executor * ex = nullptr );
  void set_domain( const D & domain );
  void set_options( const ParallelOptions & o );
  [[nodiscard]] AStarScheme scheme( void ) const noexcept;
  [[nodiscard]] Solution< state_t< D > , cost_t< D > > search( void );
  void reset( void );
  };
```

`astar_scheme()` throws `std::invalid_argument` for an unknown name, with the
list of the names in its message. The options of `run_astar_scheme()` are those
of the parallel searches ([§8.1](08-shared-memory.md#sec-8-1)), whose `threads`
$p$ counts the threads of the search with the caller among them, as for the
executors of ADS (0 is 1): the workers of `hda`, `spastar`, `mqastar`,
`multiastar`, `safepbnf`, `psdd`, `bfpsdd`, `pase` and `epase` are $p$, the
farms have a master and $p - 1$ workers (one at least, and therefore 2 threads
for $p = 1$), `batch` expands the nodes of a batch of `batch` nodes on the
threads of `ex` or, without it and for $p > 1$, on an executor of $p$ threads
that it builds, and `astar` is sequential. An executor given must have at least
the threads that the scheme runs. The function throws `std::invalid_argument`,
naming the scheme and the feature, if the options ask a scheme for the
exhaustive termination or give it an executor and the scheme does not take that
feature, and if the scheme does not run on `D`; on the contrary, a concept of
the domain that the scheme does not use (an order, the candidate dominators, a
budget, the index of the worker) is not refused, since a domain may serve
several schemes, and whether it is used can only be read in the table.
`AStarSchemeSearch` makes the same checks in its constructor, and its
`search()` returns the `Solution` of `run_astar_scheme()`: for the reusable
schemes it keeps one `AStar` or `BatchAStar` and runs its `search()`, on the
structures of the last search, and for the others it runs a new search each
time. Its `set_options( o )` changes the options of the next searches, with the
checks of the constructor and the same exceptions, the object being left as it
was if they fail, and keeps the structures; `batch` without the executor of
the caller builds its own again when `threads` changes.

The searches of the library that are not in the enumeration are not optimal
best-first searches of a plain `Domain`, and they are used by their own
classes: the bounded-suboptimal and anytime searches, e.g., `FocalSearch`,
`PWAStar` and `AnytimeAStar` ([Chapter 6](06-bounded-suboptimal.md#ch-6)),
since their path is not optimal; the iterative-deepening ones, i.e.,
`IDAStar`, `ParallelIDAStar`, `TDS` and `IDPSDD`, which search depth-first or
by layers under a bound raised from one iteration to the next; the
bidirectional searches ([Chapter 7](07-bidirectional.md#ch-7)), which need
the reverse domain; the multi-objective, real-time and incremental searches,
whose result is not a single path of a static graph; the searches on the
disk and over MPI, which need a `DiskDomain` or a communicator; and the
builders of abstractions and of pattern databases.

The test `exhaustive` builds a layered graph of 6 layers of 8 states with many
paths of least cost, whose states 2k and 2k + 1 of a layer are twins, with the
same edges at the same costs, and counts the subproblems that its expansions
solve. On 4 seeds it checks that the exhaustive `AStar`, with the ties of $f$
broken towards the larger or the smaller $g$, and `BatchAStar` with $K = 1$, 3
and 16 return the canonical path computed by a dynamic program, that `AStar`
expands exactly the states of $g^* + h \le C^* + \epsilon$ for $\epsilon =
0.5$, 1 and 2, and with $\epsilon_r = 0.2$, and that an upper bound $U = C^*
- 1$, $C^*$ and $C^* + 1$ gives `bound_held`, `bound_held` and the canonical
path. It also checks that the budget never solves more subproblems, with the
same path (and in `AStar` the same expansions), and solves fewer on some seed in
`BatchAStar` and on every seed in `AStar`, that the twins as dominators give the optimum
with fewer expansions, in `AStar` and `BatchAStar`, exhaustive or not, that the
worker passed is 0 in `AStar` and below $p$ in `BatchAStar` and `HDAStar`, never
the same index twice at once, that `BatchAStar` on 1, 2, 4 and 8 threads returns
the path, the cost and the counters of the search without the executor, and that
one executor of 4 threads serves 1000 short searches with the results of the
sequential ones. The test `search-reuse` checks that one `AStar` object and its
`search()` give, on 1000 grids of sizes from 1 to 37 by 23 (one in 100 of 300 by
300 with $h = 0$, which grows CLOSED and the arena past their first capacity,
followed by small ones again), on 1000 instances of the 8-puzzle and on the
layered graphs above, exhaustive or not, with the budget, the dominance or the
worker, the path, the bound and all the counters of a new object, bytes
included; and that one `BatchAStar` with one executor of 4 threads does the
same on 1000 layered graphs. The test `astar-scheme` runs every scheme on the
same layered graphs, given also nblocks (the layers), a pairwise heuristic
and the edges one at a time, and checks the table against what the searches
do: each scheme returns a path of cost $C^*$ on 1 and 4 threads; each
exhaustive one, on 1, 2, 4 and 8 threads and for $\epsilon = 0.5$, 1 and 2,
expands every state of $g^* + h \le C^* + \epsilon$ but the goal and returns
the canonical path if it is ordered, and ends with `bound_held` for $U =
C^* - 1$ and $C^*$; each scheme with the budget leaves successors beyond it
unsolved, with the same path, and on 1 thread solves fewer subproblems per
expansion; the dominance drops states and the domain
gets an index below $p$, never the same twice at once, exactly in the
schemes that take them; an option or an executor that a scheme does not
take, an executor of too few threads, a scheme on a domain without the
concepts it needs and an unknown name are refused; the rounds of KBFS on 4
threads are the same search at every run; and one `AStarSchemeSearch` of
each reusable scheme gives, on 1000 layered graphs, exhaustive or not, the
results of new runs, `batch` on an executor of 4 threads. The test
`bound-prove` runs `astar`, `batch`, `hda`, `farm` and `kbfs` in the proving
mode on 1 and 4 threads, on grids of 12 by 9 cells of integer and of real
costs, with $U$ equal to $h(s_0)$, to $C^*$ and above it, and checks against
the distances of the algorithm of Dijkstra that the path is optimal or the
status `bound_optimal` with the cost $U$, that no state of $g^* + h \ge U'$
is expanded, that every state of $f$ below $U'$ by more than the slack is
expanded when the bound holds, that $h(s_0) \ge U$ expands nothing, and, on
the deferred grid, eager and lazy, that no state of $g^* \ge U'$ is
evaluated; it also checks that an infinite $U$ gives the counters of the
default options, that the weighted A$^*$ returns a path within $w C^*$, that
HDA$^*$ gives the same outcome at every run, and that the tie gaps, a weight
other than 1 in the three parallel searches, the duplicate dropping and the
schemes without the mode are refused. The test `exact-cheap` runs the lazy
A$^*$ and HDA$^*$ (on 1 and 4 threads) on a grid whose cheap heuristic is
exact on the last row and column, and checks that the path is optimal, that
no exact state is evaluated, that the counter `evaluated` is the sum of the
evaluations of the states but $s_0$, that A$^*$ expands every state of $f <
C^*$ and none above, with fewer evaluations than without the flag, and that
`DeadEndPruningDomain` forwards the flag. The test `portfolio` runs, on the
same grids, GBFS and the weighted A$^*$ of $w = 2$ followed by `astar`,
`batch`, `hda` and `farm` in the proving mode, GBFS followed by the lazy
A$^*$ on the deferred view of the grid, and an iterated search followed by
A$^*$, and checks that the path is optimal and proven, that the last step
returns `bound_optimal` if the first found an optimal path and a cheaper path
otherwise, and that the counters are summed; it also checks that a known $U
= C^*$ gives `bound_optimal`, that the node limit of the last step leaves
the path of the first unproven, that a weighted scheme step does not end the
portfolio, and that the schemes without the proving mode, a tie gap, an
iterated step without phases and a portfolio without steps are refused.

## 2.17 Benchmark {#sec-2-17}

In the benchmark of this chapter we run the sequential A$^*$ on the 100
instances of the 15-puzzle of Korf [[7]](Z-bibliography.md#ref-7), with the
Manhattan distance and the goal with the blank in the first cell, run by
[`tools/AStarBench`][AStarBench] from [`tools/bench/campaign.sh`][campaign.sh]
(its table A). Each instance is solved in a process of its own, pinned to one
core and to the memory of its node, first with the bucket queue, then with the
heap, and then with the bucket queue again; the second run of the bucket queue
is an A/A comparison, which measures the noise of the machine. When the
reference solver of Burns et al. [[4]](Z-bibliography.md#ref-4) is available to
the campaign, we run it on the same instances and add its row to the table.
Costs are integers and the search is exact, i.e., each instance is solved to
its optimal cost, which is known from [[7]](Z-bibliography.md#ref-7). We state
the machine and the compiler in the note of the table. The clock is the
`Stopwatch` started at the first line of the private method `run` that
`AStar::solve()` calls ([`AStar.h:851`][AStar.h:851]) and read before it
returns ([`AStar.h:923`][AStar.h:923]). Hence, it does not include the start
of the process, the reading of the instance and the construction of the domain;
nor does it include the release of CLOSED and of the arena of the nodes, which
happens when the local objects of `solve()` are destroyed, after the clock has
been read, while it includes their allocation.

**Table 2.1.** Sequential A$^*$ on the 100 instances of Korf: for each
search (the OPEN list, and the reference solver when present), the
instances solved, the seconds summed over the instances (each instance
the median of its repetitions), the nodes expanded summed over the
instances, and the millions of expansions per second, i.e., the ratio
of the last two.

--8<-- "tables/best-first-korf.md"

### The counts

Since the next release, the counts that a change of the library is measured
by, before and after it, are taken by [`tools/bench/counts.py`][counts.py] on
the battery files of `tools/bench/batteries`: a battery names a tool, one
instance (or a list of ids or of files, each run as an instance of its own)
and $n$ searches with their options (and, through `--params`, a file of
parameters, [§1.6](01-introduction.md#sec-1-6)), and marks some of them to be
run once more as their A/A rows. Each search runs in a process of its own,
alone and under `valgrind --tool=callgrind` (or `cachegrind`), with the
simulation of the caches and of the branches, and each run is a row of
`counts.csv` with the build (its type, the commits of PBeFS and of ADS, the
compiler and its flags, whether the tool was compiled with Google Highway,
whose absence makes the prefetches do nothing and which the report of
`counts.py` names), the mode of the transparent huge pages of the machine
and `GLIBC_TUNABLES` ([§3.7](03-data-structures.md#sec-3-7)), `prefetch`, the
peak resident set of the process (read by `getrusage`, as `/usr/bin/time -v`
reads it), the events of valgrind and the counters of `SearchStats` or
`BBStats` summed over the lines of the tool (the episodes of `lpaworld`, the
batches of `--changes`). These counts, unlike the times, do not depend on the
load of the machine: the instructions (with the loads, the stores and the
branches) and the counters of a search of one worker are the same in every run
of the same build, the addresses being fixed by `setarch -R`, so that the
report of `counts.py` requires that an A/A row and every repetition agree on
all of them. The simulated misses of the caches and of the branch predictors
are not required to agree: they depend on the state of the simulation when
the search enters the region counted, which the code outside it changes (the
printing of the times of the episodes of `lpaworld` moved the mispredictions
of LPA$^*$ by 3 in 4386), and they are given with the spread of their A/A
rows; so are all the counts of a search of several workers, which depend on
the schedule.

What the counts exclude is the following. Under callgrind, the instructions
of a search of one worker are counted in the region of `bench::measured()`
([`BenchMeasure.h`][BenchMeasure.h]), a function never inlined that
`tools/AStarBench` and `tools/BranchAndBoundBench` call around the search
(callgrind counts it alone by `--toggle-collect`); hence, they do not include
the start of the process, the reading of the instance, the construction of the
domain and of its tables (the pattern databases; the distribution that a
parallel search builds on a sample is inside the region), the changes that the benchmark applies to
an incremental search between two episodes (the `Changer` of `lpaworld`, which
costs several times the repair itself) together with the delivery of their
events, nor the A$^*$ from scratch that checks each episode; they include the
first search of an incremental run, and the release of the structures of the
search that happens before `solve()` returns. The search of several workers
is counted in its whole process, since the region is counted on the thread that
enters it, and so is a battery that says `region all` (the incremental B&B,
whose repairs and checking searches from the root alternate in one loop). The
counters of the library are those that the search itself writes, the same in
the run alone and under valgrind.

### The satisficing searches
We compare the satisficing searches on the 100 instances of the 15-puzzle of
Korf [[7]](Z-bibliography.md#ref-7), with the Manhattan distance as $h_0$, the
number of misplaced tiles as $h_1$, and the moves that lower the Manhattan
distance as the preferred successors, run by [`tools/AStarBench`][AStarBench]
with `--algo gbfs` (with the evaluations `--eval eager` and `--eval lazy` and
the queues of `--queues`), `ehc`, `lama`, `iw`, `siw` and `bfws`; these runs
are not yet a table of [`tools/bench/campaign.sh`][campaign.sh]. Each instance
is solved in a process of its own, pinned to one core, as in
[§2.17](#sec-2-17), and the clock is the `Stopwatch` of `solve()`, which does
not include the construction of the domain. Since the searches are not exact,
the table reports the costs of the paths with the work, and the comparison is
between costs and expansions, not only between times. Also, the iterated
searches are run to the end of their phases, i.e., until they prove their last
path optimal (Theorem 2.29), and their time is therefore not that of their
first path.

**Table 2.2.** The satisficing searches on the 100 instances of Korf:
for each search and its options, the instances solved, the costs of the
paths summed over the solved instances, their ratio to the sum of the
optimal costs, the expansions and the evaluations of the heuristic summed
over the instances, and the seconds summed over the instances (each the
median of its repetitions).

--8<-- "tables/best-first-greedy.md"

## 2.18 Notes and references {#sec-2-18}

A$^*$ and the proof of its admissibility are due to Hart, Nilsson and Raphael
[[9]](Z-bibliography.md#ref-9), who also stated the consistency assumption and,
under it, the optimality of A$^*$ in the number of expansions (their Theorem
2). The form of the algorithm with the reopening of the closed nodes, which the
library follows, is Algorithm 1 of the survey of Fukunaga et al.
[[1]](Z-bibliography.md#ref-1). The textbook of Edelkamp and Schrödl
[[10]](Z-bibliography.md#ref-10) treats in its chapters 2 and 3 the general
best-first search, the reopening and the worst cases of inconsistent
heuristics, and chapter 3 of Russell and Norvig
[[13]](Z-bibliography.md#ref-13) compares the uninformed searches; the textbook
of Nilsson [[8]](Z-bibliography.md#ref-8) treats the graph search and the
heuristic estimates in the same framework. The analysis of inconsistent
heuristics by Felner et al. [[31]](Z-bibliography.md#ref-31) shows that they
can be useful in practice, mostly in depth-first searches with the
bidirectional pathmax, which `IDAOptions::bpmx` gives to IDA$^*$
([§4.4](04-memory-bounded.md#sec-4-4)). The engineering of
a fast A$^*$ (the bucket queue, the ties broken in favor of the larger $g$, the
parent pruning by operator and the states stored in place) is studied by Burns
et al. [[4]](Z-bibliography.md#ref-4), whose implementation is the reference of
the benchmark. We make the same choices in the library, add the prefetch of the
lookups of CLOSED and the huge pages ([Chapter 3](03-data-structures.md#ch-3)),
and keep one node per state in an arena for the whole search. The parallel
searches of [Chapter 8](08-shared-memory.md#ch-8) and [Chapter
9](09-hash-distributed.md#ch-9) keep the structure of Algorithm 2.2 in each
worker.

### The satisficing searches
Greedy best-first search goes back to the Graph Traverser of Doran and Michie
[[96]](Z-bibliography.md#ref-96), and weighted A$^*$, with its bound $w C^*$,
to Pohl [[46]](Z-bibliography.md#ref-46). The OPEN lists of `GreedySearch` are
(essentially) those of the planners. The deferred evaluation and the preferred
operators with their boosting are due to Richter and Helmert
[[97]](Z-bibliography.md#ref-97), who compare them on the planning benchmarks;
the alternation of queues over several heuristics, the lexicographic
combination and the Pareto queues to Röger and Helmert
[[98]](Z-bibliography.md#ref-98), who find the alternation the best of the
combinations they compare; the type-based exploration to Xie et al.
[[99]](Z-bibliography.md#ref-99); and the epsilon-greedy selection to Valenzano
et al. [[100]](Z-bibliography.md#ref-100), who compare the knowledge-free
exploration with the enhancements that use knowledge of the problem. Enforced
hill-climbing and the helpful actions are those of the planner FF of Hoffmann
and Nebel [[101]](Z-bibliography.md#ref-101), the phases of `lama_phases` those
of LAMA as Richter and Westphal describe them
[[102]](Z-bibliography.md#ref-102), and the restarts with the values of the
heuristic kept are those of Restarting Weighted A$^*$ of Richter, Thayer and
Ruml [[103]](Z-bibliography.md#ref-103). The width, IW$(k)$ and SIW are due to
Lipovetzky and Geffner [[104]](Z-bibliography.md#ref-104), and BFWS to the same
authors [[105]](Z-bibliography.md#ref-105), while the high-water marks, the
benches and the characterization of the states that GBFS may expand are due to
Heusner, Keller and Helmert [[112]](Z-bibliography.md#ref-112).

As to where the library stands, we state the following facts from the code. The
searches run on any `Domain`, the planning tasks of [Chapter
16](16-planning.md#ch-16) among them, and the refinements of
[§1.5](01-introduction.md#sec-1-5) supply what the planners take from the
structure of a task (several heuristics, the preferred successors, the deferred
evaluation, the goal and relevant features). The planners of the papers use the
heuristics of the delete relaxation and of the landmarks, which on a `Domain`
are available only through the planning domain. The bound of [Proposition
2.25](#prop-2-25) on the lazy weighted search, which the papers do not state,
and the optimality of the iterated searches of [Theorem 2.29](#thm-2-29) are
proved here for the code. BFWS implements the variant $f_5$ of
[[105]](Z-bibliography.md#ref-105) with the relevant features of a
`RelevantFeatureDomain`, which no domain of the library provides, and without
the other variants of the paper; the parallel greedy searches, with the theory
of the BTS that they need, are those of [Chapter
12](12-more-parallel-schemes.md#ch-12).

## 2.19 Exercises {#sec-2-19}

**Exercise 2.1** (`ctest -R PBeFS.astar`). Run Algorithm 2.2 by hand
on the graph of [Figure 2.2](02-best-first.md#fig-2-2) with the ties
broken in favor of the smaller $g$, and then in an arbitrary order;
show that the cost returned is the same, as
[Theorem 2.9](02-best-first.md#thm-2-9) requires. The test checks that
both OPEN lists, which break the ties differently, return the optimal
cost on 200 states of the 8-puzzle and on instances of the 15-puzzle.

**Exercise 2.2** (`ctest -R PBeFS.reopen`). On the graph of
[Figure 2.7](02-best-first.md#fig-2-7), list the entries of OPEN after
each iteration of Algorithm 2.2 and count the expansions and the
reexpansions. Which inequality of Definition 2.2 does
$h = (0, 3, 0, 1, 0)$ violate? Find the largest consistent heuristic
that is not larger than $h^*$ on that graph, and show that with it no
node is reopened.

**Exercise 2.3** (`ctest -R PBeFS.grid`). Show that A$^*$ on a domain whose
heuristic is zero is the algorithm of Dijkstra, and that the wrapper `Blind` of
[`test/test.h:445`][test.h:445] gives it from any domain. On a grid with 4
moves of unit cost, compare the cells expanded with $h = 0$ and with the
Manhattan distance (cf. [Figure 2.6](02-best-first.md#fig-2-6)), and explain by
[Theorem 2.15](02-best-first.md#thm-2-15) why the second never expands a cell
that the first does not, but for the ties of the last layer.

**Exercise 2.4** (`ctest -R PBeFS.graph`). On the map of Romania of
Russell and Norvig [[13]](Z-bibliography.md#ref-13), with the
straight-line distance to Bucharest as the heuristic, run A$^*$ by hand
from Arad, and check that the path returned passes through Sibiu and
costs 418. Prove that the straight-line distance is consistent if the
length of each road is at least the distance between its ends.

**Exercise 2.5** (`ctest -R PBeFS.limits`). Show that a tree search
(Algorithm 2.1 without the lookups of line 10) may not terminate on a
finite graph with a reachable goal if some costs are zero, and that the
graph search of Algorithm 2.2 terminates on any finite graph
([Theorem 2.11](02-best-first.md#thm-2-11)). The test checks that
A$^*$ proves a grid split by a wall unsolvable, and that it stops at
the node limit.

**Exercise 2.6** (`ctest -R PBeFS.shift`). Let $h$ be consistent and
$\delta > 0$. (i) Is $h + \delta$ admissible? Does it satisfy the
inequality of Definition 2.2 on the edges? (ii) Show that A$^*$ with
$h' = h + \delta$ on all the states, goals included, selects the same
entries in the same order as with $h$, and returns an optimal path,
although $h'$ is not admissible. (iii) Show by an example that if $h$
is shifted on some states only, the path returned may not be optimal.
The test checks (ii) on 200 states of the 8-puzzle, comparing the
costs and the expansions with those of the Manhattan distance.

**Exercise 2.7** (`ctest -R PBeFS.weighted`). Let $h$ be admissible and
$w \ge 1$. Prove that A$^*$ with the priority $g + w\,h$ returns a path
of cost at most $w\,C^*$, following the proof of
[Lemma 2.8](02-best-first.md#lem-2-8) with the node $u'$ of the
invariant. The test runs `AStar` on a wrapper of the 8-puzzle whose
heuristic is twice the Manhattan distance, and checks the bound on 200
states.

**Exercise 2.8** (`ctest -R PBeFS.astar`). Give a graph and an admissible but
inconsistent heuristic on which $I > 0$ and `reexpanded` $> 0$, and compute the
four counters of [Proposition 2.18](02-best-first.md#prop-2-18) by hand; check
(i) of that proposition on them. Then show that a node limit $L = 5$ on a start
at least six moves from the goal of the 8-puzzle makes the search return
`node_limit` with between 5 and $\max(4, 1) + 4 = 8$ stored nodes ([Proposition
2.17](02-best-first.md#prop-2-17)). The test checks the edge cases of a start
that is a goal, a start one move away and the node limit of 5
(`check_astar_edges`, [`test/test.h:606`][test.h:606]).

**Exercise 2.9** (`ctest -R PBeFS.reopen`). Prove that the pointers
`parent` of A$^*$ never form a cycle even when nodes are reopened
([Lemma 2.10](02-best-first.md#lem-2-10)), and that the path returned
on the graph of [Figure 2.7](02-best-first.md#fig-2-7) is the path of
the tree from $v_0$ to $v_4$. What would break in the proof if an edge
had a negative cost?

### The satisficing searches
**Exercise 2.10** (`ctest -R PBeFS.planning`). Prove (ii) of
[Proposition 2.22](#prop-2-22) for the blind heuristic and positive costs
directly, i.e., without [Theorem 2.14](02-best-first.md#thm-2-14), and
show that the number of the expansions is then the number of the states
at a distance smaller than $C^*$ from $s_0$. Give a graph on which the
search without the test at generation expands every state at distance
$C^*$ before the goal, and one on which it expands none of them. The test
checks the count of the expansions on the planning tasks of the library.

**Exercise 2.11** (`ctest -R PBeFS.gbfs`). Run Algorithm 2.5 with lazy
evaluation and $w = 1$ by hand on the graph of the proof of
[Proposition 2.25](#prop-2-25), and then with eager evaluation, and
compare the paths returned. Then build, for any $w \ge 1$ and $\bar c >
0$, a graph on which the lazy search returns a path of cost larger than
$w C^*$. The test checks the bound of [Theorem 2.24](#thm-2-24) with
eager evaluation only, as the comment of the test says.

**Exercise 2.12** (`ctest -R PBeFS.gbfs`). Give an infinite graph with a
reachable goal on which GBFS does not terminate, and show that a finite
weight $w$ and positive costs bounded below make the search terminate.
Then show that the dead ends of the test, the successors of $s_0$ but
one, are never expanded, and explain why a dead end must not be declared
on a state from which a goal is reachable ([Proposition 2.23](#prop-2-23)).

**Exercise 2.13** (`ctest -R PBeFS.gbfs-queues`). With two queues of kind
`best` on $h_0$, one of them of the preferred successors only, and
`boost` $= 1000$, describe the sequence of the queues selected after a
progress, while both queues are nonempty, and after the queue of the
preferred successors becomes empty for a while; show that a queue
selected less often than the others for a while is then selected as many
times in a row as it fell behind. The test runs all the kinds of queue
of this section, with both evaluations, and checks that the same seed
gives the same search.

**Exercise 2.14** (`ctest -R PBeFS.gbfs-queues`). Show that a queue of
kind `epsilon` with $\epsilon = 0$ selects the entries in the order of a
queue of kind `best`, so that GBFS with it expands the same states, as the
test checks on an instance of Korf. Compute the probability that a
queue of kind `type` selects a given node when OPEN holds $T$ types, the
type of the node holding $N$ nodes, and compare it with that of a queue
of kind `epsilon` with $\epsilon = 1$.

**Exercise 2.15** (`ctest -R PBeFS.ehc`). On the graph of the test with a
plateau of $h = 5$, follow Algorithm 2.6 and give the plan; then give a
graph without dead ends on which EHC with `prune` fails, and one on which
the plan found by EHC costs more than any fixed multiple of $C^*$
([Proposition 2.28](#prop-2-28)).

**Exercise 2.16** (`ctest -R PBeFS.iterated`). Show that the hypotheses of
(ii) of [Theorem 2.29](#thm-2-29) hold for the phases of `lama_phases`,
and that they fail when `max_phases` is 3, as in the second part of the
test. Then explain why the shared `HeuristicCache` lowers `evaluated`
without changing the paths, and bound `evaluated` by the number of the
distinct states that the phases evaluate.

**Exercise 2.17** (`ctest -R PBeFS.width`). Show that on the grids of the
test, whose features are the column and the row of a cell, every
problem has width at most 2 by Definition 2.31, with $T_i$ the cell at
depth $i$ of a shortest path, so that IW$(2)$ is optimal by
[Theorem 2.32](#thm-2-32); then show that IW$(1)$ keeps at most $W + H -
1$ cells on a grid of $W \times H$ cells, and give a grid on which it
fails. The test checks `record` against a brute-force enumeration, IW$(2)$
against A$^*$, and IW$(1)$, SIW and BFWS on the same grids.

**Exercise 2.18** (`ctest -R PBeFS.width`). Explain why SIW fails on many
instances of the sliding-tile puzzles with a small width
([Proposition 2.34](#prop-2-34)), and why the test runs it on the
8-puzzle with $k = 8$. Then show that k-BFWS with $k = 2$ may return a
path more expensive than BFWS without pruning, and that both may return
a path that is not optimal.

<!-- the links to the sources, written by srclinks.py -->

[AStar.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AStar.h
[AStar.h:694]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AStar.h#L694
[AStar.h:851]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AStar.h#L851
[AStar.h:923]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AStar.h#L923
[AStar.h:959]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AStar.h#L959
[AStarBench]: https://github.com/dmeoli/PBeFS/blob/main/tools/AStarBench.cpp
[AStarScheme.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AStarScheme.h
[BenchMeasure.h]: https://github.com/dmeoli/PBeFS/blob/main/tools/BenchMeasure.h
[campaign.sh]: https://github.com/dmeoli/PBeFS/blob/main/tools/bench/campaign.sh
[counts.py]: https://github.com/dmeoli/PBeFS/blob/main/tools/bench/counts.py
[Domain.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h
[Domain.h:1331]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L1385
[Domain.h:301]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L301
[Domain.h:488]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L491
[EnforcedHillClimbing.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/EnforcedHillClimbing.h
[Engine.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Engine.h
[Engine.h:245-285]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/Engine.h#L245-L285
[examples]: https://github.com/dmeoli/PBeFS/tree/main/examples
[ExplicitGraph.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/ExplicitGraph.h
[files.cpp:623]: https://github.com/dmeoli/PBeFS/blob/main/test/files.cpp#L623
[GraphPolicies.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/GraphPolicies.h
[GreedySearch.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/GreedySearch.h
[IteratedSearch.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/IteratedSearch.h
[Node.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Node.h
[Node.h:334]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Node.h#L340
[Node.h:93]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Node.h#L99
[NodeTable.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/NodeTable.h
[OpenList.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/OpenList.h
[PortfolioSearch.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PortfolioSearch.h
[SearchModel.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/core/SearchModel.h
[SequenceScore.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/SequenceScore.h
[SequenceScore.h:50]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/SequenceScore.h#L50
[Solution.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Solution.h
[Solution.h:117]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Solution.h#L117
[Solution.h:280]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Solution.h#L280
[Solution.h:321]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Solution.h#L321
[Structures.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Structures.h
[test.cpp]: https://github.com/dmeoli/PBeFS/blob/main/test/test.cpp
[test.h:445]: https://github.com/dmeoli/PBeFS/blob/main/test/test.h#L445
[test.h:606]: https://github.com/dmeoli/PBeFS/blob/main/test/test.h#L606
[WidthSearch.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/WidthSearch.h
