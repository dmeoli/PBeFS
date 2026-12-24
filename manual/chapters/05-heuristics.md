# 5. Heuristics and pattern databases {#ch-5}

[Source: [`include/PBeFS/astar/PatternDatabase.h`][PatternDatabase.h]
(`BlankRule`, `PDBOptions`, `TilePattern`, the encodings, `PatternTable`,
`AdditivePDB`, `SlidingTilePDB`),
[`include/PBeFS/astar/SlidingTile.h`][SlidingTile.h],
[`include/PBeFS/astar/Grid.h`][Grid.h],
[`include/PBeFS/astar/TravelingSalesman.h`][TravelingSalesman.h],
[`include/PBeFS/astar/SequenceScore.h`][SequenceScore.h],
[`include/PBeFS/astar/AbstractionPDB.h`][AbstractionPDB.h] (`AbstractSpace`,
`abstract_distances`, `AbstractionTable`, `Mod3Table`),
[`Permutation.h`][Permutation.h]
(the rankings), [`PermutationPDB.h`][PermutationPDB.h],
[`Pancake.h`][Pancake.h], [`TopSpin.h`][TopSpin.h],
[`RubiksCube.h`][RubiksCube.h], [`TowersOfHanoi.h`][TowersOfHanoi.h],
[`CostPartitioning.h`][CostPartitioning.h],
[`FactoredDomain.h`][FactoredDomain.h]; the tests
`pdb`, `pdb-search`, `tiles24` and `grid` of [`test/test.cpp`][test.cpp], and
`permutation`, `abstraction`, `pancake`, `topspin`, `rubik`, `rubik-pdb`,
`compressed-pdb`, `rubik-symmetry` and `hanoi` of
[`test/permutation.cpp`][permutation.cpp],
and `cost-partition` of [`test/costpartition.cpp`][costpartition.cpp];
[`tools/PDBBench.cpp`][PDBBench.cpp] and [`tools/bench/pdb.sh`][pdb.sh]]

We are concerned in this chapter with the heuristic $h$ that a domain
gives to the searches, i.e., with how admissible and consistent
heuristics are obtained (the definitions and their consequences on A$^*$
are those of [§2.4](02-best-first.md#sec-2-4) to
[§2.7](02-best-first.md#sec-2-7)). Most of the chapter is devoted to the
pattern databases of the sliding-tile puzzles, which store the exact
distances of an abstraction of the puzzle in a table: the databases of
Culberson and Schaeffer [[21]](Z-bibliography.md#ref-21), summed over a
partition of the tiles as in the disjoint databases of Korf and Felner
[[22]](Z-bibliography.md#ref-22) and of Felner, Korf and Hanan
[[23]](Z-bibliography.md#ref-23). We first derive the heuristics of the
domains of the library from relaxations and abstractions. Then we define
the abstraction of a pattern under the two rules of the blank of the
library, rank its states and build its table by a backward breadth-first
search. We prove that the sum of the tables of a partition and its
maximum with the reflection about the main diagonal are admissible, and
we establish when they are consistent; then we give the encodings of the
entries, from one byte down to one bit, with the argument by which the
relative encodings recover the exact value. The files of the tables,
their sizes and a guide to the searches whose heuristic does not help
follow. Sections 5.13 to 5.16 leave the puzzles of tiles: we build by
layers the table of any abstraction whose states are ranked, rank the
$k$-permutations in three ways, and define the pattern databases of the
permutation puzzles (the pancakes, TopSpin and Rubik's cube), with the
conditions under which their maximum and their sum are admissible and
consistent. We also prove the properties of the heuristics of these
puzzles and of the additive tables of the Towers of Hanoi. Section
5.17 splits the costs of the moves among several abstractions, so that
their tables add up whatever moves they share; the benchmark, the notes
and the exercises close the chapter (sections 5.18 to 5.20).

## 5.1 Relaxations and abstractions {#sec-5-1}

A heuristic is usually the exact cost of a simpler problem. In a
*relaxation*, the problem is given more edges or cheaper ones, and each
path of the original graph is still a path, of no larger cost; hence,
the optimal cost of the relaxation from $u$ is a lower bound on
$h^*(u)$. For instance, the Manhattan distance of the sliding-tile
puzzles is the optimal cost of the relaxation in which a tile may move
onto an occupied cell. An *abstraction* maps the states to fewer
abstract states and keeps the edges between their images, and the
distances of the abstract graph, which may be small enough to be
computed once and stored, are again lower bounds. We state the property
in general, since the pattern databases of the next sections are
abstractions of this kind.

<a id="def-5-1"></a>**Definition 5.1** (Abstraction). Let
$G = (V, E)$ be the graph of a domain, with costs $c$ and goals
$T \subseteq V$. An *abstraction* is a map $\psi : V \to V'$ onto the
states of a graph $G' = (V', E')$ with costs $c'$ and goals $T'$, such
that (i) $\psi(t) \in T'$ for each $t \in T$, and (ii) for each edge
$(u, v) \in E$, either $\psi(u) = \psi(v)$, or $(\psi(u), \psi(v)) \in
E'$ with $c'(\psi(u), \psi(v)) \le c(u, v)$. The *abstraction
heuristic* is $h_\psi(u) = d'(\psi(u))$, the least cost in $G'$ of a
path from $\psi(u)$ to a goal of $T'$.

<a id="prop-5-2"></a>**Proposition 5.2** (Abstraction heuristics are
consistent). The heuristic $h_\psi$ of an abstraction is consistent,
and hence admissible.

*Proof.* At a goal $t$, $\psi(t) \in T'$ and $h_\psi(t) = 0$. For an
edge $(u, v)$ with $\psi(u) = \psi(v)$, $h_\psi(u) = h_\psi(v) \le
c(u, v) + h_\psi(v)$; otherwise, a path of $G'$ from $\psi(v)$ to a
goal, preceded by the edge $(\psi(u), \psi(v))$, gives $h_\psi(u) \le
c'(\psi(u), \psi(v)) + h_\psi(v) \le c(u, v) + h_\psi(v)$. Admissibility
follows from [Lemma 2.4](02-best-first.md#lem-2-4). $\square$

A relaxation is the special case in which $\psi$ is the identity and
$G'$ has the same states, more edges or cheaper ones, and the same
goals; thus, its heuristic is consistent too.

Of course, the more states $\psi$ merges, the smaller $G'$ and the
(typically) weaker the bound; the art of an abstraction is to keep the
part of the state that makes the problem hard. Two abstractions combine
by the maximum, which keeps both properties ([Lemma
2.5](02-best-first.md#lem-2-5)), whereas they combine by the sum only
when they do not count the same cost twice, which is the subject of
[§5.6](05-heuristics.md#sec-5-6).

## 5.2 The heuristics of the domains of the library {#sec-5-2}

Each domain of [Chapter 14](14-domains.md#ch-14) comes with one of the
following heuristics, most of which are the exact costs of a relaxation.

* *Sliding-tile puzzles* ([`SlidingTile.h`][SlidingTile.h]): the Manhattan
  distance, the sum over the tiles of the distance, in moves of a rook of one
  cell, between the cell of the tile and its goal cell. A move changes the
  cell of one tile by one unit, and hence the distance by exactly one,
  at the cost of one. Thus the heuristic is consistent, it has the
  parity of the true distance, and the domain computes it incrementally,
  from the value of the parent passed to `for_each_successor`. The
  number of the tiles out of their goal cell (the heuristic $h_1$ of the
  example `8Puzzle`) is also consistent, and weaker.
* *Grids* ([`Grid.h`][Grid.h]): with 4 moves, the Manhattan distance between
  the cell and the goal; with 8 moves, the *octile* distance $\max(\Delta x,
  \Delta y) + (\sqrt{2} - 1)\min(\Delta x, \Delta y)$, the cost of the
  path with as many diagonal moves as possible. Both are multiplied by
  the least cost of a cell ([`Grid.h:892-895`][Grid.h:892-895]), since a move
  pays the cost of the cell it leaves, times $\sqrt{2}$ on a diagonal. Both are
  consistent by [Proposition 5.2](05-heuristics.md#prop-5-2), being the
  exact distances of the relaxation in which no cell is a wall, each
  cell costs the least cost $c_{\min}$ and every diagonal move is
  allowed: each move of the grid is a move of the relaxation, at a cost
  not smaller. In the relaxation, a path from $(x, y)$ to $(u, v)$ with
  $a$ diagonal moves needs at least $\Delta x - a$ and $\Delta y - a$
  straight moves along the two axes if $a \le \mu = \min(\Delta x,
  \Delta y)$, and at least $\max(\Delta x, \Delta y) - a$ if $a > \mu$;
  its cost over $c_{\min}$ is thus at least $\Delta x + \Delta y - (2 -
  \sqrt{2}) a$ in the first case and $\max(\Delta x, \Delta y) +
  (\sqrt{2} - 1) a$ in the second, both at least $\max(\Delta x, \Delta y) +
  (\sqrt{2} - 1) \mu$, the cost of the path with $\mu$ diagonals. With the
  life costs of the boards of Burns et al., the heuristic is instead the
  exact cost of a relaxation in closed form ([Proposition
  14.32](14-domains.md#prop-14-32) and [Proposition
  14.33](14-domains.md#prop-14-33)).
* *Traveling salesperson* ([`TravelingSalesman.h`][TravelingSalesman.h]): the
  cost of a minimum spanning tree of the cities still to be visited, together
  with the current one and the first (cf. exercise 3.30 of
  [[13]](Z-bibliography.md#ref-13)). The rest of the tour is a path
  through all these cities, and a path costs at least as much as a
  spanning tree of its cities; hence the heuristic is admissible. It is
  also consistent when the distances are symmetric. Let $U$ be the set
  of the unvisited cities with the current one $a$ and the first; a move
  to an unvisited city $k$, of cost $c(a, k)$, leaves the set $U
  \setminus \{a\}$ (or $U$ itself if $a$ is the first city), and a
  spanning tree of that set plus the edge $(a, k)$ is a spanning tree of
  $U$, so that $h(s) \le c(a, k) + h(t)$; the last move, back to the
  first city, costs exactly the spanning tree of the two cities left,
  and the goal has $h = 0$ (the full proof, and the role of the
  symmetry, are in [Proposition 14.23](14-domains.md#prop-14-23)).
* *Explicit graphs* ([`ExplicitGraph.h`][ExplicitGraph.h]): the heuristic given
  node by node by `set_heuristic`, e.g., the straight-line distance of the map
  of Romania [[13]](Z-bibliography.md#ref-13), which is consistent when
  each road is at least as long as the segment between its ends.
* *Permutation puzzles, Towers of Hanoi, road graphs and navigation*: the
  gaps of the pancakes and the breakpoints of TopSpin, which are not the
  costs of a relaxation but are consistent by the arguments of
  [§5.16](05-heuristics.md#sec-5-16), the tables of
  [§5.15](05-heuristics.md#sec-5-15) and [§5.16](05-heuristics.md#sec-5-16)
  (Rubik's cube and the Towers of Hanoi have no other heuristic), the
  great-circle distance scaled to the least ratio of the cost of a road
  to its length on the road graphs of DIMACS ([Proposition
  14.30](14-domains.md#prop-14-30)), and the Euclidean distance to the
  disk of the goal for the navigation of a robot ([Proposition
  14.31](14-domains.md#prop-14-31)).

On a grid with 8 moves the Manhattan distance is *not* admissible,
whatever the cost of a diagonal move between 1 and $\sqrt{2}$. For
instance, three diagonal moves of unit cells cost $3\sqrt{2} \approx
4.24$, while the Manhattan distance of their ends is 6 ([Figure
5.1](05-heuristics.md#fig-5-1)). The Euclidean distance is admissible
there, and consistent, but it is weaker than the octile distance, which
is the distance of the relaxation without walls. Finally, the sequence
score of Nilsson ([`SequenceScore.h`][SequenceScore.h]) adds to the
Manhattan distance a term that counts the tiles out of sequence. It is
not admissible, and A$^*$ then usually expands fewer nodes, but it may
return a path that is not optimal ([§2.4](02-best-first.md#sec-2-4)).

![Figure 5.1. On a grid with 8 moves, a path of three diagonal moves
(violet) costs $3\sqrt{2} \approx 4.24$, which the octile distance gives,
while the Manhattan distance of its ends, the cost of the path
with 4 moves (dashed), is 6: the Manhattan distance overestimates,
and it is not admissible with 8
moves.](../figures/heuristics-octile.svg){#fig-5-1}

## 5.3 The abstraction of a pattern {#sec-5-3}

In a sliding-tile puzzle, the board has $n = W H$ cells, and a state
$s$ places the tiles $1, \ldots, n - 1$ and the blank on distinct
cells; a move exchanges the blank with a tile in an adjacent cell, at
cost 1. A *pattern* is a set $\pi = \{t_1, \ldots, t_k\}$ of tiles,
and the *placement* of $\pi$ in $s$ is the vector
$p = \psi_\pi(s) = (q_{t_1}, \ldots, q_{t_k})$ of the cells of its
tiles, the other tiles being "don't care"
([Figure 5.2](05-heuristics.md#fig-5-2)). Thus, the placements are the
$k$-permutations of the $n$ cells, i.e., $N = n! / (n - k)!$ of them,
and the *goal placement* is the placement of the goal. In this chapter
$\pi$ denotes a pattern, as in the literature of the pattern databases
and in the comments of [`PatternDatabase.h`][PatternDatabase.h] (in
Table 1.2 of [§1.4](01-introduction.md#sec-1-4) it denotes a path). In
the library, `TilePattern`
([`PatternDatabase.h:254`][PatternDatabase.h:254]) takes a pattern as
the list of its tiles, in a chosen order, and the board of the goal.
Its constructor refuses a goal that is not a permutation of the cells
([`PatternDatabase.h:300`][PatternDatabase.h:300]), an empty pattern or
one of more than $n - 2$ tiles (`:294`), and a tile outside $1, \ldots,
n - 1$ (the blank, in particular) or a tile given twice (`:302`).

![Figure 5.2. The abstraction of the pattern $\pi = \{1, 2, 3\}$ of
the 8-puzzle: the states $s$ and $s'$, which differ in the other tiles
and in the blank, have the same placement $p = (1, 4, 2)$ of the tiles
of $\pi$ (the cells numbered row by row from 0); the table of $\pi$
holds the distance from each placement to the goal
placement.](../figures/heuristics-abstraction.svg){#fig-5-2}

The *abstract space* of $\pi$ is a graph on the placements whose edges
move one tile of $\pi$ to an adjacent cell, at cost 1. As
[Figure 5.3](05-heuristics.md#fig-5-3) shows, the library builds it
under two rules of the blank (`BlankRule`,
[`PatternDatabase.h:215`][PatternDatabase.h:215]).

* With the blank *ignored*, an abstract state is a placement, and each
  move of a tile of $\pi$ to an adjacent cell free of the other tiles
  of $\pi$ is allowed, as if the blank were wherever needed. The table
  holds the distance $d_\pi(p)$ from $p$ to the goal placement in this
  graph, which is undirected and has unit costs.
* With the blank *minimized*, an abstract state is a placement together
  with the cell $b$ of the blank, a move of the blank into a cell that
  no tile of $\pi$ holds costs 0 (it moves a tile out of the pattern),
  and a move of a tile of $\pi$ into the cell of the blank costs 1. The
  blank thus reaches at no cost each cell of its *region*, i.e., of
  its connected component among the cells free of $\pi$. The goal of
  this space is the goal placement with the blank in its cell $\beta$
  of the goal board, and the table holds the least distance over the
  cells of the blank, $d_\pi(p) = \min_b d_\pi(p, b)$; this is the
  rule of the disjoint databases of [[22]](Z-bibliography.md#ref-22) and
  [[23]](Z-bibliography.md#ref-23), whose breadth-first search starts
  from the goal state with the blank in its place.

![Figure 5.3. The moves of the abstraction of
$\pi = \{1, 2, 3\}$. (a) With the blank ignored, a tile of $\pi$ moves
to any adjacent cell free of the other tiles of $\pi$. (b) With the
blank minimized, the blank (top left) reaches its region (rust) at no
cost, and a tile of $\pi$ moves only into a cell of that region; the
moves in rust would need the blank in the other region, which it cannot
reach without moving a tile of
$\pi$.](../figures/heuristics-blank.svg){#fig-5-3}

In both cases a move of the puzzle that moves a tile of $\pi$ is an edge
of cost 1 of the abstract space. A move of any other tile changes no
placement (with the blank ignored) or is an edge of cost 0 (with the
blank minimized); hence, $\psi_\pi$, with the cell of the blank added
in the second case, is an abstraction in the sense of Definition 5.1. We
now compare the two rules.

<a id="lem-5-3"></a>**Lemma 5.3** (The minimized blank dominates).
For each placement $p$, $d_\pi(p)$ with the blank minimized is at
least $d_\pi(p)$ with the blank ignored.

*Proof.* A path of the minimized space from $(p, b)$ to the goal,
deprived of its moves of the blank, is a sequence of moves of the tiles
of $\pi$, each into a cell free of the other tiles of $\pi$, i.e., a
path of the space with the blank ignored, of the same cost. Hence, the
distance with the blank ignored is at most $d_\pi(p, b)$ for each $b$,
and at most their minimum. $\square$

In the test `pdb` we check the values of the tables, under both rules,
against a breadth-first search of the abstraction written apart from
the library, on each placement of patterns of 1 to 7 tiles of the
8-puzzle and with two goals. It does not compare the two rules with
each other, and therefore Lemma 5.3 rests on its proof.

## 5.4 Ranking the placements {#sec-5-4}

A table is an array indexed by the placements, which need a *perfect
ranking*, i.e., a bijection $\mathrm{rank}$ from the placements onto
$[0, N)$, computed at each lookup. We rank a placement as a
$k$-permutation in lexicographic order: the digit of the $i$-th tile is
the number $d_i$ of the cells below $p_i$ that the tiles before it do
not hold, and

$$
\mathrm{rank}(p) = \sum_{i=1}^{k} d_i \prod_{j=i+1}^{k} (n - j + 1),
$$

i.e., the number $d_1 d_2 \cdots d_k$ written in the mixed radix
$(n, n - 1, \ldots, n - k + 1)$, where the $i$-th digit $d_i$ is in
$[0, n - i + 1)$, since $p_i$ has at most $n - i + 1$ free cells below
it, itself excluded ([Figure 5.4](05-heuristics.md#fig-5-4)).

`TilePattern::rank` and `TilePattern::unrank` compute the map and its
inverse by Algorithm 5.1, in which the set $U$ of the cells already
used, and the set $F$ of the free ones, are words of $n \le 32$ bits.
Hence, the count of line 4 is one population count of $U$ restricted to
the cells below $p_i$, and the selection of line 13 clears the $d_i$
lowest bits of $F$, one at a time, and takes the lowest one left.

**Algorithm 5.1** (RANK and UNRANK, the lexicographic rank of a
placement of $k$ tiles on $n$ cells).

```text
 1  function RANK(p)              ▷ p = (p_1, …, p_k), distinct cells
 2     r ← 0;  U ← ∅              ▷ U: the cells of the tiles before
 3     for i ← 1 to k do
 4        d_i ← p_i − |{c ∈ U : c < p_i}|
 5        r ← r · (n − i + 1) + d_i
 6        U ← U ∪ {p_i}
 7     return r
 8  function UNRANK(r)            ▷ 0 ≤ r < N
 9     for i ← k down to 1 do
10        d_i ← r mod (n − i + 1);  r ← r div (n − i + 1)
11     F ← {0, 1, …, n − 1}       ▷ the free cells
12     for i ← 1 to k do
13        p_i ← the (d_i + 1)-th least cell of F;  F ← F ∖ {p_i}
14     return p
```

<a id="lem-5-4"></a>**Lemma 5.4** (The rank is a bijection). (i) The map
$\mathrm{rank}$ is a bijection from the $k$-permutations of $n$ cells
onto $[0, n! / (n - k)!)$, RANK computes it in $O(k)$ operations on
words of $n$ bits, and UNRANK computes its inverse in $O(k + \sum_i d_i)
= O(k\,n)$ of them. (ii) Two ranks
$r$ and $r'$ with $\lfloor r / (n - k + 1) \rfloor = \lfloor r' / (n - k +
1) \rfloor$, i.e., in the same *block* of $n - k + 1$ consecutive
ranks, are the ranks of placements that differ only in the cell of the
last tile.

*Proof.* (i) The cells below $p_i$ are $p_i$, of which $|\{c \in U : c
< p_i\}|$ are used; hence, line 4 computes the digit $d_i$, and lines 3
to 6 evaluate the mixed radix sum by the rule of Horner. The mixed
radix representation is a bijection from the vectors of digits with
$d_i \in [0, n - i + 1)$ onto $[0, \prod_i (n - i + 1)) =
[0, n! / (n - k)!)$, and lines 9 and 10 compute its inverse. The map from a
placement to its digits is a bijection too: given the cells $p_1,
\ldots, p_{i-1}$, the cell $p_i$ is the $(d_i + 1)$-th of the $n - i +
1$ cells that they leave free, in increasing order, which is line 13,
and therefore $p$ is rebuilt from its digits one cell after the other.
Each iteration of lines 3 to 6 takes $O(1)$ operations, and each one of
lines 12 and 13 takes $O(1 + d_i)$, one per bit cleared. (ii) The digit
of the last tile is $d_k = r \bmod (n - k + 1)$, and the other digits
are those of $\lfloor r / (n - k + 1) \rfloor$. Thus, two ranks of the
same block have the same digits $d_1, \ldots, d_{k-1}$, and hence by
(i) the same cells of the first $k - 1$ tiles. $\square$

Thus, the entries of one block are the placements that differ in the
cell of the last tile, which the max-compression of
[§5.9](05-heuristics.md#sec-5-9) exploits. The linear-time ranking of
Myrvold and Ruskey [[34]](Z-bibliography.md#ref-34) would do as well,
and it does without the population counts (it serves the permutation
puzzles, [§5.14](05-heuristics.md#sec-5-14)). However, the lexicographic one
keeps close placements in close entries, as (ii) shows, and its cost of
$k$ population counts is small against the cache miss that the lookup
of a large table pays anyway (a judgment on the hardware, not a
theorem).

![Figure 5.4. The rank of the placement $p = (4, 0, 7)$ of three
tiles on 9 cells: each row is the board before the tile $i$ is placed,
with $p_i$ in violet and the cells of the tiles before it marked; the
digit $d_i$ is the
number of the free cells below $p_i$, and the rank is accumulated in
the mixed radix $(9, 8, 7)$, giving
$(4 \cdot 8 + 0) \cdot 7 + 5 = 229$.](../figures/heuristics-rank.svg){#fig-5-4}

## 5.5 Building a table {#sec-5-5}

Each table is filled by a breadth-first search of the abstract space,
backward from the goal placement and by layers: at the layer $d$ each
entry of value $d$ is expanded, and its neighbors not seen yet get the
value $d + 1$; the search ends when a layer adds no entry. Since the
abstract space with the blank ignored is undirected, the backward
distances are the forward ones. We give the pseudocode of the Doxygen
comment of [`PatternDatabase.h`][PatternDatabase.h].

**Algorithm 5.2** (BUILD-IGNORED, the table of a pattern with the blank
ignored).

```text
 1  procedure BUILD-IGNORED(π)               ▷ the blank ignored
 2     for each r ∈ [0, N) do h[r] ← ∞          ▷ N = n! / (n − k)!
 3     h[rank(goal(π))] ← 0;  d ← 0
 4     loop
 5        new ← 0
 6        for each r with h[r] = d do        ▷ by blocks, in parallel
 7           p ← unrank(r)
 8           for each tile i of π, each cell c next to p_i, c ∉ p do
 9              r' ← rank(p with p_i ← c)
10              if h[r'] = ∞ then          ▷ by compare-and-swap
11                 h[r'] ← d + 1;  new ← new + 1
12        if new = 0 then return h
13        d ← d + 1
```

[Figure 5.5](05-heuristics.md#fig-5-5) follows Algorithm 5.2 on the
board of $3 \times 2$ cells with the pattern $\{1, 2\}$, whose 30
placements are laid out by rank as a $6 \times 5$ matrix. The layer 0
is the goal placement, the layer 1 its three neighbors, and the table
is complete after the layer 5.

![Figure 5.5. Algorithm 5.2 on the board of $3 \times 2$ cells with $\pi
= \{1, 2\}$: the 30 entries, in the order of their ranks (the row is the
cell of the tile 1, the column the digit of the tile 2), are $\infty$
until reached. (a) The layer 0 (violet) is expanded and its neighbors
get 1 (rust); (b) the layer 1 is expanded and gives the layer 2; (c) the
table at the end, whose largest distance is 5.
](../figures/heuristics-bfs.svg){#fig-5-5}

Each layer is scanned in blocks of $2^{14}$ consecutive ranks, which the
workers of a runtime take from a shared counter, one block at a time.
During the construction the entries take one byte each, with the value
255 standing for $\infty$, and an entry is claimed by an atomic
compare-and-swap from 255 to $d + 1$ (line 10). Of the workers that try
to claim the same entry in a layer, exactly one succeeds and counts it
in `new`, and the others fail and count nothing. At the start of the
layer $d = 254$, the last one whose successors could be coded, the
construction returns the table if all its entries are set, and throws
`std::logic_error` otherwise, i.e., if some placement is at a distance
beyond 254 or not reached
([`PatternDatabase.h:1530-1533`][PatternDatabase.h:1530-1533]); also,
a placement still at 255 at the end makes `PatternTable::distances`
throw ([`PatternDatabase.h:1157`][PatternDatabase.h:1157]). A pattern of
$k = n - 1$ tiles, for which the abstraction would be the puzzle itself
and only half of the placements would be reachable (Exercise 5.3), is
refused by the constructor of `TilePattern`. For $k \le n - 3$ we do not
prove that each placement is reachable, and the throw is the check of
it; no table of the library comes near the distance 254. For $k = n - 2$
with the blank minimized, the tile left out is the only one that the
blank passes for free, and the abstract space is the puzzle itself: a
placement whose two free cells hold the blank and that tile only in
unsolvable states is not reached, it belongs to no state that a search
meets, and `distances` gives it its Manhattan distance instead of
throwing; with the blank ignored every placement is reached.

With the blank minimized the states are the pairs $(p, b)$, with $b$
coded by its index among the $n - k$ cells free of the pattern, and each
state takes 2 bits (unseen, current, next, old), as in the two-bit
breadth-first search of Korf [[26]](Z-bibliography.md#ref-26). A state
is expanded once per region, from the least cell of the region, and its
successors are marked together with all the cells of the region of the
blank after the move; this realizes the moves of cost 0 without a second
queue.

**Algorithm 5.3** (BUILD-MINIMIZED, the table of a pattern with the
blank minimized).

```text
 1  procedure BUILD-MINIMIZED(π)             ▷ the blank minimized
 2     S[r, b] ← unseen for each r and each cell b ∉ unrank(r)
 3     S[rank(goal(π)), b] ← current for each b ∈ region(goal(π), β)
 4     h[r] ← ∞ for each r;  h[rank(goal(π))] ← 0;  d ← 0
 5     loop
 6        for each (r, b) with S[r, b] = current do    ▷ in parallel
 7           p ← unrank(r);  R ← region(p, b)  ▷ the cells b reaches
 8           if b ≠ min R then continue      ▷ one cell per region
 9           for each c ∈ R, each tile i of π with p_i next to c do
10              p' ← p with p_i ← c;  r' ← rank(p')
11              for each b' ∈ region(p', old p_i) do
12                 if S[r', b'] = unseen then S[r', b'] ← next
13              if h[r'] = ∞ then h[r'] ← d + 1
14        if no state is next then return h
15        S ← S with current → old and next → current;  d ← d + 1
```

Line 3 starts from the goal state of the abstraction, the goal placement
with the blank in the region of its goal cell $\beta$, since a path of the
puzzle to its goal ends with the blank in $\beta$, and so does its
projection. Starting from the goal placement with the blank anywhere would
give a smaller table, still admissible, which on the 15-puzzle lowers the
mean of the partition 5-5-5 without the reflection, on $10^6$ random states
(`PDBBench --mode table`), from 41.69 to 39.93. Line 11 marks the whole region
of the blank after the move, which contains the cell left by the tile,
since the states of a region are at the same distance (the blank moves
within it at no cost), and line 13 writes the table of the placements.
Both marks are made by a compare-and-swap, as in Algorithm 5.2. The
patterns of a partition are built one after the other, each with all
the workers (`PDBOptions::threads`, all the cores if 0). We now prove
that the two procedures compute the tables, whatever the interleaving
of the workers, and give their cost.

<a id="thm-5-5"></a>**Theorem 5.5** (The construction of the tables).
Let $D$ be the largest distance in the table. (i) Algorithm 5.2, with
the layers scanned by any number of workers in any interleaving, gives
each entry the distance $d_\pi$ of its placement from the goal
placement in the space with the blank ignored. (ii) Algorithm 5.3, in
the same conditions, gives each entry $\min_b d_\pi(p, b)$, the least
distance in the space with the blank minimized over the cells $b$ of the
blank. (iii) Algorithm 5.2 takes $O(N (D + k\,n))$ operations and $N$
bytes; Algorithm 5.3 takes $O(N (n - k)(D + k\,n))$ operations, $N$
bytes for the table and $N (n - k) / 4$ bytes for the states.

*Proof.* (i) We show by induction on $d$ that at the start of the layer
$d$ the entries of value at most $d$ are the placements at distance at
most $d$, with their distances, and the others are $\infty$; it holds
for $d = 0$ by line 3. During the layer $d$, the workers read the
entries equal to $d$ and write only the value $d + 1$ into entries
equal to $\infty$. Hence, the set of the entries equal to $d$ does not
change during the layer, whatever the interleaving; each neighbor of
such an entry that was $\infty$ at the start of the layer is set to $d +
1$ by exactly one compare-and-swap, and no other entry changes. The
placements so set are those at distance $d + 1$: a placement at
distance $d + 1$ has a neighbor at distance $d$ (since the space is
undirected, the next placement of a shortest path to the goal), and a
neighbor of a placement at distance $d$ is at distance at most $d + 1$,
hence exactly $d + 1$ if it was $\infty$. The search ends at the first
layer that sets no entry, when all the placements reachable from the
goal have their distances. (ii) The moves of the space with the blank
minimized are reversible at the same cost: a tile of $\pi$ moved from
$a$ into the blank $b$ moves back from $b$ into the blank, now in $a$,
and a move of the blank inside a region is undone by the opposite move.
Thus, the space is undirected, and the distance $d_\pi(p, b)$ is
constant over the cells $b$ of a region. The states at distance $d + 1$
are those that are not at distance at most $d$ and are reached from a
state at distance $d$ by one move of cost 1 followed by moves of cost 0
(a shortest path from such a state to the goal begins with moves of
cost 0 inside its region and then makes a move of cost 1, read
backward). Lines 7 to 12 enumerate, from the least cell of each region
of the layer $d$, all the cells $c$ of the region and all the tiles of
$\pi$ next to them, which are all the moves of cost 1 out of the states
of the region, and line 11 marks the whole region of the new blank. By
the induction of (i), with the 2 bits in place of the entries, the
states marked *current* at the start of the layer $d$ are those at
distance $d$, the *old* ones those at a smaller distance, and the marks
of the layer are those at distance $d + 1$. Line 13 writes $d + 1$ into
$h[r']$ only if no state of the placement $r'$ has been reached before,
i.e., at the least $d$ at which some state $(r', b')$ is at distance
$d$, which is $\min_b d_\pi(p, b)$. (iii) Each layer scans the $N$
entries, or the $N (n - k) / 32$ words of the states, and there are $D +
2$ layers. With the blank ignored, each placement is expanded once, at
the layer of its distance, by one unrank of $O(k\,n)$ operations and at
most $4 k$ moves with as many ranks of $O(k)$ operations, i.e.,
$O(k\,n + k^2) = O(k\,n)$ operations by [Lemma 5.4](05-heuristics.md#lem-5-4).
With the blank minimized, each state is current in one layer only and
costs an unrank, of $O(k\,n)$ operations, and the computation of its
region, of $O(n)$ operations, since the region grows by one step of
adjacency per operation on its word. The least state of a region also
makes, for each of its cells, the at most 4 tests of a neighbor, and
for each of the at most $4 k$ pairs of a cell of the region and a tile
next to it a rank, a region and the marks of that region, i.e., $O(k +
n)$ operations each. The memory is that of the arrays. $\square$

In the test `pdb` we check (i) and (ii) against a breadth-first search of
the abstraction written apart from the library, on 1 and on 3 workers.
Note that the bounds of (iii) are linear in $N$ for a fixed size of the
pattern and a fixed largest distance $D$.

## 5.6 Additive pattern databases {#sec-5-6}

Clearly, the table of one pattern is a rather weak heuristic, since it
ignores the other tiles. Taking the maximum of the tables of several
patterns is admissible ([Lemma 2.5](02-best-first.md#lem-2-5)), but it
is usually not much stronger than the best of them. The sum is much
stronger, and it is admissible when the patterns are disjoint and each
table counts only the moves of its own tiles. Let $\pi_1, \ldots,
\pi_m$ be disjoint patterns (a partition of the tiles, or of a subset of
them; [Figure 5.6](05-heuristics.md#fig-5-6)), and let

$$
h(s) = \sum_{j=1}^{m} d_{\pi_j}(\psi_{\pi_j}(s)).
$$

<a id="thm-5-6"></a>**Theorem 5.6** (Admissibility of the additive
heuristic). If the patterns are disjoint and none holds the blank, $h$
is admissible, with either rule of the blank, and $h = 0$ at the goal.

*Proof.* Consider a path $P$ from $s$ to the goal, and let $c_j(P)$ be
the number of its moves that move a tile of $\pi_j$. The projection of
$P$ on $\pi_j$ (with the cell of the blank, under the minimized rule) is
a path of the abstract space from $\psi_{\pi_j}(s)$ to the goal
placement whose cost is $c_j(P)$, since the moves of the other tiles
cost nothing there. Hence, $d_{\pi_j}(\psi_{\pi_j}(s)) \le c_j(P)$ (with
the minimized rule, $d_{\pi_j}$ is the minimum over the cells of the
blank, and the projection starts from one of them). Each move of the
puzzle moves one tile, which belongs to at most one pattern; thus,
$\sum_j c_j(P) \le c(P)$, and summing over $j$ gives $h(s) \le c(P)$ for
each path, i.e., $h(s) \le h^*(s)$. At the goal each placement is the
goal placement, of distance 0. $\square$

This is the argument of Korf and Felner
[[22]](Z-bibliography.md#ref-22), which Yang et al.
[[28]](Z-bibliography.md#ref-28) cast for any family of abstractions
whose costs split the cost of each edge. Note that the argument needs the
patterns to be disjoint and the abstract spaces to charge only the
moves of their tiles; for this reason the blank belongs to no pattern,
since a table that charged the moves of the blank would count each move
twice, once for the blank and once for the tile. `AdditivePDB`
([`PatternDatabase.h:1763`][PatternDatabase.h:1763]) refuses a tile in
two patterns, and `TilePattern` refuses the blank. Indeed, the
Manhattan distance is the additive database of the $n - 1$ patterns of
one tile each, and a partition into larger patterns dominates it
([Proposition 5.14](05-heuristics.md#prop-5-14)). The partitions of
[Figure 5.6](05-heuristics.md#fig-5-6) are given by the functions
`partition_15_7_8()`, `partition_15_5_5_5()`, `partition_15_6_6_3()` and
`partition_24_6_6_6_6()` of [`PatternDatabase.h`][PatternDatabase.h].

![Figure 5.6. The partitions of the tiles of the library, each
pattern in a color: 7-8 of the 15-puzzle
[[22]](Z-bibliography.md#ref-22), 5-5-5 and 6-6-3 of the 15-puzzle
[[23]](Z-bibliography.md#ref-23), and 6-6-6-6 of the 24-puzzle
[[22]](Z-bibliography.md#ref-22); the blank, in the first cell of the
goal, belongs to no pattern.](../figures/heuristics-partition.svg){#fig-5-6}

We compute the heuristic of a state $s$ from the array $q$ of the cells
of all the tiles, where $q[t]$ is the cell of the tile $t$ and $q[0]$
that of the blank. Algorithm 5.4 gives three functions. The first is
the lookup H of `AdditivePDB::heuristic` (with the maximum with the
reflection of [§5.8](05-heuristics.md#sec-5-8), when it is used); the
second is the value VALUE of an entry for each encoding of
[§5.9](05-heuristics.md#sec-5-9), in which $m_j(p)$ is the Manhattan
distance of the tiles of $\pi_j$ read from a table of $k_j n$ bytes and
$e_j$ the stored excess. The third is the heuristic CHILD-H of a
successor, which `SlidingTilePDB` computes for each successor that it
generates; DELTA and the residues $\mathrm{res}_j$ belong to the
relative encodings of [§5.9](05-heuristics.md#sec-5-9).

**Algorithm 5.4** (The lookups of an additive pattern database).

```text
 1  function H(q)
 2     a ← SUM(q)
 3     if not reflected then return a
 4     for each tile t, the blank included, do q'[σ(t)] ← T(q[t])
 5     return max(a, SUM(q'))              ▷ q': the reflection of s
 6  function SUM(q)
 7     v ← 0
 8     for each pattern π_j do
 9        p ← (q[t] for the tiles t of π_j, in their order)
10        v ← v + VALUE_j(RANK_j(p), m_j(p))
11     return v
12  function VALUE_j(r, m)                 ▷ by the encoding of the table
13     byte: d_j[r];  nibble: m + 2 e_j[r];  min: m + 2 e_j[r div c]
14     sparse: m if B_j[r] = 0, else m + 2 x_j[rank₁(B_j, r)]
15  function CHILD-H(q, h, x, b)   ▷ the tile x moves into the blank cell b
16     if the encoding is relative then return h + DELTA(q, x, b)
17     a ← q[x];  q[x] ← b;  q[0] ← a
18     v ← H(q);  q[x] ← a;  q[0] ← b
19     return v
20  function DELTA(q, x, b)
21     if x belongs to no pattern then return 0
22     j ← the pattern of x
23     y ← res_j(q);  y' ← res_j(q with q[x] ← b)
24     return ((y' − y + 1) mod M) − 1
```

The symbols of Algorithm 5.4 that the later sections define are the
following: $T$ and $\sigma$ of line 4 are the transposition of the cells
and the renaming of the tiles of the reflection
([§5.8](05-heuristics.md#sec-5-8)); in line 13, $d_j$ is a table of
bytes, $e_j$ a table of stored excesses and $c$ the group of
`MinNibbleEntries`; in line 14, $B_j$ is the bit vector of
`SparseEntries`, $\mathrm{rank}_1(B_j, r)$ the number of its ones before
the position $r$ and $x_j$ the array of its nonzero excesses
([§5.9](05-heuristics.md#sec-5-9)); and $M$ in line 24 is 3 or 4
([Lemma 5.10](05-heuristics.md#lem-5-10)). Line 17 makes $q$ the array
of the successor (the tile $x$ in the cell $b$, the blank in the cell
that $x$ leaves), and line 18 restores it; thus, the same array serves
all the successors of $s$. `SlidingTilePDB`
([`PatternDatabase.h:1965`][PatternDatabase.h:1965]) is the domain
`SlidingTile` whose heuristic is that of an `AdditivePDB`, and each
search of the library runs on it unchanged. It calls H, or EXACT of
[§5.9](05-heuristics.md#sec-5-9) with a relative encoding, only for the
initial state, and CHILD-H for each successor;
[Proposition 5.13](05-heuristics.md#prop-5-13) gives the cost of these
functions.

We now give the options of the construction and the classes that a user
declares: the first excerpt is from the header, while the constructors
are quoted by hand, since in the header they come with their bodies.

```cpp
--8<-- "snippets/heuristics-sig-options.cpp"
```

```cpp
template< int W , int H , class Enc = NibbleEntries >
class AdditivePDB {
 public:
 AdditivePDB( const Partition & partition ,
              const board_type & goal = Pattern::korf_goal() ,
              const PDBOptions & o = {} );
 [[nodiscard]] int heuristic( const std::uint8_t * q ) const;
 [[nodiscard]] bool reflected( void ) const;
 };

template< int W , int H , class Enc = NibbleEntries >
class SlidingTilePDB : public SlidingTile< W , H > {
 public:
 SlidingTilePDB( const board_type & start ,
                 const AdditivePDB< W , H , Enc > & pdb );
 };
```

The constructor of `AdditivePDB` builds the table of each pattern, or
takes it from the directory `cache` ([§5.10](05-heuristics.md#sec-5-10)),
with `threads` workers; `reflect` asks for the reflection where it is
valid, and `compress` is the group $c$ of `MinNibbleEntries`. A second
constructor takes the tables already built, and `make()` builds them on
another runtime of the workers ([§1.6](01-introduction.md#sec-1-6)).
`heuristic` requires an absolute encoding, whereas `exact` (H with EXACT
in place of VALUE) and `delta` (DELTA) require a relative one. The
`SlidingTilePDB` keeps a reference to the `AdditivePDB`, which must
outlive it, and it refuses a relative encoding with the reflection
([§5.9](05-heuristics.md#sec-5-9)). The following test case builds the
partition 4-4 of the 8-puzzle with two encodings and searches with both.

```cpp
--8<-- "snippets/heuristics-usage.cpp"
```

## 5.7 Consistency {#sec-5-7}

With the blank ignored the additive heuristic is consistent, and the
proof gives a finer property of the tables, on which the encodings of
[§5.9](05-heuristics.md#sec-5-9) rest. Let $m_\pi(p)$ be the Manhattan
distance of the tiles of $\pi$ in the placement $p$.

<a id="lem-5-7"></a>**Lemma 5.7** (Parity and excess). With either
rule of the blank, $d_\pi(p) \ge m_\pi(p)$ and
$d_\pi(p) \equiv m_\pi(p) \pmod 2$ for each placement $p$. With the
blank ignored, two adjacent placements $p$ and $p'$ have
$|d_\pi(p) - d_\pi(p')| = 1$.

*Proof.* A move of cost 1 moves one tile of $\pi$ by one cell, and
hence changes $m_\pi$ by exactly one unit, while a move of cost 0 (of
the blank, with the minimized rule) does not change it. Along a path of
least cost from $p$ to the goal placement, where $m_\pi = 0$, the value
of $m_\pi$ thus goes to 0 by $d_\pi(p)$ steps of $\pm 1$, which gives
both claims of the first sentence. With the blank ignored, the abstract
space is undirected with unit costs, and therefore $|d_\pi(p) -
d_\pi(p')| \le 1$ for adjacent placements. Also, the parity of $d_\pi$,
which is that of $m_\pi$, differs between them, since $m_\pi(p)$ and
$m_\pi(p')$ differ by one; hence, the difference is not zero.
$\square$

<a id="thm-5-8"></a>**Theorem 5.8** (Consistency with the blank
ignored). With the blank ignored, the additive heuristic of disjoint
patterns is consistent.

*Proof.* A move of the puzzle moves one tile. If it belongs to no
pattern, no placement changes and $h$ does not change; otherwise, only
the placement of its pattern changes, to an adjacent one, and by
[Lemma 5.7](05-heuristics.md#lem-5-7) $h$ changes by one. In either
case $h(s) \le 1 + h(s')$ for each move $(s, s')$, and $h = 0$ at the
goal by [Theorem 5.6](05-heuristics.md#thm-5-6). $\square$

With the blank minimized, the same move may change the value of a table
by more than one. Indeed, the minimum over the cells of the blank
forgets in which region the blank actually is, and the region that the
true blank occupies after the move may be far from the one that
realized the minimum before it; hence, the sum is admissible but usually
not consistent. On the 8-puzzle with the goal of Korf and the partition
4-4, the two ends of 18852 of its 241920 moves differ by more than one
without the reflection, and of 16418 with it, as a computation of the
tables written apart from the library gives (the test `pdb` prints the
same counts as ordered pairs of a state and a successor, i.e., twice
these numbers). A$^*$ stays optimal by reopening the closed nodes
([§2.7](02-best-first.md#sec-2-7) and [[31]](Z-bibliography.md#ref-31)).
In exchange, the heuristic is larger: by
[Lemma 5.3](05-heuristics.md#lem-5-3) each table with the blank
minimized is at least the one with the blank ignored, which in turn is
at least the Manhattan distance of its tiles
([Lemma 5.7](05-heuristics.md#lem-5-7)). `PDBBench --mode table`
reports the mean of each heuristic on $10^6$ random states (column
`mean_h`), against that of the Manhattan distance (column
`mean_manhattan`). By default, `PDBOptions` has the blank ignored, which
all the encodings accept and which keeps the heuristic consistent, and
the sequential A$^*$ then never expands a node twice; one chooses the
blank minimized explicitly, as in the example of
[§5.6](05-heuristics.md#sec-5-6).

## 5.8 The reflection about the main diagonal {#sec-5-8}

Let the board be square, and let the goal have the blank on the main
diagonal, as the goal of Korf (the blank in the first cell) does. The
transposition $T$ of the cells, $T(\text{row } i, \text{column } j) =
(\text{row } j, \text{column } i)$, maps adjacent cells to adjacent
cells. Let $\sigma(t)$ be the tile that the goal holds in the cell
$T(c^*_t)$, where $c^*_t$ is the goal cell of $t$, and let $\phi(s)$ be
the state that holds the tile $\sigma(t)$ in the cell $T(q_t)$, for
each tile $t$ of $s$ (the blank included,
[Figure 5.7](05-heuristics.md#fig-5-7)).

<a id="lem-5-9"></a>**Lemma 5.9** (The reflection is an automorphism).
The map $\phi$ is a bijection of the states, maps the moves of the
puzzle to moves, and fixes the goal; hence $h^*(\phi(s)) = h^*(s)$ for
each state $s$.

*Proof.* Since $T$ and $\sigma$ are bijections, so is $\phi$. The blank
is fixed by $\sigma$, since $T(c^*_0) = c^*_0$ when the goal cell of
the blank is on the diagonal. A move of $s$ exchanges the blank, in the
cell $b$, with the tile $x$ in an adjacent cell $a$; in $\phi(s)$ the
blank is in $T(b)$ and $\sigma(x)$ in $T(a)$, which is adjacent to
$T(b)$, and exchanging them gives $\phi$ of the successor. The goal
holds $t$ in $c^*_t$, and $\phi$ puts in $T(c^*_t)$ the tile
$\sigma(t)$, which is by definition the tile of the goal in $T(c^*_t)$;
i.e., $\phi$ gives the goal back. Hence, $\phi$ maps the paths from $s$
to the goal onto the paths from $\phi(s)$ to the goal, of the same
costs. $\square$

Thus, the sum of the same tables on $\phi(s)$ is another admissible
heuristic of $s$, since $h(\phi(s)) \le h^*(\phi(s)) = h^*(s)$, and it
is consistent if $h$ is, since $\phi$ maps moves to moves. The library
takes

$$
h_\phi(s) = \max \{ h(s), h(\phi(s)) \},
$$

which is the reflection of [[22]](Z-bibliography.md#ref-22), admissible
and, with the blank ignored, consistent by
[Lemma 2.5](02-best-first.md#lem-2-5). Of course, the reflection costs a second
lookup per table, and it is used only when it is valid, i.e., on a
square board whose goal has the blank on the diagonal, and when
`PDBOptions::reflect` asks for it (`AdditivePDB::reflected()` returns
whether it is used). The constructor of `AdditivePDB` computes the
arrays $T$ and $\sigma$ once, in $O(n)$ time, and line 4 of
Algorithm 5.4 builds the cells of $\phi(s)$ from them: the tile
$\sigma(t)$ of $\phi(s)$ is in the cell $T(q_t)$.

![Figure 5.7. The reflection about the main diagonal (top left to bottom right)
on the 15-puzzle with the goal of Korf (right): the state $s$
(left), two moves from the goal, has the tiles 1 and 5 out of place;
its reflection $\phi(s)$ (middle) holds $\sigma(1) = 4$ in the cell
transposed of that of 1 and $\sigma(5) = 5$ in the cell transposed of
that of 5, and it is also two moves from the
goal.](../figures/heuristics-reflection.svg){#fig-5-7}

The *dual lookup* of Zahavi et al. [[29]](Z-bibliography.md#ref-29),
which looks up the placement of the inverse permutation of the state,
is another admissible lookup of the same tables. It is not consistent,
and it pays off with the bidirectional pathmax of IDA$^*$
(`IDAOptions::bpmx`, [§4.4](04-memory-bounded.md#sec-4-4), since the next
release), which the library has, though not the dual lookup itself.

## 5.9 The encodings of the entries {#sec-5-9}

A table of the partition 7-8 of the 15-puzzle has more than half a
billion entries ([§5.11](05-heuristics.md#sec-5-11)), and the memory of
the entries decides both whether the tables fit and how often a lookup
misses the cache. Let $e_\pi(p) = (d_\pi(p) - m_\pi(p)) / 2$ be the
*excess* of the distance over the Manhattan distance of the tiles of
the pattern; by [Lemma 5.7](05-heuristics.md#lem-5-7) it is a
nonnegative integer, typically much smaller than the distance (cf.
[Figure 5.8](05-heuristics.md#fig-5-8)). At the lookup, the Manhattan
distance of the tiles is computed from a table of $k n$ bytes, and the
entries store the excess, or less. We list below the encodings of the
library ([Figure 5.8](05-heuristics.md#fig-5-8)).

* `ByteEntries` ([`PatternDatabase.h:537`][PatternDatabase.h:537]) stores
  $d_\pi$ in 8 bits per entry.
* `NibbleEntries` ([`PatternDatabase.h:602`][PatternDatabase.h:602], the
  default) stores $e_\pi$ in 4 bits per entry, saturated at 15; the value is
  $m_\pi + 2 e_\pi$. A saturated entry gives a smaller value, which is
  still admissible, and `clamped()` counts them (the test `pdb` checks
  that the tables of the 8-puzzle have none).
* `Mod3Entries` ([`PatternDatabase.h:690`][PatternDatabase.h:690]) stores
  $d_\pi \bmod 3$, five residues in a byte as the digits of a number in base 3
  ($3^5 = 243 \le 256$), i.e., $8 / 5 = 1.6$ bits per entry, after
  Breyer and Korf [[25]](Z-bibliography.md#ref-25).
* `ParityBitEntries` ([`PatternDatabase.h:769`][PatternDatabase.h:769]) stores
  $\lfloor d_\pi / 2 \rfloor \bmod 2$, one bit per entry: with the
  parity of $d_\pi$, which is that of $m_\pi$, it gives
  $d_\pi \bmod 4$, as in the 1-bit encoding of Clausecker and
  Reinefeld [[27]](Z-bibliography.md#ref-27).
* `MinNibbleEntries` ([`PatternDatabase.h:849`][PatternDatabase.h:849]) stores,
  for each group of $c$ consecutive ranks ($c$ a power of 2,
  `PDBOptions::compress`), the least excess of the group in 4 bits, i.e.,
  $4 / c$ bits per entry: the lossy max-compression of Felner et al.
  [[24]](Z-bibliography.md#ref-24), which here keeps the Manhattan
  distance of each placement exact.
* `SparseEntries` ([`PatternDatabase.h:951`][PatternDatabase.h:951]) stores a
  bit per entry that records whether its excess is nonzero, with a directory of
  rank and select of about $0.4$ bits per entry, and the nonzero excesses in 4
  bits each, in the order of their ranks; it is smaller than
  `NibbleEntries` when fewer than about 65% of the excesses are
  nonzero, at the price of a rank per lookup.

![Figure 5.8. The encodings of the entries of ranks 0 to 11 of the
table of [Figure 5.5](05-heuristics.md#fig-5-5): the distance $d$, the
Manhattan distance $m$ of the tiles of the pattern and the excess $e$;
the entries stored in a byte, in a nibble, modulo 3 and in one bit; the
least excess of each group of $c = 2$ ranks and the value it gives, in
rust where it is smaller than $d$ (the rank 5, of distance 4, gets
2).](../figures/heuristics-encodings.svg){#fig-5-8}

The values of `ByteEntries`, of `NibbleEntries` when no entry
saturates, and of `SparseEntries` (which saturates in the same way) when
no entry saturates, are the distances themselves; hence, they are
admissible and consistent as in [§5.6](05-heuristics.md#sec-5-6) and
[§5.7](05-heuristics.md#sec-5-7). Each of the other three needs an
argument.

### The relative encodings

In `Mod3Entries` and `ParityBitEntries`, the residues do not give the
value of a placement; however, they give the change of the value along
a move.

<a id="lem-5-10"></a>**Lemma 5.10** (The change from the residues).
With the blank ignored, let $p$ and $p'$ be adjacent placements and
$r$, $r'$ the residues of their distances modulo $M \in \{3, 4\}$.
Then

$$
d_\pi(p') - d_\pi(p) = \bigl( (r' - r + 1) \bmod M \bigr) - 1 .
$$

*Proof.* By [Lemma 5.7](05-heuristics.md#lem-5-7) the difference
$\delta$ is $+1$ or $-1$. If $\delta = 1$, then $r' - r \equiv 1$ and
the right-hand side is $2 - 1 = 1$; if $\delta = -1$, then $r' - r
\equiv -1$, $(r' - r + 1) \bmod M = 0$, and the right-hand side is
$-1$. The two cases are told apart, since $1 \not\equiv -1 \pmod M$ for
$M \ge 3$. $\square$

A move of the puzzle moves the tile of one pattern only, and therefore
the heuristic of a successor is that of its parent plus the change of
one table. This is DELTA in Algorithm 5.4 (`AdditivePDB::delta()`),
whose line 24 is the formula of Lemma 5.10, and CHILD-H calls it for
each successor; thus, A$^*$ needs the absolute value only for the
initial state. That one is found from the residues only, by a descent
to the goal ([Figure 5.9](05-heuristics.md#fig-5-9)).

<a id="thm-5-11"></a>**Theorem 5.11** (The value from the residues).
With the blank ignored, starting from a placement $p$ and moving each
time to a neighbor whose residue is that of the current placement
minus one modulo $M$, one reaches the goal placement in exactly
$d_\pi(p)$ steps; such a neighbor exists at each step before the
goal.

*Proof.* Let $q$ be the current placement, not the goal. The abstract
space is undirected with unit costs, and the next placement on a path
of least cost from $q$ to the goal is a neighbor of distance
$d_\pi(q) - 1$, whose residue is $r - 1 \bmod M$. Each neighbor has
distance $d_\pi(q) \pm 1$ ([Lemma 5.7](05-heuristics.md#lem-5-7)), and
those of distance $d_\pi(q) + 1$ have residue $r + 1 \bmod M \ne r - 1
\bmod M$. Hence, each neighbor with the residue sought is one step
closer, and the descent reaches the goal placement, the only one of
distance 0, after exactly $d_\pi(p)$ steps. $\square$

We give the descent as Algorithm 5.5 (`PatternTable::exact()`), which throws
`std::logic_error` if it finds no neighbor with the residue sought (a
case that Theorem 5.11 excludes for the tables that the library builds).

**Algorithm 5.5** (EXACT, the value of a placement from the residues
alone; $M = 3$ for `Mod3Entries`, 4 for `ParityBitEntries`).

```text
1  function EXACT_j(p)
2     v ← 0
3     while p ≠ goal(π_j) do
4        y ← (res_j(p) − 1) mod M
5        p ← a neighbor p' of p, i.e., p with one tile moved to an
6            adjacent cell free of the others, with res_j(p') = y
7        v ← v + 1
8     return v
```

Each step tries at most $4 k$ neighbors, i.e., $4 k$ ranks and
lookups; thus, the value of the initial state costs $O(k\, d_\pi(p))$
lookups per table ([Proposition 5.13](05-heuristics.md#prop-5-13)).

We remark that the argument needs adjacent placements to differ by
exactly one, i.e., the blank ignored (the constructor of `PatternTable`
refuses a relative encoding with the blank minimized,
[`PatternDatabase.h:1121`][PatternDatabase.h:1121]). It also needs the
heuristic to be the sum of the tables, since from the maximum of two
sums the change of one table cannot be told; for this reason
`SlidingTilePDB` refuses a relative encoding with the reflection
([`PatternDatabase.h:1988`][PatternDatabase.h:1988]).

![Figure 5.9. The value of a placement from its residues modulo 3,
on the table of [Figure 5.5](05-heuristics.md#fig-5-5). (a) From
$p = (2, 0)$, each step goes to a neighbor whose residue is one less,
and the goal placement is reached in 5 steps, i.e., $d = 5$. (b) The
neighbors of $(4, 0)$, of residue 0 and distance 3: four of them have
residue 1, i.e., distance 4, and one has residue 2, i.e., distance 2,
which is the one taken.](../figures/heuristics-descent.svg){#fig-5-9}

### The max-compression

In `MinNibbleEntries`, the ranks are grouped by $c$ consecutive ones,
with $G(p)$ the group of the rank of $p$, and the value of $p$ is
$m_\pi(p) + 2 \min_{p' \in G(p)} e_\pi(p')$, where the least excess is
saturated at 15.

<a id="prop-5-12"></a>**Proposition 5.12** (The max-compression). For
each placement $p$, $m_\pi(p) \le m_\pi(p) + 2 \min_{p' \in G(p)}
e_\pi(p') \le d_\pi(p)$; hence the sum of the max-compressed tables of
disjoint patterns is admissible and at least the Manhattan distance of
the tiles of the patterns. It is not consistent in general.

*Proof.* The excesses are nonnegative
([Lemma 5.7](05-heuristics.md#lem-5-7)), which gives the first
inequality. The least excess of the group is at most $e_\pi(p)$, and the
saturation can only lower it, which gives the second, since $m_\pi(p) +
2 e_\pi(p) = d_\pi(p)$. The sum is then at most the sum of the
distances, which is admissible by [Theorem 5.6](05-heuristics.md#thm-5-6).
For the last claim, on the table of
[Figure 5.5](05-heuristics.md#fig-5-5) with $c = 2$ the adjacent
placements $(1, 0)$ and $(2, 0)$, of ranks 5 and 10, have the values 2
and 5 (Exercise 5.10), whereas a heuristic consistent along a move of
cost 1 changes by at most 1. $\square$

A$^*$ may thus reopen nodes on these tables. Felner et al.
[[24]](Z-bibliography.md#ref-24) store the least distance of the group
instead of the least excess. Neither value dominates the other in
general (the placement of least excess may have a larger Manhattan
distance than $p$, or a smaller one), but only the second is always at
least the Manhattan distance of the pattern, by Proposition 5.12; that
it loses less on the tables of the sliding-tile puzzles is a
motivation, not a theorem. The groups are aligned to $c$ and the blocks
of [Lemma 5.4](05-heuristics.md#lem-5-4) (ii) to $n - k + 1$; thus, a
group with $c \le n - k + 1$ meets at most two blocks and holds
placements that differ mostly in the cell of the last tile.

### The cost of the lookups and the size of the patterns

<a id="prop-5-13"></a>**Proposition 5.13** (The cost of a lookup). Let
the partition have $m$ patterns of $k_1, \ldots, k_m$ tiles, $\sum_j k_j
\le n - 1$. With an absolute encoding, H of Algorithm 5.4 takes $O(n)$
operations and $m$ accesses to the tables, twice as many with the
reflection, plus one rank of the directory per table with
`SparseEntries`; CHILD-H takes the same. With a relative encoding,
CHILD-H takes $O(k_j)$ operations and 2 accesses to the table of the
tile moved, and EXACT of a placement $p$ of $\pi_j$ takes $O(k_j^2\,
d_{\pi_j}(p))$ operations and at most $4 k_j\, d_{\pi_j}(p) + 1$
accesses.

*Proof.* SUM gathers $k_j$ cells and computes a rank and a Manhattan
distance in $O(k_j)$ operations per pattern
([Lemma 5.4](05-heuristics.md#lem-5-4)), with one access to the
entries, and line 4 of Algorithm 5.4 takes $O(n)$; VALUE takes $O(1)$
operations but for the rank of `SparseEntries`. CHILD-H changes two
cells of $q$ and calls H, or DELTA, which computes two residues of one
table. By [Theorem 5.11](05-heuristics.md#thm-5-11), EXACT makes
$d_{\pi_j}(p)$ steps, each of which tries at most $4 k_j$ moves, each
with a rank of $O(k_j)$ operations and one access. $\square$

<a id="prop-5-14"></a>**Proposition 5.14** (Larger patterns). (i) The
additive heuristic of the $n - 1$ patterns of one tile, with either
rule of the blank, is the Manhattan distance. (ii) If $\pi$ and $\pi'$
are disjoint, then $d_{\pi \cup \pi'}(p, p') \ge d_\pi(p) + d_{\pi'}(p')$
for each placement $(p, p')$ of $\pi \cup \pi'$, with either rule; hence
merging two patterns of a partition never decreases the additive
heuristic.

*Proof.* (i) With the blank ignored the abstract space of one tile is
the board, in which the distance between two cells is their Manhattan
distance. With the blank minimized, the blank reaches all the cells but
that of the tile at no cost, since the board less one cell is connected
on the boards of at least $2 \times 2$ cells; thus, the tile moves to
any adjacent cell at cost 1, and the distance is again the Manhattan
distance. (ii) A path of the space of $\pi \cup \pi'$ moves one tile per
move of cost 1, each time into a cell free of the tiles of $\pi \cup
\pi'$ (and with the blank minimized, into the region of the blank). Its
moves of the tiles of $\pi$ are then moves of the space of $\pi$, into
a cell free of the tiles of $\pi$ (and of the region of the blank of
that space, which contains the region in the larger space), and its
other moves change no placement of $\pi$, or are moves of the blank of
cost 0 in the space of $\pi$. Thus, its cost is at least the sum of the
costs of its projections on $\pi$ and on $\pi'$, which are paths to the
goal placements, and at least $d_\pi(p) + d_{\pi'}(p')$. $\square$

By (i), (ii) and [Theorem 2.15](02-best-first.md#thm-2-15), a partition
into patterns larger than single tiles dominates the Manhattan
distance, which is the reason for the patterns. Between consistent
heuristics, [Theorem 2.15](02-best-first.md#thm-2-15) bounds the
expansions when the domination is strict on the states that are not
goals, whereas a mere domination bounds them only below the last layer
of $f$.

## 5.10 Files and the cache of the tables {#sec-5-10}

Building the largest tables (the 24-puzzle, the partition 7-8 of the
15-puzzle) is far more expensive than a search on them; hence, the
tables are built once and saved. `PatternTable::save()`
([`PatternDatabase.h:1314`][PatternDatabase.h:1314]) writes a table, in
little-endian order, with a header (the magic `PBeFSPDB`, the version of
the format, the board, the rule of the blank, the code of the encoding
and its parameter, the tiles and the goal), the number of the entries,
the length and the bytes of the payload, and a checksum of everything
before it. The file is written under a temporary name in the same
directory and then renamed; since a rename within a directory replaces
the name at once on the file systems of POSIX, a reader never sees a
file half written. Conversely, `load()` rejects, by throwing
`std::runtime_error`, a file that is truncated, of another version,
whose checksum differs, or that holds another table (another pattern,
goal, rule or encoding). With a cache directory (`PDBOptions::cache`),
`PatternTable::cached()`
([`PatternDatabase.h:1405`][PatternDatabase.h:1405]) runs Algorithm 5.6,
in which the *file* of a table is the name that `file_name()` derives
from the board, the rule, the encoding, its parameter, the tiles and a
checksum of the goal.

**Algorithm 5.6** (CACHED, a table from a cache directory).

```text
1  function CACHED(dir, π, rule, Enc, c)
2     if the file of (π, rule, Enc, c) is in dir and loads then
3        return it
4     if the file of (π, rule, byte, 1) is in dir and loads then
5        d ← its distances
6     else d ← BUILD(π, rule);  save d as (π, rule, byte, 1)
7     t ← the encoding Enc of d with the parameter c
8     if (Enc, c) ≠ (byte, 1) then save t as (π, rule, Enc, c)
9     return t
```

Here BUILD is Algorithm 5.2 or 5.3. A table returned by CACHED is the
encoding of the distances of Theorem 5.5, up to the corruptions of a
file that its checksum does not detect: a checksum of 64 bits detects
any change of a file with a probability close to 1, but not with
certainty, and this is the only claim of this section that we do not
prove. In the test `pdb` we check the round trip, the rejection of a
truncated, a corrupted and a foreign file, and the reuse of the cache.

## 5.11 Sizes {#sec-5-11}

The table of a pattern of $k$ tiles has $N = n! / (n - k)!$ entries. The
partitions of the library (7-8 and 6-6-6-6 of
[[22]](Z-bibliography.md#ref-22), 6-6-3 and 5-5-5 of
[[23]](Z-bibliography.md#ref-23)) give the sizes of the following table,
computed from $N$ and from the bits per entry of each encoding. In the
table, "partition" gives the sizes of the patterns, with the puzzle (15
or 24) in parentheses, "entries" the entries summed over the patterns
(e.g., $57657600 + 518918400$ for the patterns of 7 and 8 tiles of the
partition 7-8), and the next columns the bytes with 8 bits per entry
(`ByteEntries`), 4 bits (`NibbleEntries`), the residues modulo 3
(`Mod3Entries`) and 1 bit (`ParityBitEntries`). The last column, "min",
gives the max-compression by $c = 8$ for 7-8 and by $c = 16$ for 5-5-5,
the groups of the benchmark of [§5.18](05-heuristics.md#sec-5-18), and
is empty for the partitions that the benchmark does not compress.

| partition | entries | 8 bits | 4 bits | mod 3 | 1 bit | min |
|---|---|---|---|---|---|---|
| 7-8 (15) | 576576000 | 576 MB | 288 MB | 115 MB | 72 MB | 36 MB |
| 6-6-3 (15) | 11534880 | 11.5 MB | 5.8 MB | 2.3 MB | 1.4 MB | |
| 5-5-5 (15) | 1572480 | 1.6 MB | 786 KB | 314 KB | 197 KB | 49 KB |
| 6-6-6-6 (24) | 510048000 | 510 MB | 255 MB | 102 MB | 64 MB | |

A table with the blank minimized has the same size (cf.
[§5.5](05-heuristics.md#sec-5-5)), but its construction needs $N (n -
k) / 4$ more bytes for the states of Algorithm 5.3, i.e., about 1 GB for
the pattern of 8 tiles of the 15-puzzle.

## 5.12 When the heuristic does not help {#sec-5-12}

Recall that the time of a search is the number of its expansions times
the time of an expansion ([§2.10](02-best-first.md#sec-2-10)). Thus, a
search that is too slow is too slow for one of these two reasons, and
the counters of the `SearchStats` usually indicate which one, and what
one may try.

* *Reexpansions.* If `reexpanded` is positive, the heuristic is not
  consistent ([Theorem 2.13](02-best-first.md#thm-2-13)); a heuristic
  meant to be consistent then has an error, and an inconsistent one
  (e.g., the blank minimized) may cost more in reexpansions than it
  saves in expansions. On a domain whose states can all be enumerated,
  the tests of the library check the admissibility and the consistency
  of a heuristic on each state and each move (the 8-puzzle has $9!/2 =
  181440$ states, `check_heuristic8` in [`test/test.cpp`][test.cpp]). The same
  check on a small instance of a new domain is the quickest diagnosis.
* *Expansions.* The number of expansions is fixed by the heuristic up to
  the ties ([Theorem 2.14](02-best-first.md#thm-2-14)); a stronger
  admissible heuristic (larger patterns, the reflection, the blank
  minimized) reduces it, and the mean heuristic over a sample of states,
  which `PDBBench --mode table` reports, is a first estimate of the
  gain. If even a heuristic with a large weight does not solve the
  instance (a weighted A$^*$, which the library obtains by a wrapper of
  the domain, [§2.2](02-best-first.md#sec-2-2)), the instance is
  probably very hard for any optimal search. If an instance seems never
  to be solved, one should check that it is solvable at all:
  `SlidingTile` refuses a start whose permutation has the wrong parity
  ([`SlidingTile.h:253`][SlidingTile.h:253]), while on a grid A$^*$ proves the
  absence of a path only after exhausting the component of the start.
* *Time per expansion.* The rate of expansions (`expanded / seconds`)
  falls when the heuristic is costly: a lookup of a table much larger
  than the cache misses on most expansions, and a smaller encoding
  ([§5.9](05-heuristics.md#sec-5-9)) may then be faster even with more
  expansions. The data structures of
  [Chapter 3](03-data-structures.md#ch-3) are the other cost.
* *Memory.* If the search stops with `Status::node_limit`, or the memory
  runs out, `stored` measures the nodes held. Furthermore, the searches
  of [Chapter 4](04-memory-bounded.md#ch-4) trade time for memory, and
  IDA$^*$ with a pattern database is the method of
  [[22]](Z-bibliography.md#ref-22) for the 24-puzzle (the test `tiles24`
  runs it with patterns of 3 tiles).

## 5.13 The pattern databases of any abstraction {#sec-5-13}

All the tables of the previous sections rest on the structure of the
sliding-tile puzzles: the rank of a placement, the moves of a tile and
the Manhattan distance of a pattern are those of the board. The header
[`AbstractionPDB.h`][AbstractionPDB.h] gives instead the construction
for any abstraction whose states are ranked, i.e., indexed by the
integers of $[0, N)$, and whose edges have small integer costs; the
permutation puzzles of [§5.15](05-heuristics.md#sec-5-15) and the
Towers of Hanoi of [§5.16](05-heuristics.md#sec-5-16) are built on it.
Such an abstraction is described by the concept `AbstractSpace`, in
which `size()` is $N$, `for_each_goal( f )` calls `f( r )` for each
abstract goal $r$, and `for_each_predecessor( r , f )` calls `f( r' , c
)` for each edge $(r', r)$ of cost $c \in \{1, \ldots, 254\}$; both are
`const` and may be called by many threads at once.

```cpp
--8<-- "snippets/heuristics-sig-abstractspace.cpp"
```

The edges are meant to be those of an abstraction of the moves of a domain in
the sense of [Definition 5.1](05-heuristics.md#def-5-1); then the distance of
the image of a state is at most the cost of each of its paths to a goal, and
its table is a consistent heuristic by [Proposition
5.2](05-heuristics.md#prop-5-2). Of course, the concept cannot check this,
which is the responsibility of whoever writes the space. The table holds, for
each abstract state $r$, the least cost $\delta(r)$ of a path from $r$ to an
abstract goal, which `abstract_distances( space , threads )` computes on
`threads` workers of an executor (all the cores if 0) by Algorithm 5.7, the
pseudocode of the Doxygen comment of the header. This is the algorithm of Dial
[[65]](Z-bibliography.md#ref-65), whose buckets are here not lists but the
layers of the table itself: the entries of value $d$ are final when the layer
$d$ is scanned, since all the edges cost at least 1, and each of them lowers
the value of its predecessors to $d + c$. Also, the table is cut into blocks of
$2^{14}$ entries, each with the least value $\mathrm{lo}[B]$ not yet scanned;
thus, a layer skips the blocks that hold none of its entries, which are most of
them in the first and in the last layers.

**Algorithm 5.7** (DISTANCES, the table of an abstract space by layers).

```text
 1  procedure DISTANCES(S)
 2     h[r] ← ∞ for each r ∈ [0, N);  h[g] ← 0 for each goal g
 3     lo[B] ← least h of the block B;  next[B] ← ∞
 4     d ← 0
 5     while d < ∞ do
 6        for each block B with lo[B] ≤ d do          ▷ in parallel
 7           m ← ∞
 8           for each r ∈ B do
 9              if h[r] = d then
10                 for each predecessor r' of r, by an edge of cost c, do
11                    if d + c < h[r'] then          ▷ by compare-and-swap
12                       h[r'] ← d + c
                         next[B(r')] ← min(next[B(r')], d + c)
13              else if d < h[r] < ∞ then m ← min(m, h[r])
14           lo[B] ← m
15        lo[B] ← min(lo[B], next[B]);  next[B] ← ∞ for each block B
16        d ← min_B lo[B]
```

As in [§5.5](05-heuristics.md#sec-5-5), the entries take one byte each, the
value 255 standing for $\infty$, and the blocks are handed to the workers by a
shared counter, one at a time. Lines 11 and 12 are a loop of compare-and-swap
on the entry, which ends as soon as the entry holds at most $d + c$, followed,
when the entry was lowered, by a loop of compare-and-swap that lowers
$\mathrm{next}$ of its block. The writes of a layer go to $\mathrm{next}$,
since $\mathrm{lo}$ is read by the workers during the layer: a block scanned at
line 14 forgets the entries lowered after it read them, and line 15, which runs
after the workers of the layer have joined, brings them back. With unit costs
Algorithm 5.7 is a breadth-first search by layers, as Algorithm 5.2, and with
integer costs it is a uniform-cost search, backward from the goals. Two checks
are made at the end of each layer. If some relaxation of the layer had $d + c
\ge 255$ (whether or not it would have lowered the entry), `abstract_distances`
throws `std::logic_error` ([`AbstractionPDB.h:248`][AbstractionPDB.h:248]); it
throws as well if the least value of line 16 is not above $d$, which only an
edge of cost 0, excluded by the concept, can cause
([`AbstractionPDB.h:256`][AbstractionPDB.h:256]).

<a id="thm-5-15"></a>**Theorem 5.15** (The construction by layers). Let
the edges of an `AbstractSpace` have the costs of $\{1, \ldots, 254\}$,
let $\delta(r)$ be the least cost of a path from $r$ to a goal ($\infty$
if there is none), and let $D_0 < D_1 < \cdots < D_L$ be the distinct
finite values of $\delta$. (i) If no edge $(r', r)$ of cost $c$ has
$\delta(r) + c \ge 255$ with $\delta(r)$ finite, Algorithm 5.7, on any
number of workers and in any interleaving, runs its loop with $d = D_0,
D_1, \ldots, D_L$ in this order, scans at the layer $D_k$ exactly the
blocks that hold an entry at distance $D_k$, and returns $h[r] =
\delta(r)$ for each $r$ with $\delta(r)$ finite and $h[r] = 255$ for the
others. (ii) Otherwise it throws `std::logic_error`, at the end of the
first layer $D_k$ for which such an edge enters an entry at distance
$D_k$. (iii) Let $\beta_k$ be the number of the blocks that hold an entry
at distance $D_k$, $n_b = \lceil N / 2^{14} \rceil$ the number of the
blocks, and $N_f$ the number of the entries of finite distance. The
construction makes $N_f$ calls of `for_each_predecessor`, reads at most
$2^{14} \sum_k \beta_k \le 2^{14} \min\{(L + 1)\, n_b, N_f\}$ entries,
and takes $O((L + 1)\, n_b)$ operations more for lines 6 and 15; it
takes $N + 2 n_b$ bytes.

*Proof.* All the values written at line 12 are $d + c$, with $d = h[r]$
the cost of a path from $r$ to a goal (by induction on the writes) and
$(r', r)$ an edge of cost $c$; hence, $h[r'] \ge \delta(r')$ holds at
all times, and an entry of infinite distance is never written. We show
by induction on $k$ that the $k$-th iteration of the loop starts with $d
= D_k$ and with (a) $h[r] = \delta(r)$ for each $r$ with $\delta(r) <
D_k$, which was scanned at the layer $\delta(r)$; (b) $h[r] = D_k$ if
and only if $\delta(r) = D_k$; and (c) $\mathrm{lo}[B]$ equal to the
least value in $(D_{k-1}, 255)$ of the entries of $B$ (in $[0, 255)$ for
$k = 0$), 255 if there is none. For $k = 0$, the goals are the entries
of value $0 = D_0$, the others are 255, and line 3 gives (c). Assume (a)
to (c) at the start of the layer $d = D_k$. The workers write only
values $d + c > d$, and only to lower an entry; hence, the set of the
entries of value $d$ does not change during the layer, and by (b) it is
the set of the entries at distance $D_k$. By (c), the blocks with
$\mathrm{lo}[B] \le d$ are exactly those that hold one of them, and
each block is taken by one worker; thus, each such entry is scanned
exactly once. The loop of compare-and-swap of a relaxation ends with
$h[r'] \le d + c$, and therefore, after the layer, $h[r'] \le D_k + c$
for each edge $(r', r)$ of cost $c$ into an entry $r$ at distance $D_k$.
Now (a) holds for $k + 1$, since the entries at distance less than
$D_{k+1}$ are those at distance at most $D_k$. For (b), let $\delta(r)
= D_{k+1}$, and let $q$ be the next state on a path of least cost from
$r$ to a goal, by an edge of cost $c \ge 1$. Then $\delta(q) = D_{k+1} -
c \le D_k$, $q$ has been scanned with its exact value, and $h[r] \le
\delta(q) + c = \delta(r)$, i.e., $h[r] = D_{k+1}$ since $h[r] \ge
\delta(r)$; an entry at a larger distance has $h[r] \ge \delta(r) >
D_{k+1}$, and one at a smaller distance has $h[r] \le D_k$. For (c),
consider a block $B$ after line 15 and an entry $e$ of $B$ whose current
value $v$ is in $(D_k, 255)$. If $e$ was last written during the layer,
$v$ was also offered to $\mathrm{next}[B]$ by the compare-and-swap that
follows the write. Otherwise, $v$ is the value that the scan of $B$ read
at line 13, if $B$ was scanned, or a value that $e$ had at the start of
the layer, which by (c) is at least the old $\mathrm{lo}[B]$, if it was
not (such a block holds no entry of value $D_k$). Hence, the new
$\mathrm{lo}[B]$ is at most $v$. Conversely, each term of the minimum of
line 15 is a value that an entry of $B$ held during the layer, in $(D_k,
255)$, and the current value of that entry is not larger and still
above $D_k$, since entries are only lowered, to values above $D_k$.
Thus, (c) holds for $k + 1$, and line 16 sets $d$ to the least value
above $D_k$ in the table, which by (b) is $D_{k+1}$; after $D_L$ no
value is in $(D_L, 255)$, line 16 sets $d = 255$, and the loop ends.
The end of each layer is a join of the workers, which orders the writes
of a layer before the reads of the next one; within a layer the entries
and $\mathrm{next}$ are accessed by atomic operations, and
$\mathrm{lo}[B]$ only by the worker that took $B$. (ii) By the
induction, the entries scanned at the layer $D_k$ are those at distance
$D_k$, and the check of [`AbstractionPDB.h:223`][AbstractionPDB.h:223]
is made for each edge entering them, before the comparison with
$h[r']$. The first layer at which an edge with $D_k + c \ge 255$ enters
a scanned entry raises the flag, and the throw follows the join. If
some entry had a finite distance above 254, a path of least cost from it
would contain an edge $(r', r)$ with $\delta(r) \le 254 < \delta(r') =
\delta(r) + c$, and the throw would occur. (iii) Each entry of finite
distance is scanned once, with one call of `for_each_predecessor`, and a
scanned block costs $2^{14}$ reads. A block is scanned at most once per
layer and only at the layers of the distances of its entries; hence,
$\sum_k \beta_k \le (L + 1)\, n_b$, and $\sum_k \beta_k \le N_f$, since
each pair of a block and of a layer at which it is scanned holds an
entry of its own. Lines 6 and 15 visit the $n_b$ blocks once per layer,
and the memory is the byte per entry and the two bytes of $\mathrm{lo}$
and $\mathrm{next}$ per block. $\square$

Note that the condition of (i) is slightly stronger than "every
distance is at most 254": with unit costs and a space whose edges come
in both directions, as all those of the library, a table whose largest
distance is 254 is refused, whereas the construction of
[§5.5](05-heuristics.md#sec-5-5) accepts it. Also, the bound (iii) is
better than the $O((D + 1) N)$ reads of Algorithm 5.2 when the entries
of each distance are concentrated in few blocks, which the
lexicographic ranking favors ([Lemma 5.4](05-heuristics.md#lem-5-4)
(ii)). With the ranking of Myrvold and Ruskey of
[§5.14](05-heuristics.md#sec-5-14), whose ranks have no locality, it
degrades to the scan of all the blocks at all the layers. The test
`abstraction` checks (i) against the algorithm of Dijkstra on a space of
$10^5$ states with the costs 1 to 2 and 1 to 4, with chords between $r$
and $2r$ and 7 unreachable states, on 3 workers, and (ii) on a path of
300 states.

The distances are stored by the class template `AbstractionTable< B >`,
with $B \in \{4, 8\}$ bits per entry, whose constructor takes the vector
of `abstract_distances`. A value above $2^B - 1$ is stored as $2^B -
1$, and thus with $B = 4$ an entry of 255 becomes 15. Its lookups are
`operator[]( r )`, and `size()`, `bytes()` and `histogram()` (the number
of the entries of each value) describe it. We now show that the
saturation keeps both properties of the table.

<a id="lem-5-16"></a>**Lemma 5.16** (Saturation). If $h$ is admissible,
or consistent, with nonnegative costs, so is $\min\{h, M\}$ for each
constant $M \ge 0$.

*Proof.* Admissibility is immediate, since $\min\{h, M\} \le h$. For
consistency, let $(u, v)$ be an edge of cost $c \ge 0$. If $h(v) \ge M$,
then $\min\{h(u), M\} \le M \le c + \min\{h(v), M\}$; otherwise
$\min\{h(u), M\} \le h(u) \le c + h(v) = c + \min\{h(v), M\}$. Both
values are 0 at a goal. $\square$

A table is saved and loaded with a key of 64 bits that its owner
computes from the abstraction (the goal, the pattern, the ranking and
$B$, for the tables of [§5.15](05-heuristics.md#sec-5-15) and
[§5.16](05-heuristics.md#sec-5-16)). `save( path , key )`
([`AbstractionPDB.h:500`][AbstractionPDB.h:500]) writes, in
little-endian order, the magic `PBeFSABS`, the version of the format
(`file_version`, 1), $B$, the key, the number of the entries, the words
of 64 bits of the packed entries, and a checksum of everything before
it; a table of groups of $C > 1$ ranks ([§5.16](05-heuristics.md#sec-5-16))
writes the version 2, with $C$ after the number of the entries, and a
`Mod3Table` the version 2 with the code 3 in place of $B$ and the bytes of
its residues in place of the words. The checksum chains the mixing function of
SplitMix64
([§1.5](01-introduction.md#sec-1-5)) over the words of the file, and,
as in [§5.10](05-heuristics.md#sec-5-10), the file is written under a
temporary name in the same directory and then renamed.
`load( path , key , n )` throws `std::runtime_error` if the file cannot
be read, has a wrong length, fails the checksum, or holds another table
(another magic, version, $B$, key or number of entries). Finally,
`cached( dir , name , key , n , make )` returns the table of the file
`dir/name` if it exists and loads; otherwise, it builds the table by
`make()` (which returns the distances, typically by
`abstract_distances`), creates the directory if needed, and saves the
table there, whereas with `dir` empty it only builds it. A file that
does not load is thus built again and overwritten. As in
[§5.10](05-heuristics.md#sec-5-10), the only claim of this paragraph
that we do not prove is that a checksum of 64 bits detects all the
corruptions. We quote the declarations by hand, since they come with
their bodies:

```cpp
template< WorkerExecutor Executor = ThreadPool , AbstractSpace S >
[[nodiscard]] std::vector< std::uint8_t > abstract_distances(
 const S & space , unsigned threads = 0 );

template< unsigned B = 8 >
class AbstractionTable {
 public:
 static constexpr unsigned bits = B;
 static constexpr std::uint32_t file_version = 1;
 AbstractionTable( void ) = default;
 explicit AbstractionTable( const std::vector< std::uint8_t > & h );
 [[nodiscard]] unsigned operator[]( std::uint64_t r ) const noexcept;
 [[nodiscard]] std::uint64_t size( void ) const noexcept;
 [[nodiscard]] std::size_t bytes( void ) const noexcept;
 [[nodiscard]] std::vector< std::uint64_t > histogram( void ) const;
 void save( const std::string & path , std::uint64_t key ) const;
 [[nodiscard]] static AbstractionTable load( const std::string & path ,
                                             std::uint64_t key ,
                                             std::uint64_t n );
 template< class Make >
 [[nodiscard]] static AbstractionTable cached( const std::string & dir ,
                                               const std::string & name ,
                                               std::uint64_t key ,
                                               std::uint64_t n ,
                                               Make && make );
 [[nodiscard]] static std::uint64_t checksum( const std::uint8_t * b ,
                                              std::size_t n ) noexcept;
 };
```

Here `WorkerExecutor` is the concept of the executors of the workers and
`ThreadPool` the default one ([§1.6](01-introduction.md#sec-1-6)). We
remark that the construction holds at the same time the $N$ bytes of the
distances and the $N B / 8$ bytes of the packed table, into which the
constructor of `AbstractionTable` copies them; this peak, larger than the
table, decides whether a table can be built on a machine. When it does not
fit, or the workers cannot be started (e.g., under a limit of the address
space that their stacks exceed), the construction ends with the exception
of the allocation (`std::bad_alloc`, or the `std::system_error` of a thread
that does not start) in the caller, every worker started having been
joined, for the tables of the sliding-tile puzzles as for these (the test
`pdb-failure`, and `abstraction` for `abstract_distances()`).

## 5.14 Ranking the k-permutations {#sec-5-14}

The abstract states of the permutation puzzles are the $k$-permutations
of $n$ items, i.e., the sequences $a = (a_0, \ldots, a_{k-1})$ of $k$
distinct values of $[0, n)$, where $a_i$ is the position of the $i$-th
object of a pattern; there are $N = n! / (n - k)!$ of them, which
`k_permutations( n , k )` computes (0 if $k > n$ or if $N$ does not fit
in 64 bits). The header [`Permutation.h`][Permutation.h] gives three
bijections between them and $[0, N)$, each a model of the concept
`Ranking`: `R( n , k )` builds the ranking, `size()` is $N$, `rank( a )`
is the rank of the $k$ values at `a`, and `unrank( r , a )` writes the
values of the rank $r$ into `a`. Both use no state but the stack, and
therefore many threads may call them at once. Each ranking has a `name`
("lex", "tree" and "mr"), which enters the names of the files of the
tables, and its constructor throws `std::invalid_argument` if $n$
exceeds its limit, if $k > n$, or if $N$ does not fit in 64 bits (for
the full permutations, if $n > 20$, since $20! < 2^{64} < 21!$).

```cpp
--8<-- "snippets/heuristics-sig-ranking.cpp"
```

* `LexRanking`, for $n \le 64$, is the lexicographic rank of
  [§5.4](05-heuristics.md#sec-5-4) with the indices from 0: the digits
  are $d_i = a_i - |\{j < i : a_j < a_i\}| \in [0, n - i)$, the rank is
  $\sum_i d_i \prod_{j > i} (n - j)$, and the set of the values already
  seen is a word of 64 bits, so that Algorithm 5.1 applies as it is:
  each digit is a population count, and each inverse digit clears the
  $d_i$ lowest bits of the word of the free values and takes the lowest
  one left. By [Lemma 5.4](05-heuristics.md#lem-5-4), its rank takes
  $O(k)$ operations and its unrank $O(k + \sum_i d_i) = O(k\,n)$, and two
  ranks of a block of $n - k + 1$ consecutive ranks differ only in the
  last item.
* `TreeRanking`, for $n \le 256$, gives the same lexicographic rank by a
  complete binary tree of counters over the values, after Bonet
  [[62]](Z-bibliography.md#ref-62), Algorithm 5.8.
* `MyrvoldRuskeyRanking`, for $n \le 256$, is the linear-time ranking of
  Myrvold and Ruskey [[34]](Z-bibliography.md#ref-34) restricted to $k$
  items, Algorithm 5.9.

Since the header has no pseudocode for the last two, Algorithms 5.8 and
5.9 transcribe the formulae of its comments. In Algorithm 5.8 the tree
has $2^L \ge n$ leaves, where $L$ is the least such integer, the node $v
\ge 1$ has the children $2v$ and $2v + 1$, and the leaf of the value $x$
is $2^L + x$; the counters are a local array of 512 entries.

**Algorithm 5.8** (RANK and UNRANK by a tree of counters).

```text
 1  function RANK(a)
 2     c[v] ← 0 for each node v;  r ← 0
 3     for i ← 0 to k − 1 do
 4        v ← 2^L + a_i;  below ← 0
 5        while v > 1 do
 6           if v is a right child then below ← below + c[v − 1]
 7           c[v] ← c[v] + 1;  v ← ⌊v / 2⌋
 8        r ← r · (n − i) + (a_i − below)
 9     return r
10  function UNRANK(r)
11     for i ← k − 1 down to 0 do
12        d_i ← r mod (n − i);  r ← r div (n − i)
13     c[2^L + x] ← [x < n] for each x;  c[v] ← c[2v] + c[2v + 1] for v < 2^L
14     for i ← 0 to k − 1 do
15        v ← 1;  x ← d_i
16        while v < 2^L do
17           c[v] ← c[v] − 1;  v ← 2v
18           if x ≥ c[v] then x ← x − c[v];  v ← v + 1
19        c[v] ← 0;  a_i ← v − 2^L
20     return a
```

<a id="lem-5-17"></a>**Lemma 5.17** (The tree of counters). Algorithm
5.8 computes the rank of `LexRanking` and its inverse. Its rank takes
$O(k L) = O(k \log n)$ operations besides the clearing of line 2, and its
unrank $O(2^L + k L) = O(n + k \log n)$, the term $2^L$ being the
construction of the tree of line 13 at each call.

*Proof.* In RANK, $c[v]$ counts, for each node $v \ge 2$, the values of
$a_0, \ldots, a_{i-1}$ in the leaves below $v$, since line 7 adds 1 to
all the nodes on the path of $a_i$ but the root. The left siblings of
the nodes on the path from the leaf of $a_i$ to the root are the roots
of disjoint subtrees whose leaves are exactly the values smaller than
$a_i$; hence, line 6 sums to $|\{j < i : a_j < a_i\}|$, and line 8 adds
the digit $d_i$ of the lexicographic rank by the rule of Horner. In
UNRANK, $c[v]$ counts the values below $v$ not yet taken, by line 13 at
the start. By induction on the depth, if $x < c[v]$ then the $(x +
1)$-th free value below $v$ is the $(x + 1)$-th below its left child
when $x < c[2v]$, and the $(x - c[2v] + 1)$-th below its right child
otherwise, which is line 18. Hence, the loop of lines 16 to 18 reaches
the leaf of the $(d_i + 1)$-th free value, which is line 13 of
Algorithm 5.1, and lines 17 and 19 remove it from the counts on its
path. The bounds follow from the $L$ levels of each path and from the
$2^{L+1} - 1$ nodes of line 13. $\square$

The counters of RANK never exceed $2^{L-1} \le 128$, the number of the
leaves below a child of the root, and are bytes, whereas those of
UNRANK reach $n \le 256$ at the root, and have 16 bits. We remark that
the comment of the header gives $O(k \log n)$ for both directions, which
leaves out the $O(n)$ of line 13; with $n$ up to 256 and $k$ often close
to $n$ the difference is a constant.

**Algorithm 5.9** (RANK and UNRANK of Myrvold and Ruskey on $k$ items).

```text
 1  function UNRANK(r)
 2     π ← (0, 1, …, n − 1)
 3     for j ← 0 to k − 1 do
 4        e_j ← r mod (n − j);  r ← r div (n − j)
 5        exchange π[n − 1 − j] and π[e_j]
 6        a_j ← π[n − 1 − j]
 7     return a
 8  function RANK(a)
 9     π ← (0, 1, …, n − 1);  π⁻¹ ← π;  r ← 0;  m ← 1
10     for j ← 0 to k − 1 do
11        e_j ← π⁻¹[a_j]
12        r ← r + m · e_j;  m ← m · (n − j)
13        exchange π[n − 1 − j] and π[e_j], and update π⁻¹
14     return r
```

Thus, the rank is $\sum_j e_j \prod_{l < j} (n - l)$, with $e_j \in [0,
n - j)$ the position exchanged with $n - 1 - j$ at the step $j$. For $k
= n$, UNRANK runs the steps of the function unrank1 of
[[34]](Z-bibliography.md#ref-34), i.e., $\pi[i - 1] \leftrightarrow
\pi[r \bmod i]$ followed by $r \leftarrow \lfloor r / i \rfloor$ for $i
= n, n - 1, \ldots$, and RANK is its function rank1;
[Figure 5.10](05-heuristics.md#fig-5-10) follows UNRANK on an example.

![Figure 5.10. UNRANK of Algorithm 5.9 for $r = 37$, $n = 5$ and $k = 3$:
each row is the array $\pi$ before the step $j$, with the two places
that the step exchanges in violet and the places already read at the
right end; the digits $e_0 = 2$, $e_1 = 3$ and $e_2 = 1$ give $a = (2,
3, 1)$, and RANK of $(2, 3, 1)$ gives back $2 + 3 \cdot 5 + 1 \cdot 5
\cdot 4 = 37$.](../figures/heuristics-myrvold.svg){#fig-5-10}

<a id="lem-5-18"></a>**Lemma 5.18** (The ranking of Myrvold and Ruskey).
Algorithm 5.9 is a bijection between $[0, N)$ and the $k$-permutations
of $n$ items, with RANK its inverse; both take $O(n + k)$ operations.

*Proof.* Let $\pi_j$ be the array before the step $j$, in UNRANK or in
RANK. The step $l$ moves a value into the position $n - 1 - l$, and the
later steps exchange only positions below it; hence, the positions $n -
j, \ldots, n - 1$ of $\pi_j$ hold $a_{j-1}, \ldots, a_0$, and the
positions $0, \ldots, n - 1 - j$ hold the other $n - j$ values. In
UNRANK, $e_j \le n - 1 - j$, and line 6 gives $a_j = \pi_j[e_j]$, a
value not among $a_0, \ldots, a_{j-1}$; thus, the output is a
$k$-permutation. In RANK on a $k$-permutation $a$, the array $\pi_j$
depends only on $e_0, \ldots, e_{j-1}$, as in UNRANK, and $a_j$, not
among $a_0, \ldots, a_{j-1}$, lies in a position $e_j =
\pi_j^{-1}[a_j] \le n - 1 - j$. Thus, the digits are in range, and
UNRANK applied to them makes the same exchanges and outputs $\pi_j[e_j]
= a_j$ at each step. Hence, $\mathrm{UNRANK}(\mathrm{RANK}(a)) = a$ for
each $a$; also, UNRANK maps the $N$ vectors of digits (in bijection with
$[0, N)$ by the mixed radix of lines 4 and 12) onto the $N$
$k$-permutations, and it is therefore surjective between two sets of the
same size, i.e., a bijection whose inverse is RANK. Each step takes
$O(1)$ operations, and line 2 or 9 takes $O(n)$. $\square$

Thus, the three rankings differ in the order of the ranks and in the
cost. The lexicographic order keeps close abstract states in close
entries, which serves the blocks of Algorithm 5.7 and of the
max-compression, and the tree of counters extends it beyond 64 items;
the ranking of Myrvold and Ruskey has no locality, and its cost does not
depend on the digits. In the test `permutation` we check that each ranking
is a bijection, and that `LexRanking` and `TreeRanking` enumerate the
$k$-permutations in lexicographic order, for $n = 1, 4, 7$ and all $k
\le n$. It also checks that the two lexicographic rankings agree on 64
items, and that `MyrvoldRuskeyRanking` and `TreeRanking` are inverse on
200 items; which of the three is fastest in a lookup is a matter of the
hardware, not a theorem. Finally, `bytes_hash( b , n )` is the hash of
the states of the permutation puzzles, which are arrays of bytes: from
the seed `0x9E3779B97F4A7C15` exclusive-or $n$, it applies the mixing
function of SplitMix64 to the exclusive or of the hash and of each word
of 8 bytes of the array, the last one padded with zeros. It is not
injective when $n > 8$, and the searches need it only as a hash.

## 5.15 The pattern databases of the permutation puzzles {#sec-5-15}

A *permutation puzzle* has groups of positions, each holding as many
objects as positions, and an object of a group of modulus $m$ also has
an orientation in $[0, m)$. A move is, for each group, a permutation of
the positions with a turn per position: the object that comes to the
position $i$ is the one that was at $\mathrm{from}[i]$, and its
orientation grows by $\mathrm{turn}[i]$ modulo $m$. The pancakes, the
burned pancakes ($m = 2$), TopSpin, and the corners ($m = 3$) and the
edges ($m = 2$) of Rubik's cube are such puzzles
([Chapter 14](14-domains.md#ch-14)). The sliding-tile puzzles are not,
since the effect of a move depends on where the blank is, and they keep
the tables of the previous sections. In the library, `PermutationGroup`
and `PermutationMove` describe the groups and the moves, and the concept
`PermutationDomain` a `Domain` that is a permutation puzzle. Its
`permutation_groups()` and `permutation_moves()` give the groups and the
moves (all the moves of the domain are among them), `permutation_of( s
, g , obj , ori )` writes the object at each position of the group $g$
in the state $s$ and its orientation, and `for_each_goal_permutation( g
, f )` calls `f( obj , ori )` for the group $g$ of each goal (of each of
them, if they are several).

```cpp
--8<-- "snippets/heuristics-sig-permutation-types.cpp"
```

```cpp
--8<-- "snippets/heuristics-sig-permutation-domain.cpp"
```

A *pattern* is a set of $k$ objects of one group, all the others being
"don't care" as in Culberson and Schaeffer
[[21]](Z-bibliography.md#ref-21): its abstract state is the sequence
$p$ of the positions of its $k$ objects, a $k$-permutation of the $n$
positions of the group, with their $k$ orientations $o$, and its rank is

$$
\mathrm{rank}(p, o) = \mathrm{rank}_R(p)\, m^{k'} + \sum_{j < k'} o_j\,
m^j ,
$$

where $\mathrm{rank}_R$ is a `Ranking` and $k' = k$, or $k' = k - 1$
when the pattern holds the whole group and the orientations of the group
sum to 0 modulo $m$ in all the states (`PermutationGroup::zero_sum`),
since then the last orientation is implied by the others. Thus, the
abstract space has $N = m^{k'}\, n! / (n - k)!$ states, e.g., the $8!
\cdot 3^7$ of the corners of Rubik's cube in Korf
[[59]](Z-bibliography.md#ref-59). `PermutationSpace< R >` is this space,
a model of `AbstractSpace`: its goals are the images of the goals of the
puzzle, and the predecessor of $(p, o)$ by a move is the abstract state
whose object $j$ is at $\mathrm{from}[p_j]$ with the orientation $o_j -
\mathrm{turn}[p_j]$ modulo $m$. The move is skipped when it changes no
position and no orientation of the pattern (it is then a loop of the
abstract space). Its constructor refuses (by `std::invalid_argument`) a
group out of range, of more than 256 positions or of a modulus of 0 or
more than 256, an empty pattern, an object out of the group or given
twice, a move whose permutation or turns of the group do not have $n$
entries or whose cost is not in $\{1, \ldots, 254\}$, a goal of another
size, and a space of more than $2^{64}$ states; the ranking refuses, in
turn, a group beyond its limit (64 positions for `LexRanking`). It does
not check that each move permutes the positions, nor that its turns keep
the sum of the orientations when the last one is implied; these are
properties of the puzzle that the following statement assumes.

<a id="prop-5-19"></a>**Proposition 5.19** (The tables of the patterns
are consistent). Let the moves of a `PermutationDomain` be permutations
of the positions, each with the cost of the corresponding move of the
domain, and, when the group of a pattern has `zero_sum`, keep the sum of
the orientations. Then the map $\psi$ of each state to the abstract state
of a pattern is an abstraction in the sense of [Definition
5.1](05-heuristics.md#def-5-1); the table of the pattern built by
Algorithm 5.7, stored in $B$ bits, is a consistent heuristic; and so is
the maximum of the tables of any set of patterns, and its maximum with
any other consistent heuristic.

*Proof.* Let a move take the state $s$ to $t$. An object $x$ of the
pattern at the position $q$ with the orientation $u$ in $s$ is, in $t$,
at the position $p$ with $\mathrm{from}[p] = q$ (since the move is a
permutation), with the orientation $o = u + \mathrm{turn}[p]$ modulo
$m$. Hence, $\psi(s) = (q, u)$ is the predecessor of $\psi(t) = (p, o)$
that `for_each_predecessor` generates for this move, by an edge of the
cost of the move, unless the move changes no position and no orientation
of the pattern, in which case $\psi(s) = \psi(t)$. With an implied
orientation, the rank uses only the first $k - 1$ orientations, which
determine the last one in both states. The goals of the puzzle are
mapped to the abstract goals by construction; hence, $\psi$ satisfies
(i) and (ii) of Definition 5.1, and by
[Theorem 5.15](05-heuristics.md#thm-5-15) the table holds the distances
of the abstract space, whose heuristic is consistent by
[Proposition 5.2](05-heuristics.md#prop-5-2). The saturation to $2^B -
1$ keeps it so ([Lemma 5.16](05-heuristics.md#lem-5-16)), and the
maxima are consistent by [Lemma 2.5](02-best-first.md#lem-2-5).
$\square$

We now show that the tables add up only under the condition of
[§5.6](05-heuristics.md#sec-5-6), stated here for any puzzle.

<a id="prop-5-20"></a>**Proposition 5.20** (The sum of the tables). If
no move moves (changes the position or the orientation of) objects of
two of the patterns, of the same group or of different ones, the sum of
their tables is admissible and consistent.

*Proof.* Let $P$ be a path from $s$ to a goal, and $c_j(P)$ the cost of
its moves that move an object of the pattern $\pi_j$. The image of $P$
in the abstract space of $\pi_j$, without its loops, is a path from
$\psi_j(s)$ to an abstract goal of cost $c_j(P)$, and therefore the
table of $\pi_j$ is at most $c_j(P)$; since each move counts in at most
one $c_j(P)$, $\sum_j c_j(P) \le c(P)$. Along a move $(s, t)$ of cost
$c$, only the abstract state of one pattern may change, by an edge of
cost $c$, and its table changes by at most $c$ by Proposition 5.19,
while the others do not change; at a goal all the tables are 0.
$\square$

However, the condition holds for no puzzle of [Chapter 14](14-domains.md#ch-14)
but the Towers of Hanoi, whose moves move one disk
([§5.16](05-heuristics.md#sec-5-16)): a flip of $k$ pancakes, a turn of TopSpin
and a quarter turn of the cube move several objects, which may belong to
different patterns. In the library, the class template `PermutationPDB< R , B ,
T >` is the table of one pattern, stored by `T` (by default `AbstractionTable<
B >`, see the end of [§5.16](05-heuristics.md#sec-5-16) for the others). Its
constructor takes the domain, the group, the objects of the pattern, the number
of workers and a cache directory, builds the `PermutationSpace` from the
domain, and obtains the table by `T::cached` with `abstract_distances` on the
workers of an executor ([`PermutationPDB.h:468`][PermutationPDB.h:468]). The
key of the file is the checksum of the groups of the puzzle, of the costs,
permutations and turns of its moves in the group, of the goals of the group, of
the group, of the objects of the pattern, of the name of the ranking and of
`T::key_words()` ($B$ alone for the default table). The file is named `perm-`
followed by the name of the ranking, `T::tag()` ($B$ for the default table) and
the key in hexadecimal; thus, two patterns, puzzles or rankings never share a
file, up to the collisions of the checksum. `value( loc , ori )` looks up the
abstract state whose object $x$ is at `loc[x]` with the orientation `ori[x]`,
and `value( d , s )` that of a state of the domain, by `permutation_of`.
`PermutationHeuristic< D , R , B , T >` is the maximum of several tables, or
their sum when `additive` is true; it reads the state once per group and looks
up each table of that group. Since each table counts the cost of every move
that moves an object of its pattern, an additive heuristic checks the
condition of Proposition 5.20 on the moves of the domain, whatever the
positions of the objects, and throws `std::invalid_argument` otherwise (since
the next release; before, it summed the tables unchecked): the patterns of its
tables are disjoint, and no move changes (the position or the orientation of)
the objects of two groups that hold a pattern, or of two positions of a group
that holds two patterns. The check is thus stronger than Proposition 5.20,
which looks at the states that occur; the Towers of Hanoi, the only puzzle of
[Chapter 14](14-domains.md#ch-14) that meets the latter, have tables of their
own ([§5.16](05-heuristics.md#sec-5-16)). A table may also be looked up at a
conjugate of the state (since
the next release): a `PermutationLookup` names a table and a symmetry $S$ of
the puzzle, given as a `PermutationMove` whose cost is not used, and its value
is that of the table at $S^{-1} s S$, the products being those of the moves (a
state is the element whose $\mathrm{from}[i]$ and $\mathrm{turn}[i]$ are the
object at the position $i$ and its orientation, and $s M$ is the successor of
$s$ by the move $M$). The constructor that takes the lookups checks that $S^{-1}
M S$ is a move of the cost of $M$ for every move $M$, and that $S^{-1} g S$ is a
goal for every goal $g$, and throws `std::invalid_argument` otherwise. Then
conjugation by $S$, which is injective, permutes the finitely many moves and
goals, and it maps the successor $s M$ of $s$ to the successor $(S^{-1} s
S)(S^{-1} M S)$ of the conjugate by a move of the same cost; it is thus an
automorphism of the state space, which keeps the distance to the goals. The
lookup is therefore the table of another pattern, that of the objects which $S$
maps onto the pattern of the table, and the maximum of the lookups is admissible
and consistent by Proposition 5.19; with the residues of the end of
[§5.16](05-heuristics.md#sec-5-16), the conjugates of a state and of its
successor are equal or joined by an edge of cost 1 of the abstract space of the
table, which is all that Proposition 5.25 needs. Without lookups each table is
looked up once, at the state; with them, the values of `values()` and `next()`
are those of the lookups, in their order, a lookup at a conjugate costs $O(n)$
more operations for the group, and an additive heuristic refuses a table looked
up twice or at a conjugate. Finally, `PDBDomain< D , H >` is the domain `D` with the heuristic
$\max\{h_D(s), H(s)\}$ for a callable `H` of the states (such as a
`PermutationHeuristic` or the `HanoiPDB` of
[§5.16](05-heuristics.md#sec-5-16)). It forwards the members of `D`, and
`OperatorDomain`, `TreeOperatorDomain`, `FeatureDomain`,
`IncrementalFeatureDomain`, `PerfectHashDomain` and `ReversibleDomain` when
`D` models them, and `unit_undirected`, `bipartite` and `perfect_unhash`
as in `D`, so that the sorted DDD-A$^*$ of
[§4.6](04-memory-bounded.md#sec-4-6) searches a puzzle with its tables; it
passes to the expansions of `D` the heuristic of `D` itself (and thus an
incremental heuristic of `D` stays right), and computes `H` anew for each
successor. We quote the declarations by hand:

```cpp
template< Ranking R = LexRanking >
class PermutationSpace {
 public:
 PermutationSpace( const std::vector< PermutationGroup > & groups ,
                   const std::vector< PermutationMove > & moves , unsigned g ,
                   const std::vector< std::uint8_t > & objects ,
                   const std::vector< std::pair< std::vector< std::uint8_t > ,
                                                 std::vector< std::uint8_t >
                                                 > > & goals );
 [[nodiscard]] std::uint64_t size( void ) const noexcept;
 [[nodiscard]] std::uint64_t rank( const std::uint8_t * p ,
                                   const std::uint8_t * o ) const noexcept;
 [[nodiscard]] std::uint64_t rank_objects( const std::uint8_t * loc ,
                                           const std::uint8_t * ori ) const
  noexcept;
 void unrank( std::uint64_t r , std::uint8_t * p , std::uint8_t * o ) const
  noexcept;
 };

template< Ranking R = LexRanking , unsigned B = 8 ,
          class T = AbstractionTable< B > >
class PermutationPDB {
 public:
 template< PermutationDomain D , WorkerExecutor Executor = ThreadPool >
 PermutationPDB( const D & d , unsigned g ,
                 const std::vector< std::uint8_t > & objects ,
                 unsigned threads = 0 , const std::string & cache = "" ,
                 Executor * = nullptr );
 template< unsigned B2 >
 explicit PermutationPDB( const PermutationPDB< R , B2 > & p );
 [[nodiscard]] unsigned value( const std::uint8_t * loc ,
                               const std::uint8_t * ori ) const;
 [[nodiscard]] unsigned residue( const std::uint8_t * loc ,
                                 const std::uint8_t * ori ) const noexcept
  requires( T::relative );
 template< PermutationDomain D >
 [[nodiscard]] unsigned value( const D & d ,
                               const typename D::state_type & s ) const;
 };

template< PermutationDomain D , Ranking R = LexRanking , unsigned B = 8 ,
          class T = AbstractionTable< B > >
class PermutationHeuristic {
 public:
 using PDB = PermutationPDB< R , B , T >;
 PermutationHeuristic( const D & d , std::vector< PDB > pdbs ,
                       bool additive = false );
 PermutationHeuristic( const D & d , std::vector< PDB > pdbs ,
                       std::vector< PermutationLookup > lookups ,
                       bool additive = false );
 template< unsigned B2 >
 explicit PermutationHeuristic( const PermutationHeuristic< D , R , B2 > & h );
 [[nodiscard]] unsigned operator()( const typename D::state_type & s ) const;
 void values( const typename D::state_type & s , std::uint8_t * v ) const;
 void next( const std::uint8_t * v , const typename D::state_type & t ,
            std::uint8_t * w ) const requires( T::relative );
 [[nodiscard]] unsigned combine( const std::uint8_t * v ) const noexcept;
 [[nodiscard]] const std::vector< PermutationLookup > & lookups( void )
  const noexcept;
 };

struct PermutationLookup {
 std::size_t table = 0;
 PermutationMove symmetry;
 };

template< Domain D , class H >
class PDBDomain {
 public:
 PDBDomain( const D & d , const H & h );
 };
```

The domain and the tables given to `PermutationHeuristic` and to
`PDBDomain` must outlive them. A lookup costs `permutation_of`, i.e.,
$O(n)$ operations for the group, and, for each table of the group, the
gathering of the $k$ objects, one rank of
[§5.14](05-heuristics.md#sec-5-14) and one access to the table; the
access, to a table of up to tens of megabytes, is usually the cost that
counts.

## 5.16 The heuristics of the permutation puzzles {#sec-5-16}

Each permutation puzzle of [Chapter 14](14-domains.md#ch-14) comes with
a heuristic of its own, computed from the state in time linear in its
size, and `PDBDomain` combines with it the tables of
[§5.15](05-heuristics.md#sec-5-15); Rubik's cube and the Towers of Hanoi
have the heuristic 0, and their heuristics are the tables alone. In this
section a stack, a ring or a cube is the sequence of its objects by
position, and we prove the properties of each heuristic.

### The gaps of the pancakes

A stack of $N$ pancakes of sizes $0, \ldots, N - 1$ is a permutation
$p$, with $p[0]$ the top, and the flip of $k \ge 2$ reverses
$p[0..k-1]$ at cost 1; the goal is the identity. A *gap* is a pair of
adjacent pancakes whose sizes differ by more than one, or the pair of
the bottom pancake and of the plate, of size $N$, when the bottom
pancake is not $N - 1$; the gap heuristic of Helmert
[[60]](Z-bibliography.md#ref-60) is the number of the gaps. In the
variant GAP-$x$ of Holte et al. [[61]](Z-bibliography.md#ref-61) the
gaps between two pancakes one of which is among the $x$ smallest are not
counted, while the gap with the plate always is. This weakens the
heuristic in a controlled way, by which heuristics of graded strength
are obtained for the evaluation of the searches; `PancakePuzzle< N >`
takes $x$ as the second argument of its constructor (0 for the gap
heuristic itself).

<a id="prop-5-21"></a>**Proposition 5.21** (The gaps). For every $x \ge
0$, GAP-$x$ is consistent, 0 at the goal, and the heuristic of the
successor by the flip of $k$ is $h - \mathrm{gap}(p[k-1], b) +
\mathrm{gap}(p[0], b)$, with $b$ the pancake $p[k]$ or the plate if $k =
N$; for $x = 0$ it is 0 only at the goal.

*Proof.* The flip of $k$ reverses the block $p[0..k-1]$; hence, the
adjacent pairs inside the block are the same unordered pairs after the
flip, and the pairs below the block do not change. Only the pair at the
boundary, $(p[k-1], b)$, becomes $(p[0], b)$, which gives the formula.
Whether a pair is a gap depends only on the two sizes as an unordered
pair (their difference and the smaller one), except for the plate,
which is always the lower element of its pair; hence, $h$ changes by at
most 1 along a move of cost 1, and it is consistent. The identity has
no gap. Conversely, let $x = 0$ and let a stack have no gap; then $p[N - 1] =
N - 1$, and if $p[j] = j$ for each $j > i$, the pancake $p[i]$ is one of $0,
\ldots, i$ and differs from $p[i + 1] = i + 1$ by at most one, i.e., $p[i] =
i$. By induction the stack is the identity. $\square$

For $x > 0$ a stack other than the goal may have no gap that counts
(e.g., $(0, 2, 1, 3, 4, 5, 6)$ under GAP-2); thus, GAP-$x$ is weaker
than GAP-0 by construction (each gap it counts is a gap). In the burned
variant, each pancake also has a side burned, a flip turns all the
pancakes that it moves, and the goal is the identity with all the
burned sides down. A pair of adjacent pancakes, $a$ above $b$, is *good*
if $b = a + 1$ and neither is turned, or if $a = b + 1$ and both are
turned (the pair is then as after a flip of a block that holds it), and
the bottom pancake is good with the plate if it is $N - 1$ and not
turned. The heuristic of `BurnedPancakePuzzle< N >` is the number of
the pairs that are not good.

<a id="prop-5-22"></a>**Proposition 5.22** (The burned gaps). The
heuristic of the burned pancakes is consistent and 0 exactly at the
goal, and the heuristic of the successor by the flip of $k \ge 1$ is $h -
\mathrm{bad}(p[k-1], b) + \mathrm{bad}(\bar p[0], b)$, with $\bar p[0]$
the top pancake turned and $b$ as in Proposition 5.21.

*Proof.* A flip of $k$ reverses the block and turns its pancakes, and a
pair $a$ above $b$ inside the block becomes the pair $\bar b$ above
$\bar a$. If the pair was good with neither turned and $b = a + 1$, the
new pair has both turned and its upper element exceeds the lower by
one, and therefore it is good; symmetrically for a good pair with both
turned. A pair with exactly one pancake turned, or whose sizes are not
consecutive in the required order, stays bad, since the map of a pair
to its image is an involution that preserves the two kinds. Hence, only
the boundary pair changes, which gives the formula (with $k = 1$ the
flip only turns the top pancake), and the heuristic changes by at most
1 along a move of cost 1; the goal has only good pairs. Conversely, if
all the pairs are good, the bottom pancake is $N - 1$, not turned. If
the pancakes below the position $i$ are $i + 1, \ldots, N - 1$, none
turned, the pair of $p[i]$ and $i + 1$ is good with $i + 1$ not turned,
and thus $p[i]$ is not turned and equals $i$; by induction from the
bottom the stack is the goal. $\square$

### The breakpoints of TopSpin

A state of TopSpin is a ring of $N$ tokens, and the move $i$ reverses
the $K$ tokens at the positions $i, \ldots, i + K - 1$ modulo $N$; the
goals are the $N$ rotations of the identity. A *breakpoint* is a pair of
adjacent positions (the position $N - 1$ being adjacent to 0) whose
tokens are not consecutive modulo $N$ in either order, and the heuristic
of `TopSpin< N , K >` is $\lceil b / 2 \rceil$ for $b$ breakpoints.
TopSpin is the permutation puzzle of the experiments of Felner et al.
[[167]](Z-bibliography.md#ref-167) on the dual lookups and of Holte et
al. [[30]](Z-bibliography.md#ref-30) on the maximum of several
databases, whose tables the library builds as in
[§5.15](05-heuristics.md#sec-5-15).

<a id="prop-5-23"></a>**Proposition 5.23** (The breakpoints). The
heuristic $\lceil b / 2 \rceil$ of TopSpin is consistent and 0 at the
goals.

*Proof.* The move $i$ reverses the tokens of the turnstile; hence, the
adjacent pairs inside it are the same unordered pairs after the move,
and being consecutive modulo $N$ in either order is a property of the
unordered pair, while the pairs outside it do not change. Only the two
pairs at the ends of the turnstile, between the positions $i - 1$ and
$i$ and between $i + K - 1$ and $i + K$, may change (when $K = N$ they
are the same pair, whose two tokens are both in the turnstile and
simply exchange their positions, and nothing changes). Hence, $b$
changes by at most 2, and $\lceil b / 2 \rceil$ by at most 1, along a
move of cost 1. A rotation of the identity has the tokens $t$ and $t +
1$ modulo $N$ in adjacent positions, and no breakpoint. $\square$

However, the converse fails: the ring in decreasing order has no breakpoint and
is not a goal, and therefore the heuristic is not 0 exactly at the
goals. This does not affect admissibility, which follows from
consistency.

### The tables of Korf for Rubik's cube

`RubikPDBHeuristic` is the heuristic of Korf [[59]](Z-bibliography.md#ref-59):
the maximum of three tables, one of the 8 corners and two of two sets of 6 of
the 12 edges, with 4 bits per entry, i.e., a `PermutationHeuristic< RubiksCube
, LexRanking , 4 >`. The pattern of the corners is their whole group, whose
orientations sum to 0 modulo 3, and its table has $8! \cdot 3^7 = 88179840$
entries; each table of edges has $12! / 6! \cdot 2^6 = 42577920$ entries, and
the three take 86667840 bytes, about 83 MiB. By default, the sets of edges are
UR, UF, UL, UB, FR, FL and DR, DF, DL, DB, BL, BR unless given to the
constructor, two sets that the half turn about the axis of the faces L and R
maps into each other; thus, their tables have the same distribution of values.
In fact the table of the second set is that of the first at the conjugate of
the state by the half turn, and when the second set is the image of the first
it is not built (since the next release): the first is looked up at that
conjugate, as Breyer and Korf [[25]](Z-bibliography.md#ref-25) do with their
sets of 8 edges, and the two tables take 65378880 bytes, with the same values
and the same searches.
The sum of the tables is not admissible, since a quarter turn moves 4 corners
and 4 edges (Proposition 5.20 does not apply), and the heuristic is their
maximum, consistent by [Proposition 5.19](05-heuristics.md#prop-5-19). Since
the largest values are 11 for the corners and 10 for the edges, which are below
15, the entries of 4 bits are exact and no saturation occurs. The test
`rubik-pdb` checks, in an optimized build only (in the others it only reports
that it was skipped), the number of the entries of each table, its largest
value and its mean, 8.764 for the corners and 7.668 for the edges as in
[[59]](Z-bibliography.md#ref-59), within $5 \cdot 10^{-4}$. According to the
comment of the header, the split into the first and the last six edges of the
order of the positions gives the means 7.619 and 7.626 instead. The test
`rubik` checks smaller tables (4 corners and two sets of 4 edges) by IDA$^*$
and the parallel IDA$^*$ against IDA$^*$ without tables on random walks of 5
moves.

`RubiksCube::symmetries()` (since the next release) gives six rotations of the
cube as symmetries of the puzzle, those that take the faces D, U, B, F, R and L to the place of D (the
identity, the half turn about the axis of L and R, its quarter turns and the
quarter turns about the axis of F and B): each moves the cubie at a position to
the image of the position, with the turn that keeps the orientations of
Kociemba, and conjugates each face turn into a turn of the same amount of the
image face. The 8 edges of the first set of `edge_sets( 8 )` are those off D,
and the table of this set at the conjugate by the $i$-th rotation is that of
the 8 edges off the $i$-th face; with `lookups = 6` the heuristic is the maximum
of the corners and of these six lookups of one table of edges, 7 values in all.
The corners need no further lookup: a rotation maps the group of the corners
onto itself, and its conjugation, an automorphism of the abstract space of the
corners that fixes its goal, keeps their distance. The same holds for a rotation
about the axis of U and D, which maps the edges off D onto themselves; thus, the
six lookups are all the distinct values that the rotations give with one table
of 8 edges (the reflections, which reverse the orientations of the corners, map
the edges off a face onto the edges off a face, and would give no other value).
The test `rubik-symmetry` checks the sets, a table of 4 edges at each conjugate
against the table of the image of its set on random walks, IDA$^*$ with 7
lookups optimal and with the same counts modulo 3, and the refusal of what is
not a symmetry; `rubik-pdb` checks, on the tables of Korf, the conjugate by the
half turn against the table of the second set, and the corners at the six
conjugates.

```cpp
template< class T = AbstractionTable< 4 > >
class BasicRubikPDBHeuristic
 : public PermutationHeuristic< RubiksCube , LexRanking , 4 , T > {
 public:
 explicit BasicRubikPDBHeuristic( const RubiksCube & d ,
                                  unsigned threads = 0 ,
                                  const std::string & cache = "" ,
                                  const std::vector< std::uint8_t > & edges_a
                                  = { 0 , 1 , 2 , 3 , 8 , 9 } ,
                                  const std::vector< std::uint8_t > & edges_b
                                  = { 4 , 5 , 6 , 7 , 10 , 11 } ,
                                  unsigned lookups = 2 );
 template< class U >
 explicit BasicRubikPDBHeuristic( const BasicRubikPDBHeuristic< U > & h );
 };

using RubikPDBHeuristic = BasicRubikPDBHeuristic<>;
```

`BasicRubikPDBHeuristic< T >` stores the same tables by `T`
(e.g., `Mod3Table`), and converts those of `RubikPDBHeuristic` with their
lookups; with a compressed `T`, a lookup at a conjugate is the least value of a
group of ranks of the first set, which is admissible but not the entry of a
table of the second set compressed by itself.
`RubiksCube::edge_sets( k )` gives the two sets of $k$ edges (1 to 8) of
the tables of the edges, the first $k$ of UR, UF, UL, UB, FR, FL, BL, BR
and their images by the half turn about the axis of L and R, so that the
two tables have the same values; `PDBBench --edges` and the notebook
search-rubik take their tables from it. `PDBBench --puzzle rubik` looks up
the second set at the conjugate with the exact encodings and builds its table
with `min` (whose entries are not those of a conjugate), and `--lookups 6`
takes the six rotations in every encoding. On the ten instances of Korf in
[`data/rubik`][rubik], it counts the nodes of IDA$^*$, or of each of its
iterations, with the corners and two sets of up to eight edges stored by any of
the encodings above, and `--algo pida` those of the parallel IDA$^*$ with the
units and the load balance of each iteration (`--exact 1` making them those
of IDA$^*$).

### The additive tables of the Towers of Hanoi

The Towers of Hanoi with four pegs of `TowersOfHanoi< D >` place $D$
disks on the pegs 0 to 3, with the peg of the disk $d$ in the bits $2d$
and $2d + 1$ of a word, and a move takes the top disk of a peg to a peg
whose top disk is larger, or which is empty, at cost 1. The abstraction
of the range of the disks $l, \ldots, l + k - 1$, `HanoiSpace( lo , k ,
goal )`, keeps only them: its $4^k$ states are the $2k$ bits of their
pegs (the rank of the image of a state is a shift and a mask), its goal
is the image of the goal of the puzzle, and its moves are those of the
top disks among the range. Each move is its own inverse, and therefore
the predecessors of a state are its successors; the space admits $1 \le
k \le 16$ and $l + k \le 32$. The top disk of each peg is found by
`hanoi_tops( x , k , top )`, which writes in `top[p]` the smallest of
the $k$ disks of the word $x$ on the peg $p$, or $k$ if there is none.
Let $y = x \oplus (p \cdot \mathtt{0x5555\ldots5})$; a field of two
bits of $x$ equals $p$ if and only if both bits of $y$ in it are 0,
i.e., if and only if the bit of $\lnot(y \mid (y \gg 1))$ at its low
position is 1. A mask keeps the low bits of the fields of the $k$ disks,
and the disk is the number of the trailing zeros of the result divided
by 2. Since the disks on a peg are stacked by size, the smallest one is
the top one, and the four pegs take $O(1)$ operations on the word each.

<a id="prop-5-24"></a>**Proposition 5.24** (The ranges of disks).
`HanoiSpace` is an abstraction of `TowersOfHanoi` in the sense of
[Definition 5.1](05-heuristics.md#def-5-1), the table of the range of all
the disks is the exact distance to the goal, and the sum of the tables
of disjoint ranges is admissible and consistent.

*Proof.* A move of a disk $d$ of the range from the peg $a$ to the peg
$b$ requires $d$ to be the top disk of $a$ and the top disk of $b$, if
any, to be larger, among all the disks. Then the same holds among the
disks of the range, and the move is a move of the abstraction, of the
same cost, whereas a move of a disk out of the range leaves the image
unchanged. The goal is mapped to the abstract goal, which gives
Definition 5.1. With the range of all the disks the abstraction is the
puzzle itself, and its distances are exact by
[Theorem 5.15](05-heuristics.md#thm-5-15). Each move moves one disk,
which belongs to one range at most, and the argument of
[Proposition 5.20](05-heuristics.md#prop-5-20) gives the sum. $\square$

`HanoiPDB( ks , goal , threads , cache )` is the sum of the tables of
the consecutive ranges of the sizes `ks`, from the smallest disk, which
are meant to sum to the number of the disks of the puzzle (the
constructor does not check it). Each table is an `AbstractionTable< 8
>`, built by Algorithm 5.7 or read from the cache directory, where it is
named after the first disk, the size of the range and the rank of the
goal, with a key that mixes the three. The heuristic of Siag et al.
[[57]](Z-bibliography.md#ref-57) for their instances of 20 disks is the
sum of the tables of the 4 smallest and of the 16 largest disks, i.e.,
of $4^4 = 256$ and $4^{16} = 2^{32}$ entries, the latter of 4 GiB at a
byte per entry, plus as much during its construction
([§5.13](05-heuristics.md#sec-5-13)). In the test `hanoi` we check, on the
$4^8$ states of 8 disks and a random goal, that the table of all the
disks is the exact distance and that the tables of 3 and 5 disks are
admissible and consistent; it also runs A$^*$ and the parallel IDA$^*$
with them on 16 instances.

```cpp
inline void hanoi_tops( std::uint64_t x , unsigned k , unsigned top[ 4 ] )
 noexcept;

class HanoiSpace {
 public:
 HanoiSpace( unsigned lo , unsigned k , std::uint64_t goal );
 [[nodiscard]] std::uint64_t rank( std::uint64_t s ) const noexcept;
 [[nodiscard]] std::uint64_t size( void ) const noexcept;
 [[nodiscard]] unsigned lo( void ) const noexcept;
 [[nodiscard]] unsigned k( void ) const noexcept;
 };

class HanoiPDB {
 public:
 HanoiPDB( const std::vector< unsigned > & ks , std::uint64_t goal ,
           unsigned threads = 0 , const std::string & cache = "" );
 [[nodiscard]] unsigned operator()( std::uint64_t s ) const noexcept;
 [[nodiscard]] const std::vector< AbstractionTable< 8 > > & tables( void )
  const noexcept;
 };
```

### The tables modulo 3 and the compressed tables

The tables of the permutation puzzles, as those of the sliding-tile
puzzles, can be stored in fewer bits than a nibble per entry, and the
memory so saved can hold a larger pattern; the encodings of
[§5.9](05-heuristics.md#sec-5-9), however, rest on the structure of
the sliding-tile puzzles (the Manhattan distance of the pattern, the
single tile that a move displaces, the sum of the tables), none of
which a permutation puzzle has. The third template parameter `T` of
`PermutationPDB` and of `PermutationHeuristic` is therefore the type of
the table: `AbstractionTable< B >` (the default), `AbstractionTable< B , C
>`, whose entry $\lfloor r / C \rfloor$ is the least distance of the $C$
consecutive ranks $r$ that it covers (the compression by division of
Felner et al. [[24]](Z-bibliography.md#ref-24), section 4.2), or
`Mod3Table`, which stores the distances modulo 3, five residues in a
byte of the `TritArray` of ADS, i.e., $8 / 5 = 1.6$ bits per entry
(Breyer and Korf [[25]](Z-bibliography.md#ref-25)). A table of the
distances converts into any of them (a constructor of `PermutationPDB`
and of `PermutationHeuristic` takes it), and both are saved in the
cache of [§5.13](05-heuristics.md#sec-5-13) under names that carry
`T::tag()`.

The residues need an abstract space in which the distances of two
neighbors differ by at most one. `PermutationSpace::reversible()` tells
whether each move costs 1 and has its inverse among the moves (on the
group of the pattern only), and a `PermutationPDB` with `Mod3Table` refuses
(by `std::invalid_argument`) a space that is not reversible.

<a id="prop-5-25"></a>**Proposition 5.25** (The residues of a reversible
space). Let the space of a pattern be reversible, $d$ its table, and
$r$, $r'$ two ranks joined by an edge. Then $d(r') - d(r) = \bigl((d(r')
- d(r) + 1) \bmod 3\bigr) - 1$, the descent of Algorithm 5.5 with the
predecessors of the abstract space as the neighbors (`relative_value()`)
returns $d(r)$ for each rank $r$ that a goal reaches, and, for each
move $(s, t)$ of the puzzle, the table at $t$ follows from the table at
$s$ and from the residue of the image of $t$.

*Proof.* The edge $(r', r)$ comes with the edge $(r, r')$, both of cost
1, and the triangle inequality on the two gives $|d(r') - d(r)| \le 1$;
the three values $-1$, $0$, $1$ have distinct residues, which gives the
formula. The descent is then that of [Theorem
5.11](05-heuristics.md#thm-5-11), which used only these two facts and
the existence of a neighbor one step closer to a goal on a path of least
cost. Finally, the images of $s$ and $t$ are equal or joined by an edge
([Proposition 5.19](05-heuristics.md#prop-5-19)), and the formula applies
to them with $d(\psi(s))$ known. $\square$

Note that Proposition 5.25 concerns one table, whereas the heuristic of
the puzzles is usually the maximum of several: from the maximum at the parent
and the residue
of each table at the child the value of the child cannot be told in
general, since the table that attains the maximum may change along the
move and the value of each of the others is not known. `RelativePDBDomain<
D , H , K >` therefore keeps in its states, of type `RelativeState< S , K
>`, the value of each lookup of `H` besides the state of `D`, one byte per
lookup for at most $K$ lookups (one per table, unless `H` has lookups at
conjugates); the values of the start are found by the
descent, those of a successor by Algorithm 5.10 (whose line 4 is
`relative_step()`), i.e., at the cost of one
lookup per table as with the tables of the distances, and the heuristic
is the maximum of the values (or their sum, if `H` is additive) and of
the heuristic of `D`. Two states are equal when their states of `D` are,
and the hash, the features of Zobrist hashing and the operators are
those of `D`.

**Algorithm 5.10** (SUCCESSOR-VALUES, the values of the tables at a
successor; $v_j$ the value of the table $j$ at the parent, and
$\mathrm{res}_j(t)$ the residue of the image of $t$ in that table).

```text
1  function SUCCESSOR-VALUES(v, t)
2     for each table j do
3        x ← res_j(t)
4        w_j ← v_j + ((x − v_j + 1) mod 3) − 1
5     return (t, w), max_j w_j
```

<a id="prop-5-26"></a>**Proposition 5.26** (The same searches). On a
reversible space, each state of `RelativePDBDomain` that a search
generates has the values of the tables of the distances, and hence the
heuristic of `PDBDomain` with them; IDA$^*$, and A$^*$ with the same
order of the successors and the same ties, expand and generate the same
nodes in the same order on both.

*Proof.* By induction on the generation: the start has the values of
the descent, which are the distances by Proposition 5.25, and a
successor those of line 4, which are the distances by the same
proposition applied to its parent. The two searches then see the same
states (up to the values, which are a function of the state), the same
costs and the same heuristic, in the same order. $\square$

The tests check Proposition 5.26 by the counts themselves: on the
pancakes, the burned pancakes, TopSpin (whose goals are several) and
small tables of the cube, the counts of IDA$^*$ and A$^*$ with the
residues equal those with the distances, and, in an optimized build, the
same holds for the tables of Korf, which take 26151552 bytes
modulo 3 against 65378880 in nibbles. Of course, a state of `RelativePDBDomain`
is $K$ bytes larger, which matters for A$^*$ and HDA$^*$ (whose nodes
store it) and hardly at all for IDA$^*$ (cf. [Chapter
4](04-memory-bounded.md#ch-4)).

The compressed tables are admissible, since the least distance of a
group is at most the distance of each of its ranks, and so is the
maximum of several of them; they are not consistent in general, since
two neighbors may lose different amounts (Felner et al.
[[24]](Z-bibliography.md#ref-24), section 4.5, give an example), and
A$^*$ may then reopen nodes while IDA$^*$ stays optimal. Their effect
depends, rather predictably, on how close the ranks of a group are in
the abstract space: in
the ranking of [§5.15](05-heuristics.md#sec-5-15) the orientations are
the lowest digits, and the ranks of a small group differ mostly in the
orientations of the first objects of the pattern, i.e., they are
abstract states that a move of the cube does not join (a quarter turn
moves the objects whose orientation it changes); we thus expect a
larger loss on the cube than on the domains where a group is a set of
neighbors (a clique, in the terms of Felner et al.). Also, the same memory can
hold two tables of the same pattern
compressed by $2C$ along two orders of its objects (e.g., the objects in
reverse order, which changes which ranks share a group), whose maximum
is again admissible; Felner et al. [[24]](Z-bibliography.md#ref-24)
(table 6, row 9) report that the maximum of two tables compressed by 2
solves the 15-puzzle faster than one table of the same memory, and
`PDBBench --puzzle rubik --twin 1` counts the same choice on the cube.

## 5.17 Cost partitionings over abstractions {#sec-5-17}

> **Status — beta**

The sum of the tables of [§5.6](05-heuristics.md#sec-5-6) and of
Proposition 5.20 needs the patterns to share no move, and the maximum of
[Lemma 2.5](02-best-first.md#lem-2-5) wastes all the tables but one at
each state. A *cost partitioning* (Katz and Domshlak
[[225]](Z-bibliography.md#ref-225)) lies in between: it splits the cost
of each move among the abstractions, so that each table counts only its
share and the tables may be summed whatever moves they share. The header
[`CostPartitioning.h`][CostPartitioning.h] gives this component, and the
domain that searches with the maximum of the orders in its store, for any
domain whose abstractions are explicit transition systems with labelled
transitions. It holds the concepts and the goal distances under a cost
function with general (possibly negative) costs, the saturated cost
partitioning of Seipp, Keller and Helmert
[[223]](Z-bibliography.md#ref-223), and a store for the general cost
partitionings of Pommerening et al. [[224]](Z-bibliography.md#ref-224)
computed elsewhere.

### Labelled abstractions

Each move of the domain has a *label* $l \in [0, L)$ (the operator of a
factored domain, or the tile and the cells of a move of the puzzle), and
a cost function is a map $c : [0, L) \to \mathbb{Z} \cup \{-\infty,
+\infty\}$; the domain itself has costs $c(l) \ge 0$. An abstraction
$\alpha$ in the sense of [Definition 5.1](05-heuristics.md#def-5-1) maps
the move from $s$ to $t$ of label $l$ to the transition $\alpha(s)
\xrightarrow{l} \alpha(t)$, possibly a self-loop. Its goal distance
$h^c_\alpha(a)$ is the least cost under $c$ of a path from $a$ to an
abstract goal, with $+\infty$ if there is none and $-\infty$ if such a
path goes through a cycle of negative cost. A type satisfies the concept
`LabelledSpace` if it has `size()`, `num_labels()`, `for_each_goal( f )`
and `for_each_labelled_predecessor( b , f )`, which calls `f( a , l )` for
each transition $a \xrightarrow{l} b$. It also has `is_irrelevant( l )`,
true if all the transitions of $l$ are self-loops and one of them is at a
state with a finite distance: such a label leaves the
abstraction unchanged, and its loops are not listed, while the concept
`Abstraction< A , State >` adds `abstract_state( s )`.

```cpp
--8<-- "snippets/heuristics-sig-labelledspace.cpp"
```

Of the three abstractions given by the library, `ExplicitAbstraction<
State >` stores the transitions by target, in rows of 8 bytes, with the
map as a callable; it is built from a list of transitions or from a
`LabelledTransitions`, the transition systems of merge and shrink
([§16.6](16-planning.md#sec-16-6)), whose `goal_distances` it shares.
In `TileAbstraction< W , H >`, the pattern of a sliding-tile puzzle, the
label of a move is the tile with its two cells; with the blank ignored it
is the abstraction of [§5.3](05-heuristics.md#sec-5-3), in which the moves
of the other tiles are irrelevant. With the blank included, instead, each
label moves the blank, and the labels of the tiles out of the pattern
share the transitions of the blank into the cells free of the pattern.
Finally, the function `projection( d , pattern , options )` projects a
domain that satisfies the concept `FactoredDomain` of
[`FactoredDomain.h`][FactoredDomain.h]. Such a domain has states that are
the values of finitely many variables, and operators with a cost, a
precondition and effects as partial assignments, as in the SAS$^+$
formalism of Bäckström and Nebel [[133]](Z-bibliography.md#ref-133).

```cpp
--8<-- "snippets/heuristics-sig-factoreddomain.cpp"
```

Each of $pre(o)$ and $eff(o)$ names a variable at most once. An effect
on $v$ without a precondition on $v$ gives the projection a transition
of $o$ from each value of $v$ (a self-loop from the value that it sets),
whereas an operator with no effect on the pattern is irrelevant. Five
optional concepts extend this one: with `BulkFactoredDomain` the domain
gives all the values at once (`values( s , x )`, which `factored_values`
uses when present), and with `ContiguousFactoredDomain` it gives the
partial assignments as spans of `FactoredFact` (which `for_each_pre` and
`for_each_eff` read when present). `MutexFactoredDomain` adds
`for_each_mutex( f )`, the pairs of facts that no reachable state
satisfies together, `NamedFactoredDomain` the names of the operators
(for the plans only), and `ConditionalFactoredDomain` the conditional
effects, which the projections read (see below) and the Cartesian
abstractions refuse when `has_conditional_effects` is true.

With `ProjectionOptions::mutexes` the projection drops the abstract states
that satisfy both facts of a mutex, and with `reachable_only` those that
the image of the initial state does not reach. Both options keep the
numbering and give an infinite distance to a state that maps to a dropped
one, which is admissible on the reachable states only (a state reached
from a reachable state is reachable). Hence, both must stay off when the
heuristic is evaluated on states that need not be reachable, e.g., on
the representatives of the orbits of a symmetry or in a backward search.
In `TileFactoredView< W , H >`, the sliding-tile puzzle as a
`FactoredDomain`, the variable $t$ is the cell of the tile $t$ (the blank
for $t = 0$), and the mutexes are the pairs of two tiles in one cell.
Without them, the projection on a pattern of tiles lets a tile move onto
another tile of the pattern, and it is weaker. With them, it is
`TileAbstraction` with the blank ignored, and on the blank and the tiles
it is `TileAbstraction` with the blank included (the case
`cost-partition` checks both on the 8-puzzle).

A conditional effect $e$ of $o$ sets $v_e$ to $q_e$ in the state $s$
where $o$ is applied if $s$ satisfies its condition $C_e$, a partial
assignment, and leaves $v_e$ as it is otherwise. Every condition is
read in $s$, and if several effects that hold in $s$ set one variable,
the last of them counts (the unconditional effects coming first, the
conditional ones in the order of `for_each_conditional_effect`); the
projections read them since the next release. At an abstract state $a$ of the projection on $P$, an
effect on a variable of $P$ is *false* if a fact of $C_e$ on $P$
disagrees with $a$ or a fact outside $P$ disagrees with $pre(o)$, *sure*
if every fact of $C_e$ either is on $P$ and agrees with $a$ or lies
outside $P$ and in $pre(o)$, and *open* otherwise; an unconditional
effect is sure. The values that $v \in P$ may take after $o$ form the
set $Q_v(a)$ obtained from $\{a(v)\}$ by taking the effects on $v$ in
their order, a sure effect replacing the set by $\{q_e\}$, an open one
adding $q_e$ to it and a false one changing nothing. Then $o$ has a
transition from $a$ to every abstract state of the product of the sets
$Q_v(a)$ over the variables of $P$ with an effect of $o$, the other
variables keeping their values, and an operator is irrelevant if each
of its effects on $P$, if any, is false by $pre(o)$ alone. Thus, an operator
may have several transitions from one abstract state, one for each
outcome of its open effects, and [Proposition 5.30](#prop-5-30) shows
that the cost partitionings below are admissible on these projections
as they stand. The product ignores that the conditions of two open
effects may exclude each other (e.g., $u = 0$ and $u = 1$ for some $u
\notin P$), which adds transitions and can only lower the distances.

Which patterns to project is left to the caller, and the library gives
the *interesting patterns* of Pommerening, Röger and Helmert
[[234]](Z-bibliography.md#ref-234) (since the next release). The *causal
graph* of a factored domain has a precondition arc $u \to v$ when some
operator has a precondition on $u$ and an effect on $v \ne u$, or a
conditional effect on $v$ whose condition has a fact on $u$, and an
effect arc between $v$ and $w \ne v$ when some operator has an effect,
possibly conditional, on both [[234]](Z-bibliography.md#ref-234);
`causal_graph( d )` gives both kinds of arcs (a `CausalGraph`), but
`interesting_patterns( d , cg , goals , options )` takes the graph and the
goal variables as arguments, so that the caller may give its own, and the
concept `FactoredDomain` does not gain a causal graph. The patterns of one
variable are the goal variables, and those of $k + 1$ variables extend
each pattern of $k$ by a variable linked to one of its variables by an
arc of either kind. A pattern is kept the first time it is generated, and
only if (i) its abstract states, the product of the ranges of its
variables, are at most `PatternOptions::max_states` ($2^{20}$ by default),
(ii) the patterns kept so far and this one have at most `max_total`
abstract states in all ($2^{24}$), (iii) the arcs among its variables
form a weakly connected graph, and (iv) each of its variables reaches a
goal variable of the pattern by precondition arcs. The last two
conditions drop the patterns whose projection is the sum of the
projections of its parts, or whose variables outside the goal change no
precondition of the goal variables in it, and which therefore add nothing
to the heuristic of the parts [[234]](Z-bibliography.md#ref-234). The
result lists the patterns by size up to `max_size` variables (2 by
default), in the order in which they are kept; the overload
`interesting_patterns( d , options )` takes the causal graph and the goal
of $d$. The case `patterns` checks the patterns of a small task and, on the
28 SAS$^+$ tasks of the data, those of a reference written apart, of 1 to
3 variables, with and without small caps.

### Saturated costs

Let $h = h^c_\alpha$. The *saturated cost function* of $\alpha$ is
$$\mathrm{scf}(l) = \max \{ h(a) - h(b) : a \xrightarrow{l} b,\ h(a),
h(b) \text{ finite} \},$$
which is 0 for an irrelevant label and $-\infty$ for a label of no such
transition; `saturated_costs( space , h )` computes it in one pass over
the transitions. In turn, `goal_distances( space , cost )` computes $h$
by a search of Dijkstra backward from the goals when the costs are
nonnegative, and otherwise by a search that corrects the labels in the
order of a queue. In the latter, a state put in the queue more than $N$
times lies on a path to a negative cycle and gets $-\infty$, as do the
states that reach it; both skip the self-loops, which never shorten a path.
Since the queue is first in, first out, a state enters it at most once per
pass, and with no negative cycle no state is lowered after the pass $N - 1$
(after the pass $k$ every distance is at most the least cost of the paths
of $k + 1$ arcs at most); hence a state that enters it $N + 1$ times is
lowered to the cost of a walk shorter than all the simple paths to a goal,
which contains a negative cycle. A count of the lowerings would not do,
since a state may be lowered once per successor within a pass: on the
acyclic system of 5 states of the test `cost-partition`, the state 4 is
lowered 6 times, and such a count gave it $-\infty$ instead of $-6$.

<a id="prop-5-27"></a>**Proposition 5.27** (Saturation). For every
transition $a \xrightarrow{l} b$ with $h(a)$ and $h(b)$ finite,
$h(a) \le \mathrm{scf}(l) + h(b)$; if moreover $c(l) \ge 0$ for every
$l$, then $\mathrm{scf}(l) \le c(l)$ for every label $l$.

*Proof.* The first claim is the definition of the maximum. For the
second, if $c \ge 0$ every finite $h$ is nonnegative, and a transition
$a \xrightarrow{l} b$ with $c(l)$ finite gives $h(a) \le c(l) + h(b)$
(a path from $b$, preceded by the transition), i.e., $h(a) - h(b) \le
c(l)$. With $c(l) = +\infty$ the bound holds trivially, and an
irrelevant label has $\mathrm{scf}(l) = 0 \le c(l)$. $\square$

The *saturated cost partitioning* of an order $\alpha_1, \ldots,
\alpha_n$ gives each abstraction the costs left by those before it:

**Algorithm 5.11** (SCP, the saturated cost partitioning of an order).

```text
 1  function SCP(α_1, ..., α_n, c)
 2     r_0 ← c
 3     for i = 1, ..., n do
 4        h_i ← goal distances of α_i under r_{i−1}
 5        s_i ← saturated cost function of α_i and h_i
 6        r_i ← r_{i−1} − s_i              ▷ +∞ where s_i = −∞
 7     return h_1, ..., h_n
```

and the heuristic of the order is $h(s) = \sum_i h_i(\alpha_i(s))$, a
dead end if some term is $+\infty$. By Proposition 5.27, $s_i \le
r_{i-1}$ and therefore $r_i \ge 0$ for every $i$, so that line 4 is
always a search of Dijkstra. The function `saturated_partition( spaces ,
order , cost )` returns the tables of the $h_i$, with 32 bits per entry
(empty for the spaces left out of the order); since Theorem 5.28 below needs
$c \ge 0$, it throws `std::invalid_argument` if a cost is negative, as do
`hill_climb_order` and `diversify` (since the next release).

<a id="thm-5-28"></a>**Theorem 5.28** (The saturated cost partitioning
is admissible and consistent). Let $c \ge 0$ and $h_1, \ldots, h_n$ be
returned by Algorithm 5.11. For every state $s$ with a path to a goal,
$\sum_i h_i(\alpha_i(s)) \le h^*(s)$, all the terms being finite; for
every move from $s$ to $t$ of label $l$ with $t$ solvable,
$\sum_i h_i(\alpha_i(s)) \le c(l) + \sum_i h_i(\alpha_i(t))$.

*Proof.* Let $s = s_0, s_1, \ldots, s_m$ be a path to a goal, of labels
$l_1, \ldots, l_m$, and $a^i_j = \alpha_i(s_j)$. We show by induction on
$i$ that $r_{i-1}(l_j)$ is finite for every $j$, which holds for $i = 1$
since $r_0 = c$. If it holds for $i$, the image $a^i_0, \ldots, a^i_m$
is a path of $\alpha_i$ to an abstract goal whose costs under $r_{i-1}$
are finite and nonnegative; hence, every $h_i(a^i_j)$ is finite (at most
the cost of the rest of the path, at least 0). Then Proposition 5.27 gives
$h_i(a^i_{j-1}) - h_i(a^i_j) \le s_i(l_j)$ for every $j$ (for a loop of
an irrelevant label, $0 = s_i(l_j)$), and so $s_i(l_j) > -\infty$ and
$r_i(l_j) = r_{i-1}(l_j) - s_i(l_j)$ is finite. Summing along the path,
$h_i(\alpha_i(s)) = \sum_j (h_i(a^i_{j-1}) - h_i(a^i_j)) \le \sum_j
s_i(l_j)$, and summing over $i$,
$$\sum_i h_i(\alpha_i(s)) \le \sum_j \sum_i s_i(l_j) = \sum_j \bigl(
c(l_j) - r_n(l_j) \bigr) \le \sum_j c(l_j),$$
since $r_n \ge 0$; the path being any, the sum is at most $h^*(s)$. For
the move from $s$ to $t$, the same argument applied to the move followed
by a path from $t$ gives $h_i(\alpha_i(s)) - h_i(\alpha_i(t)) \le
s_i(l)$ for every $i$, and $\sum_i s_i(l) = c(l) - r_n(l) \le c(l)$.
$\square$

Of course, the maximum of the heuristics of several orders keeps both
properties ([Lemma 2.5](02-best-first.md#lem-2-5)). The proof also shows
why the value $+\infty$ of line 6 is harmless: a label whose saturated
cost is $-\infty$ in some abstraction labels no move of a path to a
goal, and its cost never reaches a table that a solvable state looks up.
The partitioning depends on the order, and besides `random_order( n ,
seed )` the library gives `greedy_order( spaces , at , cost )`, which
sorts the abstractions by the decreasing score
$h_\alpha(a_\alpha) / \max(1, \sum_l \mathrm{stolen}_\alpha(l))$ (the
score h/stolen of [[223]](Z-bibliography.md#ref-223)). Here
$h_\alpha$ and $\mathrm{scf}_\alpha$ are taken under the costs $c$,
$a_\alpha$ is the abstract state of a given state (e.g., the start of
the search), and $\mathrm{stolen}_\alpha(l) = \max(0,
\min(\mathrm{scf}_\alpha(l), \sum_{\beta \ne \alpha} \max(0,
\mathrm{scf}_\beta(l))))$ is the cost that $\alpha$ takes from the
others. Yet, when each label moves at most one abstraction, as the tiles
of a partition with the blank ignored do, the order does not matter:

<a id="prop-5-29"></a>**Proposition 5.29** (Disjoint labels). If every
label is irrelevant in all the abstractions but at most one, Algorithm
5.11 returns $h_i = h^c_{\alpha_i}$ for every order, i.e., the sum of the
tables of [§5.6](05-heuristics.md#sec-5-6).

*Proof.* A label $l$ relevant only in $\alpha_j$ has $s_i(l) = 0$ for
every $i \ne j$, and therefore $r_{j-1}(l) = c(l)$. Since the goal
distances of $\alpha_j$ read only the costs of its relevant labels,
$h_j = h^c_{\alpha_j}$. $\square$

None of these results assumes that a label has at most one transition
from an abstract state, and the projections of conditional effects have
several.

<a id="prop-5-30"></a>**Proposition 5.30** (Projections with
conditional effects). Let $\alpha$ be the projection on $P$ of a
`ConditionalFactoredDomain`, without the options `mutexes` and
`reachable_only`. Every move of the domain from $s$ to $t$ of label $o$
is a transition $\alpha(s) \xrightarrow{o} \alpha(t)$ of $\alpha$, or
$\alpha(s) = \alpha(t)$ with $o$ irrelevant, and every goal state maps
to an abstract goal. Hence $\alpha$ is an abstraction in the sense of
[Definition 5.1](05-heuristics.md#def-5-1). Moreover, Proposition 5.27
and Theorems 5.28 and 5.31 hold for any abstractions some of which are
such projections, the saturated cost of a label being the maximum of
$h(a) - h(b)$ over all its transitions. With the two options, the same
holds on the reachable states.

*Proof.* Let $a = \alpha(s)$; since $s$ satisfies $pre(o)$, $a$
satisfies its facts on $P$. Fix $v \in P$ with an effect of $o$, let
$e_1, \ldots, e_m$ be the effects of $o$ on $v$ in their order, $t_i$
the value of $v$ after the first $i$ of them have been applied to $s$
(so that $t_0 = s(v)$ and $t_m = t(v)$), and $Q_i$ the set of the
construction after $i$ of them. We show $t_i \in Q_i$ by induction on
$i$, the case $i = 0$ being $Q_0 = \{s(v)\}$. If $e_i$ is false at $a$,
a fact of $C_{e_i}$ disagrees with $s$ on $P$, or with $pre(o)$, which
$s$ satisfies, so that $e_i$ does not hold in $s$ and $t_i = t_{i-1}
\in Q_{i-1} = Q_i$. If it is sure, every fact of $C_{e_i}$ holds in $s$
(on $P$ because $s$ agrees with $a$, outside $P$ because it is a fact
of $pre(o)$), so that $t_i = q_{e_i}$ and $Q_i = \{q_{e_i}\}$. If it is
open, $t_i \in \{t_{i-1}, q_{e_i}\} \subseteq Q_{i-1} \cup
\{q_{e_i}\} = Q_i$. Hence $t(v) \in Q_m$ for every such $v$, while the
other variables of $P$ keep their values; thus $\alpha(t)$ belongs to
the product, and the transition exists. If $o$ is irrelevant, each of
its effects on $P$ is false by $pre(o)$, and $\alpha(t) = \alpha(s)$ by
the same argument. A goal state satisfies the goal on $P$. Finally, the
proofs of Proposition 5.27 and of Theorems 5.28 and 5.31 use of each
abstraction only that the image of a path of the domain is a path of it
with the same labels, and they bound $h(a) - h(b)$ on the one transition
to which a move maps by the maximum over all the transitions of its
label; neither step depends on how many transitions a label has from
an abstract state. With the options, the states dropped are not images
of reachable states, which reach only reachable states, and the
argument holds on these as for the projections without conditional
effects. $\square$

The case `cond-projection` builds a task of a position and 3 lamps,
with an operator that lights the lamp of the position, one that swaps
two lamps, and one that copies a lamp into another by an effect followed
by a conditional one on the same variable. On it and on 300 random tasks
of up to 4 variables, it checks every projection against a reference
that enumerates the choices of the open effects, every move among the
transitions, and the saturated cost partitionings of 4 orders against
$h^*$ on all the states.

### General cost partitionings and the store

An order may also come from elsewhere, e.g., from the duals of a linear
program over the abstractions, whose costs may be negative and real
[[224]](Z-bibliography.md#ref-224).

<a id="thm-5-31"></a>**Theorem 5.31** (General cost partitionings). Let
$c_1, \ldots, c_n$ be cost functions with values in $\mathbb{Z} \cup
\{-\infty\}$ such that $\sum_i c_i(l) \le c(l)$ for every label, and
$h_i = h^{c_i}_{\alpha_i}$. For every state $s$, either some
$h_i(\alpha_i(s)) = +\infty$ and no path leads from $s$ to a goal, or
$\sum_i h_i(\alpha_i(s)) \le h^*(s)$.

*Proof.* If a path of labels $l_1, \ldots, l_m$ leads from $s$ to a
goal, its image in $\alpha_i$ is a path to an abstract goal of cost
$\sum_j c_i(l_j)$. Hence $h_i(\alpha_i(s)) \le \sum_j c_i(l_j) <
+\infty$, and summing over $i$, $\sum_i h_i(\alpha_i(s)) \le \sum_j \sum_i
c_i(l_j) \le \sum_j c(l_j)$, with the convention $-\infty + x =
-\infty$. $\square$

The heuristic of Theorem 5.31 need not be consistent, and a term
$-\infty$ makes its order useless at that state. The class
`CostPartitionStore< State >` holds the maps of $m$ abstractions and the
orders appended by `add_order( tables , scale )`. An order has one table
of 32-bit entries per abstraction (empty if the order does not use it),
and each entry is a goal distance times the scale of the order. Also,
`add_order` takes tables of reals, rounded down to multiples of
$1/\mathrm{scale}$, and `cp_table` turns a vector of distances into a
table, with `cp_dead_end` for $+\infty$ and `cp_minus_infinity` for
$-\infty$. The value at $s$ is the maximum over the orders of
$\sum_i t_i[\alpha_i(s)] / \mathrm{scale}$, which is the heuristic when
the costs are not integral. When they are, the heuristic is $\lceil v -
\epsilon \rceil$, at least 0, with $\epsilon$ the error of the division
in floating point (the sums of the entries are integers, exact below
$2^{53}$). This stays admissible: rounding down keeps each term below
$h_i$, and since $h^*(s)$ is an integer, $v \le h^*(s)$ implies $\lceil
v \rceil \le h^*(s)$.

Since the next release, a table whose entries are all 0 is not stored,
since it adds nothing to any sum (a table with a dead end is kept), and a
table equal to one already stored for the same abstraction points to it,
found by a hash of its contents and checked by comparison; this is
frequent among the orders of a saturated cost partitioning, where an
abstraction early in several orders, or one that receives the whole cost
of its relevant labels, gets the same table in each. `table( k , i )`
returns a span, empty for a table not stored, and `bytes()` counts each
table once, which is what the budget of bytes of `diversify` bounds. The
values do not change, since a table not stored counts 0 and a shared
table is the same table. Moreover, `value_at( r , b )` (and `value( s ,
b )`) returns the value $v$ when $v \le b$, and otherwise stops at the
first order whose sum exceeds $b$ and returns that sum, a value in $(b,
v]$; in an order whose entries are all nonnegative, as those of a
saturated cost partitioning under costs $c \ge 0$, the sum itself stops as
soon as it exceeds $b$. The value so cut is admissible whenever $v$ is,
but it depends on $b$ and not on the state alone, so that a search that
stores it with a node must not rely on its consistency; without a finite
bound the value is the maximum as before. The case `cp-store` checks on
the 8-puzzle that the values are those of the tables as given, the
sharing and the bytes, and the bounded values for every bound up to the
distance of each state.

The orders are kept in segments that never move, and `add_order`
publishes an order only once it is complete. Therefore, orders may be
added while searches on other threads read the store, and the heuristic
of a state may then grow during a search, while staying admissible. The
maps of the abstractions are given one by one, or by one callable that
writes the abstract states of all of them, e.g., `ProjectionMaps`, which
reads the values of a state once for all the patterns; a lookup then
needs no allocation up to 64 abstractions, and beyond reuses a buffer of
its thread. A `ProjectionMap` numbers the states as `projection()` does
but holds no transition, and the transitions may then be freed once the
tables are computed. Also, `DiverseOrders` evaluates a candidate order on
sample states and adds it to the store only if it raises the value of the
store at some of them, which is the diversification of
[[223]](Z-bibliography.md#ref-223). A problem with real costs is given
through costs $\lfloor 2^k c(o) \rfloor$ (`scaled_cost`), under which a
goal distance is at most $2^k$ times its real cost, and its tables enter
the store with scale $2^k$, whose division is exact in floating point. In
turn, `CostPartitionDomain< D >` is the `PDBDomain` of $D$ with the store
as heuristic, plus `heuristic_or_dead` (a `DeadEndDomain`); hence, the
successors that a table proves dead ends are not generated (cf.
[§2.3](02-best-first.md#sec-2-3)), and A$^*$, IDA$^*$ and HDA$^*$ search
it as any domain. On the 15-puzzle, `PDBBench --cp max | scp` takes the
patterns of `--heur` with `--blank ignored | included`, and gives the
maximum of their tables under the costs of the puzzle, or the saturated cost
partitionings of a greedy order and of random orders (`--orders` in all).
With the blank ignored the partitioning is the sum of
[§5.6](05-heuristics.md#sec-5-6) by Proposition 5.29, which `--cp none
--reflect 0` also gives.

### Diverse orders

A single order serves well the states near the one for which it is chosen,
and a store of several orders serves more of them; the library searches
such orders as Seipp, Keller and Helmert [[223]](Z-bibliography.md#ref-223)
do (since the next release). The function `diversify( store , spaces ,
cost , init , sample , options )` takes the abstractions of a store, in its
order and already built (it builds none), and repeats three moves: it draws
a state $t$, takes the greedy order of `greedy_order` at the abstract
states of $t$ under the whole costs, and improves it by hill climbing on
the value at $t$ of its saturated cost partitioning
(`hill_climb_order( spaces , order , at , cost , steps , seconds )`). The
neighbours of an order are those obtained by swapping two positions $i <
j$, scanned by increasing $i$ and then $j$; the first neighbour of a
strictly larger value takes the place of the order, and the climb stops
when a whole scan finds none, or at its own limits. Since a swap of $i$
and $j$ leaves the positions before $i$ as they are, the costs $r_{i-1}$
that they leave in Algorithm 5.11 are carried along the scan, and a
neighbour costs only the searches of the positions from $i$ on; a scan
still costs $O(n^2)$ neighbours of up to $n$ searches each, hence the
limits. The first order is that of the initial state, added to the store
if this is empty, and its value $h_0$ there gives the length of the walks
below. Then `options.samples` states (1000 by default) are drawn once by
`sample( gen , h0 )`, and the order of each further state, drawn in the
same way, enters the store through `DiverseOrders`, i.e., only if it
raises the value of the store at some sample. By Theorem 5.28 every order
is admissible and consistent whatever the way in which it is chosen, and
so is their maximum by [Lemma 2.5](02-best-first.md#lem-2-5): the samples
and the climb decide only which admissible orders are kept.

The options are those of `DiverseOrdersOptions`: the search stops after
`max_candidates` orders beyond the first (100 by default), at `max_orders` orders added, after `max_time` seconds, or at
the first order that would improve a sample but take the bytes of the
tables added beyond `max_bytes`, while `climb_steps` and `climb_time`
bound each climb (0 stands for no limit in all of them but
`max_candidates`, where it leaves the first order alone). The defaults
bound counts only, so that the orders added depend only on the seed and
the counts and are the same on every machine; a time limit makes them
depend on the machine, and the report (`DiverseOrdersReport`: the orders
tried and kept, the neighbours evaluated, the bytes and the seconds) then
tells what the search did. The tables enter the store with
`options.scale`, for costs given in units of $2^{-k}$ (cf. `scaled_cost`),
and an order whose distances do not fit 32 bits is dropped. We remark that
the neighbourhood of the swaps and the 1000 samples are our reading of
[[223]](Z-bibliography.md#ref-223), whose public abstract confirms the
hill climbing and the search of diverse orders but not these two details;
moving one abstraction to another position is a larger neighbourhood that
we have not tried. The case `diverse-orders` checks on the 8-puzzle 3-3-2
with the blank that the climb never falls below the greedy order nor
above the best of the 6 orders, that a seed gives the same orders, the
budgets, and that the store is admissible and consistent on all the
states and never below its first order. It also checks, with 5 patterns
of 3 tiles and the blank on the 15-puzzle, the admissibility on the 100
instances of Korf, and with three small abstractions of Rubik's cube (the
orientations of the corners, those of the edges, the places and
orientations of two corners) the admissibility and the consistency on the
cubes within 4 moves of the goal.

The samples are drawn by random walks from the initial state, as Haslum et
al. [[233]](Z-bibliography.md#ref-233) do to choose their patterns. The function `random_walk_state( init ,
successors , d , gen , dead )` takes the steps of one walk, each to a
successor drawn uniformly among those that the callable `successors( s ,
f )` lists by calls `f( t , c )`, so that it needs neither a heuristic nor
any other part of a domain; an overload takes a `Domain` and walks over
its `for_each_successor`, ignoring the values of the heuristic that this
computes. The length of a walk is drawn from the binomial distribution of
$2\hat d$ trials of probability $1/2$, whose mean is $\hat d$, and
`walk_length( h0 , mean_cost )` gives $\hat d = \lceil h_0 / \bar c
\rceil$, with $h_0$ a lower bound on the cost from the initial state
(e.g., the value of a first order there) and $\bar c$ the mean cost of the
moves (1 if it is 0), i.e., an estimate of the number of moves of a plan.
A walk that reaches a state with no successor, or a successor for which
the predicate `dead` holds (e.g., one that a table proves a dead end),
goes back to the initial state and takes from there the steps left, so
that its last state is a dead end only if the predicate misses it. The
draws read the 64-bit words of the generator (e.g., `std::mt19937_64`),
and a seed therefore gives the same walks on every platform; the case
`random-walk` checks the lengths on a chain, whose last state is the
length, and the walks on the 8-puzzle.

### Cartesian abstractions of a factored domain

A projection fixes its variables in advance, while the Cartesian abstractions
of Seipp and Helmert [[201]](Z-bibliography.md#ref-201) start from the
abstraction of a single abstract state and split only where an optimal abstract
plan fails on the domain. The header
[`CartesianAbstraction.h`][CartesianAbstraction.h] gives them for any
`FactoredDomain` without conditional effects (since the next release), and the
refinement of planning tasks of [§16.6](16-planning.md#sec-16-6) is the
instance of it on a SAS$^+$ task, with the same abstractions and therefore the
same counts. An abstract state is a Cartesian set $a = A_0 \times \cdots \times
A_{n-1}$ with $\emptyset \ne A_v \subseteq D_v$, and the goal is a Cartesian
set $G = G_0 \times \cdots \times G_{n-1}$ (a `CartesianSet`, alias
`CartesianGoal`, in which an empty list stands for $D_v$): a partial
assignment, such as the goal of the domain (`CartesianSet::of_domain`) or a
single goal fact (`goal_fact_goals`), fixes one value of each of its variables,
whereas a list of several values is a disjunction on one variable (e.g., "the
package is in some truck"). Thus, $a$ is an abstract goal if $A_v \cap G_v \ne
\emptyset$ for every $v$, and an operator $o$ has a transition from $a$ to $b$
under the conditions of [Lemma 16.19](16-planning.md#lem-16-19), which are
tested variable by variable.

```cpp
--8<-- "snippets/heuristics-sig-cartesian.cpp"
```

<a id="prop-5-32"></a>**Proposition 5.32** (Cartesian abstractions of a
factored domain). The transition system of Cartesian sets above, with the
operators as labels, is an abstraction of the domain in the sense of
[Definition 5.1](05-heuristics.md#def-5-1), and each goal state maps to an
abstract goal. Hence, its goal distances under costs $c \ge 0$ are
admissible and consistent on every state, and an abstract state that
reaches no abstract goal by any operator holds only dead ends.

*Proof.* By [Lemma 16.19](16-planning.md#lem-16-19), whose proof uses only
the facts of $pre(o)$ and $eff(o)$ and the absence of conditional effects,
$o$ leads from a state of $a$ to a state of $b$ if and only if the
transition exists; a goal state $s$ of the abstract state $a$ has $s_v \in
A_v \cap G_v$ for every $v$. A path of the domain from $s$ to a goal is
therefore mapped to an abstract path of the same cost to an abstract goal,
which gives admissibility and, applied to a move followed by such a path,
consistency; a state whose abstract state reaches no abstract goal has no
path to a goal. Since no abstract state is pruned, all this holds on every
state, reachable or not. $\square$

The refinement is Algorithm 16.4, with the goal flaw of line 13 read as a
value $s_v \notin G_v$ and the split of line 14 made by $G_v$.

The initial states, too, may be a Cartesian set $I$ (since the next
release), given in place of the initial state of the domain to the two
other constructors, as a `CartesianSet` or as a single state
(`CartesianSet::of_state`): the subtasks of the landmark decomposition of
[[201]](Z-bibliography.md#ref-201) need one for each abstraction. The plan
of line 4 is then an optimal abstract plan from any abstract state that
intersects $I$, found by A$^*$ from all of them at once, and the trace of
lines 6 to 12 follows, in place of the single state $s$, the Cartesian set
$C$ of the states that the prefix of the plan reaches from the states of
$I$ in its first abstract state. Each step restricts $C$ to the states in
which $o$ applies and whose successor lies in $b$, which is again a
Cartesian set since the two conditions are tested variable by variable,
and a flaw is a step at which $C$ would become empty: a value $p =
pre_v(o)$ out of $C_v$, a variable not changed by $o$ with $C_v \cap B_v =
\emptyset$, or, at the end, a goal variable with $C_v \cap G_v =
\emptyset$. Since $C$ lies in the current abstract state $a$, the splits
by $\{p\}$, by $A_v \cap B_v$ and by $G_v$ are proper, as with a single
state, which is the case $|C| = 1$ of this trace; hence, the refinement
from the initial state of the domain is unchanged. When the trace reaches
the goal, some state of $I$ has a plan of cost `init_distance()`, the least
distance of the abstract states that intersect $I$, and `exact_init()` is
true. We remark that $I$ only steers the refinement: no abstract state is
pruned, whether $I$ reaches it or not, and therefore Proposition 5.32
holds on every state of the domain. This matters when the heuristic is
evaluated on states that $I$ does not reach, e.g., in a backward search or
on the representatives of the orbits of a symmetry, where a pruned state
would give an infinite value to a solvable state (cf. the pruning of
`ProjectionOptions`). The costs are
given apart from those of the domain, one per operator, and an operator of
cost `cp_infinity` is not used; this keeps the distances admissible only if
such an operator labels no move of a path from a solvable state to a goal,
as with the costs left by a saturated cost partitioning (cf. the proof of
[Theorem 5.28](#thm-5-28)). The `CartesianLimits` bound the abstract states,
the transitions, the bytes of the transition system and of the hierarchy
(none by default), and the seconds, and they are tested before each split.

```cpp
--8<-- "snippets/heuristics-sig-cartesianlimits.cpp"
```

The map from a state to its abstract state is the refinement hierarchy
(`CartesianHierarchy`), which reads only the variables of the splits on the way
to its leaf. A `CartesianMap` shares the hierarchy, and therefore may be copied
into a store and kept after the abstraction is gone. Once refined, the
abstraction gives `distances()`, `dead_ends()` (the abstract states that reach
no abstract goal by any operator, dead ends of the domain whatever the costs),
`saturated_costs()`, the largest $h(a) - h(b)$, and at least 0, over the
transitions between distinct states of finite distance, and `exact_init()`. It
is exported as an `ExplicitAbstraction` (`explicit_abstraction()`) or as a
`LabelledTransitions`, with the operators whose transitions are all self-loops
as irrelevant labels and the self-loops of the others among the transitions,
which keep their saturated costs at least 0 under any cost function; hence,
`saturated_costs`, `saturated_partition`, the orders and `CostPartitionStore`
work on it unchanged, and the transitions may be freed
(`release_transitions()`, or `keep_transitions = false`) once the tables are
computed. In turn, `additive_cartesian( d , goals , cost , limits )`
refines one abstraction per goal, in their order (or one per
`CartesianSubtask`, a goal with its own initial states, when it is given
subtasks in place of goals), each under the costs left by the saturated costs
of those before it (the additive abstractions of
[[202]](Z-bibliography.md#ref-202) when the goals are those of
`goal_fact_goals`), sharing the budgets of states, bytes and time; the tables
of their distances are then an order of a store, which Theorem 16.20 proves
admissible, and the exported abstractions may enter other orders. On the
sliding-tile puzzle, through `TileFactoredView`, the abstractions of the goal
facts are admissible and consistent (the case `cartesian` checks them on the
whole 8-puzzle), but they do not see the mutexes of two tiles in one cell,
since a Cartesian set cannot drop the pairs of values of two variables; they
are therefore weaker than the projections with the mutexes of the same size,
and we see their use mainly in planning.

### The dead-end store

A dead end proved by one heuristic is useful to the others, and the header
[`DeadEndStore.h`][DeadEndStore.h] (since the next release) keeps them
apart from any heuristic. A *source* is a map $\alpha$ from the states to
$[0, N)$ with a set $X \subseteq [0, N)$ such that no state $s$ with
$\alpha(s) \in X$ reaches a goal: e.g., an abstraction and its abstract
states that reach no abstract goal, which `dead_ends( space )` computes by a
backward search over all the transitions, or a table of a cost partitioning
and its entries `cp_dead_end` (`dead_ends( table )`). The class
`DeadEndStore< State >` appends the sources by `publish( map , dead )`, which
stores a bit per abstract state and drops a source with no dead end, and
`is_dead_end( s )` tests one bit per source once the map is computed. As in
the `CostPartitionStore`, the sources never move, and a source may be
published while searches read the store on other threads. Finally,
`DeadEndPruningDomain< D >` is the `PDBDomain` of $D$ whose heuristic is that
of $D$, or `infinite_cost()` on a dead end of the store, and a
`DeadEndDomain`, whose `heuristic_or_dead` is also `infinite_cost()` on a dead
end that $D$ itself proves: the successors that the store or $D$ prove dead
ends are not generated. Of course, a source taken from an abstraction that
prunes the states that break a mutex or that the initial state does not reach
(cf. `ProjectionOptions`) holds dead ends of the reachable states only, and the
caveat on such pruning of [`FactoredDomain.h`][FactoredDomain.h] applies to
it.

The wrapper keeps what $D$ declares for the searches (since the next release).
If $D$ is a `PruningDomain` ([§1.5](01-introduction.md#sec-1-5)), e.g., the
planning domain with the stubborn sets
([§16.3](16-planning.md#sec-16-3)), so is `DeadEndPruningDomain< D >`, with
the `operator_type`, the applicable operators and the successors by the
operators of $D$, and with a pruning object that asks the one of $D$ on the
state of $D$, whose switch-off thus counts each state expanded once, as on
$D$ alone; `for_each_child` then drops the successors of the operators kept
whose `heuristic_or_dead` is infinite, on the path of the operators as on the
plain one. The `stored_cost_type` of $D$, if any, is that of the wrapper too,
since its $g$ and its finite $h$ are those of $D$ (an infinite $h$ is never
stored, [§3.7](03-data-structures.md#sec-3-7)), so that `search_node_t` of the
wrapper is that of $D$ (16 bytes on a reversible domain with costs in 2
bytes, the node of $D$ with its parent otherwise). If $D$ is a `DeferredDomain`
([§1.5](01-introduction.md#sec-1-5)), as the planning domain is, so is the
wrapper, and only then: `for_each_successor_state` gives the successors of $D$
without their $h$, dropping at the generation those that the store proves dead
ends, by the test of its bits alone, and so do the successors by the operators
kept by the pruning; the $h$ of $D$, which may be expensive (e.g., a linear
program per state), is then computed only where the search asks for it, i.e.,
when a new state is stored, or at its selection with the lazy A$^*$
([§2.3](02-best-first.md#sec-2-3)). The cheap
heuristic of $D$, if any, is forwarded as well. The wrapper changes neither
`PDBDomain` nor the abstract spaces, whose construction and backward searches
never see the pruning: a pruning of the successors of an abstract space would
not be safe, since the abstract transitions are not those of the operators
of $D$.

<a id="prop-5-33"></a>**Proposition 5.33** (Strongly safe pruning and dead
ends). Let a pruning be strongly safe, and let every successor that a set
$X$ of dead ends (states from which no goal is reachable) contains be dropped
as well. Then every state $s$ from which a goal is reachable keeps its
distance $h^*(s)$ to a goal in the graph of the operators kept and of the
successors not in $X$, and the searches of
[§1.5](01-introduction.md#sec-1-5) find a path as cheap as without the
pruning and without $X$.

*Proof.* The graph kept is a subgraph of the state space, hence no distance
decreases. Let $s$ be a state that is not a goal and from which a goal is
reachable, and let $o$ be the operator kept by the pruning that starts a
strongly optimal plan $\pi$ from $s$, i.e., an optimal plan with the fewest
operators of cost 0. Its successor $t = o(s)$ has $h^*(t) = h^*(s) - c(o)$,
and a goal is reachable from $t$, so that $t \notin X$ and the edge
$(s, t)$ is kept; the rest of $\pi$ is a strongly optimal plan from $t$ with
either a smaller cost or the same cost and one operator of cost 0 fewer. By
induction on $h^*(s)$ and then on the number of operators of cost 0 of a
strongly optimal plan, the edges kept hold an optimal plan from $s$, and the
argument of Theorem 1 of Wehrle and Helmert
[[219]](Z-bibliography.md#ref-219) applies unchanged. $\square$

Since $X$ may grow while a search runs (a source published meanwhile), the
graph kept may lose edges during the search; it loses only edges to states
of $X$, which lie on no plan, and every graph between the two keeps the
distances of [Proposition 5.33](#prop-5-33), as the switch-off of the
pruning does when it turns from pruned to all.

## 5.18 Benchmark {#sec-5-18}

Our benchmark of the heuristics is the sequential A$^*$ on the 100
instances of the 15-puzzle of Korf [[7]](Z-bibliography.md#ref-7), with
the Manhattan distance and with the pattern databases, run by
[`tools/PDBBench`][PDBBench] from [`tools/bench/pdb.sh`][pdb.sh]. First,
the script builds (or loads from its cache directory) the tables of the
partitions 5-5-5, 6-6-3 and 7-8, with the blank ignored and, for 5-5-5
and 7-8, minimized. The searches use the encodings in a nibble, in one
bit (without the reflection), max-compressed (by 16 for 5-5-5, by 8 for
7-8), and by rank and select when it is available. Then the script
solves each instance with each heuristic, twice, running up to `JOBS`
searches at the same time (4 by default). The costs are integers and
exact, i.e., each heuristic is admissible and each instance is solved
to its optimal cost; the machine and the compiler are those stated in
the note of the table. The clock is the `Stopwatch` of `AStar::solve()`,
as in [§2.17](02-best-first.md#sec-2-17): it does not include the
construction or the loading of the tables, which precede the search,
nor the start of the process and the reading of the instances.

**Table 5.1.** A$^*$ with the Manhattan distance and with the pattern
databases on the 100 instances of Korf: for each heuristic (the
partition and its encoding), the instances solved, the nodes expanded
summed over the instances, and the seconds summed over the instances,
each instance the median of its repetitions.

--8<-- "tables/heuristics-pdb.md"

The numbers of expansions do not depend on the machine. Those of a run
of the same script are given in Table 5.2, summed over the 100
instances: "heuristic" is the partition (and how its tables are
encoded or compressed), "blank" its rule of the blank, "entries" the encoding
(4 bits for `NibbleEntries`, 1 bit for `ParityBitEntries`, min for
`MinNibbleEntries`), "memory" the bytes of the tables
([§5.11](05-heuristics.md#sec-5-11)), "expanded" the nodes expanded,
and "ratio" the expansions of the Manhattan distance over those of the
heuristic.

**Table 5.2.** The expansions of A$^*$ on the 100 instances of Korf with
each heuristic, summed over the instances.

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

In these runs the rule of the blank weighs more than the size of the patterns:
with the blank minimized the partition 7-8 expands about 6800 nodes
per instance, 64 times fewer than with the blank ignored, at the price
of 1625 reexpansions over the 100 instances (and 5-5-5 minimized expands
16554795 nodes with 46554 reexpansions, 16 times fewer than 5-5-5 ignored).
The means of the tables on $4 \cdot 10^6$ random states, with the
reflection, are 42.20 (5-5-5), 43.01 (6-6-3) and 45.72 (7-8) with the blank
minimized, against the 41.56, 42.92 and 45.63 that Felner, Korf and Hanan
[[23]](Z-bibliography.md#ref-23) report on 1000 random instances (Table 1),
and 38.80, 39.37 and 40.90 with the blank ignored. On the 24-puzzle the
same script solves, with IDA$^*$ and the partition 6-6-6-6, the ends of
50 random walks of 150 moves of the blank from the goal
(`PDBBench --walk 150`, the $i$-th walk seeded by $i$), with at most
$10^{10}$ expansions each, while the 50 instances used by Jinnai and
Fukunaga [[5]](Z-bibliography.md#ref-5) are beyond such a limit (with the
blank ignored, IDA$^*$ solves only one of them within $10^9$ expansions, of
cost 82 with $6.5 \cdot 10^8$ expansions). These 50
are those of Korf and Felner [[22]](Z-bibliography.md#ref-22), and with the
blank minimized and the reflection IDA$^*$ (`PDBBench --puzzle 24 --heur
6666 --blank minimized --algo ida`) generates on the problems 1, 3, 4 and 5
of Table 2 of [[23]](Z-bibliography.md#ref-23) (lines 7, 9, 10 and 11 of
[`data/24-puzzle/instances50.txt`][instances50.txt], of optimal costs 95, 97,
98 and 100) exactly the 2031102635, 21148144928, 10991471966 and 2899007625
nodes of that table, i.e., the same heuristic, the same order of the moves and
the same count of the generated nodes as theirs.

Of the 50 random walks, 49 are solved, with optimal costs from 50 to 84 and
$4.7 \cdot 10^{10}$ expansions in all (the median being $3.5 \cdot 10^7$),
while the walk 36 exceeds the limit. Table 5.3 groups the 49 by their optimal
cost, and gives for each group the number of its instances and the least, the
mean and the largest number of nodes that IDA$^*$ expands on one of them.

**Table 5.3.** IDA$^*$ with the partition 6-6-6-6 on the ends of 49 random
walks of the 24-puzzle, by optimal cost.

| optimal cost | instances | least expanded | mean expanded | most expanded |
|---|---|---|---|---|
| 50-60 | 3 | $3.9 \cdot 10^5$ | $7.5 \cdot 10^5$ | $1.3 \cdot 10^6$ |
| 62-66 | 12 | $2.6 \cdot 10^5$ | $1.3 \cdot 10^7$ | $7.2 \cdot 10^7$ |
| 68-70 | 9 | $3.3 \cdot 10^6$ | $4.0 \cdot 10^7$ | $2.2 \cdot 10^8$ |
| 72-74 | 11 | $2.8 \cdot 10^6$ | $4.9 \cdot 10^8$ | $2.2 \cdot 10^9$ |
| 76-78 | 9 | $2.1 \cdot 10^8$ | $2.9 \cdot 10^9$ | $9.5 \cdot 10^9$ |
| 80-84 | 5 | $2.3 \cdot 10^8$ | $3.1 \cdot 10^9$ | $5.5 \cdot 10^9$ |

Thus, the mean grows by about one order of magnitude every 6 moves of the
optimal cost up to 78; within a group of costs, however, the expansions of two
instances may differ by up to 3 orders of magnitude.

We measure the tables of [§5.13](05-heuristics.md#sec-5-13) to
[§5.16](05-heuristics.md#sec-5-16) by `AStarBench` on the permutation puzzles
and on the Towers of Hanoi (`--domain pancake`, `burned`, `topspin`, `rubik`
and `hanoi`, with the tables of `--pdb`, built on `--threads` workers or read
from the directory of `--cache`), with the heuristic of the domain alone and
with the tables. As in Table 5.1, the clock of a search does not include the
construction of the tables, which is measured apart, by the same program with
an empty cache.

**Table 5.4.** The pattern databases of the permutation puzzles and of
the Towers of Hanoi: for each puzzle, search and heuristic, the
instances, the entries and the bytes of the tables, the seconds of their
construction, and the instances solved, the nodes expanded and the
seconds of the searches, summed over the instances.

--8<-- "tables/heuristics-permutation.md"

## 5.19 Notes and references {#sec-5-19}

Pattern databases were introduced by Culberson and Schaeffer
[[21]](Z-bibliography.md#ref-21) for the 15-puzzle, with patterns that
count each move. Korf and Felner [[22]](Z-bibliography.md#ref-22) made
them additive by counting only the moves of the tiles of the pattern,
with the partitions 7-8 and 6-6-6-6 and the reflection, and Felner, Korf
and Hanan [[23]](Z-bibliography.md#ref-23) studied the static and
dynamic partitions, among them 5-5-5 and 6-6-3. Yang et al.
[[28]](Z-bibliography.md#ref-28) gave the general theory of the additive
abstractions, and Holte et al. [[30]](Z-bibliography.md#ref-30) showed
that the maximum over several smaller databases can beat one larger
database. Zahavi et al. [[29]](Z-bibliography.md#ref-29) introduced the
dual lookups, which Felner et al. [[31]](Z-bibliography.md#ref-31)
exploit with the bidirectional pathmax. Felner et al.
[[24]](Z-bibliography.md#ref-24) compressed the tables by the maximum
(lossy) and without loss when the merged entries are known to differ by
little. Breyer and Korf [[25]](Z-bibliography.md#ref-25) stored the
distances modulo 3, and Clausecker and Reinefeld
[[27]](Z-bibliography.md#ref-27) in one bit with the zero-aware
encoding. Samadi et al. [[33]](Z-bibliography.md#ref-33) learned a
smaller model of the entries, and Nagahashi and Takahashi
[[32]](Z-bibliography.md#ref-32) built the largest tables on clusters,
by partitioning the ranks among the processes as the blocks of the
library are partitioned among the threads. The ranking of Myrvold and
Ruskey [[34]](Z-bibliography.md#ref-34) is the linear-time alternative
to the lexicographic one, and the two-bit breadth-first search of Korf
[[26]](Z-bibliography.md#ref-26) is the model of the construction with
the blank minimized. The library differs from these works in storing
the excess over the Manhattan distance rather than the distance;
according to the documentation of the repository, this makes 4 bits per
entry enough for the tables of the library, and it keeps the Manhattan
distance exact in the max-compression. Yet, the library has neither the
dual lookups nor the lossless compression; the bidirectional pathmax
[[31]](Z-bibliography.md#ref-31), with which IDA$^*$ uses the dual
lookups best on the 24-puzzle, is an option of its IDA$^*$
([§4.4](04-memory-bounded.md#sec-4-4)), so far without the lookups that
would make it pay off.

As to the general tables, the construction of
[§5.13](05-heuristics.md#sec-5-13) is the algorithm of Dial
[[65]](Z-bibliography.md#ref-65) with the table itself as its buckets; the
lexicographic ranking by a tree of counters is that of Bonet
[[62]](Z-bibliography.md#ref-62), and the ranking of Myrvold and Ruskey
[[34]](Z-bibliography.md#ref-34) is restricted to $k$ items by stopping their
unranking after $k$ steps. The pancake problem is due to Dweighter
[[63]](Z-bibliography.md#ref-63), the gap heuristic to Helmert
[[60]](Z-bibliography.md#ref-60), and its variant GAP-$x$ to Holte et al.
[[61]](Z-bibliography.md#ref-61); TopSpin is the permutation puzzle of the
experiments of Felner et al. [[167]](Z-bibliography.md#ref-167) and of Holte et
al. [[30]](Z-bibliography.md#ref-30). The three tables of Rubik's cube, in half
a byte per entry, are those with which Korf [[59]](Z-bibliography.md#ref-59)
solved optimally random instances of the cube, and the additive tables of
ranges of disks of the Towers of Hanoi with four pegs follow Felner, Korf and
Hanan [[23]](Z-bibliography.md#ref-23), with the split of Siag et al.
[[57]](Z-bibliography.md#ref-57) for 20 disks. We remark that the permutation
puzzles are those on which the dual lookups of [[29]](Z-bibliography.md#ref-29)
and [[167]](Z-bibliography.md#ref-167) apply most directly, and that the tables
of [§5.15](05-heuristics.md#sec-5-15) do not have them; their residues modulo 3
and their compression by division are those of Breyer and Korf
[[25]](Z-bibliography.md#ref-25) and of Felner et al.
[[24]](Z-bibliography.md#ref-24). Breyer and Korf (tables 3 and 4, p. 43)
solved the ten instances of Korf with the corners and two sets of 7 edges, and
then of 8 edges, the latter stored once and looked up a second time through a
symmetry of the cube; the library does the same, and takes also the other
rotations of [§5.16](05-heuristics.md#sec-5-16), but it does not have the
compression by the remainder (MOD) of Felner et al., which on TopSpin did
better than the division (their tables 8 and 9).

## 5.20 Exercises {#sec-5-20}

**Exercise 5.1** (`ctest -R PBeFS.grid`). On a grid with 8 moves, where
a move pays the cost of the cell it leaves and $\sqrt{2}$ times that on
a diagonal, prove that the octile distance times the least cost of a
cell is consistent, that the Euclidean distance times the same cost is
consistent and dominated by it, and that the Manhattan distance is not
admissible ([Figure 5.1](05-heuristics.md#fig-5-1)). The test checks
A$^*$ with the octile distance against the costs of Dijkstra.

**Exercise 5.2** (`ctest -R PBeFS.pdb`). Compute by hand, by
Algorithm 5.1, the rank of the placement $(2, 7, 1)$ of three tiles on 9
cells, and unrank 229 back to $(4, 0, 7)$ ([Figure
5.4](05-heuristics.md#fig-5-4)). How many ranks does a block of [Lemma
5.4](05-heuristics.md#lem-5-4) (ii) hold for the pattern of 8 tiles of
the 15-puzzle, and how many blocks does a group of `MinNibbleEntries`
with $c = 8$ meet at most? The test checks that unrank and rank are
inverse on every placement of the patterns of the 8-puzzle.

**Exercise 5.3** (`ctest -R PBeFS.pdb`). Prove that with $k = n - 1$
tiles (all the tiles in the pattern) both rules of the blank give the
puzzle itself, and deduce from the parity of [Chapter
14](14-domains.md#ch-14) that only half of the placements are reachable,
which is why the constructor of `TilePattern` refuses such a pattern. Give a
placement of a pattern of 2 tiles of the 8-puzzle for which the two
rules give different distances. The test checks the tables of both
rules against a breadth-first search written apart from the library, on
each placement of patterns of 1 to 7 tiles of the 8-puzzle.

**Exercise 5.4** (`ctest -R PBeFS.pdb`). Find a move of the 8-puzzle
along which the sum of the tables of the partition 4-4 with the blank
minimized decreases by more than one, and explain it by the regions of
the blank. Why does the proof of
[Theorem 5.8](05-heuristics.md#thm-5-8) not apply? The test counts these
moves.

**Exercise 5.5** (`ctest -R PBeFS.pdb`). Prove that the reflection of
[Lemma 5.9](05-heuristics.md#lem-5-9) is not an automorphism when the
goal has the blank off the diagonal, by an example on the 8-puzzle, and
check that the library then does not use it. Show that
$\phi(\phi(s)) = s$.

**Exercise 5.6** (`ctest -R PBeFS.pdb`). Prove
[Lemma 5.10](05-heuristics.md#lem-5-10) for $M = 4$ with the bit of
`ParityBitEntries` and the parity of $m_\pi$, and show by an example
that the residues modulo 2 would not suffice. Why does a relative
encoding with the reflection fail? The test checks that the value of
each state of the 8-puzzle is recovered from the residues only, and
that of each successor from its parent.

**Exercise 5.7** (`ctest -R PBeFS.pdb`). Show by an example that the sum
of the tables of two patterns that share a tile, or of a pattern that
holds the blank, may exceed $h^*$; the test checks that the library
refuses both.

**Exercise 5.8** (`ctest -R PBeFS.pdb-search`). Show that the
domination of [Proposition 5.14](05-heuristics.md#prop-5-14) (ii) may be
strict by a placement of the patterns $\{1\}$ and $\{2\}$ of the
8-puzzle in which the two tiles block each other. By [Theorem
2.15](02-best-first.md#thm-2-15), what can be said of the expansions of
A$^*$ with the partition 4-4 of the 8-puzzle against those with the
Manhattan distance, and why only below the last layer of $f$? The test
checks that they are fewer on its instances.

**Exercise 5.9** (`ctest -R PBeFS.tiles24`). The test builds the
additive database of the 24-puzzle with the 8 patterns of 3 consecutive
tiles, checks that it dominates the Manhattan distance on random walks
of 40 moves, and solves them with IDA$^*$. Compute the number of the
entries of these tables, and compare it with that of the partition
6-6-6-6 ([§5.11](05-heuristics.md#sec-5-11)).

**Exercise 5.10** (`ctest -R PBeFS.pdb`). Prove that the value of
`MinNibbleEntries` is admissible, and give two adjacent placements of
the table of [Figure 5.5](05-heuristics.md#fig-5-5) whose values with
$c = 2$ differ by 3. The test checks that the max-compressed tables
never exceed the exact ones, that `SparseEntries` gives the same values
as `NibbleEntries`, and that a corrupted file is rejected.

**Exercise 5.11** (`ctest -R PBeFS.abstraction`). Run Algorithm 5.7 by
hand on the space of the states $0, \ldots, n - 1$ with the goal 0 and
the edges between $r$ and $r + 1$ of cost $1 + (r \bmod c)$, for $c = 2$
and $n = 8$: list the layers $D_k$ and the entries lowered at each of
them. Then show, by [Theorem 5.15](05-heuristics.md#thm-5-15) (ii), that
the path of 300 states with unit costs is refused, and that so is a
path of 255 states, whose largest distance is 254. The test checks the
distances against the algorithm of Dijkstra on a space of $10^5$ states
with chords and unreachable states, and the refusal of the path of 300.

**Exercise 5.12** (`ctest -R PBeFS.abstraction`). Prove that the bound
of [Theorem 5.15](05-heuristics.md#thm-5-15) (iii) on the entries read
is attained, up to a constant, by a ranking that puts the entries of
each distance in every block, and give the bound for a ranking that puts
them in consecutive ranks. Show by an example that the saturation of
[Lemma 5.16](05-heuristics.md#lem-5-16) may make two adjacent abstract
states, whose distances differ, take the same value. The test checks that
the tables of 4 bits are the tables of 8 bits saturated at 15, their
save and load, the refusal of another key, and that a table of the cache
is built once.

**Exercise 5.13** (`ctest -R PBeFS.permutation`). Unrank 2 by
Algorithm 5.9 with $n = 4$ and $k = 2$, compare the result with the
lexicographic rank of the same 2-permutation, and conclude that the
ranks of Myrvold and Ruskey are not in lexicographic order. Then rank
$(4, 0, 7)$ on 9 items by Algorithm 5.8, and check that it gives 229 as
in [Figure 5.4](05-heuristics.md#fig-5-4). The test checks the three
rankings as bijections for $n = 1, 4, 7$ and every $k$, the lexicographic
order of the first two, and the agreement of the lexicographic rankings
on 64 items.

**Exercise 5.14** (`ctest -R PBeFS.pancake`). Prove [Proposition
5.21](05-heuristics.md#prop-5-21) in detail, and give a stack of 7
pancakes, other than the goal, on which GAP-2 is 0. Is GAP-0 an
abstraction heuristic in the sense of [Definition
5.1](05-heuristics.md#def-5-1)? The test checks on the 5040 stacks of 7
pancakes that GAP-0 and GAP-2 are consistent and that the domain computes
them incrementally, and A$^*$ and IDA$^*$ against the exact distances.

**Exercise 5.15** (`ctest -R PBeFS.pancake`). Compute the number of the
entries of the table of 3 of the 5 burned pancakes, and show that its
abstract space is connected. Then show that the maximum of the gap
heuristic and of a table is consistent, while the sum of the tables of
$\{0, 1, 2, 3\}$ and of $\{3, 4, 5, 6\}$ of 7 pancakes (which share an
object) or of $\{0, 1, 2\}$ and $\{3, 4, 5\}$ (which do not) may exceed
$h^*$ (consider the stack in decreasing order), since [Proposition
5.20](05-heuristics.md#prop-5-20) applies to neither. The test checks
the tables of 4 of 7 pancakes, with two rankings, and of 3 of 5 burned
ones against the exact distances, and the consistency of the maximum.

**Exercise 5.16** (`ctest -R PBeFS.topspin`). Prove [Proposition
5.23](05-heuristics.md#prop-5-23), and show that the ring in decreasing
order has no breakpoint; is it reachable in TopSpin with 8 tokens and a
turnstile of 4? Explain why the table of a pattern of TopSpin is built
from the $N$ goals at once, and what its value would be if only the
identity were a goal. The test checks the breakpoints and a table of 5
tokens on the 40320 rings of TopSpin with 8 tokens, and A$^*$ and IDA$^*$
with them.

**Exercise 5.17** (`ctest -R PBeFS.rubik-pdb`). Derive the numbers of
the entries of the three tables of Korf, and show by the state after one
quarter turn from the goal that the sum of the table of the corners and
of a table of the edges is not admissible. Why does the half turn about
the axis of L and R give the two tables of the edges the same mean? The
test checks the sizes, the largest values and the means of the tables
against [[59]](Z-bibliography.md#ref-59), in an optimized build.

**Exercise 5.18** (`ctest -R PBeFS.hanoi`). Prove that `hanoi_tops`
returns the top disk of each peg, and [Proposition
5.24](05-heuristics.md#prop-5-24). Show that the sum of the tables of two
ranges of disks that are not consecutive (e.g., the disks 0 and 2 in one
table and 1 in the other) is still admissible. The test checks, on the
$4^8$ states of 8 disks, that the table of all the disks is exact and
that the tables of 3 and 5 disks are additive and consistent.

**Exercise 5.19** (`ctest -R PBeFS.compressed-pdb`). Show that the space
of a pattern of the pancakes is reversible, and that the space of a puzzle
whose only move rotates 4 positions by one is not, although each of its
abstract states has a predecessor; why does the descent of Algorithm 5.5
need the inverse moves? Then give two values of two tables at a parent
and at a child such that the maximum at the parent and the residues at
the child admit two different maxima at the child. The test checks the
residues and the descent on every entry of tables of the pancakes, the
burned pancakes, TopSpin and the cube, the same counts of IDA$^*$ and
A$^*$ with `RelativePDBDomain`, the refusal of a space that is not
reversible, and the least distance of each group of the compressed tables.

<!-- the links to the sources, written by srclinks.py -->

[AbstractionPDB.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AbstractionPDB.h
[AbstractionPDB.h:223]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AbstractionPDB.h#L223
[AbstractionPDB.h:248]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AbstractionPDB.h#L248
[AbstractionPDB.h:256]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AbstractionPDB.h#L256
[AbstractionPDB.h:500]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AbstractionPDB.h#L500
[CartesianAbstraction.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/CartesianAbstraction.h
[costpartition.cpp]: https://github.com/dmeoli/PBeFS/blob/main/test/costpartition.cpp
[CostPartitioning.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/CostPartitioning.h
[DeadEndStore.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/DeadEndStore.h
[ExplicitGraph.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/ExplicitGraph.h
[FactoredDomain.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/FactoredDomain.h
[Grid.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Grid.h
[Grid.h:892-895]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Grid.h#L892-L895
[instances50.txt]: https://github.com/dmeoli/PBeFS/blob/main/data/24-puzzle/instances50.txt
[Pancake.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Pancake.h
[PatternDatabase.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h
[PatternDatabase.h:1121]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L1121
[PatternDatabase.h:1157]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L1157
[PatternDatabase.h:1314]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L1314
[PatternDatabase.h:1405]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L1405
[PatternDatabase.h:1530-1533]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L1530-L1533
[PatternDatabase.h:1763]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L1763
[PatternDatabase.h:1965]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L1965
[PatternDatabase.h:1988]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L1988
[PatternDatabase.h:215]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L215
[PatternDatabase.h:254]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L254
[PatternDatabase.h:300]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L300
[PatternDatabase.h:537]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L537
[PatternDatabase.h:602]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L602
[PatternDatabase.h:690]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L690
[PatternDatabase.h:769]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L769
[PatternDatabase.h:849]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L849
[PatternDatabase.h:951]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PatternDatabase.h#L951
[pdb.sh]: https://github.com/dmeoli/PBeFS/blob/main/tools/bench/pdb.sh
[PDBBench]: https://github.com/dmeoli/PBeFS/blob/main/tools/PDBBench.cpp
[PDBBench.cpp]: https://github.com/dmeoli/PBeFS/blob/main/tools/PDBBench.cpp
[permutation.cpp]: https://github.com/dmeoli/PBeFS/blob/main/test/permutation.cpp
[Permutation.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Permutation.h
[PermutationPDB.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PermutationPDB.h
[PermutationPDB.h:468]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/PermutationPDB.h#L468
[rubik]: https://github.com/dmeoli/PBeFS/tree/main/data/rubik
[RubiksCube.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/RubiksCube.h
[SequenceScore.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/SequenceScore.h
[SlidingTile.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/SlidingTile.h
[SlidingTile.h:253]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/SlidingTile.h#L253
[test.cpp]: https://github.com/dmeoli/PBeFS/blob/main/test/test.cpp
[TopSpin.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/TopSpin.h
[TowersOfHanoi.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/TowersOfHanoi.h
[TravelingSalesman.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/TravelingSalesman.h
