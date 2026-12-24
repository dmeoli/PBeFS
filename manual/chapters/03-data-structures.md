# 3. The data structures of search {#ch-3}

[Source: [`include/PBeFS/astar/OpenList.h`][OpenList.h] (`OpenEntry`,
`OpenKind`, `HeapOpenList`, `BucketOpenList`),
[`include/PBeFS/astar/NodeTable.h`][NodeTable.h] (`NodeTable`),
[`include/PBeFS/astar/Node.h`][Node.h] (`Node`, `NodePool`, `packed_fg`,
`infinite_cost`, `trace_path`),
[`include/PBeFS/astar/Structures.h`][Structures.h],
[`include/PBeFS/astar/structures/`][structures] (the sets `std`, `boost` and
the default one), [`include/PBeFS/astar/AStar.h`][AStar.h] (`AStar`, `astar`);
the tests `open`, `astar` and `ddd` of [`test/test.cpp`][test.cpp];
[`tools/bench/structures.sh`][structures.sh]]

We are concerned in this chapter with the data structures on which a best-first
search runs: the OPEN list, i.e., a priority queue of the entries $(f, g, u)$
of [§2.3](02-best-first.md#sec-2-3), the CLOSED list, i.e., a dictionary from
the generated states to their nodes, and the memory of the nodes. On the
domains whose expansion takes "a few" instructions, e.g., the sliding-tile
puzzles and the grids, these structures take most of the time of a search
([§2.10](02-best-first.md#sec-2-10)), and the choices made here are those of
all the searches of the library, the parallel ones included. We first list the
operations that a search performs on the three structures, and we prove that
the lazy deletion, which replaces the decrease of a key, is exact. Then we
describe the heaps, the two-level bucket queue and the packed keys, each with
its invariant and its cost, and we prove what the breaking of the ties changes.
In the second half of the chapter we treat CLOSED (a hash table with open
addressing), the arena of the nodes, the prefetch of the lookups, the perfect
hashes of the domains, and the two variants of duplicate detection used by the
memory-bounded searches of [Chapter 4](04-memory-bounded.md#ch-4). Finally, we
describe the three sets of data structures among which a build of the library
chooses, and how one selects the OPEN list of a search. Our pseudocode follows
the conventions of [§1.4](01-introduction.md#sec-1-4); in it, $n$ is the number
of the entries of a structure and $b$ the branching factor of the domain.

## 3.1 The operations of a search {#sec-3-1}

An iteration of A$^*$ (Algorithm 2.2 of
[§2.3](02-best-first.md#sec-2-3)) performs on its data structures (i)
one extraction of the first entry of OPEN, (ii) for each of the $b$
successors of the node, one evaluation of the hash of its state and one
lookup in CLOSED, which inserts the state if it is new, and (iii) for
each successor that is new or reached through a cheaper path, one push
in OPEN. In the library, the three structures have the following
interfaces, implemented in the same way by the three sets of
[§3.12](03-data-structures.md#sec-3-12). Here a *node* is the record of
a state described in [§3.7](03-data-structures.md#sec-3-7), and the
*hash* of a state is the 64-bit value returned by the member `hash` of
the `Domain` (cf. [Chapter 1](01-introduction.md#ch-1)).

* *OPEN* ([`OpenList.h`][OpenList.h]): `push( node )` pushes the node with its
  current $f$ and $g$, `push( node , g )` pushes it with the given $g$ (and
  $f = g + h$) without reading `node->g`, `top()` is the entry with the least
  $f$ and, among those, the largest $g$, `top_f()` is its $f$, `pop()` removes
  and returns it, and `empty()` and `size()` count the entries, the stale ones
  included. An entry (`OpenEntry`) is the pair of the pointer to the node and
  of the value of $g$ at the push.
* *CLOSED* ([`NodeTable.h`][NodeTable.h]):
  `find_or_insert( state , hash , make )` looks the state up and, if it is
  absent, inserts the node returned by `make()`, returning the node of the
  state and whether it has just been inserted; `find( state , hash )` returns
  the node or `nullptr`; `prefetch( hash )` brings into the cache the first
  place probed for the hash; `slots_for( n )` is the number of places that
  holds $n$ nodes without growing; `size()` and `bytes()` measure the table.
* *The arena of the nodes* (`NodePool`, [`Node.h`][Node.h]): `allocate()`
  returns a new node, whose address never changes until the end of the search;
  the nodes are never freed one by one.

We remark that the hash is computed once, by the search, and passed to
the operations of CLOSED; hence, neither the lookup, nor the growth of
the table, nor the prefetch evaluates it again.

### Lazy deletion

Neither OPEN list of the library can lower the key of an entry: a node reached
through a cheaper path is pushed again with its new $g$, and the old entry,
which records the $g$ of its push, becomes *stale*. In general, an entry $(u,
g)$ is stale when the node $u$ is closed or when $g \ne g(u)$. A search drops a
stale entry when it reaches the top (line 6 of Algorithm 2.2), by the following
loop.

**Algorithm 3.1** (The selection with lazy deletion).

```text
1  function SELECT(OPEN)
2     while OPEN ≠ ∅ do
3        (u, g) ← pop(OPEN)
4        if u is closed or g ≠ g(u) then continue      ▷ a stale entry
5        return u
6     return nil
```

This is the *lazy deletion* of the textbooks. It makes the entries plain
values, without the handles by which a heap would find an entry to move
it (and which each swap of the heap would have to update). We first show
that it selects the right nodes, and then we bound its price, i.e., the
number of the entries.

<a id="lem-3-1"></a>**Lemma 3.1** (Lazy deletion is exact). At the
beginning of each iteration of Algorithm 2.2, every node of CLOSED that
is not closed has exactly one entry in OPEN that is not stale, namely
$(u, g(u))$, and a closed node has none. Hence Algorithm 3.1 returns the
node that a queue with the decrease of the keys would return, under the
same rule for the ties.

*Proof.* The value $g(u)$ changes only at line 12 (when $u$ is created) and at
line 15 (when it decreases), and each of the two lines is followed by a push
of $(u, g(u))$ with the new value; also, the flag *closed* is cleared only at
line 15. Thus, after the last change of $g(u)$ the entry pushed with it is in
OPEN, and it is not stale until $u$ is closed, which happens only when that
entry is selected (line 7). Any other entry of $u$ carries a value of $g$ that
$u$ had before, and these values differ from the current one, since $g(u)$
only decreases; hence, they are stale. Thus, the entries that are not stale
are in a one-to-one correspondence with the open nodes, each carrying its
current key $(g(u) + h(u), g(u))$, which is the content of a queue with the
decrease of the keys. $\square$

<a id="lem-3-2"></a>**Lemma 3.2** (The entries of OPEN). The entries
pushed by A$^*$ are $1 + N + I$, with $N$ the nodes stored besides the
root and $I$ the improvements of $g$ at line 14 of Algorithm 2.2; for any
heuristic they are at most the successors generated plus one, and with a
consistent one the improved nodes are all still in OPEN.

*Proof.* Line 3 pushes the root, line 13 pushes each new node once, and
line 16 pushes once per improvement. A successor generated is either
new, or an improvement, or a duplicate; hence, $N + I$ is at most the
number of the successors generated. Furthermore, with a consistent
heuristic no closed node is improved ([Theorem
2.13](02-best-first.md#thm-2-13)), and the improvements are those of
nodes still in OPEN. $\square$

By Lemma 3.1, the entries that become stale are the $I$ entries overtaken by an
improvement, and each of them costs at most one extraction, without an
expansion (none, if it is still in OPEN when the search ends). On the
sliding-tile puzzles with the Manhattan distance, and on the grids with unit
costs, a node of OPEN is rather rarely improved, since its first path is
usually a shortest one. One can then expect the stale entries to be a
"small" fraction of the pushes (of course, this is an observation on these
domains, not a property that we can prove in general).

## 3.2 Heaps {#sec-3-2}

A *binary heap* keeps $n$ entries in an array, the entry in the place
$i$ being not worse than its children in the places $2i + 1$ and $2i +
2$, and the first entry in the place 0. A *$d$-ary heap* has $d$
children per node, in the places $d i + 1, \ldots, d i + d$, and the
parent of the place $i > 0$ is the place $\lfloor (i - 1) / d \rfloor$
(cf. Johnson [[158]](Z-bibliography.md#ref-158)). Here "better" is a
strict weak order on the keys of the entries, i.e., a strict order whose
incomparability is transitive (as the order of A$^*$ below, in which
the entries with the same $f$ and $g$ are incomparable), and "not
worse" is its negation, which is then transitive too. A push puts the
new entry in the place $n$ and moves it up, past its parent as long as
it is better ([Figure 3.1](03-data-structures.md#fig-3-1)). A pop takes
the entry of the place 0, moves the last entry there and moves it down,
past the best of its children as long as that child is better
([Figure 3.2](03-data-structures.md#fig-3-2)). Note that the default
heap moves a hole rather than swapping: it shifts each parent (or child)
into the hole, and it writes the moving entry once, at its final place.

**Algorithm 3.2** (Push and pop in a $d$-ary heap $A[0 .. n − 1]$).

```text
 1  procedure PUSH(A, x)
 2     i ← n;  n ← n + 1
 3     while i > 0 and x is better than A[(i − 1) div d] do
 4        A[i] ← A[(i − 1) div d];  i ← (i − 1) div d
 5     A[i] ← x

 1  function POP(A)                                    ▷ n ≥ 1
 2     r ← A[0];  x ← A[n − 1];  n ← n − 1;  i ← 0
 3     if n = 0 then return r
 4     loop
 5        if d i + 1 ≥ n then break                 ▷ i is a leaf
 6        c ← the best of A[d i + 1 .. min(d i + d, n) − 1]
 7        if A[c] is not better than x then break
 8        A[i] ← A[c];  i ← c
 9     A[i] ← x
10     return r
```

<a id="prop-3-3"></a>**Proposition 3.3** (Correctness and cost of a
$d$-ary heap). Algorithm 3.2 keeps the *heap order*, i.e., no entry is
better than its parent; hence $A[0]$ is an entry of which no other is
better. Let $k = \lceil \log_d ((d - 1) n + 1) \rceil - 1$ be the depth
of the place $n - 1$, with $n$ the entries after a push or before a
pop. A push makes at most $k$ comparisons and a pop at most $d k$, i.e.,
$O(\log_d n)$ and $O(d \log_d n)$.

*Proof.* Order. In PUSH, let the hole be at $i$. We use as invariant of the
loop that the array, with the hole filled by any entry not worse than the
entries of its subtree, but not better than its parent, is in heap order. It
holds at the start, since the hole is a new leaf, and line 4 keeps it: the
parent moved into the hole is not worse than the entries below it (it was their
ancestor), and $x$ is better than it. When the loop stops, $x$ is not better
than the parent of the hole, and it is better than the entries moved below it,
which were already not worse than the rest of the subtree. In POP the argument
is symmetric: line 8 moves into the hole the best child, which is not worse
than its siblings and than the entries of its subtree, and line 9 writes $x$
where no child is better than it. Since the order is transitive along the paths
to the root, $A[0]$ is an entry of which no other is better. Cost. In a $d$-ary
heap, the levels $0, \ldots, \ell$ hold $(d^{\ell + 1} - 1) / (d - 1)$ places;
hence, the place $n - 1$ has the depth $k$ of the statement. PUSH makes one
comparison per level that the entry climbs, i.e., at most $k$. POP makes, per
level that the hole descends, at most $d - 1$ comparisons to find the best
child and one with $x$, i.e., at most $d k$ in all. $\square$

In the default set, `HeapOpenList` is a $d$-ary heap with $d = 4$. Its items
are the triples $(f, g, u)$: they carry $f$ and $g$ next to the pointer to the
node, and hence a comparison never follows the pointer. We order the items as
A$^*$ does, i.e., the item $(f_1, g_1, u_1)$ is better than $(f_2, g_2, u_2)$
if $f_1 < f_2$, or $f_1 = f_2$ and $g_1 > g_2$. Two items with the same $f$ and
$g$ are not better than each other, and they leave the heap in an order that
the operations do not fix. With $d = 4$ the heap has half the levels of a
binary heap, and by Proposition 3.3 a push makes half the comparisons; a pop
makes 4 comparisons per level against 2, on half the levels, i.e., about as
many in all. Furthermore, with integer costs an item takes 16 bytes. Hence, the
four children of a place $i$ are the 64 consecutive bytes from the offset $16
(4i + 1) = 64 i + 16$, and in an array aligned to a line of 64 bytes (as the
arrays on huge pages are, cf. [§3.7](03-data-structures.md#sec-3-7)) they
straddle two lines of cache. (An array shifted by three places would align them
on one.) The descent of a pop thus reads at most two lines per level, on half
the levels of a binary heap. Also, the array of a "large" heap is allocated on
huge pages, and the walk from the root to a leaf, whose places are far apart,
then does not miss the translation lookaside buffer at each level. In the set
`std` the heap is the binary heap of `std::priority_queue`, and in the set
`boost` it is the 4-ary `boost::heap::d_ary_heap`; the three heaps use the same
order, and they may differ only in the order of the items with the same $f$ and
$g$.

![Figure 3.1. A push in a 4-ary heap of entries $(f, g)$, as a tree and
as an array (the children of the place $i$ are the places $4i + 1$ to
$4i + 4$). (a) The new entry $(5, 4)$ goes to the place 8, a child of
the place 1. (b) It moves up twice, past $(6, 3)$, which has a larger
$f$, and past $(5, 2)$, which has the same $f$ and a smaller
$g$.](../figures/data-structures-heap-push.svg){#fig-3-1}

![Figure 3.2. A pop from the heap of Figure 3.1. (a) The first entry
$(5, 4)$ is returned and the last one, $(6, 3)$, fills the root. (b) It
moves down past the best of the four children of the root, $(5, 2)$,
and it stops at the place 1, being better than its children; the
places read are those of two lines of
cache.](../figures/data-structures-heap-pop.svg){#fig-3-2}

## 3.3 The two-level bucket queue {#sec-3-3}

With integer costs and a bounded range of $f$, one can build a priority queue
without comparisons: the queue of Dial [[65]](Z-bibliography.md#ref-65) keeps
an array of buckets indexed by the key, and it finds the least key by a scan
that moves forward. Since the order of A$^*$ has two keys, the least $f$ and
then the largest $g$, `BucketOpenList`, the default OPEN for integer costs,
nests two levels of buckets, as the nested bucket queue of Burns et al.
[[4]](Z-bibliography.md#ref-4) (which they distinguish from the 2-level bucket
queue of [[10]](Z-bibliography.md#ref-10), meant to shrink the array when the
values of $f$ are many). It has an array of *layers* indexed by $f$, and the
layer $f$ holds the entries with that $f$ in a set of LIFO *lists*, one per
value of $g$ ([Figure 3.3](03-data-structures.md#fig-3-3)). Two bounds make the
scans "short": $\mathit{minF}$, below which no layer has entries, and, in each
layer $L$, $\mathit{topG}(L)$, above which no list of the dense array of the
layer (see below) has entries.

The lists of a layer need somewhat more care, since an array of heads indexed
by $g$ costs $\Theta(G)$ to rebuild, with $G$ the largest $g$ of the layer, and
on a grid $g$ grows to thousands while a layer holds "few" entries. For this
reason, the default queue keeps in a *dense array* the heads of the lists of $g
< D = 256$ (the first $S = 4$ of them inside the layer), and those of $g \ge D$
as a sorted vector of at most $R = 64$ *runs* $(g, \mathit{head})$, the last of
which is the top of the layer; a layer that has runs is *sparse*. A push of
some $g \ge D$ into a layer that already has $R$ runs turns it *dense*: it
moves the heads of its runs into the dense array, which then covers all its
values of $g$. A dense layer stays so until it empties, and then it frees the
part of the array of $g \ge S$ and resets $\mathit{topG}$ to 0. All the items
lie in cells, each with the index of the next cell of its list, and the cells
freed by a pop form a free list, from which a push takes first. Hence, a push
or a pop calls no allocator once the cells have reached the largest size of
the queue. The cells are kept in blocks of $2^{16}$, the first of which grows
as a vector and the others are allocated whole (since the next release); a full
block never moves, and a growth past the first block copies no cell, whereas a
vector that doubles holds the old cells and the new ones at once, i.e., up to
three times the cells, while it copies them.

A cell holds the item and the index of 32 bits of the next cell; with the
pointer to a node as the item, a cell takes 16 bytes, i.e., 8 for the pointer,
4 for the index and 4 of padding. Since the next release, the default OPEN of
`AStar` and `HDAStar` for integer costs is `IndexBucketOpenList`, the same
queue whose item is the index of 32 bits of the node in its arena
([§3.7](03-data-structures.md#sec-3-7)), whose cell takes 8 bytes, half as
many. The list is built on the arena (`make_open`, which builds an OPEN list
on the arena of the nodes if it takes one, and with no argument otherwise) and
reads the node of an entry through it, by a shift and a mask; the index of a
node pushed is that of the node just allocated, found in $O(1)$, except when
the node is pushed again on a cheaper path, when `NodePool::index_of` finds it
by a binary search among the blocks of the arena sorted by address, i.e., in
$O(\log b)$ for $b$ blocks (about 8000 blocks of $2^{16}$ nodes for $5 \cdot
10^8$ nodes, whose addresses take 128 KB). The order of the entries is that of
`BucketOpenList`, since the lists and the order in which they are pushed and
popped are the same, and so are the expansions and all the counts (the case
`node-memory` of the tester, with an inconsistent heuristic that reopens
nodes, and on HDA$^*$). With the sets `std` and `boost`, `IndexBucketOpenList`
is `BucketOpenList`; with `NodeLayout::compact_full` and `NodeLayout::wide`,
`astar()` keeps the pointers in the cells.

**Algorithm 3.3** (The two-level bucket queue; $L$ is the layer of
$f$, $v$ its runs, $\mathit{head}_L[g]$ its dense array).

```text
 1  procedure PUSH(x, f, g)
 2     if g ≥ D and L is not dense then
 3        if |v| = R then MAKE-DENSE(L)                ▷ L is now dense
 4        else insert x at the head of the run of g in v
 5                    ▷ a new last run if g > the last g of v, else the
 6                    ▷ run of g found, or inserted, by binary search
 7     if g < D or L is dense then
 8        insert x at the head of the list head_L[g]
 9        if L had no entry or g > topG(L) then topG(L) ← g
10     count(L) ← count(L) + 1
11     if the queue was empty or f < minF then minF ← f

 1  function FRONT()                                   ▷ queue not empty
 2     while count(the layer of minF) = 0 do minF ← minF + 1
 3     L ← the layer of minF
 4     if v = ∅ then
 5        while head_L[topG(L)] = nil do topG(L) ← topG(L) − 1
 6        return the head of head_L[topG(L)], with (minF, topG(L))
 7     return the head of the last run of v, with (minF, its g)

 1  function POP()
 2     (x, f, g) ← FRONT();  unlink x from its list; its cell to the free list
 3     if x came from the last run of v and that run is now empty then
 4        drop the run
 5     count(L) ← count(L) − 1
 6     if count(L) = 0 then free head_L[S ..];  topG(L) ← 0
 7     return (x, f, g)

 1  procedure MAKE-DENSE(L)
 2     G ← the last g of v;  extend head_L to the places 0 .. G
 3     for each run (g', h') of v do head_L[g'] ← h'
 4     v ← ∅;  topG(L) ← G
```

In the following, we write $f_{\max}$ for the largest $f$ pushed and
$G_L$ for the largest $g$ pushed into the layer $L$.

<a id="lem-3-4"></a>**Lemma 3.4** (The invariants of the bucket
queue). After each operation of Algorithm 3.3: (i) no layer below
$\mathit{minF}$ has an entry; (ii) the runs of a layer are sorted by
increasing $g$, all of $g \ge D$ and with entries, there are at most $R$
of them, and a dense layer has none; (iii) in a layer that is not dense
every entry of $g \ge D$ is in a run and every other one in the dense
array, and in a dense layer all are in the dense array; (iv) no list of
the dense array above $\mathit{topG}(L)$ has entries. Hence FRONT
returns an entry of the least $f$, of the largest $g$ among those, and
the last one pushed among those with the same $f$ and $g$.

*Proof.* (i) A push lowers $\mathit{minF}$ to its $f$ if $f$ is smaller
(or sets it, if the queue was empty), and FRONT moves it forward only
past empty layers. (ii) A run is appended only with a $g$ larger than
the last one, or inserted at its sorted position, and it is dropped when
its list empties. MAKE-DENSE empties $v$, and it is called when $|v| =
R$, before a further run would be created. (iii) This follows from the
tests of lines 2 and 7 of PUSH and from MAKE-DENSE, which moves all the
runs. (iv) Line 9 of PUSH raises $\mathit{topG}$ to each $g$ pushed into
the dense array (and sets it to $g$ when the layer was empty), and
MAKE-DENSE sets it to the largest $g$ of the layer. Also, line 5 of
FRONT lowers it only past empty lists, and line 6 of POP resets it only
when the layer is empty. For the last claim, by (i) the layer of
$\mathit{minF}$ after line 2 of FRONT is the least nonempty one. If it
has runs, by (ii) and (iii) the last run holds the largest $g$ of the
layer, since all the entries of the dense array have $g < D$; otherwise,
by (iv), line 5 stops at the largest nonempty list. In both cases the
lists are LIFO, since an entry is inserted at the head and taken from
it. $\square$

We now give the cost. In the following proposition, we pay the two scans (lines
2 and 5 of FRONT) by the moves of the bounds in the opposite direction.

<a id="prop-3-5"></a>**Proposition 3.5** (The cost of the bucket
queue). (i) Over any sequence of operations, the steps of the scan of
line 2 of FRONT are at most $f_{\max} + 1$ plus the sum of the decreases
of $\mathit{minF}$ at line 11 of PUSH, and the steps of the scan of line
5 in a layer are at most the sum of the raises of $\mathit{topG}$ in it
(line 9 of PUSH and line 4 of MAKE-DENSE). (ii) Besides the scans, a
push costs $O(1)$ amortized time if it goes to the dense array or to the
end of the runs, and $O(\log R + R)$ if it inserts a run in the middle;
a MAKE-DENSE costs $O(G_L)$; a pop costs $O(1)$ besides FRONT, plus
$O(G_L)$ for the release of a dense array at line 6. (iii) Hence, if
the least $f$ never decreases between two pops (as in A$^*$ with a
consistent heuristic, by [Theorem 2.13](02-best-first.md#thm-2-13)),
all the pops of a search cross at most $f_{\max} + 1$ layers; and if
all the pushes into a layer that is never dense precede its first pop,
its scan of line 5 makes at most $D - 1$ steps until it empties.

*Proof.* (i) While the queue holds an entry, $\mathit{minF}$ never exceeds
$f_{\max}$; it increases only by one at line 2, and otherwise it changes only
at line 11. Hence, its increases are at most $f_{\max}$ plus its decreases (a
push into the empty queue may also raise it, which costs no step). A similar
argument holds for $\mathit{topG}(L)$, which decreases only at line 5 and
starts at the $g$ of the first push at each filling of the layer. (ii) The
dense array grows by doubling, which costs $O(1)$ amortized per element, and a
cell comes from the free list or from the end of the last block. A
binary search over at most $R$ runs costs $O(\log R)$, and the insertion shifts
at most $R$ runs, while MAKE-DENSE extends the array to $G_L + 1$ places, and
the release frees as many. (iii) Under the first hypothesis no push lowers
$\mathit{minF}$ after the first pop. Under the second, the raises of
$\mathit{topG}$ in a dense array of $g < D$ total at most $D - 1$, since
$\mathit{topG}$ only increases until the first pop. $\square$

Thus, in A$^*$ with a consistent heuristic the scan of the layers costs
$O(f_{\max})$ over the whole search. Within a layer, however, the pushes and
the pops interleave, since the expansion of an entry of the least layer pushes
its children of equal $f$ into the same layer. Such a push raises
$\mathit{topG}$ by at most $c(u, v)$ above the $g$ of the entry just popped, at
which FRONT had left $\mathit{topG}$. Therefore, the scan of line 5 costs at
most $D - 1$ steps for the pushes made before the first pop of the layer, plus
$c(u, v)$ per child pushed into it afterwards. Without the first hypothesis the
bound $\mathit{minF}$ moves back, and by (i) the scan may cross a layer many
times; this is the case of a worker of HDA$^*$, whose least layer empties and
fills again each time the nodes sent by the other workers arrive. Also, a
sequence that alternates a push of a "large" $g < D$ with its pop, in a layer
that keeps an entry of $g = 0$, costs a scan of $\Theta(D)$ per pop. For the
values $g \ge D$, the runs avoid this, since their top is the last run, found
without a scan; in fact, a dense array over them is built only after $R$
distinct values $g \ge D$ have been pushed into the layer, i.e., its $O(G_L)$
is paid by at least $R$ pushes, whereas a dense array alone would cost
$\Theta(G_L)$ at each filling, even of one entry. As to the memory, the queue
takes that of the $f_{\max} + 1$ layers, of the cells (as many as the largest
size of the queue), of the dense arrays (at most $D$ heads per layer that is
not dense, and $G_L + 1$ per dense layer) and of at most $R$ runs per sparse
layer. Since it grows with the range of the keys rather than with the entries,
we use the queue only for integer costs. We remark that the cells are indexed
by 32-bit integers, and the queue therefore holds fewer than $2^{32} - 1$
entries at a time. Note that the sets `std` and `boost`, which have no bucket
queue, use the heap for all the cost types.

![Figure 3.3. The two-level bucket queue: a layer per value of $f$,
and in each layer a LIFO list per value of $g$ (the places without an
entry are empty lists). (a) The push of $(5, 4, x)$ puts $x$ on top of
the list of $f = 5$ and $g = 4$. (b) The pop returns the entry of the
least $f$,
then of the largest $g$, then the last pushed, i.e., $x$; the next pops
return $c$, $b$, $a$ and then $y$, the top of the layer
6.](../figures/data-structures-buckets.svg){#fig-3-3}

We check both OPEN lists, in the test `open`, against an ordered multiset of
the pairs $(f, -g)$, on random sequences of 20000 pushes and pops in which the
least $f$ moves back below the $f$ of the last pop (as in a worker of HDA$^*$),
with $g$ up to 200 and up to 2000, i.e., on both sides of $D$.

> **Status — planned.** The *radix heap* of Ahuja et al.
> [[160]](Z-bibliography.md#ref-160), which needs only that no key pushed
> be smaller than the last key popped (the case of A$^*$ with a
> consistent heuristic) and costs $O(\log C)$ amortized time per
> extraction for keys in a range of $C$, is not an OPEN list of the
> library; the bucket queue covers the integer costs of its domains,
> and the heap the others.

## 3.4 Packed keys {#sec-3-4}

The parallel searches whose OPEN is shared or relaxed (MultiQueue A$^*$
and PA$^*$SE of [Chapter 8](08-shared-memory.md#ch-8)) compare the keys
of the entries as single machine words; a comparison, or an atomic read
of a key, is then one instruction. For integer costs, `packed_fg`
([`Node.h:328-334`][Node.h:322-328]) puts $f = g + h$ in the high half of
a word of 64 bits and the complement of $g$ in the low one.

**Algorithm 3.4** (The packed key of $(g, h)$).

```text
1  function PACKED(g, h)                   ▷ 0 ≤ g and 0 ≤ g + h < 2^32
2     return (g + h) · 2^32 + (2^32 − 1 − g)
```

Note that the second term is the complement of $g$ in 32 bits, which the code
computes as the bitwise negation of $g$ masked to its low 32 bits.

<a id="lem-3-6"></a>**Lemma 3.6** (The order of the packed keys). Let $0
\le g_i$, $0 \le h_i$ and $g_i + h_i < 2^{32}$ for $i = 1, 2$, and let
$k_i$ be the packed key of $(g_i, h_i)$. Then $k_1 < k_2$ if and only
if $f_1 < f_2$, or $f_1 = f_2$ and $g_1 > g_2$.

*Proof.* The key is $k_i = 2^{32} f_i + (2^{32} - 1 - g_i)$, and since
$0 \le g_i \le f_i < 2^{32}$ (here $h_i \ge 0$ is used) the low half
lies in $[0, 2^{32})$. Hence, the comparison of the keys is that of the
high halves and, for equal high halves, that of the low ones, i.e., the
comparison of $f$ and then the reverse comparison of $g$. $\square$

Note that the sum $g + h$ is computed in the cost type before it is
widened; with a signed 32-bit cost, the range is therefore $g + h <
2^{31}$, the largest value of the type. In
[Figure 3.4](03-data-structures.md#fig-3-4), of two keys with the same
$f$, the one of the larger $g$ is the smaller word, and it comes first.

![Figure 3.4. The packed keys of two entries with $f = 7$, in
hexadecimal: the high half holds $f$, the low half the complement of
$g$, so that the entry with $g = 5$ has the smaller word and comes
before the one with $g = 3$, as in the order of
A$^*$.](../figures/data-structures-packed.svg){#fig-3-4}

## 3.5 Breaking the ties {#sec-3-5}

Both OPEN lists break the ties of $f$ in favor of the larger $g$, i.e.,
of the smaller $h$, since $g = f - h$ when $f$ is fixed; ordering by
the least $h$ among the least $f$, as some textbooks put it, is thus the
same rule. We now make precise what the choice changes, with a
consistent heuristic and the notation of
[§2.6](02-best-first.md#sec-2-6).

<a id="prop-3-7"></a>**Proposition 3.7** (The ties change only the
last layer). With a consistent heuristic and any rule for the ties,
A$^*$ expands the same nodes with $g^*(u) + h(u) < C^*$ and none with
$g^*(u) + h(u) > C^*$; the rules differ only in the nodes of the last
layer, $g^*(u) + h(u) = C^*$, that they expand before a goal.

*Proof.* The claim is [Theorem 2.14](02-best-first.md#thm-2-14), whose
proof does not depend on the order of the entries with equal keys.
$\square$

<a id="prop-3-8"></a>**Proposition 3.8** (The ties with a perfect
heuristic). Let the costs be at least some $\varepsilon > 0$ and $h =
h^*$, and let a goal be reachable. With the ties of
$f$ broken in favor of the larger $g$, A$^*$ expands the nodes of one
optimal path from $s_0$ to a goal, and no other node.

*Proof.* Since $h = h^*$, a node $v$ has $g^*(v) + h(v) = C^*$ if and only if
it lies on an optimal path, and $g^*(v) + h(v) > C^*$ otherwise. Also, $h$ is
consistent ($h^*(u) \le c(u, v) + h^*(v)$ on each edge), and by [Theorem
2.14](02-best-first.md#thm-2-14) no node of the second kind is expanded. Let
$x_0 = s_0, x_1, \ldots$ be the nodes selected from entries that are not
stale, in their order. We show by induction on $j$ that, as long as $x_j$ is
not a goal, (a) $x_{j+1}$ is a successor of $x_j$ on an optimal path, with
$g(x_{j+1}) = g(x_j) + c(x_j, x_{j+1}) > g(x_j)$, and (b) when $x_j$ is
selected, each entry of key $C^*$ in OPEN has $g \le g(x_j)$. Note that (b)
holds for $x_0$, the only entry. Let (b) hold for $x_j$, not a goal. By
[Theorem 2.13](02-best-first.md#thm-2-13), $g(x_j) = g^*(x_j)$, and since
$h(x_j) = h^*(x_j)$ is finite, $x_j$ has a successor $y$ on an optimal path,
with $g^*(y) = g(x_j) + c(x_j, y) > g(x_j)$. Indeed, $y$ is not closed: the
nodes closed so far are $x_0, \ldots, x_j$, whose values of $g$ are at most
$g(x_j)$ by (a), while a closed node has $g = g^*$ (Theorem 2.13). Nor did
$y$ have, before the expansion, the entry $(C^*, g^*(y), y)$, whose $g$
exceeds $g(x_j)$, against (b). Hence, the expansion of $x_j$ sets $g(y) =
g^*(y)$ and pushes that entry (line 13 or 16 of Algorithm 2.2). After the
expansion, all the entries have a key at least $C^*$. Those of key $C^*$ are
the ones that were there, with $g \le g(x_j)$, and those just pushed, which
have $g = g(x_j) + c > g(x_j)$ and belong to successors on optimal paths;
none of the latter is stale, since a value $g^*$ cannot be improved. Hence,
the next entry selected has the largest $g$ among those of key $C^*$, which
gives (a) and (b) for $j + 1$. Since the values of $g$ increase by at least
$\varepsilon$ from each $x_j$ to the next and are at most $C^*$, the sequence
reaches a goal after at most $C^* / \varepsilon$ steps. Thus, the selected
nodes form a path from $s_0$, each the successor of the previous one on an
optimal path, and it ends at the first goal selected. $\square$

In words, with the ties in favor of the larger $g$ the search dives
along the last layer, and with an exact heuristic it expands only the
$d + 1$ nodes of the path it returns, $d$ being its number of edges. An
informative heuristic, exact on part of the last layer, usually gives a
similar dive on that part (an observation, not a theorem). Conversely,
the opposite rule does the reverse. Since $h \ge 0$, a goal $t$ has the
largest $g$ of the last layer, $g(t) = C^*$; with the ties in favor of
the smaller $g$ (as in `LowGOpenList`, chosen by `OpenKind::heap_low_g`,
cf. [§3.12](03-data-structures.md#sec-3-12)), it is selected only when
no other entry of key $C^*$ is left in OPEN, i.e., after all the nodes
of the last layer generated before it have been expanded. On the grid of
[Figure 2.6](02-best-first.md#fig-2-6) the two rules expand 8 and 31 of
the 31 cells of the last layer. On the domains with unit costs and few
values of $f$, such as the sliding-tile puzzles, the last layer may hold
a "large" part of the nodes, and the experiments of Burns et al.
[[4]](Z-bibliography.md#ref-4) report that the larger $g$ is the better
rule. Among the entries with the same $f$ and $g$, the bucket queue
takes the last one pushed (cf. Lemma 3.4), which follows the most recent
path, while the heaps take any of them. This last order differs among
the three sets of [§3.12](03-data-structures.md#sec-3-12), which may
therefore expand different nodes of the last layer (and only of it).

With real costs, two values of $g$ that are sums of the same edge costs in
another order may differ in their last bits. A node closed with the larger one
would then be reopened with the smaller, and its subtree expanded again,
although the two paths have the same cost. For this reason, in all the searches
of the library a path counts as cheaper only by more than $\tau \max\{1,
g(v)\}$, $\tau = 10^{-9}$ by default (the option `cost_tolerance` of
`SearchOptions`; `cheaper()` and `cost_slack()` of
[`Node.h:282-320`][Node.h:281-314]), and the cost returned may exceed $C^*$ by
at most $\tau \max\{1, C^*\}$ per edge of the path. On the random grid 1 of 60
by 60 cells with 8 moves, for instance, A* thus selects 252 nodes instead of
276, 24 of which were reopened by the rounding alone (with either order of
OPEN below). The order of OPEN cannot compare $f$ up to a tolerance, since such
a comparison is not transitive and would break the order of a heap; compared
exactly, however, the values of $f$ that are equal but for the rounding are
taken in the order of their last bits, and the ties among them are not broken
by $g$. For this reason, since the next release, the heap of `AStar` with real
costs (`astar_open_t`, i.e., `QuantizedOpenList` over `HeapOpenList`, in
[`OpenList.h`][OpenList.h]) pushes each entry with its key $f$ replaced by
$q(f) = 2^{-B} \operatorname{round}(2^B f)$, $B = 24$ by default, and keeps $g$
exact. The scaling by a power of 2 and the rounding to an integer are exact in
floating point, so that $q(f)$ is a cost of the same type compared exactly, and
the order is the lexicographic one of the pairs $(q(f), -g)$, a function of the
entry, hence transitive. Two values of $f$ equal but for the rounding of their
sums have the same $q$ unless they straddle a midpoint of $2^{-B}\mathbb{Z}$,
and their ties then go to the larger $g$, as with integer costs. Of course,
$|q(f) - f| \le 2^{-B-1}$, and with an admissible heuristic the goal selected
first costs at most $C^* + 2^{-B}$ (besides the slack above); the values of
$f$ that differ by less than $2^{-B}$ are taken as ties, and a domain with such
costs should raise $B$. On the 500 problems of the 10 hardest buckets of five
maps of Dragon Age: Origins (Moving AI, 8 moves, no corner cut), A* thus
expands 5724728 nodes, as many as the A* of HOG2
[[165]](Z-bibliography.md#ref-165) on each problem, against 5841187 with the
exact comparison (from 0.5% to 4.9% more per map), with the same costs. The
goal test at the generation (`goal_at_generation`, `--gengoal 1` of
`AStarBench`), which compares the keys with the incumbent rounded alike
(`open_key()`), saves there only the expansion of the goal, 500 in all, since
with a consistent heuristic the ties of the last layer already take the goal
first. `OpenKind::heap` keeps the exact comparison in `astar()`, and the other
searches with real costs, the parallel ones included, still use it.

## 3.6 CLOSED: a hash table with open addressing {#sec-3-6}

CLOSED is a dictionary from the generated states to their nodes, with no
removal, since a search never forgets a state. In the default set, `NodeTable`
is a hash table with *open addressing* and *linear probing*. Its places are an
array of $m \ge 16$ cells (a power of 2, but for a table built for a known
number of nodes, as we see below), each holding the pointer to a node
($\mathrm{nil}$ in an empty place) and the 64-bit hash of its state; a state is
looked for from its first place onward, along consecutive places taken modulo
$m$, up to its place or an empty one
([Figure 3.5](03-data-structures.md#fig-3-5)). Two
choices make a probe "cheap". First, the hash is stored; hence, a probe
compares two states only when their hashes are equal, and a growth moves the
places without touching the nodes. Also, the places are consecutive in memory,
and a probe sequence reads one or two lines of cache instead of following the
pointers of a list.

The first place of a hash $x$ in a table of $m$ places is

$$
\left\lfloor \frac{t \, m}{2^{32}} \right\rfloor ,
\qquad t = \left\lfloor \frac{(x \cdot M) \bmod 2^{64}}{2^{32}}
\right\rfloor ,
\qquad M = \left\lfloor \frac{2^{64}}{\phi} \right\rfloor ,
\qquad \phi = \frac{1 + \sqrt{5}}{2} ,
$$

i.e., $t$ is the top 32 bits of the product of $x$ by $M$, which is the
multiplicative hashing of Knuth with the golden ratio (*Fibonacci hashing*, cf.
section 6.4 of [[157]](Z-bibliography.md#ref-157)), and the product by $m$
maps $t$ onto the places with no division. For $m = 2^k$ the table takes
instead the top $k$ bits of the product of $x$ by $M$, which is the same place
for $k \le 32$; a table built for a known number of nodes has as many places
as they need (the `ExactSize` of ADS, since the next release), which need not
be a power of 2. Note that the low bits of
$x$ are often "regular": e.g., in a worker of HDA$^*$ all the states
have the same $x \bmod p$, and a table that took the low $k$ bits of $x$ would
use one place in $p$. Instead, the product spreads all the bits of $x$ into its
top bits, and the states of a worker fill the whole table.

**Algorithm 3.5** (The lookup with insertion in CLOSED; $S[0 .. m − 1]$
the places, $n$ the nodes stored).

```text
 1  function FIND-OR-INSERT(s, x, make)            ▷ x the hash of s
 2     i ← ⌊t m / 2^32⌋                             ▷ t as above
 3     while S[i].node ≠ nil do
 4        if S[i].hash = x and the state of S[i].node = s then
 5           return (S[i].node, false)
 6        i ← (i + 1) mod m
 7     u ← make();  S[i] ← (x, u);  n ← n + 1
 8     if 10 n > 7 m then GROW
 9     return (u, true)

 1  procedure GROW
 2     T ← S;  m ← the least power of 2 ≥ 3m/2;  S ← m empty places
 3     for each place (x, u) of T with u ≠ nil do
 4        i ← the first place of x
 5        while S[i].node ≠ nil do i ← (i + 1) mod m
 6        S[i] ← (x, u)
```

As to the lookup without insertion, `find` is made of lines 2 to 6, with
$\mathrm{nil}$ returned at the first empty place, and `prefetch( x )` issues a
prefetch of the place of line 2. Thus, the table doubles when its load factor
$\alpha = n / m$ would exceed $7/10$ (a table whose places are not a power of
2 grows to the least power of 2 at least $3 m / 2$, and doubles from then on),
and the insertion is done by the same probe that finds the state absent, with
one inspection only. A growth holds the old places and the new ones at once,
which a search that knows how many nodes it will store avoids through
`expected_nodes` (Lemma 3.10).

By default, however, `AStar` and `HDAStar` keep CLOSED in `IndexNodeTable`,
the same table with places of 8 bytes instead of 16: a place
holds the high 32 bits of the hash, from which its first place is computed as
above, and the index plus one of the node in the arena ([§3.7](#sec-3-7)), 0
marking an empty place. Line 4 of Algorithm 3.5 then compares the 32 bits and,
only when they are equal, reads the node through the blocks of the arena;
since two hashes that differ only in their low 32 bits are told apart by the
comparison of their states alone, a probe compares slightly more states, while
the table takes half the memory and a line of cache holds 8 places instead of
4. The places come from the `ZeroPageAllocator` of ADS, whose blocks are
zeros as the system gives them (an empty place being the word 0), so that
neither the table nor a growth writes the empty places, and only the pages
that the probes touch are faulted in. Of course, at most $2^{32} - 1$ nodes can
be stored, and past $2^{32}$ places the first places no longer cover the
table; the places of 16 bytes stay available as `ClosedSlots::wide`, the last
template parameter of both searches, which `closed_table_t` turns into the
type of the table. Lemmas 3.9 and 3.10 hold for both tables, with the same
proofs, the 32 bits taking the place of the hash.

<a id="lem-3-9"></a>**Lemma 3.9** (Correctness of the linear probing).
After each operation of Algorithm 3.5, every node stored is in a place
reached from the first place of its hash along occupied places only, and
the load factor is at most $7/10$. Hence FIND-OR-INSERT returns the node
of $s$ if $s$ is stored, and otherwise inserts it, and `find` returns
$\mathrm{nil}$ exactly for the states not stored.

*Proof.* A place, once occupied, is never emptied, since there is no removal;
hence, the places between the first place of a node and its place, all occupied
when it was inserted, stay occupied. GROW reinserts the nodes by the same probe
in an empty table, which gives the property again. Also, the load factor is at
most $7/10$ after line 8, at most $7/20$ after a doubling and at most $7/15$
after a growth from places that are not a power of 2. Since $\alpha <
1$, the table has an empty place, and the loop of line 3 ends. If $s$ is
stored, its place is on the probe sequence from its first place before any
empty place, and the loop meets it (the hash compared at line 4 is the one
stored with it); if $s$ is not stored, the loop reaches an empty place.
$\square$

<a id="lem-3-10"></a>**Lemma 3.10** (The size for $n$ nodes). A table built
with `slots_for( n )` $= \max\{ 16 , \lceil 10 n / 7 \rceil \}$ places,
the least $m \ge 16$ with $10 n \le 7 m$, holds $n$ nodes without growing,
at the load factor $7/10$ (up to the rounding) when they are stored.

*Proof.* The constructor takes the given number of places (at least 16), here
`slots_for( n )`; hence, $7 m \ge 10 n \ge 10 n'$ after each of the first $n$
insertions, $n'$ being the nodes stored, and the test of line 8 fails for
each of them. $\square$

`SearchOptions::expected_nodes` gives the number $n$ of nodes for which
`AStar` builds its table with `slots_for( n )` places at the start of a
search ([§2.3](02-best-first.md#sec-2-3)), as do the other searches with a
table of their own (the shared one of PwA$^*$, PA$^*$SE, ePA$^*$SE, MPLP and
of the farm, since the next release) and each worker of `HDAStar`, of TDS
and of HDGBFS (and each process of HDA$^*$ over MPI); by Lemma 3.10, a search
that stores at most that many nodes never grows its table, and hence never
holds the places of two tables at once. Otherwise, the table starts at 1024
places and doubles. The searches whose tables are per nblock (SafePBNF and
PSDD), in shards (the parallel GBFS) or concurrent (SPA$^*$, MQA$^*$,
HD-LPA$^*$ and the parallel bidirectional searches) do not read it. With a
power of 2 of places (before the next release) the load of a table built for
$n$ nodes is anywhere from $7/20$ to $7/10$, and its places are up to twice
those of Lemma 3.10. A table that
grows by half its places instead of doubling holds $5 m / 2$ places at once
instead of $3 m$, but its growths come at other numbers of nodes, and one
late in a search may take more memory than a doubling made earlier, when the
nodes were fewer: on the 100 instances of Korf of the 15-puzzle under a limit
of 3.5 GB on the address space it gave no gain, which is why the tables grow
by doubling. We recall the classical analysis of linear probing for the cost
of a lookup.

<a id="prop-3-11"></a>**Proposition 3.11** (The cost of CLOSED). With hash
values independent and uniformly distributed, and a load factor $\alpha < 1$, a
successful lookup inspects about $\frac{1}{2}\bigl(1 + \frac{1}{1 -
\alpha}\bigr)$ places on average and an unsuccessful one about
$\frac{1}{2}\bigl(1 + \frac{1}{(1 - \alpha)^2}\bigr)$; with $\alpha \le 7/10$
these are at most about 2.2 and 6.1 places. Without any hypothesis on the
hashes, the growths cost $O(1)$ amortized time per insertion, besides the
probes of the reinsertions.

*Proof.* The two averages are the classical results on linear probing
(section 6.4 of [[157]](Z-bibliography.md#ref-157)), and at $\alpha =
7/10$ they are $\frac{1}{2}(1 + 10/3) \approx 2.17$ and $\frac{1}{2}(1 +
100/9) \approx 6.06$. A doubling from $m$ to $2m$ places scans the $m$
places, writes $2m$ empty ones and reinserts at most $\frac{7}{10} m +
1$ nodes; it costs $O(m)$, besides the probes of the reinsertions. It
follows at least $\frac{7}{20} m$ insertions since the previous
doubling, i.e., at least $\lfloor 7m/10 \rfloor - \lfloor 7m/20 \rfloor
\ge 7m/20 - 1$ of them (and $\lfloor 7m/10 \rfloor - 1$ before the
first growth, from an empty table, which also bounds the growth of a table
whose places are not a power of 2 to at most $3 m$ of them), to which its
cost is charged, $O(1)$ each for $m \ge 16$. $\square$

We remark that the hypothesis on the hashes is an assumption on the member
`hash` of the domain, which the library does not check: a domain whose hashes
collide often makes the probe sequences (perhaps much) longer, and the averages
above then may not hold. Note that the unsuccessful lookups are those of the
new states (one per node stored), and the successful ones those of the
duplicates. A probe sequence of 6 places of 16 bytes spans 96 bytes, i.e., two
or three lines of cache. In the set `std`, CLOSED is a `std::unordered_map` (a
table of chains) whose key is the pair of the state and of its hash, the hash
of the key being the one stored in it and the equality that of the states.
Thus, the map does not evaluate the hash of the domain again, and `try_emplace`
gives the insertion with one lookup; its `prefetch` does nothing, since a table
of chains cannot prefetch a bucket. In the set `boost`, CLOSED is
`boost::unordered_flat_map`, a table with open addressing, with the same key,
and its `prefetch` does nothing either; in both sets the table is reserved for
$7/10$ of its places, as the default one. We remark that ADS built with the
headers of Boost (`ADS_WITH_BOOST`) would put the places of the table of the
set `ads` in a `boost::unordered_flat_set`, which cannot be prefetched. PBeFS
defines `ADS_POINTERTABLE_BOOST=0`, and the table is the one above with any
build of ADS, since it is the faster of the two on "large" searches, where most
of the lookups miss the cache ([§3.8](03-data-structures.md#sec-3-8)).

A search repeated on the same structures (`AStar::search()`,
[§2.3](02-best-first.md#sec-2-3); since the next release) empties CLOSED by
`reset()` ([`NodeTable.h`][NodeTable.h]). The table cannot be emptied by
zeroing all its places at each search, which on 1024 places costs more than a
search of a few expansions, nor can it stamp each place with the number of
its search, since a place of 8 bytes has no bit to spare. Instead, from its
first `reset()` on, the table records the hashes of the nodes it inserts, as
long as they are at most a sixteenth of its places, and `reset()` gives them
to `PointerTable::clear( hashes )` of ADS, which empties each place found from
the first place of its hash; the inspection does not stop at an empty place,
since a place emptied before may have broken the run of a later one, and two
nodes with the same hash may empty each other's place, one place of those
bits per hash. With more nodes, all the places are zeroed, which then costs
less than the search; a table that has grown is built again with its initial
places, so that `bytes_closed` is that of a new table. In the sets `std` and
`boost`, `reset()` clears the map, which keeps its buckets, or builds it again
if they have grown.

![Figure 3.5. Linear probing in CLOSED, whose places hold a hash
(here 3 hexadecimal digits) and a pointer to a node. (a) The insertion
of $v$, whose first place is 5: the places 5, 6 and 7 hold other hashes,
compared without reading their states, and $v$ goes into the empty place
8. (b) The lookup of $w$, of the same first place: the place 5 has the
same hash and another state, which costs one comparison of states, and
the place 7 holds $w$.](../figures/data-structures-probe.svg){#fig-3-5}

## 3.7 The arena of the nodes {#sec-3-7}

A node (`Node`, [`Node.h:89-110`][Node.h:83-104]) has the following fields, in
this order: (i) the state; (ii) $g$, the cost of the best path found from
$s_0$; (iii) $h$; (iv) the pointer to its parent on that path ($\mathrm{nil}$
at the root); (v) the flag *closed*, set when the node is expanded with its
current $g$ and cleared when $g$ improves; (vi) the flag *expanded*, set at the
first expansion and never cleared, by which the re-expansions are counted
([§2.3](02-best-first.md#sec-2-3)); (vii) the operator that generated the
state, of one byte (`no_op` at the root, used only by an `OperatorDomain`);
(viii) the flag *cheap*, set by the lazy A$^*$ on a node whose $h$ is still a
lower bound ([§2.3](02-best-first.md#sec-2-3)); and (ix) a 32-bit key of the
state for its owner, used by the distributions of the parallel searches that
follow the moves ([Chapter 9](09-hash-distributed.md#ch-9)), and by PA$^*$SE
as the number of the node in the order of creation, which breaks the ties of
OPEN ([§8.8](08-shared-memory.md#sec-8-8)). The member
`f()` returns $g + h$. For instance, with a state of one word and integer costs
of 32 bits, a node takes 32 bytes: 8 for the state, 4 each for $g$ and $h$, 8
for the parent, and 8 for the three flags, the operator and the key, which fit
in what would otherwise be the padding after the flags. In [`Node.h`][Node.h], the infinite cost of a cost
type, which stands for no incumbent and for the bound of a search not yet cut,
is `infinite_cost()`, i.e., the infinity of a floating-point type and the
largest value of an integer one. Finally, the path to a goal is rebuilt by
`trace_path`, which follows the parents from the goal and reverses the states.

The pointer to the parent can be spared when the domain undoes its operators,
i.e., when it models `ReversibleDomain`: an `OperatorDomain`
whose `predecessor( s , op )` is the state that the operator `op` turns into
$s$, as the sliding-tile puzzles (the tile in the cell `op` goes back to the
blank), the grids (one step back along the move), the pancakes (the same
flip) and the Towers of Hanoi (the disk back to the peg it left), and the
`PDBDomain` of any of them ([§5.16](05-heuristics.md#sec-5-16)). On such a domain the node of `AStar` and `HDAStar` is by default a
`CompactNode`, which has the fields above but the parent (24 bytes in the
example above, 16 with the stored costs below), and `trace_back` rebuilds
the path from the goal $t$ backward:
the parent of a state $v \neq s_0$ is the predecessor of $v$ by the operator of
its node, whose node is found again in CLOSED, down to $s_0$, whose operator is
`no_op`. A node gets its operator only together with its $g$ and with the
parent that the pointer would record (line 10 of Algorithm 3.7), and the
predecessor of $v$ by that operator is the state of that parent, whose $g$ is
then at most $g(v) - c$ and can only decrease afterwards (when it does, the
walk follows the better path of the parent, which the pointer would not).
When a state has several nodes, as in the workers of HDA$^*$ with an owner
drawn at random ([§9.4](09-hash-distributed.md#sec-9-4)), the lookup takes
the one of least $g$, since the operator of another one may lead back to a
state already on the path; `trace_back` throws if the walk comes back to a
state, which it finds in constant space by comparing each state with one
marked at the steps $2^k$. The price is a lookup in CLOSED per state of the
path, i.e., $O(d)$ lookups for a path of $d$ moves, once per search. The search
tree is thus kept in a few bits of operator per node instead of in pointers of
64 bits; `search_node_t` chooses the node of a domain, and the concept
`ParentNode` (a node type with the field `parent`) selects, at compile time,
the way of rebuilding the path in `path_to`, as well as the code of the two
functions through which the searches write a node without knowing its type,
i.e., `make_node`, which builds a node from its state, $g$, $h$, parent,
operator and key, and `set_parent`, which records the parent and the operator
of a node whose $g$ improves (the parent being dropped by both when the node
has no field for it).

Since the next release, the node of `search_node_t` takes less memory in two
more ways. First, a domain may declare the member type `stored_cost_type`, in
which its nodes store $g$ and $h$ (`stored_cost_t`,
[`Domain.h:1210`][Domain.h:1156]), e.g., `std::uint16_t` on the sliding-tile
puzzles, the pancakes, TopSpin, the Towers of Hanoi and the Rubik's cube, whose
costs and heuristics are small integers; a node declares its cost type as
`cost_type`, in which its fields are read (`node_cost_t`,
[`OpenList.h:118`][OpenList.h:116]), the keys of OPEN are kept and the
arithmetic of the search is done, and a cost is narrowed only when it is
written in a node, by `store_cost` ([`Node.h:413`][Node.h:407]), which
`make_node`, `store_g` and `store_h` call and which throws
`std::overflow_error` if the cost does not fit (one comparison per node
written), since a value wrapped around would break the order of OPEN and thus
the optimality of the search. Hence, a domain declares a narrower type only if
its $g$ and its finite $h$ fit in it. An infinite $h$, i.e., a dead end, is
allowed (since the next release), since it is never written in a node of a
narrower type: `AStar` and `HDAStar` drop a successor whose $h$ is infinite
before its node is built (counted as generated, as before), and a dead end
that a `DeadEndDomain` proves when its node is built, with a deferred
evaluation, keeps its node closed and never expanded, so that it is evaluated
once; `make_node` then stores 0 as its $h$ (by `store_h_cost`), and `dead_end_node` tells it by the
two flags, closed and not expanded, which no other node has. A dead initial
state, of any domain, is kept closed and never pushed, and the search ends at
once without a solution (with the costs in their own type it was expanded
before, or its infinite key broke the bucket queues). Otherwise, with the costs
in their own type nothing changes, the $h$ of a dead end being
`infinite_cost()`, and the counts are those of before. Second, the
node has no key (`NodeKey`, [`Node.h:198`][Node.h:192], and the concept
`KeyedNode`, [`Node.h:261`][Node.h:255], for a node type that has one): A$^*$
never reads it, and HDA$^*$ computes it from the state when it expands the node
([§9.1](09-hash-distributed.md#sec-9-1)), at the price of one key from scratch
per expansion instead of 4 bytes per node, while
`search_node_t< D , NodeKey::stored >` keeps it, with the same counts. Either
change alone leaves 20 bytes on the 15-puzzle, which the alignment of the state
rounds up to 24; together they give nodes of 16 bytes (8 for the state, 2 each
for $g$ and $h$, and 4 for the flags and the operator), against 24, and
messages of HDA$^*$ of 16 bytes against 24 (in which the key, when there is
one, is a `KeyOf`, an empty type otherwise). On the 24-puzzle, whose state
takes 16 bytes, a node takes 24 bytes against 32. A domain that declares no
`stored_cost_type`, e.g., a grid with real costs, keeps its costs as they are
(`layout_node_t` gives the node of a domain for any type of the stored costs,
with or without the key).

Finally, `NodeLayout::wide`, given to `astar()`, runs the same search with
`Node` and the places of 16 bytes, and `NodeLayout::compact_full` with the
nodes of the default but their costs in the cost type of the domain and the
key, i.e., the layout before the stored costs, with the same expansions,
successors and duplicates (the cases `layout` and `node-memory` of the
tester); the options `--layout wide` and `--layout full` of AStarBench and of
PDBBench run them, and HDA$^*$ with them on the C++ threads and the
distribution Z (and AZ with `full`).

The nodes are allocated from an *arena* (`NodePool`): a block of $B$
nodes is taken from the system when the previous one is full, and a node
is allocated by advancing an index in the block, without a call to the
allocator ([Figure 3.6](03-data-structures.md#fig-3-6)). In the default set
$B = 2^{16}$ if the block takes less than 2 MB, and otherwise $B$ is the least
power of 2 whose block takes 16 MB at least (since the next release; before,
$B = 2^{16}$ always), for the reason given below.

**Algorithm 3.6** (The allocation of a node from the arena).

```text
1  function ALLOCATE()
2     if there is no block or used = B then
3        append a new block of B nodes;  used ← 0
4     used ← used + 1
5     return the place used − 1 of the last block, value-initialized
```

<a id="prop-3-12"></a>**Proposition 3.12** (The arena). The address of
a node never changes until the arena is destroyed, a call of ALLOCATE
costs $O(1)$ time besides the allocation of a block once in $B$ calls,
and $N$ nodes take the memory of $\lceil N / B \rceil$ blocks, i.e., of
at most $B - 1$ nodes more than $N$.

*Proof.* A block is never moved nor freed before the arena, and each node is
built in place in a block (line 5); the other claims follow from line 2, which
takes a new block only when the last one is full. $\square$

The arena has some consequences. First, the pointers to a node (from CLOSED,
from the entries of OPEN and from its children as their parent) stay valid
until the end; hence, one can store pointers in CLOSED and OPEN, and neither
moves a node. Also, the nodes made one after another are next to each other in
memory, and the children of a node, which are made together, quite often share
lines of cache; furthermore, a node costs no header of the allocator. With
nodes of 24 bytes a block is 1.5 MB, and with nodes of 32 bytes it is 16 MB,
i.e., 8 huge pages. Of course, the price
is that the nodes are freed only all together, at the end of the search, and
that the arena does not reuse the nodes of the states that are closed "for
good". In the set `std` the nodes are kept in a `std::deque`, whose
`emplace_back` does not move the nodes already there either, and in the set
`boost` in a `boost::object_pool`. A search repeated on the same arena
(`AStar::search()`; since the next release) drops all the nodes at once by
`clear()`, which in the default set keeps the blocks and makes the next node
the first of the first block, a new epoch of the `Arena` of ADS; the set `std`
clears the deque, and the set `boost` builds its pool again, since
`boost::object_pool` cannot keep its blocks.

In the default set, the blocks of the arena, the places of CLOSED and
the array of a "large" heap are allocated so that the operating system
can back them by *huge pages*. A request of at least 2 MB is aligned to
2 MB and rounded up to whole huge pages, while a smaller one goes to the
standard allocator. Note that the allocator does not advise the kernel:
on Linux, a block gets huge pages when the transparent huge pages are
under the policy `always` (the default of several distributions), and
under the policy `madvise` it is only aligned, on pages of 4 KB. A
structure whose places are reached in no useful order, as those of
CLOSED by hashes, then misses the translation lookaside buffer once per
2 MB instead of once per 4 KB page, and its memory is faulted in a huge
page at a time. The alignment and the rounding cost address space,
though: an aligned block of $b$ bytes takes up to $b + 4$ MB of it
(the C library maps a huge page more to align it, which no page of it
touches), i.e., twice the memory of a block of 2 MB. A limit on the
address space (`ulimit -v`) counts it, which is why a block of the arena
that cannot stay below 2 MB takes 16 MB at least: the waste is then at most a
quarter of the block, and an eighth when the block is a whole number of huge
pages (as with nodes of 32 or 40 bytes). A block of 16 MB for nodes that
would fit $2^{16}$ in less than 2 MB would instead add the waste that the
standard allocator does not have: on the instances of Korf of the 15-puzzle,
whose nodes take 24 bytes, it raised the peak of the address space by about
4%.

Since the allocator does not ask for huge pages, whether a structure gets
them depends on the machine, and so do its misses of the translation lookaside
buffer and its time. Under the policy `madvise`, the C library can ask for
them: with `GLIBC_TUNABLES=glibc.malloc.hugetlb=1` (glibc 2.35 and later)
`malloc` advises the kernel (`madvise( MADV_HUGEPAGE )`) on the blocks that it
maps, among which are the aligned blocks above, with no change to the code; the
price is up to a huge page more of resident memory per block partly used, and
the blocks of 0s of CLOSED ([§3.6](03-data-structures.md#sec-3-6)) are then
faulted in 2 MB at a time. A measure of time is therefore stated with the mode
of the transparent huge pages (`/sys/kernel/mm/transparent_hugepage/enabled`)
and with `GLIBC_TUNABLES`, which [`tools/bench/counts.py`][counts.py] records
with every run (since the next release, [§2.17](02-best-first.md#sec-2-17)), and
two runs are compared only under the same ones.

![Figure 3.6. The arena of the nodes, in chunks: each node points to
its parent (the arcs above), the places of CLOSED and the entries of
OPEN point to the nodes, and no node ever moves; a chunk that is full is
followed by a new one, from which the next node ($t$) is
allocated.](../figures/data-structures-arena.svg){#fig-3-6}

## 3.8 Prefetching the lookups {#sec-3-8}

On a "large" search, CLOSED is much larger than the cache, and the place
of a successor lies at an address that the hash makes (essentially)
random. Almost all the lookups then miss the cache, and the time of an
iteration is dominated by $b$ misses. For this reason, the sequential
A$^*$ splits the expansion of lines 9 to 16 of Algorithm 2.2 in two
passes.

**Algorithm 3.7** (The expansion of $u$ in two passes).

```text
 1  procedure EXPAND(u)
 2     K ← ∅                                    ▷ the successors of u
 3     for each successor v of u do              ▷ the first pass
 4        x ← hash(v);  prefetch the first place of x in CLOSED
 5        append (v, c(u, v), h(v), x) to K
 6     for each (v, c, h(v), x) in K do         ▷ the second pass
 7        (w, new) ← FIND-OR-INSERT(v, x, a node of v with g(u) + c)
 8        if new then push w in OPEN
 9        else if g(u) + c < g(w) then
10           g(w) ← g(u) + c;  parent(w) ← u;  w is not closed
11           push w in OPEN
```

The first pass generates all the successors, computes their hashes and issues a
prefetch of the first place of each hash into the cache, without waiting for
it, and the second does the lookups, by which time the lines are on their way
or already there. A prefetch is a hint to the processor, which changes no
value; hence, Algorithm 3.7 makes the same lookups, insertions and pushes as
lines 9 to 16 of Algorithm 2.2, in the same order. Its gain, on the other hand,
is not a property that we can prove. On a processor that serves several misses
at a time, the misses of the $b$ lookups overlap ([Figure
3.7](03-data-structures.md#fig-3-7)), and the iteration waits for about one
miss instead of $b$; on one that serves a single miss at a time, nothing is
gained. Also, the parallel searches do the same with the batches of nodes they
receive ([Chapter 9](09-hash-distributed.md#ch-9)), whose lookups are
independent of each other. One pays for this with the memory of $K$, i.e., $b$
records, reused from one expansion to the next. In HDA$^*$ the successors that
a worker keeps for itself are handled in the same way, i.e., queued with their
places prefetched and inserted after the expansion, as those it receives.

The node that a pop of OPEN returns was generated "long" before, and the test
of a stale entry (`closed` and $g$ of the node) is a miss as well. The bucket
queue of the set `ads` therefore prefetches, at each pop, the node of the next
entry, i.e., of the top of the queue after the removal. That
node is read at the next pop at the earliest, an expansion later, which is
more than the latency of a miss; when the successors just pushed come first,
as in a dive within one layer of $f$, the node prefetched waits for a later
pop, and the prefetch is wasted, but it is never wrong, since it changes no
value.

![Figure 3.7. The lookups of the four successors of a node in time:
one after the other, each waits for its miss (above); prefetched, the
four misses overlap after the four hashes, and the comparisons follow
(below).](../figures/data-structures-prefetch.svg){#fig-3-7}

## 3.9 Perfect hashing {#sec-3-9}

A *perfect hash* of the states is an injective map of the states to the
integers, and a *minimal* one maps $n$ states onto $[0, n)$. A domain
with a perfect hash models the concept `PerfectHashDomain`
([`Domain.h:563`][Domain.h:560]), whose `perfect_hash( s )` is used by the
distribution HDA$^*$[P] of Burns et al. [[3]](Z-bibliography.md#ref-3)
to assign the states to the workers
([Chapter 9](09-hash-distributed.md#ch-9)). On a grid of width $W$ and
height $H$, the cell $(x, y)$, with $0 \le x < W$ and $0 \le y < H$, has
the index $x + W y$, and the state of the domain `Grid` is that index
([Figure 3.8](03-data-structures.md#fig-3-8)).

<a id="lem-3-13"></a>**Lemma 3.13** (The perfect hash of a grid). The
map $(x, y) \mapsto x + W y$ is a bijection of the cells of a grid of
width $W$ and height $H$ onto $[0, W H)$, i.e., a minimal perfect hash.

*Proof.* Since $0 \le x \le W - 1$, the index $i = x + W y$ satisfies $W
y \le i \le W y + W - 1$; hence, $y = \lfloor i / W \rfloor$ and $x = i
\bmod W$ are determined by $i$, i.e., the map is injective. Its values
lie in $[0, W (H - 1) + W - 1] = [0, W H)$, and the $W H$ cells are
thus mapped injectively onto these $W H$ integers. $\square$

The explicit graphs use the index of the node, and the traveling
salesperson, the vacuum world and the missionaries and cannibals pack
their states into words that are their perfect hashes. On the
permutations, the lexicographic ranking of
[§5.4](05-heuristics.md#sec-5-4) is a minimal perfect hash of the
placements of a pattern, which the pattern databases use as the indices
of their tables (the ranking of Myrvold and Ruskey
[[34]](Z-bibliography.md#ref-34) would serve as well, cf.
[§5.4](05-heuristics.md#sec-5-4)).

![Figure 3.8. The perfect hash of a grid: the cell $(x, y)$ of a grid
of width $W = 6$ has the index $x + W y$, a bijection of the cells
onto $[0, W H)$.](../figures/data-structures-perfect.svg){#fig-3-8}

With a minimal perfect hash and a known number of states, one could make CLOSED
a plain array indexed by it, with no probe at all. However, we keep the hash
table for all the domains, since it depends neither on the range of the hash
nor on the number of states, and we leave the perfect hashes to the
distributions and to the tables of the heuristics.

## 3.10 Transposition tables {#sec-3-10}

A *transposition table* is a CLOSED that may forget: it has a fixed
number of places, and when it is full a new state replaces an old one by
a replacement rule (e.g., the one with the smaller $g$, or the one
reached less often), or the new state is not stored. Such a table gives
the depth-first searches, which keep no CLOSED, part of the duplicate
detection of a graph search within a bounded memory: a state found in
the table with a $g$ not larger is not searched again (that this keeps
IDA$^*$ optimal is [Proposition 4.10](04-memory-bounded.md#prop-4-10)).
With the *stochastic node caching* of Miura and Ishida
[[162]](Z-bibliography.md#ref-162), a state is stored with a probability
$p$ at each visit, the draws being independent. A state visited $n$
times is then in the table with probability $1 - (1 - p)^n$, since it is
missing only if all the $n$ draws fail; hence, the states reached by
many paths, whose detection typically saves the most, are stored with a
high probability.

> **Status — planned.** The library has no transposition table; its
> depth-first search, IDA$^*$, detects only the move back to the parent
> ([§2.9](02-best-first.md#sec-2-9) and
> [Chapter 4](04-memory-bounded.md#ch-4)).

## 3.11 Immediate and delayed duplicate detection {#sec-3-11}

The searches of [Chapter 2](02-best-first.md#ch-2) detect the duplicates
*immediately*: a successor is looked up in CLOSED when it is generated, and it
is dropped at once if its state is known with a $g$ that is not larger. A
search with *delayed* duplicate detection, instead, appends the successors to a
buffer, or to a file on the disk, without looking them up, and it removes the
copies later, in a batch, by sorting or hashing the buffer and comparing it
with the states already expanded ([Figure 3.9](03-data-structures.md#fig-3-9)).
Thus, the batch replaces the random lookups by sequential passes, as the disk
requires, and it lets CLOSED live outside the memory. Its price is that the
copies are stored until the batch, and that the expansions follow the order of
the batches instead of that of the single nodes. In [Chapter
4](04-memory-bounded.md#ch-4), `DDDAStar` keeps its buckets in files and
detects the duplicates of a file at once, before expanding it; hence, each
state is expanded at most once ([Theorem 4.15](04-memory-bounded.md#thm-4-15)).
We check this in the test `ddd`, together with the fact that the records of a
search that exhausts its buckets split, with the root, into the states stored
and the copies dropped.

![Figure 3.9. Immediate and delayed duplicate detection. (a) Each
successor is looked up in CLOSED when it is generated. (b) The
successors are appended to a buffer or a file, copies included, and the
copies are removed later in a batch, together with the states already
closed.](../figures/data-structures-ddd.svg){#fig-3-9}

## 3.12 The sets of data structures {#sec-3-12}

The arena, CLOSED and the OPEN lists of A$^*$ come from one of three sets,
chosen when the library is built ([`Structures.h`][Structures.h]): the default
one, that of the standard library, chosen by the macro `PBEFS_STRUCTURES_STD`,
and that of Boost, chosen by `PBEFS_STRUCTURES_BOOST`. CMake defines the macro
from its option `PBEFS_STRUCTURES`, whose values are `std`, `boost` and the
name of the default set (the default; any other value stops the configuration),
and the makefile from `PBeFSSTRUCT` (`std`, `boost`, or empty for the default
set); defining more than one macro is an error. [`Node.h`][Node.h],
[`NodeTable.h`][NodeTable.h], [`OpenList.h`][OpenList.h] and
[`ConcurrentClosed.h`][ConcurrentClosed.h] then include the classes of the set
from `structures/std/`, `structures/boost/` or the default directory, with the
same interface. Note that the adjacency of the explicit graphs has a version in
`structures/boost/` and in the default directory, and that of the grids only in
the default one; the other sets use the adjacency written in
[`ExplicitGraph.h`][ExplicitGraph.h] and [`Grid.h`][Grid.h]. With the default
set, a grid takes its moves from a graph of the grid that computes the moves
from a cell and their costs from a vector of the costs of the cells (a move
paying the cell it leaves, as in the domain), and an explicit graph from an
array of the arcs built before the first expansion. Neither the standard
library nor Boost has a graph of a grid with blocked cells and diagonal moves
(a graph in compressed rows of a map of 20000 by 20000 cells would take tens of
GB), and hence with them the moves of a grid are computed from its map, while
the arcs of an explicit graph are kept in a list per node or in the
`compressed_sparse_row_graph` of Boost. Outside A$^*$, the hash table of the
searches with external memory follows `boost::unordered_flat_map` when the
default data structures are built with Boost, the free list of SafePBNF and
the OPEN of PA$^*$SE are B$^+$-trees, which give both the least key and the
scan in order that their tests of interference need, and the queue of the
branch-and-bound is a pair of indexed heaps on the same nodes, one by the key
of the selection and one by the bound; the branch-and-bound does not depend on
the set. We give the sets
in the table below, whose columns are the arena of the nodes, CLOSED and the
two OPEN lists (for the latter, the structure that the set uses in place of the
bucket queue, if it has none).

| set | `NodePool` | `NodeTable` | `HeapOpenList` | `BucketOpenList` |
|---|---|---|---|---|
| default | arena, huge pages | linear probing | 4-ary heap | two levels |
| `std` | `std::deque` | `std::unordered_map` | binary heap | binary heap |
| `boost` | `object_pool` | `unordered_flat_map` | 4-ary heap | 4-ary heap |

With all the sets the searches are the same, and so is the order of
their expansions, but for the ties of $f$ and $g$ in OPEN, which the
sets break differently (except on an `OrderedDomain`, whose
`OrderedOpenList` breaks them by `order()` with every set), and for the
bytes of the arena and of CLOSED, which are those of each structure.
By [Proposition 3.7](03-data-structures.md#prop-3-7), with a consistent
heuristic they expand the same nodes but in the last layer, and the costs
returned are the same. A search is parametrized by its OPEN list at compile
time, and the function `astar` chooses it at run time by an `OpenKind`. We
give their declarations ([`AStar.h`][AStar.h], here without the bodies):

```cpp
template< Domain D , class Open = std::conditional_t<
                      std::is_integral_v< cost_t< D > > ,
                      BucketOpenList< Node< state_t< D > , cost_t< D > > > ,
                      HeapOpenList< Node< state_t< D > , cost_t< D > > > > >
class AStar {
 public:
 explicit AStar( const D & domain , const SearchOptions & options = {} );
 [[nodiscard]] Solution< state_t< D > , cost_t< D > > solve( void ) const;
 };

template< Domain D >
[[nodiscard]] Solution< state_t< D > , cost_t< D > >
astar( const D & domain , OpenKind open = OpenKind::automatic ,
       const SearchOptions & options = {} );
```

with the kinds

```cpp
--8<-- "snippets/data-structures-sig-openkind.cpp"
```

Thus, `AStar< D , Open >` takes `IndexBucketOpenList` by default for integer
costs ([§3.3](03-data-structures.md#sec-3-3); since the next release) and
otherwise `QuantizedOpenList` over `HeapOpenList`, the heap whose real keys
are rounded (`astar_open_t`, [§3.5](03-data-structures.md#sec-3-5); since the
next release). In `astar`, `automatic` and `buckets` give
`IndexBucketOpenList` for integer costs (`BucketOpenList` with the layouts
`compact_full` and `wide`) and `heap` gives `HeapOpenList`; with costs that
are not integers `automatic` and `buckets` give the heap with the rounded keys
(a request of `buckets` is then silently served by it) and `heap` the heap
that compares the keys as they are. `heap_qkey` asks for the rounded keys explicitly, and with
integer costs it is the plain heap. For any cost type, `heap_low_g` gives
`LowGOpenList` over `HeapOpenList`, a heap whose ties of $f$ go to the smaller
$g$ ([§3.5](03-data-structures.md#sec-3-5)). With integer costs,
`OffsetOpenList< Base >` stores in `Base` each key less an offset, the key of
the first push into the empty list, lowered (with the entries pushed again in
the reverse order of their extraction, which keeps the order of the pops of the
bucket queue, the ties of $f$ and $g$ included with the default set, whose
bucket queue is LIFO among them, and only that of $f$ and $g$ with the heaps
of `std` and `boost`) when a smaller key comes, so that a bucket queue holds
the layers of the band of $f$ of its entries instead of all those from 0; it is
the default list of the nblocks of the searches of [Chapter
11](11-safepbnf.md#ch-11) and [§12.2](12-more-parallel-schemes.md#sec-12-2)
(`nblock_open_t`, since the next release), each of which keeps a short list
whose keys lie far from 0. As to the options, `SearchOptions`
are those of [Chapter 1](01-introduction.md#ch-1), of which `expected_nodes`
sizes CLOSED (Lemma 3.10), while the arena and CLOSED have no parameter, being
those of the set. Furthermore, the parallel searches use the same classes in
each worker, and their shared structures (e.g., the CLOSED of SPA$^*$) are
described in [Chapter 8](08-shared-memory.md#ch-8). We keep the standard
library and Boost to measure the searches against them, with the script of the
next section.

### An example

Our example below, a case of the tester, solves an instance of the 15-puzzle
with the two OPEN lists chosen at run time and with the heap chosen at compile
time, the table of CLOSED being sized by `expected_nodes`. All the costs are
those of the instance, and the automatic choice is the bucket queue, with the
same expansions.

```cpp
--8<-- "snippets/data-structures-usage.cpp"
```

## 3.13 Benchmark {#sec-3-13}

> **Status — under development.** The counts of memory and of the
> caches quoted below are measured; the table of the times is not yet
> produced by the tables of the manual.

The script [`tools/bench/structures.sh`][structures.sh] runs
[`tools/AStarBench`][AStarBench] from three builds of the library, one per set
of data structures, on instances of growing size. These are the 15-puzzle in
four bands of the instances of Korf [[7]](Z-bibliography.md#ref-7), by the
nodes that A$^*$ expands (about $10^5$, $10^6$, $10^7$ and above $7 \cdot
10^7$), and random grids of 2000 to 20000 cells a side, with 35% of the cells
blocked and 4 and 8 moves. We solve each instance by the sequential A$^*$ (with
both OPEN lists on the 15-puzzle) and by the parallel searches (by default
HDA$^*$ with the Zobrist distribution, whose structures are those of each
worker, and SPA$^*$, whose CLOSED is shared) on 1, 2, 4, 8 and 16 threads,
twice (by default) with each set, and the sets take turns, so that a drift of
the machine falls on all of them; each run is a separate process, pinned to the
cores and the memory of one node, and the two runs of a set are its A/A. As in
[§2.17](02-best-first.md#sec-2-17), the clock is that of `solve()`, which
includes neither the reading of the instance nor the construction of the
domain. Since the expansions are the same for the three sets but for the last
layer, the comparison is one of time and of memory per node.

The same script gives also counts that do not depend on the load of the
machine, i.e., the peak resident memory of each run and, with `GRIND=1`, the
instructions and the misses of the data caches of the sequential A$^*$ as
simulated by cachegrind, which `structures.py --counts` sums over the
instances. Table 3.1 gives the memory per stored node on the largest instances
that we ran, i.e., the 100 instances of Korf, three random grids of 10000 by
10000 cells with 4 and with 8 moves (35% of the cells blocked), and the last
three scenarios of the map `Berlin_0_512` of Moving AI
[[15]](Z-bibliography.md#ref-15) (512 by 512 cells, 8 moves). For each set,
"counter" is the counter `bytes` of the solutions and "RSS" the peak resident
memory of the processes (from `/usr/bin/time`), both summed over the instances
and divided by the stored nodes. Note that RSS also includes the program, the
instance and, on the grids, the map, which weigh on the small searches of
`Berlin_0_512`; also, with `std` the counter is an estimate (a node of a list
per entry and a pointer per bucket of `std::unordered_map`), while with the
other two sets it is the memory allocated.

**Table 3.1.** The bytes per stored node of the three sets, by the counter
`bytes` and by the peak resident memory (RSS).

| problem | search | counter default | `std` | `boost` | RSS default | `std` | `boost` |
|---|---|--:|--:|--:|--:|--:|--:|
| 15-puzzle, Korf | A$^*$ | 47.0 | 83.3 | 75.3 | 50.8 | 93.4 | 100.1 |
| 15-puzzle, Korf | HDA$^*$, 8 threads | 49.4 | 83.6 | 71.0 | 52.0 | 94.2 | 87.6 |
| grid 10000, 4 moves | A$^*$ | 35.2 | 74.9 | 64.2 | 59.1 | 97.2 | 101.5 |
| grid 10000, 8 moves | A$^*$ | 44.1 | 84.0 | 67.4 | 62.6 | 102.9 | 92.9 |
| `Berlin_0_512` | A$^*$ | 62.9 | 94.0 | 87.2 | 175.8 | 214.9 | 214.9 |

Table 3.2 gives the instructions (Ir) and the misses of the data cache at the
first and at the last level (D1 and LL, reads and writes together) per
expansion of A$^*$. These are simulated by cachegrind (Valgrind 3.22) for a
core of AMD Zen 4, with 32 KB and 8 ways at the first level, 32 MB and 16 ways
at the last and lines of 64 bytes; thus, they are not the counts of a real
processor, since the simulator models neither its prefetchers nor its TLB. As
the simulation is about an order of magnitude slower than the program, the
instances are smaller: the 10 instances of Korf that A$^*$ solves in about
$10^5$ expansions, three random grids of 2000 by 2000 cells, and the hardest
scenario of `Berlin_0_512`. From the counts of each run,
[`structures.py`][structures.py] subtracts those of a run whose start is its
goal (on the same map, or from the goal of the 15-puzzle), i.e., the start of
the process, the reading of the instance and the construction of the domain and
of the empty structures. OPEN is the bucket queue on integer costs, which `std`
and `boost` replace by their heap, and the heap otherwise.

**Table 3.2.** The instructions (Ir) and the misses of the first (D1) and of
the last (LL) level of the data cache per expansion of A$^*$, as simulated by
cachegrind.

| problem | OPEN | Ir default | `std` | `boost` | D1 default | `std` | `boost` | LL default | `std` | `boost` |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 15-puzzle, Korf | buckets | 828 | 2227 | 1294 | 5.91 | 27.9 | 11.0 | 1.91 | 2.86 | 3.29 |
| 15-puzzle, Korf | heap | 1356 | 2190 | 1285 | 6.90 | 27.9 | 11.0 | 1.90 | 2.86 | 3.29 |
| grid 2000, 4 moves | buckets | 956 | 1426 | 946 | 4.79 | 15.2 | 6.33 | 0.84 | 1.26 | 1.34 |
| grid 2000, 8 moves | heap | 1625 | 1849 | 1463 | 9.13 | 22.8 | 13.2 | 0.99 | 1.91 | 2.18 |
| `Berlin_0_512` | heap | 3107 | 2793 | 2521 | 14.9 | 34.0 | 19.9 | 1.21 | 1.86 | 1.39 |

On the 100 instances of Korf, the default set stores a node in about 47 bytes,
against 75 with Boost and 83 with the standard library, and its counter is
close to its RSS, since its arena and its table touch only the pages they
fill; on the random grids of 10000 cells a side the ratio is about the same (35
to 44 bytes against 64 to 84), and HDA$^*$ keeps it on the 15-puzzle. On the
instance 88 of Korf, the hardest, the peak RSS of A$^*$ is 22.9 GiB with the
default set, 38.7 GiB with `std` and 50.2 GiB with `boost`, whose RSS exceeds
its counter by a third. HDA$^*$ ran out of the 64 GiB of address space given to
each run on the instances 17 and 49 with all three sets and on 82 with the
default one, and with `std` it did not solve 88 within the 2 hours given to a
run; this is presumably because its search overhead depends on how its threads
are scheduled on a loaded machine (e.g., on the instance 66 it expanded 546,
251 and 97 million nodes with the default set, `std` and `boost`, against 72
million of A$^*$), and hence its row is on the 96 instances that it solved with
the three sets. Also, on searches of fewer than about $10^5$ nodes the counter
of the default set exceeded those of the others, since its arena counted its
chunks of $2^{16}$ nodes whole (e.g., 173 bytes per node against 91 with `std`
on the last three scenarios of `den520d`, of about 14000 nodes each), whereas
since the next release it counts the nodes allocated; the pages that the arena
does not touch are not resident, and RSS is the same as with `std`.

In Table 3.2, the default set has the fewest misses on all the rows: at the
first level, from 1.3 to 1.9 times fewer than Boost and from 2.3 to 4.7 times
fewer than the standard library, and at the last level from 13% (on
`Berlin_0_512`, against Boost) to 2.2 times fewer. With the bucket queue on the
15-puzzle it also executes 36% fewer instructions than Boost. It is fair to
remark, however, that it does not execute fewer instructions everywhere: its
4-ary heap executes about 6% more than that of Boost on the 15-puzzle, and
A$^*$ executes about as many instructions as with Boost on the grids with 4
moves, but 11% (random grids) to 23% (`Berlin_0_512`) more on those with 8
moves (on `Berlin_0_512` even 11% more than with `std`); we have not broken
this difference down by structure. Finally, the expansions differ between the
sets only by the ties of OPEN: they are the same on the grids with 8 moves and
on the maps, and the totals of A$^*$ on the 100 instances of Korf differ by
less than 0.4%, although on a single instance they may differ by up to 9%
(e.g., 81.7 to 89.4 million on the instance 17), while those of HDA$^*$ change
from run to run with all the sets, since its order of expansion depends on the
arrival of its messages. All the programs were built by g++ 13.3 in Release
(`-O3`), with Boost 1.83 and the default data structures at the commit pinned
by the build, and run on Linux on an AMD EPYC 9654 (the counts of cachegrind
being those of its model of the caches, not of this processor).

## 3.14 Notes and references {#sec-3-14}

The bucket queue for integer keys is due to Dial
[[65]](Z-bibliography.md#ref-65). Its nested use with two levels, the ties
broken in favor of the larger $g$ and the pruning of the move back to the
parent in a "fast" A$^*$ are studied by Burns et al.
[[4]](Z-bibliography.md#ref-4), who report the bucket queue to be faster than a
binary heap on the sliding-tile puzzles (they update the position of a node in
OPEN when its $g$ improves, where the library uses the lazy deletion). Also,
the textbook of Edelkamp and Schrödl [[10]](Z-bibliography.md#ref-10) treats
the priority queues, the hash tables and the duplicate detection of the
searches at length. The $d$-ary heaps go back to Johnson
[[158]](Z-bibliography.md#ref-158), the radix heap is due to Ahuja et al.
[[160]](Z-bibliography.md#ref-160), the linear probing and the multiplicative
hashing are analyzed in section 6.4 of [[157]](Z-bibliography.md#ref-157), and
the arenas, i.e., the allocation by lifetime, are those of Hanson
[[159]](Z-bibliography.md#ref-159). Delayed duplicate detection on the disk is
that of Korf [[40]](Z-bibliography.md#ref-40) and of the External A$^*$ of
Edelkamp, Jabbar and Schrödl [[39]](Z-bibliography.md#ref-39), and the
stochastic node caching that of Miura and Ishida
[[162]](Z-bibliography.md#ref-162). With respect to
[[4]](Z-bibliography.md#ref-4), the library adds the prefetch of the lookups,
the huge pages, and the sparse lists of the "large" values of $g$ in the bucket
queue, which keep the queue usable on the grids and in the workers of HDA$^*$.
It does not reuse the nodes of the closed states, which the arena keeps until
the end, and it has neither the radix heap nor the transposition tables.

## 3.15 Exercises {#sec-3-15}

**Exercise 3.1** (`ctest -R PBeFS.open`). Show that the order of
`BucketOpenList` (least $f$, then largest $g$, then the last pushed)
and that of `HeapOpenList` agree on the pairs $(f, g)$ that they pop,
and explain why the test compares the pops with an ordered multiset of
the pairs $(f, -g)$ rather than of the entries.

**Exercise 3.2** (`ctest -R PBeFS.open`). In a worker of HDA$^*$ the
least $f$ of OPEN may fall below the $f$ of the last pop. Give a
sequence of $m$ pushes and pops on which, by [Proposition
3.5](03-data-structures.md#prop-3-5) (i), the scan of the layers costs
$\Theta(m f_{\max})$, and explain what the sparse lists of the values
$g \ge 256$ save in the same situation.

**Exercise 3.3** (`ctest -R PBeFS.astar`). On the 8-puzzle, break the
ties of $f$ by the least $h$ and then by the largest $h$, and compare the
nodes expanded; show by
[Proposition 3.7](03-data-structures.md#prop-3-7) that the two rules
differ only in the last layer, and that the costs are equal, as the
test checks for the two OPEN lists of the library.

**Exercise 3.4** (`ctest -R PBeFS.mqa-thread`). Prove [Lemma
3.6](03-data-structures.md#lem-3-6) also when $g + h$ reaches $2^{32} -
1$, and show that it fails when $g + h \ge 2^{32}$. Which representation
of the key should a domain whose costs exceed that range use? (MultiQueue
A$^*$, whose test runs here, orders its queues by these keys.)

**Exercise 3.5** (`ctest -R PBeFS.hda-thread`). Show, from [Lemma
3.13](03-data-structures.md#lem-3-13), that the distribution
HDA$^*$[P], which takes the perfect hash modulo the number $p$ of the
workers, gives each worker the cells of whole columns when $p$ divides
$W$. The test runs HDA$^*$[P] on the 15-puzzle, with the other
distributions.

**Exercise 3.6** (`ctest -R PBeFS.ddd`). Compare, on the 8-puzzle, the
nodes expanded and generated by A$^*$ with immediate duplicate
detection and by the search with delayed duplicate detection of
[Chapter 4](04-memory-bounded.md#ch-4); explain why the second expands
each state at most once but may expand more states, and why, on a search
that ends without a goal (as on the grid with the wall of the test), its
records satisfy `generated` $+ 1 =$ `stored` $+$ `duplicates`.

**Exercise 3.7** (`ctest -R PBeFS.astar`). With a load factor of at most
$7/10$, compute the memory of CLOSED per node stored, and that of the nodes in
the arena, for the 15-puzzle (a state of 8 bytes and integer costs); how much
memory does a search that stores $10^8$ nodes need, without OPEN? How much
would a power of 2 of places add to the $\lceil 10 n / 7 \rceil$ of
`slots_for( n )` ([Lemma 3.10](03-data-structures.md#lem-3-10)), at worst?

<!-- the links to the sources, written by srclinks.py -->

[AStar.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/AStar.h
[AStarBench]: https://github.com/dmeoli/PBeFS/blob/main/tools/AStarBench.cpp
[ConcurrentClosed.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/ConcurrentClosed.h
[counts.py]: https://github.com/dmeoli/PBeFS/blob/main/tools/bench/counts.py
[Domain.h:1156]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L1210
[Domain.h:560]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Domain.h#L563
[ExplicitGraph.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/ExplicitGraph.h
[Grid.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Grid.h
[Node.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Node.h
[Node.h:192]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Node.h#L198
[Node.h:255]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Node.h#L261
[Node.h:281-314]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Node.h#L282-L320
[Node.h:322-328]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Node.h#L328-L334
[Node.h:407]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Node.h#L413
[Node.h:83-104]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Node.h#L89-L110
[NodeTable.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/NodeTable.h
[OpenList.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/OpenList.h
[OpenList.h:116]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/OpenList.h#L118
[structures]: https://github.com/dmeoli/PBeFS/tree/main/include/PBeFS/astar/structures
[Structures.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Structures.h
[structures.py]: https://github.com/dmeoli/PBeFS/blob/main/tools/bench/structures.py
[structures.sh]: https://github.com/dmeoli/PBeFS/blob/main/tools/bench/structures.sh
[test.cpp]: https://github.com/dmeoli/PBeFS/blob/main/test/test.cpp
