# 16. Classical planning {#ch-16}

[Source: [`include/PBeFS/astar/SASTask.h`][SASTask.h] (`SASTask`,
`StripsTask`), [`include/PBeFS/astar/SASHeuristics.h`][SASHeuristics.h]
(`RelaxedHeuristic`, `LMCut`, `SASPatternDatabase`, `SASMergeAndShrink`),
[`include/PBeFS/astar/Planning.h`][Planning.h] (`PlanningBase`, `Planning`,
`PlanningOptions`, `planning_heuristic`), their sources
[`src/SASTask.cpp`][SASTask.cpp], [`src/SASHeuristics.cpp`][SASHeuristics.cpp]
and [`src/Planning.cpp`][Planning.cpp], the translator
[`tools/pddl2sas.py`][pddl2sas.py] and the tasks of
[`data/planning`][planning]]

> **Status — beta.** The code that this chapter describes is in `main`
> but not yet in a release, and its interface may still change.

We are concerned in this chapter with classical planning as a domain of the
library, i.e., with the problem of finding a cheapest sequence of operators
that leads a system described by finitely many variables from an initial
assignment to an assignment that satisfies a goal. Unlike the domains of
[Chapter 14](14-domains.md#ch-14) and [Chapter 15](15-msa-instances.md#ch-15),
which are written by hand for one problem each, a planning task is read from a
file, and whatever a search of the library needs is computed from the task: the
successors, the heuristic, the features of Zobrist hashing, the abstractions of
the distributions and of the nblocks, and the operators with an inverse. Hence
the planning domain is the test of the domain-independent side of the parallel
searches: in fact, HDA$^*$ was proposed for planning by Kishimoto, Fukunaga and
Botea [[2]](Z-bibliography.md#ref-2), and the automatic work distributions of
Jinnai and Fukunaga [[138]](Z-bibliography.md#ref-138),
[[5]](Z-bibliography.md#ref-5) were first built on the structure of planning
tasks.

The tasks are in the SAS+ formalism of Bäckström and Nebel
[[133]](Z-bibliography.md#ref-133), as written by the translator of Fast
Downward [[134]](Z-bibliography.md#ref-134). We use the heuristics of the
literature of optimal planning. These are $h^{\max}$ of Bonet and Geffner
[[135]](Z-bibliography.md#ref-135) and the landmark-cut heuristic of Helmert
and Domshlak [[136]](Z-bibliography.md#ref-136) (both from the delete
relaxation), the pattern databases of Edelkamp
[[137]](Z-bibliography.md#ref-137), the merge-and-shrink abstraction of
Helmert, Haslum, Hoffmann and Nissim [[140]](Z-bibliography.md#ref-140) and the
Cartesian abstractions refined by counterexamples of Seipp and Helmert
[[200]](Z-bibliography.md#ref-200), [[202]](Z-bibliography.md#ref-202),
together with the inadmissible $h^{\rm add}$ and $h^{\rm FF}$
[[101]](Z-bibliography.md#ref-101) and the count of the unsatisfied goals.
Admissibility and consistency are meant as in [§2.4](02-best-first.md#sec-2-4),
the distributions of HDA$^*$ are those of
[§9.4](09-hash-distributed.md#sec-9-4), and the nblocks those of [Definition
11.1](11-safepbnf.md#def-11-1).

The structure of the chapter is as follows. Section 16.1 defines the tasks, the
format of their files and their STRIPS view, and section 16.2 the translator
from PDDL of the library. Section 16.3 describes the domain `Planning` (the
packed state, the successor generator, the dead ends and the operators with an
inverse), and sections 16.4, 16.5 and 16.6 give the heuristics of the delete
relaxation, the landmark cut and the abstraction heuristics, with the proofs of
admissibility where they hold. Section 16.7 gives the features and the
abstractions for the parallel searches, section 16.8 the goal test at the
generation, section 16.9 the searches that run on the tasks and the options of
`AStarBench`, and section 16.10 the tasks of the data; sections 16.11 to 16.13
give the benchmark, the notes and the exercises.

## 16.1 SAS+ tasks and their STRIPS view {#sec-16-1}

<a id="def-16-1"></a>**Definition 16.1** (SAS+ task). A *SAS+ task* has a set
of variables $V = \{0, \ldots, n - 1\}$, the variable $v$ having the finite
domain $D_v = \{0, \ldots, |D_v| - 1\}$. A *state* assigns a value to each
variable, a *fact* is a pair $v = d$, and a *partial assignment* is a set of
facts of distinct variables. Each task has an initial state $s_0$, a goal $G$,
which is a partial assignment, and a set of operators. An operator $o$ has a
set of *prevail conditions* (the facts that must hold before and are not
changed), a set of *effects* $(v, p, q)$, each of which sets $v$ to $q$ and
requires $v = p$ before unless $p = -1$, and a cost $c(o) \ge 0$. The
*preconditions* $\mathrm{pre}(o)$ are the prevail conditions and the facts $v =
p$ of the effects with $p \ge 0$; an operator $o$ is applicable in $s$ if $s$
satisfies $\mathrm{pre}(o)$, and then $o(s)$ is $s$ with each $v$ of an effect
set to its $q$. A *plan* is a sequence of operators applicable in turn from
$s_0$ that reaches a state satisfying $G$, its cost is the sum of the costs of
its operators, and an optimal plan is a plan of least cost.

Thus one can see the state space of a task as the graph of the states with an
edge $(s, o(s))$ of cost $c(o)$ for each operator applicable in $s$; the search
for an optimal plan is then a shortest-path problem of [Chapter
1](01-introduction.md#ch-1), on a graph that is given implicitly and is
exponential in the number of variables.

In the library, a task is the class `SASTask` ([`SASTask.h`][SASTask.h]), read
from the file `output.sas` written by the translator of Fast Downward. Its
types and its reader are declared as follows:

```cpp
--8<-- "snippets/planning-sig-sastask.cpp"
```

and its data are public members:

```cpp
--8<-- "snippets/planning-sig-sastask-data.cpp"
```

A `Fact` is a pair (`var`, `val`), an `Effect` the triple (`var`, `pre`,
`post`), with `pre` equal to $-1$ when the effect requires no value, and an
`Operator` has a name, its prevail conditions, its effects and its cost. Then
`preconditions( o )` returns $\mathrm{pre}(o)$ sorted by variable and value,
without repetitions, `satisfies_goal( s )` is true if the values `s`, one per
variable, satisfy the goal, and `num_vars()` is $n$. The members `var_names`
and `values` keep the names of the file (the values are the atoms of the
translator, e.g., `Atom carry(ball1, left)`) and `range` the sizes $|D_v|$.
Furthermore, `mutexes` holds the mutex groups of the file (read and kept, but
not used by the searches), `init` and `goal` hold the initial state and the
goal, `ops` the operators, and `use_costs` is true if the file has a metric.

### The format output.sas and what is refused

The reader `SASTask::read( in )` ([`src/SASTask.cpp:126`][SASTask.cpp:126])
parses the version 3 of the format, which is made of sections. The section
`begin_version` holds the number 3, and the section `begin_metric` holds either
0 (the costs of the file are then ignored, and each operator costs 1) or 1 (the
costs are read). Then come the number of the variables and, for each of them, a
section `begin_variable` with its name, its axiom layer, its range and the
names of its values, followed by the number of the mutex groups and their
facts, the section `begin_state` with a value per variable and the section
`begin_goal` with its facts. Last come the number of the operators and, for
each of them, a section `begin_operator` with its name, its prevail conditions,
its effects (each the line `0 v p q`, whose leading 0 is the number of the
conditions of the effect) and its cost, and finally the number of the axioms.
Blank lines are skipped and the spaces at the ends of a line are trimmed, while
`read_file( name )` opens the file and reads it. On a malformed file, the
reader throws `std::invalid_argument` with the number of the line (a missing
section, a number out of range, a fact or a value out of the range of its
variable). It also throws on the features that the searches of the library do
not support, i.e., on a version other than 3, the axioms (a variable whose
axiom layer is not $-1$, i.e., a derived variable, or a nonzero number of
axioms at the end), the conditional effects (an effect whose number of
conditions is not 0) and the negative costs. In the case `planning`, we check
each of these refusals, and the reading of a task with costs and of one without
a metric.

### The STRIPS view

Since the heuristics of the delete relaxation (sections 16.4 and 16.5) work on
propositions rather than on variables, the library gives each task a STRIPS
view, the class `StripsTask`:

```cpp
--8<-- "snippets/planning-sig-strips.cpp"
```

```cpp
--8<-- "snippets/planning-sig-strips-data.cpp"
```

<a id="def-16-2"></a>**Definition 16.2** (The STRIPS view). The proposition of
the fact $v = d$ is the number $\mathrm{offset}[v] + d$ (`fact( v , d )`), the
offsets numbering the facts of the variables one after the other, and the task
has $\sum_v |D_v|$ propositions (`num_facts`). The STRIPS operator of $o$ has
the preconditions $\mathrm{pre}(o)$, the add list $\mathrm{add}(o) = \{v = q\}$
over its effects, and the delete list $\mathrm{del}(o)$, which holds $v = p$
for an effect $(v, p, q)$ with $p \ge 0$ and $p \ne q$, and each $v = d$ with
$d \ne q$ for an effect with $p = -1$; the three lists are sorted. A state $s$
stands for the set of propositions $F(s) = \{v = s_v : v \in V\}$.

<a id="lem-16-3"></a>**Lemma 16.3** (The STRIPS view is faithful). An operator
$o$ is applicable in $s$ if and only if $\mathrm{pre}(o) \subseteq F(s)$, and
then $F(o(s)) = (F(s) \setminus \mathrm{del}(o)) \cup \mathrm{add}(o)$.

*Proof.* The first statement is the definition of applicability. For the
second, a variable that no effect of $o$ sets keeps its fact, which is in no
delete list of $o$. Each variable is set by at most one effect of $o$, which
`SASTask::read` and `PlanningBase` check (`std::invalid_argument`): with two
effects $(v, p, q_1)$ and $(v, p, q_2)$ the state would take the last one and
the add list both, and the lemma would fail. For a variable $v$ set by the
effect $(v, p, q)$, $F(s)$
holds the single fact $v = s_v$: if $p \ge 0$, then $s_v = p$, and $v = p$ is
deleted unless $p = q$, in which case it is added back; if $p = -1$, each $v =
d$ with $d \ne q$ is deleted, and $v = q$ is added. In both cases the facts of
$v$ in the result reduce to $\{v = q\}$. $\square$

## 16.2 The translator from PDDL {#sec-16-2}

The tasks of [`data/planning`][planning] were written by the script
[`tools/pddl2sas.py`][pddl2sas.py], run as `pddl2sas.py domain.pddl
problem.pddl output.sas`, which translates a STRIPS task of PDDL with `:typing`
into the format of section 16.1 (it refuses negative preconditions or goals,
disjunctions, quantifiers and conditional effects). It is a small translator in
the spirit of that of Fast Downward [[134]](Z-bibliography.md#ref-134), and it
proceeds in three steps.

First, the actions are grounded by relaxed reachability. Starting from the
atoms of the initial state, each action schema is instantiated by a join over
its preconditions with the atoms reached so far (the equalities among the
parameters are checked at the end), and the atoms added by the ground actions
join the reached set, until no new ground action appears. Atoms of the
predicates that no action changes are called static, and a ground action whose
static precondition is false is dropped.

Second, the fluent atoms are grouped into finite-domain variables by
*invariants*. A candidate invariant is a set of up to three predicates, each
with the positions of the parameters that identify a group. It is proved if (i)
the initial state holds at most one atom of each group, (ii) each ground action
that adds an atom of a group also requires an atom of that group in its
preconditions and deletes it (or adds back the same atom), and (iii) a ground
action deletes an atom of a group only if it requires an atom of the group. By
induction on the length of a plan, a proved invariant holds in all the
reachable states, i.e., each group has at most one true atom. The groups, the
largest first, become the variables (each atom in one variable only), with the
value `<none of those>` when an action may delete the atom of a group without
adding another or when the initial state has no atom of the group. The atoms
left out become binary variables, with the values `Atom` and `NegatedAtom`.

Third, each ground action becomes an operator. Its preconditions on a variable
are the prevail conditions when the operator does not change the variable, and
the values required by its effects otherwise. Its add effects set their
variables, a delete effect that is not replaced by an add sets the variable to
`<none of those>` (requiring no value if the action does not require the atom),
and each operator costs 1 (the metric is 0). Finally, the mutex groups of the
output are the groups of the variables. We have not proved the translation
equivalent to the PDDL task in general; however, the case `planning` checks the
optimal costs of the 28 tasks of the data, which agree with the bounds of the
public collections (section 16.10).

## 16.3 The domain Planning {#sec-16-3}

A task becomes a `Domain` of the library through the class template
`Planning< W >` ([`Planning.h:726`][Planning.h:726]), which derives from the
class `PlanningBase` ([`Planning.h:269`][Planning.h:269]), i.e., from the part
that does not depend on the size of the state. The heuristic and the parameters
of the abstractions are chosen by a `PlanningOptions`:

```cpp
--8<-- "snippets/planning-sig-options.cpp"
```

whose fields are the following.

* `heuristic`: the heuristic of the domain, a `PlanningHeuristic`, LM-cut by
  default; `blind` is 0, `goal_count` is the number of the facts of the goal
  that do not hold, and the others are those of sections 16.4 to 16.6.
  `planning_heuristic( name )` maps the names `blind`, `goalcount`, `hmax`,
  `hadd`, `hff`, `pdb`, `lmcut`, `mas`, `cegar` and `cegaradd` to the values
  (the last two to `cegar` and `cegar_add`), and throws
  `std::invalid_argument` on another name.
* `pattern`: the variables of the pattern database; if empty, the greedy
  pattern of section 16.6 of at most `pdb_size` abstract states ($2^{16}$ by
  default).
* `mas_size`: the largest number of abstract states of merge-and-shrink (1000
  by default, the size of the experiments of Jinnai and Fukunaga, section 6.3
  of [[5]](Z-bibliography.md#ref-5) according to the comment of the header).
* `cegar_size` and `cegar_time`: the largest number of abstract states of the
  Cartesian abstraction of `cegar`, and of all the abstractions of `cegar_add`
  together (1000 by default), and the largest number of seconds of their
  refinement (0, i.e., no limit, by default).
* `ignored`: the fraction of the variables of largest fluency that the
  abstraction of Abstract Zobrist hashing leaves out (0.3 by default; section
  16.7).
* `max_nblocks` and `nblock_facts`: the largest number of nblocks (10000 by
  default) and, if positive, the largest fraction of the facts that the
  variables of the abstraction of the nblocks may hold (section 16.7).
* `external`: the function of the heuristic `external` (since the next
  release), which gives the value of a state from the values of its
  variables, one per variable, or `dead_end`; the searches call it from
  several threads at once, hence it has to be safe for that, and the domain
  throws `std::invalid_argument` if the heuristic is `external` and the
  function is empty. It lets a program give the search a heuristic of its
  own (say, one computed by a linear program over the state) without
  changing the domain; whether it is admissible and consistent is up to
  the function. It has no name for `planning_heuristic()`, since a name
  alone cannot give the function.
* `stubborn_sets`, `stubborn_switch_off`, `stubborn_min_pruned` and
  `stubborn_after` (since the next release): whether the successors of a
  state are only those of the applicable operators of a strong stubborn set
  of it (off by default), and whether the pruning is given up when, after the
  first `stubborn_after` states (1000), it has removed at most a fraction
  `stubborn_min_pruned` (0.2) of the applicable operators (on by default);
  see the end of section 16.3. The constructor throws
  `std::invalid_argument` if `stubborn_min_pruned` is not in $[0, 1]$.
* `symmetries` and `generators` (since the next release): whether the
  states are the canonical representatives of their orbits under a group of
  symmetries of the task (off by default), and the generators of the group,
  each a `PlanningSymmetry`; if they are empty, those of `find_symmetries(
  task )` are taken, i.e., those that bliss finds, which throws
  `std::logic_error` when PBeFS is built without bliss. The constructor
  throws
  `std::invalid_argument` if a generator is not a symmetry of the task; with
  the symmetries, merge-and-shrink keeps the abstract states not reachable
  from the abstract initial state. See the end of section 16.3.
* `blocks` (since the next release): the blocks of interchangeable objects
  of the task, each an `ObjectBlock`, under whose group the states are
  canonical, exactly, with or without `symmetries` (empty by default);
  `find_object_blocks( task )` finds them from the names of the values.
  The constructor throws `std::invalid_argument` if the blocks do not form a
  forest or if the exchange of two adjacent objects of a block is not a
  symmetry of the task, and drops the generators that lie in the group of
  the blocks. See the end of section 16.3.

The constructor of `PlanningBase` and its static member `words_for` are
declared as follows:

```cpp
--8<-- "snippets/planning-sig-base.cpp"
```

In [`src/Planning.cpp:293`][Planning.cpp:293], the constructor takes the task
by value and keeps it, with its STRIPS view, behind shared pointers, which the
copies of a domain share. It packs the variables into at most `max_words` words
(throwing `std::invalid_argument` if they do not fit), builds the successor
generator, the codes of the operators with an inverse, the abstract features
and the heuristic of the options, and leaves the nblocks to their first use. It
also throws if an operator requires two values of one variable (a precondition
that no state satisfies) or if the task has $2^{32}$ operators or more. In
turn, `Planning< W >` (with `W` equal to 4 by default) adds the state of `W`
words of 64 bits, `std::array< std::uint64_t , W >`, and the members of a
`Domain`, and its constructor `Planning( SASTask task , const PlanningOptions &
o = {} )` passes `W` as `max_words`. The domain models
`IncrementalFeatureDomain`, `AbstractFeatureDomain`, `FeatureGroupDomain`,
`FeatureTransitionDomain`, `AbstractStateDomain`, `NBlockDomain`,
`OperatorDomain` and `DiskDomain` ([§1.5](01-introduction.md#sec-1-5)) and,
with `W = 1`, also `PerfectHashDomain` (the packed word is the perfect hash,
`perfect_hash( s )`); it is neither a `LevelDomain` nor a `PairwiseDomain` nor
a `BidirectionalDomain`. A `static_assert` of the tester checks these concepts
on `Planning< 4 >` and on `Planning< 1 >`.

### The packed state

<a id="prop-16-4"></a>**Proposition 16.4** (The packed state). The variable $v$
takes a field of $b_v = \max\{1, \lceil \log_2 |D_v| \rceil\}$ bits, and the
fields fill the words in the order of the variables, a field that does not fit
in the rest of a word opening the next one; hence no field crosses two words,
and `words_for( t )` is the number of the words so used. The value of a
variable is read by a shift and a mask in $O(1)$, an operator is applied in
$O(e)$ for $e$ effects, and two states are compared and hashed in $O(W)$.

*Proof.* The bits of $b_v$ are those of `std::bit_width( |D_v| - 1 )`, at least
1, which hold the values $0, \ldots, |D_v| - 1$. The function `fields` of
[`src/Planning.cpp:217`][Planning.cpp:217] opens a new word when
`used + b > 64`, and hence each field lies in one word. Then `value( s , v )`
is `( s[ word ] >> shift ) & mask`, and `apply( s , o )` clears and sets the
field of each effect. Both the comparison of `std::array` and the hash, which
chains SplitMix64 over the words, take $O(W)$. $\square$

In the interface, `value( s , v )` reads a variable, `unpack( s )` returns the
values of all the variables, and `pack( x )` builds the state of the values
`x`. All the 28 tasks of [`data/planning`][planning] fit in one word, and
`Planning< 1 >` keeps their states in 8 bytes; a task of 65 binary variables
needs two words, which the case `planning` checks, together with the refusal of
`Planning< 1 >` for it.

### The successor generator

An operator is applicable in $s$ if its preconditions hold, and testing each
operator in turn would cost $O(|O|)$ per expansion. Instead, the library builds
the *successor generator* of Fast Downward [[134]](Z-bibliography.md#ref-134),
a decision tree over the variables in the order of their indices. A node of the
tree tests a variable $v$, has a child for each value of $v$ required by some
operator below it and a *don't care* child for the operators that require no
value of $v$, and lists the operators whose preconditions have all been tested
on the way to it. It is built by the recursive procedure `GenBuilder::build` of
[`src/Planning.cpp:97`][Planning.cpp:97], applied to all the operators, each
with the index 0 of its next precondition in the sorted list $\mathrm{pre}(o)$.
At each node, the operators whose preconditions are exhausted are listed and
the node tests the least variable $v$ among the next preconditions of the
others, and the operators whose next precondition is on $v$ go to the child of
the value they require (with the index advanced); the others go unchanged to
the don't care child. We then enumerate the successors by the following
procedure, which transcribes `PlanningBase::visit`
([`Planning.h:618`][Planning.h:618]; the header has no pseudocode of it).

**Algorithm 16.1** (The visit of the successor generator).

```text
 1  procedure VISIT(n, s)
 2     for each operator o listed at the node n do report o
 3     if n tests no variable then return                       ▷ a leaf
 4     v ← the variable tested at n
 5     if n has a child c for the value s_v then VISIT(c, s)
 6     if n has a don't care child d then VISIT(d, s)
```

<a id="lem-16-5"></a>**Lemma 16.5** (The successor generator). VISIT(root, $s$)
reports each operator applicable in $s$ exactly once, and no other operator;
the depth of the tree is at most $n$, and a visit costs $O(n_s + a)$, $n_s$
being the number of the nodes visited and $a$ the number of the operators
reported.

*Proof.* Let $o$ be an operator and $(v_1, d_1), \ldots, (v_k, d_k)$ its
preconditions sorted by variable. By construction, $o$ follows a single path
from the root: at a node that tests $v$, $o$ goes to the child of $d_i$ if its
next precondition is on $v = v_i$, and to the don't care child otherwise (the
next variable of $o$ is then larger than $v$, since the node tests the least
next variable). Then $o$ is listed at the node where its preconditions are
exhausted. Along a path, the variables tested increase strictly, whence the
depth. At each node, VISIT($s$) follows the child of $s_v$ and the don't care
child, i.e., the edges whose condition $s$ satisfies and no other. Hence it
reaches the node of $o$ if and only if $s_{v_i} = d_i$ for each $i$, i.e., if
and only if $o$ is applicable, and it reaches each node at most once, since the
tree has no two paths to a node. $\square$

[Figure 16.1](#fig-16-1) shows the generator of a small task, which we use
throughout the chapter. It has a package $p$ and a truck $t$, with the
variables $p \in \{\mathtt{A}, \mathtt{B}, \mathtt{T}\}$ (the package at A, at
B, or in the truck) and $t \in \{\mathtt{A}, \mathtt{B}\}$, the operators
`load-A`, `unload-A`, `load-B`, `unload-B` (each requiring the truck at its
place) and `drive-AB`, `drive-BA`, the initial state $p = \mathtt{A}$, $t =
\mathtt{A}$, the goal $p = \mathtt{B}$ and unit costs. Its optimal plan is
`load-A`, `drive-AB`, `unload-B`, of cost 3.

![Figure 16.1. A small task. (a) The domain transition graphs of its two
variables, the package $p$ and the truck $t$, an arc labeled by the operator
that realizes it. (b) Its successor generator, $p$ (the variable 0) being
tested first: the leaves list the operators, and the nodes and the edges in
the primary color are those that the visit of the state $p = \mathtt{A}$,
$t = \mathtt{A}$ follows, which reports `load-A` and `drive-AB` (in the accent
color).](../figures/planning-generator.svg){#fig-16-1}

In turn, `for_each_successor( s , h , f )` visits the generator and, for each
operator $o$ reported, computes $t = o(s)$ and its heuristic, and calls
`f( t , c(o) , h(t) )` unless $t$ is a dead end (see below). It is built on the
form `for_each_successor( s , h , op , f )` of `OperatorDomain`
([`Planning.h:856`][Planning.h:856]), which also passes the code of $o$ and
skips the operators that undo the operator of code `op` (see below).
Furthermore, `plan( path )` returns the names of the operators of a path of
states (e.g., the `path` of a `Solution`), choosing at each step the cheapest
operator that leads from a state to the next, and it throws if two consecutive
states are not joined by an operator. The tests check each plan by simulating
it on the values of the variables (`simulate` of [`test/test.h`][test.h]).

### Dead ends

A heuristic of sections 16.4 to 16.6 may prove that no goal is reachable from a
state, and then it returns the constant `dead_end` (the largest `int`) of
[`SASHeuristics.h`][SASHeuristics.h]. Of the two accessors, `heuristic_or_dead(
s )` returns the value of the heuristic of the options, `dead_end` included,
while `heuristic( s )` returns 0 instead of `dead_end`, which keeps $f$ within
the range of the bucket queues ([Chapter 3](03-data-structures.md#ch-3)).
The domain is also a `DeferredOperatorDomain`, a `DeadEndDomain` and a
`ConsistencyDomain`
([§1.5](01-introduction.md#sec-1-5), since the next release): A$^*$ takes the successors without their heuristic and
computes it only for the states that it has not stored yet
([§2.3](02-best-first.md#sec-2-3)), storing a dead end closed instead of not
generating it, which changes no plan for the reason given below.

<a id="prop-16-6"></a>**Proposition 16.6** (Dead ends). A successor that the
heuristic proves a dead end is not generated, and this changes no plan. Hence
only the initial state can be a dead end among the states that a search
handles; if it is, its value 0 is admissible, and the search expands it alone
and ends without a goal.

*Proof.* A dead end has no path to a goal, and therefore no plan passes through
it and dropping it from the successors removes no plan. Each other state that a
search handles is a generated successor, hence not a dead end. A dead end $s$
that is the initial state has $h(s) = 0$, admissible since $h^*(s) = \infty$.
Its successors are dead ends for each heuristic that can return `dead_end`: for
those of the delete relaxation (LM-cut included, which returns `dead_end` only
when $h^{\max}$ does), because the facts reachable in the relaxation from
$o(s)$ are among those reachable from $s$ (the facts of $o(s)$ are those of $s$
or added by $o$, which is applicable in $s$). They are dead ends also for the
abstraction heuristics (the pattern database, merge-and-shrink and the
Cartesian abstractions), because the abstract state of $o(s)$ is reached in the
abstraction from that of $s$ (section 16.6). Hence none of them is generated,
and the search ends after one expansion. $\square$

We check this, in the case `planning`, on a task whose goal no operator
reaches: with $h^{\max}$, the initial state is a dead end, `heuristic` returns
0, and A$^*$ returns `unsolvable` after one expansion.

### The operators with an inverse

<a id="lem-16-7"></a>**Lemma 16.7** (Inverse operators). Let $o$ and $o'$ be
two operators such that (i) $o'$ has an effect on exactly the variables of the
effects of $o$, (ii) each effect $(v, p, q)$ of $o$ has $p \ge 0$, and the
effect of $o'$ on $v$ sets $v$ to $p$, and (iii) each precondition $v = d$ of
$o'$ is either on a variable of an effect $(v, p, q)$ of $o$, with $d = q$, or
a precondition of $o$ on a variable that $o$ does not change. Then, for each
state $s$ in which $o$ is applicable,
$o'$ is applicable in $o(s)$ and $o'(o(s)) = s$.

*Proof.* Let $t = o(s)$. A precondition $v = d$ of $o'$ of the first kind holds
in $t$, since $t_v = q = d$; one of the second kind is a precondition of $o$,
which holds in $s$, on a variable that $o$ does not change, and hence it holds
in $t$. Thus $o'$ is applicable in $t$. It changes the variables of the effects
of $o$ and no other, each to the value $p$ that $o$ required before, i.e., to
$s_v$; the other variables are those of $s$. $\square$

The conditions of Lemma 16.7 are checked by the function `inverse` of
[`src/Planning.cpp:240`][Planning.cpp:240] (with the same number of effects,
each variable of $o$ being found among those of $o'$). The constructor gives
the first 255 operators that have an inverse the codes $0, \ldots, 254$
(`code( o )`) and the others the code `no_op`. It also keeps the list of the
inverses of each code (`undoes( c , o )` is true if $o$ is an inverse of the
operator of code `c`). At a state generated by the operator of code `op`, the
form of `for_each_successor` of `OperatorDomain` then skips the inverses of
that operator, which lead back to the parent; since the costs are not negative,
this skips no cheaper path, as [§2.9](02-best-first.md#sec-2-9) shows for the
parent pruning in general. In the task of Figure 16.1, for instance, `unload-A`
is an inverse of `load-A` and `drive-BA` of `drive-AB`. Along an optimal plan
of four tasks, the case `planning` checks that a state generated by a coded
operator skips its parent and no other successor. Note that `Planning` passes
`no_op` for an operator without an inverse (or beyond the first 255), which the
concept `OperatorDomain` allows, and which only means that no successor is
skipped after it.

### Strong stubborn sets

Many operators of a planning task commute: applied in either order, they lead
to the same state at the same cost, and A$^*$ then generates (and evaluates)
every interleaving of them. The strong stubborn sets of Alkhazraji et al.
[[218]](Z-bibliography.md#ref-218) remove most of these interleavings. A set
$T$ of operators is a *strong stubborn set* of a state $s$ that is not a goal
if (i) it holds all the achievers (the operators with an effect $v := d$) of
a fact $v = d$ of the goal false in $s$, (ii) for each of its operators not
applicable in $s$, it holds all the achievers of one of its preconditions
false in $s$, and (iii) for each of its operators $o$ applicable in $s$, it
holds all the operators that interfere with $o$, i.e., those that set a
variable of a precondition of $o$ to another value, those with a precondition
on a variable that $o$ sets to another value, and those that set a variable
that $o$ sets to another value. A search that, in each state $s$ that is not
a goal, applies only the operators of $T \cap \mathrm{app}(s)$ is still
optimal: Theorem 1 of [[218]](Z-bibliography.md#ref-218) proves it for
A$^*$, and Wehrle and Helmert [[219]](Z-bibliography.md#ref-219) prove that
any optimal search that sees the state space as a black box stays optimal if
the pruning keeps, in each solvable state that is not a goal, the first
operator of some optimal plan with the fewest operators of cost 0 (their
Theorem 1), which a strong stubborn set does even when some costs are 0. The
set depends on the state only, and therefore every search of the library,
serial or parallel, may use it, whichever worker expands the state; the
heuristic, being computed on fewer successors, is not changed.

The skip of the inverses, which the pruned successors keep, does not spoil
this optimality, also when some operators cost 0. Let $u = o(p)$ be a state
generated by $o$ from its parent $p$, and let $o'$ be an inverse of $o$, so
that $o'(u) = p$ by [Lemma 16.7](#lem-16-7). In a search that keeps the
least $g$ of each state reached and acts only on a strictly smaller one
(A$^*$ and its variants, serial or parallel), the successor $p$ skipped at
$u$ would have the value $g(u) + c(o') \ge g(p) + c(o) + c(o') \ge g(p)$,
and it would be a duplicate without effect, as in the proof of
[Proposition 2.16](02-best-first.md#prop-2-16); the pruned search with the
skip thus makes the expansions of the pruned search without it, which is
optimal by Theorem 1 of [[219]](Z-bibliography.md#ref-219). In a search
that keeps no CLOSED, such as IDA$^*$, consider the path from $s_0$ that,
at each state $u$, applies an operator kept by the set that is the first of
an optimal plan $\pi_u$ from $u$ with the fewest operators of cost 0, say
$z(u)$ of them; it is an optimal plan, and the last iteration follows it.
Suppose that its step $o_1$ at $u = o(p)$ is an inverse of the step $o$
before it, so that $\pi_p = o\,\pi_u$ and $\pi_u = o_1 \pi'$ with $o_1(u) =
p$. Then $h^*(p) = c(o) + c(o_1) + h^*(p)$, whence $c(o) = c(o_1) = 0$; the
rest of $\pi_p$ is an optimal plan from $u$, and $\pi'$ one from $p$, so
that $z(u) \le z(p) - 1$ and $z(p) \le z(u) - 1$, which is absurd. Hence
the path takes no skipped operator. Of course, with positive costs both
arguments reduce to the fact that an optimal plan never comes back to a
state; with costs 0 an optimal plan may contain the loop $o\,o'$, and it is
the fewest operators of cost 0 of the plans that the sets keep which
excludes it. The case `planning` checks A$^*$ and IDA$^*$ with the stubborn
sets, with the blind heuristic and LM-cut, on a task whose optimal plan
flips a variable twice by inverse operators of cost 0.

`PlanningBase::stubborn( x , out )`, in
[`src/Planning.cpp:611`][Planning.cpp:611], computes the set from the facts
rather than from the operators, as Röger et al. do
[[220]](Z-bibliography.md#ref-220) (their Algorithm 2): the constructor
lists the achievers and the dependers (the operators with the fact as a
precondition) of each fact, and an operator added to the set asks for the
achievers or the dependers of some facts, each fact being served at most
once. For an operator not applicable in $x$, these are the achievers of its
first false precondition (in the order of the variables), unless the
achievers of another false one have already been asked for, which costs
nothing and gives smaller sets (the quick skip of
[[220]](Z-bibliography.md#ref-220)); for an applicable one, they are the
achievers of the other values of the variables of its preconditions, and the
achievers and the dependers of the other values of the variables of its
effects, i.e., exactly the operators that interfere with it. The fact of the
goal is the false one of the first variable, since a static order of the
variables is much better than a random or a dynamic one (section 5 of
[[219]](Z-bibliography.md#ref-219)). The time per state is thus $O(|A| (p
d + 1))$, $p$ being the largest number of preconditions and effects of an
operator and $d$ the largest domain, and `stubborn` returns false, filling
nothing, in a goal state. The searches apply the sets through the generic
interface of the successor pruning ([§1.5](01-introduction.md#sec-1-5);
since the next release): `Planning` is a `PruningDomain`, whose `pruning()`
is the object `PlanningBase::StubbornSets` (the achievers, the dependers
and the switch-off, shared by the copies of the domain), `nullptr` when
`stubborn_sets` is off, whose operators are their indices
(`operator_type` is `std::uint32_t`), whose `applicable_operators( s , v
)` lists those of the successor generator, and whose
`for_each_successor_of( s , op , ops , f )` applies the operators of
`ops`, still skipping the inverses of the operator that generated the
state and giving the canonical successors when the symmetries are on. The
`select( d , s , app , out )` of the object computes the set from the
facts on the values of $s$ (`stubborn_set`), and `for_each_child` and
`for_each_deferred_child` call it at each expansion and then
`for_each_successor_of` on `out`; it asks the view `app` for the
applicable operators only to count them for the switch-off, so that the
successor generator runs once per expansion while the switch-off counts
and not at all afterwards (`stubborn( x , out )`, called outside a search,
counts them by the generator itself); the successors that the domain gives by
itself (`for_each_successor` and `for_each_successor_state`) are all of
them, which `path_cost()` and `plan()` read. The expansions are those of
the earlier versions, in which the domain pruned its own successors.

Since on some domains the sets keep almost all the applicable operators, and
their cost is then pure overhead, the pruning is given up for the rest of the
search when, after the first `stubborn_after` states, the operators kept are
at least $1 - $ `stubborn_min_pruned` of those applicable, summed over the
states (more than that with `stubborn_strict`), a state with no applicable
operator not being counted; this rule, with 1000 states and 20%, is the one
of the planners that use stubborn sets (section 6 of
[[220]](Z-bibliography.md#ref-220)). The counters are relaxed atomics shared by
the copies of the domain, and hence by all the workers of a parallel search, so
that the moment of the decision (and the expansions of a parallel search)
depends on the interleaving of the workers; `stubborn_stats()` gives them (the
states, the operators applicable and kept, and whether the pruning has been
given up), and are those of the search alone, since `path_cost()` does not ask
the pruning. The switch-off is a `PruningSwitchOff` held by the pruning object,
not by the search, and it only ever turns the pruning off; a search that sees
some states pruned and the others not stays optimal, since each pruned
expansion keeps on its own the first operator of a strongly optimal plan from
its state. On the 25 tasks of [`data/planning`][planning] on which A$^*$ with
LM-cut expands at most a few thousand states, the case `planning` checks that
A$^*$ with the stubborn sets, kept throughout, finds the optimal cost, with
fewer expansions than without in all (on the tasks of blocks, where the sets
keep almost every operator, only the order of the successors changes, and with
it the ties at the optimal $f$, so that a task may expand one or two states
more, while on some tasks of logistics the expansions drop by more than two
thirds); it checks the optimal cost with the switch-off as well, that a pruning
ratio of 1 gives up the pruning after 10 states, and, in `planning-thread`,
HDA$^*$ with the distribution H and the stubborn sets on four tasks.

### Symmetries and orbit space search

A task may also have states that are the same up to a renaming of its
objects, e.g., the balls of gripper, which are interchangeable, and A$^*$
then expands each of them. A `PlanningSymmetry` $\sigma$ maps the facts of a
variable onto those of a variable (the fact $v = d$ onto $\mathrm{var}[v] =
\mathrm{val}[v][d]$), and it is a *structural symmetry* of the task, as
Shleyfman et al. define it [[228]](Z-bibliography.md#ref-228), if it maps
each variable onto one of the same range, the goal onto itself and each
operator onto an operator of the same cost whose preconditions and effects
are the images of its own; the initial state need not be mapped onto
itself. Since then $\sigma$ maps the plans of a state onto plans of
$\sigma(s)$ of the same cost, the two states have the same $h^*$, and a
search may keep one state per orbit of the group generated by the
symmetries. `is_symmetry( g )` checks these conditions on the task, at a
cost of $O(|A| \log |A|)$ (the operators and their images are compared as
sorted multisets of their cost, preconditions and effects), and the
constructor applies it to every generator, so that a wrong generator cannot
make the search unsound.

Unless they are given, the generators are found by `find_symmetries( task
)` as Shleyfman et al. do, i.e., as the automorphisms of the *problem
description graph* of the task, which bliss
[[230]](Z-bibliography.md#ref-230) computes. The graph has a vertex for
each variable and one for each of its facts, joined to it, the facts of the
goal in a color of their own; a vertex for each operator, in a color for
each of its costs; and, for each precondition and each effect of an
operator, a vertex of the color of its kind joined to the operator and to
the fact. An automorphism of the graph maps then the variables onto
variables of the same range, the goal onto itself and the operators onto
operators of the same cost with the images of their preconditions and
effects, and its restriction to the facts is a structural symmetry; those
that only exchange operators with the same preconditions, effects and cost
are the identity on the facts, and the constructor drops them. bliss is
built with PBeFS when the CMake option `PBEFS_WITH_BLISS` is on (the
default): its sources are taken from `BLISS_ROOT`, or else the release 0.77
is downloaded and checked against its SHA-256, and they are compiled into
the library, of which bliss is then a part, under its LGPL-3.0 license as
PBeFS; the makefiles compile them if they are in `BLISS_ROOT`.

The representative of the orbit of $x$ is the canonical state of Pochter et
al. [[226]](Z-bibliography.md#ref-226): `canonical( x , p )` applies the
generators to the values $x$ and keeps the image whenever it is
lexicographically smaller, until no generator gives a smaller one (if `p`
is given, it composes into it the symmetry that maps the old values onto the
new ones). Two states with the same canonical state are in the same orbit,
while two states of one orbit may end in different local minima, which costs
pruning and not correctness. With the symmetries, `initial_state()` is the
canonical initial state, and the form of `for_each_successor` of
`OperatorDomain` gives, for each operator $o$ applicable in the canonical
state $s$, the canonical state of $o(s)$, with the code of $o$ only if
$o(s)$ is canonical itself (otherwise the inverse of $o$ does not lead back
to $s$, and the code is `no_op`). This is the orbit space search of
Domshlak, Katz and Shleyfman, whose correctness Wehrle et al.
[[229]](Z-bibliography.md#ref-229) prove (their Theorem 1) together with that
of any strongly safe pruning of the successors, the stubborn sets of this
section among them; therefore the two options combine, the stubborn set
being that of the canonical state expanded. The heuristic is computed on the
canonical state, and the search stays optimal under the following condition.

<a id="prop-16-8"></a>**Proposition 16.8** (Heuristics on the orbits).
Let $h$ be admissible on a set $R$ of states, i.e., $h(s) \le h^*(s)$ for every
$s \in R$. If $R$ contains the canonical state of every state reachable from
the initial state, then A$^*$ with reopening on the canonical states, with $h$
computed on them, finds an optimal plan. This holds if $R$ is the set of all
states (as for blind, $h^{\max}$, LM-cut, the pattern database, the Cartesian
abstractions and merge-and-shrink with `prune_unreachable` false), or if $h$ is
invariant under the group ($h(\sigma(s)) = h(s)$), and then admissible on the
reachable states is enough; it may fail for a heuristic admissible only on the
states reachable from the initial state.

*Proof.* Let $s$ be reachable and $c = \sigma(s)$ its canonical state, $\sigma$
in the group. Since $\sigma$ maps the plans of $s$ onto plans of $c$ of the
same cost and $\sigma^{-1}$ maps them back, $h^*(c) = h^*(s)$, and by
assumption $h(c) \le h^*(c)$. The distance from $c$ to a goal in the graph of
the canonical states equals $h^*(c)$ (Theorem 1 of Wehrle et al.
[[229]](Z-bibliography.md#ref-229)), hence $h$ is admissible on that graph,
and A$^*$ with reopening is optimal with an admissible heuristic. If $h$ is
invariant and admissible on the reachable states, $h(c) = h(s) \le h^*(s) =
h^*(c)$. $\square$

The symmetries need not fix the initial state $s_0$, and the canonical state
$\sigma(s)$ of a reachable state is reachable from $\sigma(s_0)$ but not
necessarily from $s_0$, as the canonical initial state itself shows. An
abstraction that drops the abstract states not reachable from the abstract
initial state is admissible only on the reachable states (Theorem 16.18), and
may return `dead_end` on a canonical state from which a goal is reachable; the
search then drops a successor on an optimal path, or every one. Hence, with the
symmetries, the constructor of the domain builds merge-and-shrink with
`prune_unreachable` false, and the other heuristics of the library are
admissible on every state (their values depend on the state alone, and the
pattern database and the Cartesian abstractions compute the distances of all
their abstract states). The value of a heuristic that is not invariant is not
consistent on the graph of the canonical states in general, which costs
reopenings, and searches that never reopen a node lose optimality with it.
Hence, with the symmetries, `consistent_heuristic()` is true only for blind
and $h^{\max}$, which a structural symmetry maps onto themselves (the facts,
the operators and their costs are mapped onto facts, operators and costs
of the same values, and so are the fixpoint equations of Definition 16.9),
and not for the abstractions, which depend on the variables they take (a
pattern that holds one ball of gripper and not the others gives two
different values to two states that differ by the exchange of two balls),
nor for merge-and-shrink without pruning, whose linear merge order is not
mapped onto itself; then the searches that would drop the duplicates
reopen them ([§1.5](01-introduction.md#sec-1-5)). Without the symmetries it
is true for every heuristic, so that `drop_duplicates` behaves as before;
we remark that, with an admissible heuristic that is not consistent, such
as LM-cut, the duplicate dropping need not keep the bound $w C^*$
([Chapter 6](06-bounded-suboptimal.md#ch-6)). With the weight 1, the
other searches of the library that run on this domain lose nothing: those
with a closed list reopen a node reached by a cheaper path (A$^*$ and its
parallel versions, `IDDAStar`), those without one (IDA$^*$ and its kin)
need only admissibility, and those that cannot reopen a node (`DDDAStar`
and the forward searches of `PEMSearch`) throw `std::logic_error` on an
inconsistent edge; Safe PBNF and PSDD refuse the symmetries. LM-cut is not
invariant under the symmetries with its deterministic tie-breaking (Theorem
12 of [[228]](Z-bibliography.md#ref-228)), so that its value, and with it
the expansions, may depend on the canonicalization. An
`external` heuristic has to be admissible on every state, or invariant.

The plan is rebuilt by the trace-forward of Domshlak et al.
[[227]](Z-bibliography.md#ref-227): `plan( path )` keeps the real state $r$
(initially the initial state) and a symmetry $\pi$ with $\pi(r) =
\mathrm{path}[i]$, finds the cheapest operator $o'$ of $\mathrm{path}[i]$ whose
canonical state is $\mathrm{path}[i + 1]$, together with the symmetry $\rho$ of
that canonicalization, sets the next real state to $\pi^{-1}(o'(
\mathrm{path}[i]))$, names the cheapest operator from $r$ to it, and goes on
with $\rho \circ \pi$. The graph of the nblocks does not hold on the orbits,
since the canonical successor of a state need not lie in a successor of its
nblock, and Safe PBNF and PSDD rely on it; hence `for_each_nblock_successor()`
throws `std::invalid_argument` with the symmetries, while the abstract state of
AHDA$^*$, the features of Zobrist hashing and the perfect hash of
`Planning< 1 >` stay valid, being functions of the state. On gripper-01, with the four
generators that swap two consecutive balls and the two grippers, the case
`planning` checks that A$^*$ with LM-cut finds the optimal cost with 16
expansions instead of 103, and a plan of the real task of that cost, alone,
with the lazy heuristic and with the stubborn sets, and that a map that is not
a symmetry and the graph of the nblocks are refused; it also checks that bliss
finds four generators, with which the search makes the same 16 expansions,
while `planning-thread` checks the plan of HDA$^*$ with the distribution H on
the orbits of the same task.

The greedy canonical state may leave many states in one orbit when the group
is large: the balls of gripper, or the sandwiches and the trays of childsnack,
generate the symmetric groups of the objects, of order $k!$, whose orbits the
descent along the generators splits among its local minima. For such groups
the option `blocks` (since the next release) gives an exact representative.
An `ObjectBlock`, declared in
[`include/PBeFS/astar/ObjectBlocks.h`][ObjectBlocks.h] as follows,

```cpp
--8<-- "snippets/object-blocks-sig.cpp"
```

describes $k$ interchangeable objects: `rows[ o ]` holds the variables of the
object $o$ (as many for every object, with equal ranges place by place), and
each reference `Ref` is a variable whose value `val[ o ]` names $o$. A
permutation $\pi$ of the objects of a block moves the row of $o$ to the place
of the row of $\pi(o)$ and renames the value `val[ o ]` of each reference as
the value that names $\pi(o)$, and the group $H$ of the blocks is the product
of their symmetric groups. In the encoding SAS+ of gripper, the variable of the
position of a ball is the row of the ball, and the variable of a gripper is
both the row of the gripper and a reference to the balls, whose values
`carry(ball, gripper)` name them; hence the exchange of two balls moves two
variables and renames two values of each gripper, while the exchange of the
grippers moves their two variables only.

The class `ObjectBlocks` asks that the blocks form a forest: each variable
lies in at most one row, each row holds at most one reference variable (in
the same place of every row of its block, with the same references), and the
graph with an arc from a block to each block that its rows reference is
acyclic; its constructor throws `std::invalid_argument` otherwise. A state
then points each object to at most one object of another block, and each
reference variable out of the rows to at most one object, i.e., it is a
forest whose nodes are the objects, and `canonical( x , perm )` computes the
canonical form of trees of Aho, Hopcroft and Ullman
[[232]](Z-bibliography.md#ref-232): from the blocks that no block references
to those that reference none, the signature of an object is its row with the
reference erased (the block referenced kept), followed by the sorted pairs of
the block and the signature of each object that points to it and by the
reference variables out of the rows that point to it; then, from the blocks
that reference none back, the objects of each block are sorted by their
signature and by the new place of the object they point to, the rows are
moved to their new places and the values of the references renamed, and
`perm` receives the permutation of each block. With $n$ variables and the
block $b$ of $k_b$ rows of $w_b$ variables, this costs $O(n + \sum_b k_b w_b
\log k_b)$, against $O(|\mathrm{gens}|\, n)$ for each pass of the greedy
descent, which is repeated after each improvement; the scratch vectors are
`thread_local`, so that the function is safe from several threads at once.
The canonical state is exact, i.e., two states have the same canonical state
if and only if one is the image of the other under $H$: the result is an
image of the state, and the signatures and the order are functions of its
orbit, since two objects of one block with the same signature that point to
the same object have isomorphic subtrees, whose exchange leaves the result
as it is. The forest cannot be dropped: with two references in a row a state
is a general graph, three objects that reference each other in a cycle defeat
any sort, and the canonical state would need the canonical labelling of a
graph; such tasks keep the generators.

The domain checks with `is_symmetry` the exchange of every two adjacent
objects of each block, which generate $H$, and throws `std::invalid_argument`
if one is not a symmetry. With blocks and generators together, the canonical
state of $x$ is $B(x)$, $B$ being that of the blocks, then $B(g(x))$ while a
generator $g$ gives one lexicographically smaller, and the generators that
lie in $H$ are dropped (`ObjectBlocks::contains`, while
`ObjectBlocks::permutation` gives the map of the facts of a permutation of
the objects); the result is constant on every orbit of $H$, and an orbit of
the group $G$ generated by both has at most $[G : H]$ canonical states,
against no bound for the descent alone. Without blocks the canonical state is
that of the descent alone, computed as before. The rest of this section holds
as it is: the searches see canonical states only, the trace-forward composes
the permutations of the blocks, HDA$^*$ finds the owner of a canonical state,
the stubborn sets and the lazy heuristic combine with them, and Safe PBNF and
PSDD refuse them. We remark that a sort moves every row between the old and
the new place of the object changed, so that the incremental key of Zobrist
hashing and any incremental evaluation see more changes than one operator
makes.

`find_object_blocks( task )` finds the blocks from the names of the values,
the atoms `Atom p(a, b)` of the translators: two objects are in one class if
the renaming that exchanges them in the names maps the variables onto
variables and is a structural symmetry, which is an equivalence since $(a\,c)
= (a\,b)(b\,c)(a\,b)$; the row of an object holds the variables that its
exchange with another object of the class moves and whose values name it,
and the references of the class are the variables that the exchange does not
move but whose values it renames. A class becomes a block if the exchanges
of its objects are the permutations of the block, and if the block keeps the
blocks taken before it a forest. The case `planning-blocks` checks on
gripper-01 that `find_object_blocks` finds the 4 balls and the 2 grippers,
and, on all the reachable states, that the canonical state of a state is
that of its image under each exchange of two adjacent objects and the image
of the state under the permutation returned, and that there are as many
canonical states as orbits, counted by union-find over the exchanges (256
reachable states, 24 orbits). On gripper-01 to gripper-04, with LM-cut, it
checks the optimal cost and a plan of the real task, alone, with the lazy
heuristic and with the stubborn sets, with fewer expansions than without the
symmetries, and prints them with those of the exchanges as generators of the
descent: 15, 27, 39 and 51 expansions with the blocks, 16, 28, 40 and 52 with
the generators, 103, 1346, 10557 and 66208 without symmetries. It checks that
the generators within $H$ are dropped (bliss gives none outside $H$ on
gripper-01); on a task like childsnack written in the test (4 sandwiches, 2
trays, 2 tables with 2 children each, of optimal cost $3 \cdot 4 + 2$),
blind, that the blocks expand fewer states than the exchanges as generators,
and these fewer than no symmetry (559, 574 and 17189); and the
refusals of a block whose objects are not interchangeable, of a row with two
references and of references in a cycle. The case `planning-thread` checks
the plan of HDA$^*$ with the distribution H on the orbits of the blocks of
gripper-01.

## 16.4 The delete relaxation: $h^{\max}$, $h^{\rm add}$ and $h^{\rm FF}$ {#sec-16-4}

One obtains the *delete relaxation* of a task by ignoring the delete lists of
its STRIPS view: a relaxed state is a set of propositions that only grows, and
a relaxed plan from $s$ is a sequence of operators, each with its preconditions
among the facts of $s$ or those added before, whose additions cover the goal.
Since a plan is a relaxed plan (by Lemma 16.3, the facts of the states of a
plan are among those of the relaxed states), the cost $h^+(s)$ of an optimal
relaxed plan is an admissible heuristic; however, it is NP-hard to compute, and
the heuristics of this section approximate it.

<a id="def-16-9"></a>**Definition 16.9** (The heuristics of the relaxation).
For a state $s$, let $h_s(q) = 0$ for the facts $q \in F(s)$ and, for the other
facts,
$$h_s(q) = \min_{o : q \in \mathrm{add}(o)} \Bigl( c(o) + \bigoplus_{r \in
\mathrm{pre}(o)} h_s(r) \Bigr),$$
the minimum of the empty set being $\infty$ and $\bigoplus$ being the maximum
for $h^{\max}$ and the sum for $h^{\rm add}$ (the empty aggregate being 0).
Then $h^{\max}(s) = \max_{g \in G} h_s(g)$ and $h^{\rm add}(s) = \sum_{g \in G}
h_s(g)$, both $\infty$ (a dead end) if a goal fact has $h_s(g) = \infty$. For
$h^{\rm FF}$, each fact $q \notin F(s)$ of finite $h_s(q)$ under $h^{\rm add}$
has a *best supporter*, the operator that attains the minimum; the relaxed plan
is traced back from the goal facts through the best supporters and their
preconditions, and $h^{\rm FF}(s)$ is the sum of the costs of its operators,
each counted once.

In the library, the class `RelaxedHeuristic` computes the three:

```cpp
--8<-- "snippets/planning-sig-relaxed.cpp"
```

Its constructor splits each operator into its *unary operators*
$\mathrm{pre}(o) \to q$, one for each $q \in \mathrm{add}(o)$, and indexes them
by their preconditions. Then `operator()( s )`
([`src/SASHeuristics.cpp:158`][SASHeuristics.cpp:158]) evaluates the values
`s`, one per variable, by the generalized Dijkstra algorithm of Bonet and
Geffner [[135]](Z-bibliography.md#ref-135), which we transcribe in the
following procedure (the header has no pseudocode of it).

**Algorithm 16.2** (The heuristics of the relaxation).

```text
 1  procedure RELAXED(s)
 2     h(q) ← ∞ and best(q) ← nil for each fact q
 3     for each q ∈ F(s) do h(q) ← 0;  push (0, q)
 4     for each unary operator u: ∅ → q do relax q to c(u) by u
 5     for each unary operator u do left(u) ← |pre(u)|;  agg(u) ← 0
 6     while a goal fact is unsettled and the queue is not empty do
 7        (k, q) ← the pair of least k, removed;  if q is settled then continue
 8        settle q
 9        for each unary operator u with q ∈ pre(u) do
10           agg(u) ← agg(u) + k   (h^add, h^FF)   or   max(agg(u), k)   (h^max)
11           left(u) ← left(u) − 1
12           if left(u) = 0 then relax eff(u) to agg(u) + c(u) by u
13     if h(g) = ∞ for a goal fact g then return dead_end
14     if h^max then return max over g ∈ G of h(g)
15     if h^add then return Σ over g ∈ G of h(g)
16     trace back from G through best(·) and the preconditions, each operator once
17     return the sum of the costs of the operators traced
```

where "relax $q$ to $k$ by $u$" sets $h(q) \leftarrow k$ and $\mathrm{best}(q)
\leftarrow u$ and pushes $(k, q)$ if $k < h(q)$. Line 6 stops as soon as all
the goal facts are settled, which is correct since the values of the settled
facts do not change afterwards. All the vectors of the computation are
`thread_local`, and therefore several workers may evaluate the heuristic at
once.

<a id="thm-16-10"></a>**Theorem 16.10** ($h^{\max}$ is admissible and
consistent). Algorithm 16.2 computes the values $h_s$ of Definition 16.9, and
for each state $s$ and each operator $o$ applicable in $s$,
$$h^{\max}(s) \le h^*(s), \qquad h^{\max}(s) \le c(o) + h^{\max}(o(s)),$$
with $h^{\max}(s) = 0$ if $s$ satisfies the goal.

*Proof.* The aggregation (maximum or sum of nonnegative values) is monotone and
not smaller than each of its arguments, and the costs are nonnegative. Hence
the generalized Dijkstra algorithm settles the facts in the order of their
values and computes the least fixpoint of the equations of Definition 16.9, as
Dijkstra's algorithm does for a sum of one argument
[[135]](Z-bibliography.md#ref-135). For the admissibility, let $\pi = o_1,
\ldots, o_k$ be a relaxed plan from $s$, $C_i$ the cost of its prefix $o_1,
\ldots, o_i$, and $C_0 = 0$. We show by induction on $i$ that each fact $q$
added by $o_i$ has $h_s(q) \le C_i$, and that each fact of $s$ has $h_s(q) =
0 = C_0$: the preconditions of $o_i$ are facts of $s$ or added by some $o_j$
with $j < i$, whence $h_s(r) \le C_{i-1}$ for each of them, and $h_s(q) \le
c(o_i) + \max_r h_s(r) \le c(o_i) + C_{i-1} = C_i$. A plan is a relaxed plan,
and its goal facts are facts of $s$ or added by some operator of it, whence
$h^{\max}(s) \le C_k$, the cost of the plan. For the consistency, let $t =
o(s)$, and let us show $h_s(q) \le c(o) + h_t(q)$ for each fact $q$, by
induction on the order in which the algorithm settles the facts in $t$. If $q
\in F(t)$, either $q \in F(s)$ and $h_s(q) = 0$, or $q \in \mathrm{add}(o)$ and
$h_s(q) \le c(o) + \max_{r \in \mathrm{pre}(o)} h_s(r) = c(o)$, since the
preconditions of $o$ hold in $s$. Otherwise $h_t(q) = c(o') + \max_r h_t(r)$
for an operator $o'$ whose preconditions $r$ are settled before $q$, and
$$h_s(q) \le c(o') + \max_r h_s(r) \le c(o') + \max_r (c(o) + h_t(r)) = c(o) +
h_t(q).$$
Taking the maximum over the goal facts gives the consistency, and the value at
a goal state is the maximum of zeros. $\square$

<a id="prop-16-11"></a>**Proposition 16.11** (The inadmissible heuristics). The
heuristics $h^{\rm add}$ and $h^{\rm FF}$ and the count of the unsatisfied goal
facts are not admissible.

*Proof.* Let the goal be $\{g_1, g_2\}$ and let the state $s$ hold neither. If
a single operator of cost 1 adds both, the optimal cost is 1, while $h^{\rm
add}(s) = 2$ and the goal count is 2. For $h^{\rm FF}$, let the operators be
$o_1$, of cost 3, adding both, and $o_2$ and $o_3$, adding $g_1$ and $g_2$
respectively, of cost 2 each, all without preconditions: the best supporters of
$g_1$ and $g_2$ are $o_2$ and $o_3$, and $h^{\rm FF}(s) = 4 > 3 = h^*(s)$.
$\square$

It is worth noting that $h^{\rm FF}$ is the cost of a relaxed plan, and hence
at least $h^+(s)$, although the plan traced is not necessarily an optimal
relaxed one. The three inadmissible heuristics serve the bounded-suboptimal
searches of [Chapter 6](06-bounded-suboptimal.md#ch-6) and the greedy searches
of [§2.12](02-best-first.md#sec-2-12); on the tasks of the data, the case
`planning` checks that A$^*$ with each of them returns a valid plan, not
cheaper than the optimum.

## 16.5 The landmark-cut heuristic {#sec-16-5}

A *disjunctive action landmark* of a state $s$ is a set $L$ of operators such
that each plan from $s$ contains an operator of $L$. The landmark-cut heuristic
(LM-cut) of Helmert and Domshlak [[136]](Z-bibliography.md#ref-136) finds
landmarks one after the other in the delete relaxation, and it lowers the costs
in such a way that their contributions add up admissibly. In the library it is
the class `LMCut`:

```cpp
--8<-- "snippets/planning-sig-lmcut.cpp"
```

Its constructor adds to the STRIPS view a fact $\top$ that always holds, given
as a precondition to the operators that have none, and a fact $G^\star$ added
by a *goal operator* of cost 0 whose preconditions are the goal facts; thus the
goal is the single fact $G^\star$, and each operator has a precondition. Each
evaluation ([`src/SASHeuristics.cpp:296`][SASHeuristics.cpp:296]) runs, on a
copy $c'$ of the costs, the rounds that the header describes and that we
transcribe in the following procedure.

**Algorithm 16.3** (LM-cut).

```text
 1  procedure LMCUT(s)
 2     c'(o) ← c(o) for each operator o;  h ← 0
 3     loop
 4        compute h^max(q) for each fact q from F(s) ∪ {TOP}, with the costs c'
 5        if h^max(G*) = ∞ then return dead_end
 6        if h^max(G*) = 0 then return h
 7        pcf(o) ← a precondition of o of largest h^max, for each o reached
 8        N* ← the goal zone: the facts from which G* is reached backwards by the arcs
               pcf(o) → q, q ∈ add(o), of the operators with c'(o) = 0
 9        N₀ ← the facts reached from F(s) ∪ {TOP} by the arcs pcf(o) → q
               with q ∉ N*
10        L ← the operators o with pcf(o) ∈ N₀ that add a fact of N*  ▷ the cut
11        m ← min over o ∈ L of c'(o);  h ← h + m
12        c'(o) ← c'(o) − m for each o ∈ L
```

In the pseudocode, `TOP` stands for $\top$, `N₀` for $N^0$ and `N*` for $N^*$.
The arcs $\mathrm{pcf}(o) \to q$ form the *justification graph*, in which each
operator is reduced to its most costly precondition (among the largest ones,
the code takes, when line 8 needs the choice of an operator that adds a fact
of $N^*$, one already in $N^*$, else one that no operator of cost $c' = 0$
adds, else the last in the order of the sorted preconditions, and elsewhere the
last; this is the goal zone and border detection of Lauer and Fickert
[[217]](Z-bibliography.md#ref-217), which keeps $N^*$ and the cuts small: on the
task 3 of depot it takes A$^*$ from 61706 expansions with the first of the
largest ones to 9025, and on the tasks 9 and 10 of logistics to the expansions
of A$^*$ with LM-cut in Fast Downward), and $h^{\max}$
of a fact is then the cost of a shortest path in that graph. [Figure
16.2](#fig-16-2) shows the first round on the task of Figure 16.1.

![Figure 16.2. The first round of LM-cut on the initial state of the task of
Figure 16.1: the facts with their $h^{\max}$, the arcs of the justification
graph from the precondition chosen by $\mathrm{pcf}$ to each fact added,
labeled by the operator and its cost, the goal zone $N^*$ (right) and the
facts $N^0$ reached from the state without entering it (left); the cut is
the single operator `unload-B`, in the accent color. The next rounds cut
`load-A` and `drive-AB`, and the heuristic is $3 = h^*$.
](../figures/planning-lmcut.svg){#fig-16-2}

<a id="lem-16-12"></a>**Lemma 16.12** (The cut is a landmark). In a round with
$0 < h^{\max}(G^\star) < \infty$, each relaxed plan from $s$, and hence each
plan, contains an operator of $L$, and $m > 0$.

*Proof.* The facts of $F(s) \cup \{\top\}$ have $h^{\max} = 0$; if one of them
were in $N^*$, the arcs of cost 0 from it to $G^\star$, each from the most
costly precondition of its operator, would give $h^{\max}(G^\star) = 0$. Hence
$F(s) \cup \{\top\} \subseteq N^0$. Let $\pi$ be a relaxed plan from $s$ (with
the goal operator at its end), and let $o$ be its first operator that adds a
fact of $N^*$, which exists since $G^\star \in N^*$. We show that each fact
reached by $\pi$ before $o$ is in $N^0$. By induction, an operator $o'$ of
$\pi$ before $o$ has its preconditions among the facts reached before it, which
are in $N^0$, in particular $\mathrm{pcf}(o')$. Its added facts are not in
$N^*$ by the choice of $o$, and they are reached from $\mathrm{pcf}(o')$ by an
arc of the justification graph, whence they are in $N^0$. Then $\mathrm{pcf}(o)
\in N^0$, and $o$ adds a fact of $N^*$, i.e., $o \in L$. Finally, an operator
$o \in L$ with $c'(o) = 0$ would put $\mathrm{pcf}(o)$ in $N^*$ by line 8,
whereas $\mathrm{pcf}(o) \in N^0$ and $N^0 \cap N^* = \emptyset$; hence $m >
0$. $\square$

In fact, the code throws `std::logic_error` if a cut is empty or has $m \le 0$
([`src/SASHeuristics.cpp:474`][SASHeuristics.cpp:474]), which cannot happen by
Lemma 16.12.

<a id="thm-16-13"></a>**Theorem 16.13** (LM-cut is admissible). LM-cut ends
after finitely many rounds with integer costs, and its value is at most
$h^*(s)$; it returns `dead_end` only if $s$ is a dead end of the relaxation,
and hence of the task.

*Proof.* Each round lowers by $m \ge 1$ the costs of the operators of a
nonempty cut and keeps them nonnegative, whence the sum of the costs decreases
by at least 1, and there are finitely many rounds. Let $L_1, \ldots, L_r$ be
the cuts and $m_1, \ldots, m_r$ their values, and let $\pi$ be a plan from $s$.
In the round $i$, $L_i$ is a landmark by Lemma 16.12, and $\pi$ contains an
operator of $L_i$. The final costs $c'$ are nonnegative and $c(o) = c'(o) +
\sum_{i : o \in L_i} m_i$; hence
$$c(\pi) = \sum_{o \in \pi} c(o) \ge \sum_{o \in \pi} \sum_{i : o \in L_i} m_i
\ge \sum_{i=1}^{r} m_i = h,$$
since each $L_i$ meets $\pi$ (an operator repeated in $\pi$ is counted as many
times, which only adds). Finally, `dead_end` is returned when
$h^{\max}(G^\star) = \infty$ in the first round, i.e., when the goal is not
reachable in the relaxation, which a plan would contradict. $\square$

Helmert and Domshlak also prove that LM-cut dominates $h^{\max}$
([[136]](Z-bibliography.md#ref-136); we have not reproduced the proof), and the
case `planning` checks $h^{\max} \le$ LM-cut along an optimal plan of four
tasks. We do not claim that LM-cut is consistent; A$^*$ remains optimal with
it, since it reopens a closed state reached by a cheaper path
([§2.7](02-best-first.md#sec-2-7)). Each round costs a computation of
$h^{\max}$, i.e., a Dijkstra search over the facts in $O((|F| + U) \log |F|)$
time for $|F|$ facts and $U$ arcs of the operators. The number of the rounds is
usually small, but we know no bound on it better than the sum of the costs. Only
the first round runs the whole search, however: line 12 only lowers costs, so
that $h^{\max}$ can only decrease, and the code settles again only the facts
whose value decreases, starting from the facts added by the operators of the
cut, and recomputes the precondition chosen for an operator only when its own
value decreases. With integer costs $c \le C$ and $C |F|$ at most $2^{18}$, the
queue of the search is a bucket queue indexed by the value, which removes the
logarithm; the operators, their preconditions and their added facts are stored
in compressed arrays, one per relation.

## 16.6 Abstraction heuristics {#sec-16-6}

An *abstraction* of a task maps its states onto the states of a smaller
transition system in a way that preserves the paths. The distances in the
abstract system are then an admissible and consistent heuristic ([Chapter
5](05-heuristics.md#ch-5) gives the pattern databases of the permutation
puzzles, which are built on the same principle).

<a id="def-16-14"></a>**Definition 16.14** (Abstraction). An abstraction is a
map $\alpha$ from the states of the task to the states of a transition system
$\mathcal{T}$, with transitions labeled by the operators and abstract goal
states, such that (i) for each state $s$ and operator $o$ applicable in $s$,
either $\alpha(o(s)) = \alpha(s)$ or $\mathcal{T}$ has a transition
$(\alpha(s), o, \alpha(o(s)))$, of cost $c(o)$, and (ii) $\alpha$ maps the goal
states to abstract goal states. The heuristic of $\alpha$ is $h^\alpha(s) =
d_{\mathcal{T}}(\alpha(s))$, the distance in $\mathcal{T}$ from $\alpha(s)$ to
an abstract goal state.

<a id="lem-16-15"></a>**Lemma 16.15** (Abstraction heuristics). The heuristic
of an abstraction is admissible and consistent, and it is $\infty$ only on dead
ends.

*Proof.* By (i), a path from $s$ to a goal of cost $C$ is mapped onto an
abstract path from $\alpha(s)$ of cost at most $C$ (the self-loops dropped),
which ends at an abstract goal by (ii); whence $h^\alpha(s) \le h^*(s)$, and
$h^\alpha(s) = \infty$ implies that $s$ has no path to a goal. For an operator
$o$ applicable in $s$, either $\alpha(o(s)) = \alpha(s)$ and the two values are
equal, or the transition of (i) gives $d_{\mathcal{T}}(\alpha(s)) \le c(o) +
d_{\mathcal{T}}(\alpha(o(s)))$. $\square$

### Pattern databases

The *projection* onto a set $P$ of variables (the *pattern*) maps a state onto
its values on $P$; the abstract system has the partial states on $P$, the
transitions of the operators restricted to $P$ and the goal restricted to $P$,
and it satisfies Definition 16.14. The class `SASPatternDatabase`
([`src/SASHeuristics.cpp:505`][SASHeuristics.cpp:505]) stores the distances of
all its abstract states:

```cpp
--8<-- "snippets/planning-sig-pdb.cpp"
```

Its constructor sorts the pattern and numbers the abstract state of the values
$s$ by $\sum_{v \in P} s_v m_v$, where $m_v$ is the product of the ranges of
the variables of $P$ before $v$ (in the order of the sorted pattern), and it
throws `std::invalid_argument` if a variable is out of range or if the abstract
space exceeds $2^{40}$ states. It keeps the operators that change a variable of
$P$, restricted to $P$, and runs Dijkstra's algorithm backward from all the
abstract goal states. An abstract operator is regressed through a state $j$ if
$j$ has the values of its effects. The predecessor has the values required
before by its preconditions on $P$ (a prevail condition must hold in $j$ as
well) and the other values of $j$, each variable of an effect with no value
before ranging over all its values. Abstract states that reach no abstract goal
keep the distance `dead_end`. Finally, `operator()( s )` looks the distance up
in $O(|P|)$, `pattern()` returns the pattern and `size()` the number of the
abstract states.
The tasks of the reader have no conditional effects; a `FactoredDomain` that
has them (a `ConditionalFactoredDomain`) is projected by `projection()` of
[§5.17](05-heuristics.md#sec-5-17), whose transitions take every outcome of
the effects that the pattern does not decide, and whose saturated cost
partitionings stay admissible by [Proposition 5.30](05-heuristics.md#prop-5-30)
(since the next release).

When the options give no pattern, `greedy_pattern( task , max_size )`
([`src/SASHeuristics.cpp:642`][SASHeuristics.cpp:642]) chooses one. It first
adds the goal variables in the order of the goal, skipping those that would
take the product of the ranges beyond `max_size`. Then, repeatedly, it adds the
first variable, in the order of the indices, that fits and is a parent of a
variable of the pattern in the causal graph (i.e., the variable of a
precondition of an operator that changes a variable of the pattern), until no
such variable fits. Of course, the pattern may be empty if no goal variable
fits, and then the database has a single abstract state of distance 0, i.e., it
is the blind heuristic.

<a id="prop-16-16"></a>**Proposition 16.16** (The pattern database). The
distances of `SASPatternDatabase` are those of the projection, and the
heuristic is admissible and consistent; it is built in time $O(N \log N
\cdot |O| (|P| + R))$, $N$ being the number of the abstract states and $R$ the
largest number of the abstract states that the regression of an operator
through a state yields.

*Proof.* The regression enumerates, for an abstract state $j$ and an abstract
operator $o$ whose effects $j$ shows, the abstract states $i$ in which $o$ is
applicable and from which it leads to $j$, and no other. Hence Dijkstra's
algorithm backward from the goals computes the distances of the projection, and
Lemma 16.15 applies. Each state settled scans the $|O|$ operators, each in
$O(|P|)$ for the test and $O(R)$ for the predecessors, each relaxed in $O(\log
N)$ by the binary heap. $\square$

### Merge-and-shrink

The class `SASMergeAndShrink`
([`src/SASHeuristics.cpp:816`][SASHeuristics.cpp:816]) builds an abstraction
that is not, in general, a projection, by the method of Helmert, Haslum,
Hoffmann and Nissim [[140]](Z-bibliography.md#ref-140):

```cpp
--8<-- "snippets/planning-sig-mas.cpp"
```

The *atomic* system of a variable $v$ has the values of $v$ as states; it has a
transition $(d, o, q)$ for each effect $(v, p, q)$ of $o$ and each $d$ with
$p = -1$ or $d = p$, a self-loop on $d$ for an operator with the prevail
condition $v = d$ and no effect on $v$, and self-loops everywhere for the
operators that do not mention $v$ (which the code marks *irrelevant* instead of
storing them). Its goal states are the value of $v$ in the goal, or all the
values if the goal has no fact of $v$. The *synchronized product* of two
systems has the pairs of their states, a transition labeled $o$ from $(a, d)$
to $(b, q)$ if the two systems have a transition labeled $o$, from $a$ to $b$
and from $d$ to $q$ respectively, and the pairs of goal states as goals. The
constructor proceeds as follows.

1. It takes the variables that are ancestors of the goal in the causal graph
   (in which $u$ is a parent of $v$ if an operator with an effect on $v$ has a
   precondition or another effect on $u$). It orders them for a *linear
   merge*: the first goal variable, then repeatedly the variable of least
   index that is a parent of one already taken, or else the next goal
   variable not taken. The other variables are left out, which is a further
   abstraction.
2. For each variable $v$ of the order, it shrinks the current system to at
   most $\lfloor N / |D_v| \rfloor$ states (at least 1) if it has more ($N$
   being `max_states`, clamped to $[1, 2^{24}]$), and multiplies it by the
   atomic system of $v$, whence the product has at most $N$ states unless
   $|D_v| > N$, when it has $|D_v|$ states (the system shrunk to one state;
   the first variable is not shrunk at all, its system being the atomic one,
   of $|D_v|$ states). Then it
   prunes from the product the states that reach no goal state (they are
   dead ends) and, if `prune_unreachable` is true (the default; since the
   next release, before which they were always pruned), those not
   reachable from its initial state.
3. The map of a state to its abstract state is kept as one table per step,
   from the pair (abstract state so far, value of the variable merged) to the
   abstract state after the step ($-1$ for a pruned one), and each table is
   renamed when the next shrink merges states. The call `operator()( s )`
   follows the
   tables in $O(k)$ for $k$ variables merged and returns the distance of the
   final abstract state, or `dead_end` if a table gives $-1$.

In the interface, `variables()` returns the variables in the order of the
merge, and `size()` the number of the final abstract states. The *shrink* is
the greedy bisimulation of Nissim, Hoffmann and Helmert
[[168]](Z-bibliography.md#ref-168) (`shrink_map` of
[`src/SASHeuristics.cpp:759`][SASHeuristics.cpp:759]). It starts from the
partition of the states by their distance $h$ to the goal (the largest values
being merged into one block if there are more of them than the bound allows).
Then it refines the partition by the signatures of the states, i.e., by the
pairs (label, block of the target) of their transitions $(a, o, b)$ with
$h(a) = c(o) + h(b)$, as long as the number of the blocks stays within the
bound. The refinement stops at the last partition within the bound, or at a
fixpoint, which is then a greedy bisimulation.

<a id="lem-16-17"></a>**Lemma 16.17** (Shrinking by equal distances). Let a
partition of the states of a system $\mathcal{T}$, all of which reach a goal,
have blocks of states of equal distance $h$, and let $\mathcal{T}'$ be the
quotient system (a transition between two blocks for each transition between
their states, and a block is a goal if it holds a goal state). Then the
distance of a block in $\mathcal{T}'$ is the common distance of its states in
$\mathcal{T}$. If the blocks of the largest distances are merged, the distance
of the merged block is at most the least distance of its states.

*Proof.* The quotient map is an abstraction of $\mathcal{T}$ in the sense of
Definition 16.14, and the distance of a block is at most the distance of each
of its states (Lemma 16.15). Conversely, a transition $(B, o, B')$ of
$\mathcal{T}'$ comes from a transition $(a, o, b)$ with $a \in B$, $b \in B'$,
and $h(a) \le c(o) + h(b)$; since $h$ is constant on the blocks, $h(B) \le
c(o) + h(B')$. Along a path of $\mathcal{T}'$ to a goal block (where $h = 0$, a
goal state having distance 0 and the block holding states of equal distance)
these inequalities sum to $h(B) \le$ the cost of the path. For the last
statement, the first half of the argument suffices. $\square$

Hence any shrink of the library keeps the distances of the current system exact
when the number of the distinct distances is within the bound; as Nissim et al.
show [[168]](Z-bibliography.md#ref-168), the role of the greedy bisimulation is
to keep the information that the later products need. When it stops before its
fixpoint, the abstraction is coarser, but the heuristic remains admissible.

<a id="thm-16-18"></a>**Theorem 16.18** (Merge-and-shrink). On the states
reachable from the initial state, the heuristic of `SASMergeAndShrink` is
admissible and consistent, and it returns `dead_end` only on dead ends; with
`prune_unreachable` false, this holds on every state of the task.

*Proof.* The synchronized product of the atomic systems of a set of variables
is the projection onto them (an operator applies to a pair of values if and
only if it applies to each, the task having no conditional effects). Each
shrink and each pruning is the composition with a map that merges or drops
abstract states; the composition of the tables is the map $\alpha$ of the final
system. Merging preserves (i) and (ii) of Definition 16.14. Dropping a state
not reachable from the abstract initial state affects no state reachable from
the initial state of the task, since by (i) such a state is mapped onto an
abstract state reachable from the abstract initial state. Dropping a state that
reaches no abstract goal maps the states onto it to `dead_end`, which is
correct, since a concrete path to a goal would be mapped onto an abstract one.
Hence, on the reachable states, $\alpha$ is an abstraction of the task into the
final system, and Lemma 16.15 applies. With `prune_unreachable` false only the
second kind of dropping takes place, which is correct on every state, and the
argument holds on all of them. $\square$

### Cartesian abstractions refined by counterexamples

The class `SASCartesianAbstraction`
([`src/SASHeuristics.cpp:1083`][SASHeuristics.cpp:1083]) builds an abstraction
by counterexample-guided abstraction refinement (CEGAR), the method of Seipp
and Helmert [[200]](Z-bibliography.md#ref-200),
[[201]](Z-bibliography.md#ref-201). Instead of fixing a set of variables in
advance, as a projection does, it starts from the coarsest abstraction and
splits only the abstract states on which an optimal abstract plan fails in the
task (the counterexamples). The refinement is that of `CartesianAbstraction`
([§5.17](05-heuristics.md#sec-5-17)) on the task seen as a factored domain,
which gives the same abstractions (since the next release).

```cpp
--8<-- "snippets/planning-sig-cegar.cpp"
```

An abstract state is a *Cartesian set* $a = A_0 \times \cdots \times A_{n-1}$,
with $\emptyset \neq A_v \subseteq D_v$, and the abstract states partition the
states of the task. The system has a transition $(a, o, b)$, $b \neq a$, if $o$
leads from a state of $a$ to a state of $b$, and $a$ is an abstract goal if it
holds a state that satisfies the goal; since $a$ and $b$ are products, both
conditions can be tested variable by variable. For an operator $o$ and a
variable $v$, let $\mathrm{pre}_v(o)$ be the value that $o$ requires of $v$ (by
a prevail condition or by an effect with a value before), if any, and
$\mathrm{post}_v(o)$ the value that it gives to $v$, if any.

<a id="lem-16-19"></a>**Lemma 16.19** (Cartesian abstractions). Let $a$ and $b$
be Cartesian sets. Then $o$ leads from a state of $a$ to a state of $b$ if and
only if, for each variable $v$, (i) $\mathrm{pre}_v(o) \in A_v$ when it is
defined, and (ii) $\mathrm{post}_v(o) \in B_v$ when it is defined, or else
$\mathrm{pre}_v(o) \in B_v$ when $\mathrm{pre}_v(o)$ is defined, or else $A_v
\cap B_v \neq \emptyset$. Hence the system of Cartesian sets with these
transitions satisfies Definition 16.14, its heuristic is admissible and
consistent on all the states, and it is `dead_end` only on dead ends.

*Proof.* The conditions are necessary: a state $s \in a$ in which $o$ applies
has $s_v = \mathrm{pre}_v(o)$, and $o(s)_v$ is $\mathrm{post}_v(o)$, or $s_v$
if $o$ does not change $v$. They are sufficient, since in a product one can
choose $s_v$ for each variable apart: $s_v = \mathrm{pre}_v(o)$ where it is
defined, a value of $A_v \cap B_v$ for a variable that $o$ neither mentions nor
changes, and any value of $A_v$ otherwise; the task having no conditional
effects, $o$ applies in $s$ and $o(s) \in b$. Hence (i) of Definition 16.14
holds, with the self-loops dropped, and (ii) holds by the definition of the
abstract goals. Thus Lemma 16.15 applies, and it applies to all the states,
since no abstract state is pruned. $\square$

Each abstract state keeps its incoming and outgoing transitions and its
self-loops, labeled by the operators, and the refinement proceeds as follows.

**Algorithm 16.4** (CEGAR).

```text
 1  procedure CEGAR(task, goal G, costs c)
 2     the single abstract state of all the states, every operator a self-loop
 3     while no limit is reached
 4        a₀ ← the abstract state of s₀;  π ← an optimal abstract plan from a₀
 5        if there is no such plan then leave the loop   ▷ s₀ is a dead end
 6        s ← s₀;  a ← a₀
 7        for each step (o, b) of π
 8           if o does not apply in s then
 9              split a by {p} on a v with pre_v(o) = p ≠ s_v;  continue at 3
10           if o(s) ∉ b then
11              split a by A_v ∩ B_v on a v with o(s)_v ∉ B_v;  continue at 3
12           s ← o(s);  a ← b
13        if s misses a fact v = g of G then
14           split a by {g} on v;  continue at 3
15        leave the loop                                 ▷ π is a plan of the task
16     the goal distances h, by Dijkstra's algorithm backward from the goals
```

In the pseudocode, "split $a$ by $W$ on $v$" replaces $a$ by the two Cartesian
sets whose sets of values of $v$ are $A_v \setminus W$ and $A_v \cap W$ and
whose other components are those of $a$. Each split is proper, i.e., both parts
are nonempty. At line 9, $p \in A_v$ (the transition of $\pi$ out of $a$
exists, whence (i) of Lemma 16.19) and $s_v \in A_v \setminus \{p\}$; at line
11, $o$ does not change $v$ (otherwise $o(s)_v = \mathrm{post}_v(o) \in B_v$ by
(ii)), and hence $s_v = o(s)_v \notin B_v$, while $A_v \cap B_v \neq \emptyset$
by (ii); at line 14, $g \in A_v$ (since $a$ is an abstract goal) and $s_v \neq
g$. Since the state $s$ of the trace stays in the abstract state $a$ of the
plan (by the test of line 10), the split separates $s$ from the part of $a$
whose states admit the step of the plan that failed. When several variables
offer a flaw of the same kind, the code splits on the one whose $A_v$ is the
smallest fraction of $D_v$, with the least index on a tie (the most refined
one, one of the strategies compared in [[201]](Z-bibliography.md#ref-201)).

We now turn to the implementation. A split rewires only the transitions of the
abstract state split: each incoming transition, outgoing transition and
self-loop of $a$ is tested against the two parts by the condition of Lemma
16.19 on the variable $v$ only (the other components did not change). Since a
transition out of (or into) a part is also one of $a$, the transitions after
the split are those of the new system (cf. Lemma 16.19). The optimal abstract
plan of line 4 is found by A$^*$, with the goal distances of an earlier
abstraction as heuristic and the new part of a split taking the distance of the
state split. Indeed, a split may only remove transitions and abstract goals,
and therefore these distances remain admissible and consistent; they are
computed again whenever the number of the abstract states has grown by a
quarter. The map of a state to its abstract state is the *refinement
hierarchy*, a binary tree whose leaves are the abstract states and whose inner
nodes are the splits, each testing whether the value of its variable is among
those of $W$; the call `operator()( s )` descends it in $O(k)$ steps for a leaf
of depth $k$ and returns the distance of the leaf. Finally, the `Limits` bound
the abstract states (1000 by default), the transitions ($10^6$) and the seconds
of the refinement (none by default), and they are tested before each split
(hence a limit on the transitions may be exceeded by the transitions of the
last split). Also, `size()` and `transitions()` return the numbers of the
abstract states and of the transitions, and `exact_init()` is true if the
refinement ended at line 15.

Note that the refinement terminates, since each split adds an abstract state
and there are at most $\prod_v |D_v|$ of them. If it ends at line 15, the
operators of $\pi$ form a plan of the task of cost $h(a_0)$, and since $h(a_0)
\le h^*(s_0)$ by Lemma 16.19, the value of the initial state is its optimal
cost; if it ends at line 5, the initial state is a dead end. Otherwise, the
abstraction is the one reached within the limits, and its value on the initial
state may be below the optimal cost.

### Additive Cartesian abstractions

A single abstraction of the task usually spends its abstract states on one goal
fact after another. Instead, Seipp and Helmert
[[202]](Z-bibliography.md#ref-202) build one abstraction for each goal fact and
add their values under *saturated cost partitioning*, which the class
`SASAdditiveCartesian` ([`src/SASHeuristics.cpp:1148`][SASHeuristics.cpp:1148])
implements:

```cpp
--8<-- "snippets/planning-sig-cegar-add.cpp"
```

In turn, the second constructor of `SASCartesianAbstraction` refines the
abstraction of a subtask, i.e., of the task with another goal and other costs,
and `saturated_costs()` returns, for each operator $o$,
$$\sigma(o) = \max\Big\{ 0 , \max_{(a, o, b)} \big( h(a) - h(b) \big) \Big\},$$
the inner maximum taken over the transitions labeled $o$ with $h(b)$ finite
(the maximum of the empty set being $-\infty$). For the goal facts $g_1,
\ldots, g_k$, in the order of the goal, `SASAdditiveCartesian` refines the
abstraction $h_i$ of the subtask whose goal is $\{g_i\}$ with the costs $c_i$,
where $c_1 = c$ and $c_{i+1} = c_i - \sigma_i$; its value is $h(s) = \sum_i
h_i(s)$, or `dead_end` if one of the terms is `dead_end`. The limits on the
abstract states and on the time are on the total: each abstraction gets what is
left, divided by the number of the abstractions still to be built (at least one
state), and the construction stops after an abstraction in which the initial
state is a dead end.

<a id="thm-16-20"></a>**Theorem 16.20** (Saturated cost partitioning). For each
$i$, $0 \le \sigma_i \le c_i$, the distances of the abstraction $h_i$ are the
same under the costs $\sigma_i$ as under $c_i$, and $\sum_i \sigma_i \le c$.
Hence the heuristic of `SASAdditiveCartesian` is admissible and consistent on
all the states, and it is `dead_end` only on dead ends.

*Proof.* A transition $(a, o, b)$ with $h_i(b)$ finite has $h_i(a) \le c_i(o) +
h_i(b)$, since the distances are computed under $c_i$; hence $\sigma_i(o) \le
c_i(o)$, and $c_{i+1} \ge 0$. Under $\sigma_i$ no distance is smaller, since
$\sigma_i \le c_i$, and none is larger: each transition $(a, o, b)$ with
$h_i(b)$ finite has $h_i(a) \le \sigma_i(o) + h_i(b)$ by the definition of
$\sigma_i$, and summing these inequalities along a path to a goal gives $h_i(a)
\le$ its cost under $\sigma_i$. By induction, $\sum_{j \le i} \sigma_j = c -
c_{i+1} \le c$. Now let $s$ have a path to a goal of cost $C$, whose operators
$o$ cost $c(o) \ge \sum_i \sigma_i(o)$: by Lemmas 16.19 and 16.15 under the
costs $\sigma_i$, $h_i(s)$ is at most the cost of the path under $\sigma_i$,
and the sum over $i$ is at most $C$. For consistency, the same argument on an
operator $o$ applicable in $s$ gives $h_i(s) \le \sigma_i(o) + h_i(o(s))$ for
each $i$, and the sum is at most $c(o) + h(o(s))$. A term is `dead_end` only on
a dead end of its subtask, which is a dead end of the task, since the goal of a
subtask is a part of the goal. $\square$

Of course, the result depends on the order of the subtasks, since the first
ones take the costs that they saturate. The code keeps the order of the goal,
while Seipp and Helmert also study other orders and the subtasks of the
landmarks of the task [[201]](Z-bibliography.md#ref-201), which the library
does not implement.

In the case `planning`, we check the optimal costs of the tasks with the
pattern database, with merge-and-shrink and with the Cartesian abstractions,
the admissibility of the first two along an optimal plan, and their consistency
on each successor of the states of the plan. For the Cartesian abstractions, we
enumerate the states reachable in five small tasks, and then we check, against
their distances to the goal computed backward, that both heuristics are 0 on
the goals, that they are admissible and consistent, that the additive one is
not below each of its terms, and that `exact_init()` implies an exact value of
the initial state. We also check the limits on the abstract states and on the
time, the dead end of a task whose goal no operator reaches and, on four tasks,
that A$^*$ with each of the two heuristics finds the optimal cost and expands
no more states than with $h^{\max}$.

## 16.7 Features and abstractions for the parallel searches {#sec-16-7}

We now describe how `PlanningBase` derives from the task the structure that the
distributions of HDA$^*$ and the nblocks of PBNF need.

### The features of Zobrist hashing

The features of a state are its facts, i.e., the propositions of the STRIPS
view, as in the HDA$^*$ for planning of Kishimoto, Fukunaga and Botea
[[2]](Z-bibliography.md#ref-2); `num_features()` is their number, and
`for_each_feature( s , f )` calls `f` for the fact of each variable. A move
changes the facts of the variables that its operator sets, and
`for_each_feature_change( s , t , f )` ([`Planning.h:996`][Planning.h:996])
finds them by the exclusive or of the words of the two states and the fields of
the variables of each word that differs. Hence the incremental Zobrist key of
[§9.5](09-hash-distributed.md#sec-9-5) costs $O(W + e)$ for $e$ variables
changed. In the case `planning`, we check that the facts reported are the
symmetric difference of the facts of $s$ and $t$ on each successor of the
states of an optimal plan.

### The abstract features of FAZHDA$^*$

The abstraction of the features for Abstract Zobrist hashing is that of
FAZHDA$^*$ of Jinnai and Fukunaga ([[138]](Z-bibliography.md#ref-138), section
3, and [[5]](Z-bibliography.md#ref-5), section 4.2, according to the comments
of the header). The *fluency* of a variable is the number of the effects that
change it (those with $p \ne q$, an effect with $p = -1$ counting as a change).
The fraction `ignored` of the variables of largest fluency (the first $\lfloor
\mathit{ignored} \cdot n \rfloor$ in the order of decreasing fluency, ties
broken by index) is left out. All their facts are mapped to the abstract
feature 0, whose key is the same in all the states, and hence their moves never
change the owner of a state. The values of each other variable are split into
two abstract features by GreedyAFG. On the undirected domain transition graph
of the variable (with an edge $\{d, q\}$ for each effect that may change $d$
into $q$), the first half $S_1$ starts from a value of least degree and grows
by the value with the most edges into $S_1$ (the first one on a tie) until it
holds $\lceil |D_v| / 2 \rceil$ values. The facts of $S_1$ and those of the
rest get one abstract feature each. A move of such a variable then changes the
owner only if it crosses from one half to the other, and the halves are chosen
greedily to keep most transitions inside one half. With `ignored` $= 0$ the
abstraction is that of GAZHDA$^*$. Finally, `num_abstract_features()` and
`abstract_feature( i )` give the abstraction to `AbstractZobristDistribution`,
and in the case `planning` we check that each abstract feature is in range.

### The groups and the transitions

The automatic distributions of [Chapter 10](10-auto-distributions.md#ch-10)
read two further structures of the task. The *groups* of the features are the
variables (`num_feature_groups()` is $n$, and `feature_group( i )` is the
variable of the fact $i$), whose facts are mutually exclusive, as the concept
`FeatureGroupDomain` requires. The *transitions* are the arcs of the domain
transition graphs: `for_each_feature_transition( f )`
([`Planning.h:356`][Planning.h:356]) calls `f( i , j )` for each operator, each
effect $(v, p, q)$ and each fact $i$ of $v$ that the effect may delete ($v =
p$, or each $v = d$ with $d \ne q$ if $p = -1$), $j$ being the fact $v = q$
that it adds. Each arc is reported once per operator that realizes it, which
gives the weights of the cuts of GRAZHDA$^*$. In the case `planning`, we check
that both facts of each arc are of the same variable, and that each move of the
states of an optimal plan is an arc reported.

### The nblocks and the abstract states

The nblocks of Safe PBNF, which are also the abstract states of AHDA$^*$
(`abstract_state( s )` returns `nblock( s )`), are the states of the projection
onto a set of variables chosen by the greedy abstraction of the structured
duplicate detection of Zhou and Hansen [[139]](Z-bibliography.md#ref-139)
(described also in section 2.4 of [[3]](Z-bibliography.md#ref-3)). The member
`PlanningBase::build_nblocks` ([`src/Planning.cpp:1170`][Planning.cpp:1170])
starts from the empty set of variables and adds one at each step. The
candidates are the variables $v$ not yet taken with $|D_v| \ge 2$ such that the
projection onto the set with $v$ has at most `max_nblocks` states and, if
`nblock_facts` is positive, the variables of the set hold at most that fraction
of the facts (this is the dynamic threshold of DAHDA$^*$, section 5 of
[[138]](Z-bibliography.md#ref-138) according to the comment of the header). For
each candidate, the code builds the directed abstract graph of the projection
(with an edge from each abstract state matching the preconditions of an
operator that changes a variable of the set to the abstract state after its
effects), and it takes the variable whose graph has the least largest
out-degree (the larger projection on a tie). It stops when no variable fits.
The graph of the final set is then made undirected, its edges being taken in
both directions. It is stored in compressed rows: `num_nblocks()` is the number
of its nodes, `nblock_vars()` the variables of the projection, `nblock( s )`
the index of the projection of $s$ in mixed radix, and
`for_each_nblock_successor( b , f )` calls `f` for the neighbors of $b$. This
abstraction is built at its first use, under a `std::once_flag`; thus a search
that needs no nblocks does not pay for it, and several workers may request it
at once.

<a id="prop-16-21"></a>**Proposition 16.21** (The nblocks are an abstraction).
The projection chosen by `build_nblocks`, with its undirected graph, satisfies
the conditions (i) and (ii) of [Definition 11.1](11-safepbnf.md#def-11-1).
Building it takes $O(n \cdot |O| \cdot N \cdot (k + e) \cdot \log_2 N)$ time,
$N$ being `max_nblocks`, $k$ the number of the variables of the projection and
$e$ the largest number of effects of an operator.

*Proof.* (i) Let $o$ be applicable in $s$. If $o$ changes no variable of the
projection, $s$ and $o(s)$ have the same nblock. Otherwise the abstract state
of $s$ matches the preconditions of $o$ on the variables of the projection;
hence the enumeration of the abstract states matching them (the odometer of
`abstract_graph`) reaches it and adds the edge to the abstract state after the
effects, which is that of $o(s)$, if the two differ. (ii) The graph is made
symmetric, and no node is its own neighbor, since an edge is added only
between two different abstract states. For the time, each step multiplies the
size of the projection by at least 2, whence there are at most $\log_2 N$
steps; each step tries at most $n$ variables, and each graph enumerates, for
each of the $|O|$ operators, at most $N$ abstract states in $O(k + e)$ each.
$\square$

In the case `planning`, we check, along an optimal plan of four tasks, that the
nblock of each successor is that of its parent or one of its neighbors, and
that the graph is undirected; the parallel cases build at most 512 nblocks,
which keeps the build of the coverage within its time.

## 16.8 The goal test at the generation {#sec-16-8}

On planning tasks, whose costs are often all 1 and whose heuristics are often
"weak", the last layer of $f = C^*$ may be rather large, and the planners test
the goal when a node is generated. The sequential A$^*$ does so with the option
`SearchOptions::goal_at_generation` of [`Solution.h`][Solution.h], which
[§2.11](02-best-first.md#sec-2-11) describes with its proof of optimality
([Theorem 2.21](02-best-first.md#thm-2-21)). With it, A$^*$ keeps the
incumbent, i.e., the goal of least $g$ among those generated with $h = 0$, and
returns it as soon as no entry of OPEN has a smaller $f$. This saves the nodes
of $f = C^*$ that come before a goal in the order of the ties, and all of the
last layer when the parent of an optimal goal has $f < C^*$. A successor is
tested only if its $h$ is 0, and therefore an informative heuristic pays little
for the option; the goals that improve the incumbent are counted in
`SearchStats::goals_generated`.

We check the option, in the case `planning`, on the tasks of the data. With the
blind heuristic, A$^*$ with the option expands exactly the states closer to the
initial state than the optimum (counted by a breadth-first search, the costs
being 1) on four tasks, and without it at least as many. With LM-cut, the
option saves one expansion on each of four tasks: 284 and 283 nodes on
`blocks-6-2`, 77 and 76 on `logistics-4-0`, 23 and 22 on `driverlog-03`, 83 and
82 on `gripper-01` (with the default data structures, on whose order of the
ties these counts depend). The option is set in `AStarBench` by
`--gengoal 0 | 1`, by default 1 for `--domain planning` and 0 otherwise; the
parallel searches do not honor it.

## 16.9 The searches on planning tasks {#sec-16-9}

Since `Planning` models the concepts of section 16.3, each search of the
library whose concepts it models runs on a task. These are A$^*$ and its
variants, IDA$^*$, the search with delayed duplicate detection on the disk
([§4.6](04-memory-bounded.md#sec-4-6)), and the bounded-suboptimal and the
greedy searches. The parallel ones are SPA$^*$, MQA$^*$ and the farm ([Chapter
8](08-shared-memory.md#ch-8)), HDA$^*$ with the distributions Z, AZ, A, H and
R, with P for `Planning< 1 >`, and with the automatic distributions of [Chapter
10](10-auto-distributions.md#ch-10), Safe PBNF and the parallel structured
duplicate detection ([Chapter 11](11-safepbnf.md#ch-11), [Chapter
12](12-more-parallel-schemes.md#ch-12)), and HDA$^*$ over MPI
([§9.6](09-hash-distributed.md#sec-9-6)). Searches that need a concept that
`Planning` does not model refuse it at compile time or, in `AStarBench`, with
an exception, e.g., the bidirectional searches (no predecessors), the
edge-based ones of PA$^*$SE (no pairwise heuristic), EPEA$^*$ (no selection of
the operators by $\Delta f$), SIW (no goal features) and the hyperplanes (no
levels). In the case `planning`, we run A$^*$ on the 28 tasks with each
admissible heuristic (except the pairs that take more than a few thousand
expansions in the unoptimized build of the coverage) and with the inadmissible
ones on eight tasks, IDA$^*$ on three tasks and the search on the disk on four.
In the case `planning-thread`, we run HDA$^*$ with Z, AZ, A, H and P, the farm,
Safe PBNF, SPA$^*$ and MQA$^*$ with 1, 2, 3 and 8 workers on four tasks, with
merge-and-shrink and at most 512 nblocks, while `planning-openmp` and
`planning-fastflow` do the same on the other executors, the latter without Safe
PBNF, SPA$^*$ and MQA$^*$. Finally, the case `mpi` runs HDA$^*$ over MPI with Z
and AZ on `blocks-6-2`.

The command `AStarBench --domain planning --file <output.sas>` reads a task by
`SASTask::read_file` and builds a `Planning< 2 >` if `words_for` gives at most
two words, and a `Planning< 16 >` otherwise; a task of more than 16 words is
refused. There are only two sizes, since each one instantiates all the
searches, and the build of the coverage runs out of memory with three. The
options of the domain are `--heur blind | goalcount | hmax | hadd | hff | pdb |
lmcut | mas | cegar | cegaradd` (`lmcut` by default). The sizes are set by
`--pdbsize` (the most abstract states of the greedy pattern, 65536),
`--massize` (those of merge-and-shrink, 1000), `--cegarsize` and `--cegartime`
(those of the Cartesian abstractions, 1000, and the seconds of their
refinement, 0 for no limit), while `--ignored` gives the fraction of the
variables left out of the abstraction of AZH (0.3), `--nblocks` (the most
nblocks, 10000), `--nbfacts` (the largest fraction of the facts in the nblocks,
0 for no limit), `--stubborn off | on | always` (the stubborn sets, with the
switch-off if `on`, off by default; their counters are written on the
standard error), `--sym off | on | blocks | all` (the orbit space search on
the generators of `find_symmetries` if `on`, on the blocks of
`find_object_blocks` if `blocks`, since the next release, on both if `all`,
off by default), `--deadends 0 | 1` (with `--algo astar`, A$^*$ on
the `DeadEndPruningDomain` of the task, [§5.17](05-heuristics.md#sec-5-17), whose
store holds the dead ends of a Cartesian abstraction of `--cegarsize` states
refined for `--cegartime` seconds, since the next release; 0 by default) and
`--gengoal`. For instance,
`AStarBench --domain planning --file data/planning/logistics-6-0.sas --heur
mas --algo hda --dist AZ --threads 8` solves the task with HDA$^*$ on 8
workers, the distribution of FAZHDA$^*$ and merge-and-shrink.

## 16.10 The tasks of the data {#sec-16-10}

The directory [`data/planning`][planning] holds 28 small tasks of the
International Planning Competitions (IPC), written by
[`tools/pddl2sas.py`][pddl2sas.py] from the PDDL files of the collection of the
benchmarks of Fast Downward: the domains gripper of IPC 1998, blocks and
logistics00 of IPC 2000, and driverlog of IPC 2002. Its list
[`optimal.txt`][optimal.txt] gives the cost of an optimal plan of each task
(all the operator costs are 1). The cost is marked by `*` when the lower and
the upper bound of the public collection planning.domains coincide, and in any
case it is proved by A$^*$ with the blind heuristic (according to the file).
The IPC tasks carry no license nor copyright notice, and they are redistributed
freely by the public collections of planning benchmarks. Table 16.1 gives their
sizes, which we counted on the files.

**Table 16.1.** The tasks of [`data/planning`][planning]: the number of the
variables, of the facts (the propositions of the STRIPS view), of the operators
and of the goal facts, and the optimal costs of [`optimal.txt`][optimal.txt].
All the states fit in one word of 64 bits.

| tasks | variables | facts | operators | goal facts | optimal costs |
|---|---|---|---|---|---|
| `blocks-4-0` to `-2` | 9 | 34 | 32 | 3 | 6, 10, 6 |
| `blocks-5-0` to `-2` | 11 | 47 | 50 | 4 | 12, 10, 16 |
| `blocks-6-0` to `-2` | 13 | 62 | 72 | 5 | 12, 10, 20 |
| `blocks-7-0` to `-2` | 15 | 79 | 98 | 6 | 20, 22, 20 |
| `driverlog-01` | 8 | 34 | 88 | 4 | 7 |
| `driverlog-02` | 9 | 41 | 108 | 7 | 19 |
| `driverlog-03` | 10 | 46 | 120 | 6 | 12 |
| `gripper-01` to `-04` | 7 to 13 | 24 to 54 | 34 to 82 | 4 to 10 | 11, 17, 23, 29 |
| `logistics-4-0` to `-2` | 9 | 48 | 78 | 4 | 20, 19, 15 |
| `logistics-5-0` to `-2` | 9 | 48 | 78 | 5 | 27, 17, 8 |
| `logistics-6-0` to `-2` | 9 | 48 | 78 | 6 | 25, 14, 25 |

Of course, the tasks are "small" on purpose, since the tests solve them with
each heuristic in the unoptimized build of the coverage; the larger tasks of
the same domains can be translated by the same script.

## 16.11 The benchmark {#sec-16-11}

We compare, first, the admissible heuristics under the sequential A$^*$ on the
28 tasks, and, second, the parallel searches with merge-and-shrink. Table 16.2
gives, for each task and each of the heuristics `blind`, `hmax`, `lmcut`, `pdb`
and `mas`, the expansions and the seconds, with the goal test at the generation
(the default of `AStarBench` for planning). The expansions do not depend on the
machine, but they do depend on the order of the ties of the OPEN list.

**Table 16.2.** A$^*$ with the admissible heuristics on the tasks of
[`data/planning`][planning]: for each task, the optimal cost, and for each
heuristic the expansions and the seconds (the median of two runs); the machine
and the compiler are given in the note of the table.

--8<-- "tables/planning-heuristics.md"

**Table 16.3.** The parallel searches on the larger tasks of
[`data/planning`][planning] with merge-and-shrink: HDA$^*$ with the
distributions Z, AZ (FAZHDA$^*$) and A, and Safe PBNF, on the threads of C++
with 8 workers; for each task and search, the seconds, the speedup over
sequential A$^*$, the search overhead SO, the communication overhead CO and the
load balance LB of [§8.2](08-shared-memory.md#sec-8-2).

--8<-- "tables/planning-parallel.md"

The tables are written by [`manual/build/tables.py`][tables.py] from the CSV of
the campaign, and until the runs are made on an idle machine they are
placeholders marked as such. The clock is the field `seconds` of the
`Solution`, which does not include the reading of the task nor the construction
of the domain (the pattern database or the merge-and-shrink abstraction, built
once by the constructor). The nblocks, however, are built at their first use
within the search, and hence the clock includes them for Safe PBNF and
AHDA$^*$.

## 16.12 Notes and references {#sec-16-12}

The SAS+ formalism is that of Bäckström and Nebel
[[133]](Z-bibliography.md#ref-133), and the format of the files, the successor
generator and the causal graph are those of Fast Downward
[[134]](Z-bibliography.md#ref-134). The heuristics of the delete relaxation are
due to Bonet and Geffner [[135]](Z-bibliography.md#ref-135) ($h^{\max}$ and
$h^{\rm add}$) and to Hoffmann and Nebel [[101]](Z-bibliography.md#ref-101)
($h^{\rm FF}$, in the form traced from the best supporters of $h^{\rm add}$ of
Keyder and Geffner [[173]](Z-bibliography.md#ref-173)), and the landmark-cut
heuristic to Helmert and Domshlak [[136]](Z-bibliography.md#ref-136). The
pattern databases for planning are due to Edelkamp
[[137]](Z-bibliography.md#ref-137), merge-and-shrink to Helmert, Haslum,
Hoffmann and Nissim [[140]](Z-bibliography.md#ref-140), with the greedy
bisimulation of Nissim, Hoffmann and Helmert
[[168]](Z-bibliography.md#ref-168), and the Cartesian abstractions refined by
counterexamples, with their additive form under saturated cost partitioning, to
Seipp and Helmert [[200]](Z-bibliography.md#ref-200),
[[201]](Z-bibliography.md#ref-201), [[202]](Z-bibliography.md#ref-202). On the
parallel side, HDA$^*$ was proposed for planning, with the facts as the
features of Zobrist hashing, by Kishimoto, Fukunaga and Botea
[[2]](Z-bibliography.md#ref-2), and the abstractions of FAZHDA$^*$, GAZHDA$^*$
and DAHDA$^*$ are those of Jinnai and Fukunaga
[[138]](Z-bibliography.md#ref-138), [[141]](Z-bibliography.md#ref-141),
[[5]](Z-bibliography.md#ref-5). The greedy abstraction of the nblocks is that
of the structured duplicate detection of Zhou and Hansen
[[139]](Z-bibliography.md#ref-139). The sections of the papers cited in this
chapter are those of the comments of the headers, which we have not checked
against the papers.

It is fair to remark that the library is not a planner. Its translator handles
STRIPS with types only, without the action costs, the conditional effects, the
quantifiers and the derived predicates of PDDL, and its invariant synthesis is
a simple search over candidates of up to three predicates. Its heuristics are
the classical ones, in their basic forms (e.g., the linear merge and a single
shrink strategy for merge-and-shrink, one greedy pattern for the pattern
database, and only the subtasks of the goal facts, in the order of the goal,
for the additive Cartesian abstractions), and its tasks are small. Rather, the
domain serves to run the searches of the library, sequential and parallel, on a
domain-independent problem whose structure is read from a file, and to compare
them with the planners of the literature on the same tasks.

## 16.13 Exercises {#sec-16-13}

**Exercise 16.1** (`ctest -R PBeFS.planning`). Write the task of section 16.1
of one variable of three values with the operators `ab` (0 to 1, cost 5), `bc`
(1 to 2, cost 1) and `any-c` (any value to 2, cost 7) in the format
`output.sas`, and show that its optimal cost is 6 with each admissible
heuristic. Then show why the reader refuses a conditional effect, an axiom, a
negative cost, a value out of range and the version 2 of the format.

**Exercise 16.2** (`ctest -R PBeFS.planning`). Compute, on the task of Figure
16.1, $h^{\max}$, $h^{\rm add}$, $h^{\rm FF}$, the goal count and LM-cut at the
initial state, and verify the three rounds of LM-cut given in Figure 16.2.
Which of the values equal $h^* = 3$?

**Exercise 16.3** (`ctest -R PBeFS.planning`). Prove that, with the blind
heuristic, unit costs and the goal test at the generation, A$^*$ expands
exactly the states whose distance from the initial state is less than $C^*$, as
the case checks by a breadth-first search (use [Theorem
2.21](02-best-first.md#thm-2-21)); why may the count of the expansions without
the option exceed it?

**Exercise 16.4** (`ctest -R PBeFS.planning`). Show by Lemma 16.7 that, in the
task of Figure 16.1, `unload-A` is an inverse of `load-A` and `drive-BA` of
`drive-AB`, and that `unload-B` is not an inverse of `load-A`. Check that the
case finds that a state generated by a coded operator skips its parent and no
other successor.

**Exercise 16.5** (`ctest -R PBeFS.planning`). Prove that the pattern database
of the greedy pattern of `blocks-6-2` is consistent (Proposition 16.16) and
that merge-and-shrink is consistent on the reachable states (Theorem 16.18);
give a state, not reachable from the initial one, on which merge-and-shrink may
return `dead_end` although a goal is reachable from it.

**Exercise 16.6** (`ctest -R PBeFS.planning-thread`). Show that, under
FAZHDA$^*$ with `ignored` $= 0.3$, the moves of the variables left out never
change the owner of a state, and that the nblocks of the case (at most 512)
satisfy [Definition 11.1](11-safepbnf.md#def-11-1) (Proposition 16.21). Check
that HDA$^*$, the farm, Safe PBNF, SPA$^*$ and MQA$^*$ find the optimal costs
of the four tasks of the case with 1, 2, 3 and 8 workers.

**Exercise 16.7** (`ctest -R PBeFS.mpi`). Explain why HDA$^*$ over MPI can run
on a task whose states are arrays of words with the distributions Z and AZ,
which need only the facts and their abstraction, and check that the case finds
the optimal cost 20 of `blocks-6-2` with both.

**Exercise 16.8** (`ctest -R PBeFS.planning`). Run Algorithm 16.4 by hand on
the task of section 16.1 of one variable of three values (the operators `ab`,
`bc` and `any-c` of Exercise 16.1), and show that it ends at line 15 with three
abstract states and the value 6 of the initial state. Then show, by Lemma
16.19, why the task whose only operator is `ab` gives two abstract states and
the value `dead_end` of its initial state, as the case checks.

<!-- the links to the sources, written by srclinks.py -->

[ObjectBlocks.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/ObjectBlocks.h
[optimal.txt]: https://github.com/dmeoli/PBeFS/blob/main/data/planning/optimal.txt
[pddl2sas.py]: https://github.com/dmeoli/PBeFS/blob/main/tools/pddl2sas.py
[planning]: https://github.com/dmeoli/PBeFS/tree/main/data/planning
[Planning.cpp]: https://github.com/dmeoli/PBeFS/blob/main/src/Planning.cpp
[Planning.cpp:1170]: https://github.com/dmeoli/PBeFS/blob/main/src/Planning.cpp#L1170
[Planning.cpp:217]: https://github.com/dmeoli/PBeFS/blob/main/src/Planning.cpp#L217
[Planning.cpp:240]: https://github.com/dmeoli/PBeFS/blob/main/src/Planning.cpp#L240
[Planning.cpp:293]: https://github.com/dmeoli/PBeFS/blob/main/src/Planning.cpp#L293
[Planning.cpp:611]: https://github.com/dmeoli/PBeFS/blob/main/src/Planning.cpp#L611
[Planning.cpp:97]: https://github.com/dmeoli/PBeFS/blob/main/src/Planning.cpp#L97
[Planning.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Planning.h
[Planning.h:269]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Planning.h#L269
[Planning.h:356]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Planning.h#L356
[Planning.h:618]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Planning.h#L618
[Planning.h:726]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Planning.h#L726
[Planning.h:856]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Planning.h#L856
[Planning.h:996]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Planning.h#L996
[SASHeuristics.cpp]: https://github.com/dmeoli/PBeFS/blob/main/src/SASHeuristics.cpp
[SASHeuristics.cpp:1083]: https://github.com/dmeoli/PBeFS/blob/main/src/SASHeuristics.cpp#L1083
[SASHeuristics.cpp:1148]: https://github.com/dmeoli/PBeFS/blob/main/src/SASHeuristics.cpp#L1148
[SASHeuristics.cpp:158]: https://github.com/dmeoli/PBeFS/blob/main/src/SASHeuristics.cpp#L158
[SASHeuristics.cpp:296]: https://github.com/dmeoli/PBeFS/blob/main/src/SASHeuristics.cpp#L296
[SASHeuristics.cpp:474]: https://github.com/dmeoli/PBeFS/blob/main/src/SASHeuristics.cpp#L474
[SASHeuristics.cpp:505]: https://github.com/dmeoli/PBeFS/blob/main/src/SASHeuristics.cpp#L505
[SASHeuristics.cpp:642]: https://github.com/dmeoli/PBeFS/blob/main/src/SASHeuristics.cpp#L642
[SASHeuristics.cpp:759]: https://github.com/dmeoli/PBeFS/blob/main/src/SASHeuristics.cpp#L759
[SASHeuristics.cpp:816]: https://github.com/dmeoli/PBeFS/blob/main/src/SASHeuristics.cpp#L816
[SASHeuristics.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/SASHeuristics.h
[SASTask.cpp]: https://github.com/dmeoli/PBeFS/blob/main/src/SASTask.cpp
[SASTask.cpp:126]: https://github.com/dmeoli/PBeFS/blob/main/src/SASTask.cpp#L126
[SASTask.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/SASTask.h
[Solution.h]: https://github.com/dmeoli/PBeFS/blob/main/include/PBeFS/astar/Solution.h
[tables.py]: https://github.com/dmeoli/PBeFS/blob/main/manual/build/tables.py
[test.h]: https://github.com/dmeoli/PBeFS/blob/main/test/test.h
