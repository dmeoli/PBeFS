/*--------------------------------------------------------------------------*/
/*-------------------------- File SASHeuristics.h --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the heuristics of classical planning on a SASTask [see
 * SASTask.h]: the class RelaxedHeuristic, which gives \f$ h^{\max} \f$
 * (admissible), \f$ h^{\rm add} \f$ and \f$ h^{\rm FF} \f$ (not
 * admissible) from the relaxation that ignores the delete lists, the class
 * LMCut, the landmark-cut heuristic (admissible), the class
 * SASPatternDatabase, the pattern database of a projection of the task
 * onto a subset of its variables, and the class SASMergeAndShrink, the
 * merge-and-shrink abstraction, the class SASCartesianAbstraction, the
 * Cartesian abstraction refined by counterexamples, and the class
 * SASAdditiveCartesian, the sum of the Cartesian abstractions of the goal
 * facts under saturated cost partitioning (all four admissible and
 * consistent).
 *
 * Each heuristic is evaluated on the values of the variables in a state,
 * by const methods that may be called by several threads at once; the
 * value dead_end marks a state from which no goal is reachable.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ DEFINITIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __PBeFS_SASHeuristics
 #define __PBeFS_SASHeuristics
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cstddef>

#include <cstdint>

#include <limits>

#include <span>

#include <vector>

#include "PBeFS/astar/SASTask.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/
/// the value of a heuristic on a dead end

inline constexpr int dead_end = std::numeric_limits< int >::max();

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS RelaxedHeuristic -------------------------*/
/*--------------------------------------------------------------------------*/
/// the heuristics of the delete relaxation
/** With the unary operators \f$ pre( o ) \to q \f$, one for each operator
 * \f$ o \f$ and each \f$ q \f$ of its add list, the cost \f$ h( p ) \f$
 * of a fact is 0 if it holds in the state \f$ s \f$ and otherwise
 * \f[
 *  h( q ) = \min_{ o : q \in add( o ) }
 *           \{ c( o ) + \textstyle{\bigoplus}_{ p \in pre( o ) } h( p ) \} ,
 * \f]
 * computed by the generalized Dijkstra algorithm, \f$ \bigoplus \f$ being
 * the maximum for \f$ h^{\max} \f$ and the sum for \f$ h^{\rm add} \f$,
 * which give the same aggregation over the goal [see Bonet and Geffner,
 * AIJ 2001]. \f$ h^{\rm FF} \f$ is the cost of the relaxed plan traced
 * back from the goal through the operators that attain the minima of
 * \f$ h^{\rm add} \f$, each counted once [see Hoffmann and Nebel, JAIR
 * 2001, and Keyder and Geffner, ECAI 2008]. Only \f$ h^{\max} \f$ is
 * admissible. */

class RelaxedHeuristic {

 public:

 //! [planning-sig-relaxed]
 /// the heuristic of the relaxation
 enum class Kind {
  hmax ,     ///< the maximum over the preconditions
  hadd ,     ///< the sum over the preconditions
  hff        ///< the cost of the relaxed plan of h^add
  };

 /// constructor, on the STRIPS view of a task, which must outlive it

 RelaxedHeuristic( const StripsTask & task , Kind kind );

 /// the value on the state of the values s, one per variable

 [[nodiscard]] int operator()( const std::vector< int > & s ) const;
 //! [planning-sig-relaxed]

 private:

 struct Unary {
  int eff;                                   ///< the fact added
  int op;                                    ///< the operator
  int cost;                                  ///< its cost
  int npre;                                  ///< its preconditions
  };

 const StripsTask & f_task;                  ///< the task
 Kind f_kind;                                ///< the heuristic
 std::vector< Unary > v_unary;               ///< the unary operators
 std::vector< int > v_first;                 ///< CSR of the unary ops
 std::vector< int > v_of;                    ///< by precondition
 std::vector< int > v_free;                  ///< with no preconditions

 };  // end( class( RelaxedHeuristic ) )

/*--------------------------------------------------------------------------*/
/*------------------------------ CLASS LMCut -------------------------------*/
/*--------------------------------------------------------------------------*/
/// the landmark-cut heuristic of Helmert and Domshlak (ICAPS 2009)
/** Each round computes \f$ h^{\max} \f$ with the current costs, chooses
 * for each operator a precondition of largest \f$ h^{\max} \f$, and finds
 * in the justification graph so obtained the goal zone, i.e., the facts
 * that reach the goal through operators of cost zero, and the cut, i.e.,
 * the operators that lead into the goal zone from the facts reachable from
 * the state without entering it. The cut is a disjunctive action landmark:
 * the least cost \f$ m \f$ of its operators is added to the heuristic and
 * subtracted from the cost of each of them, until \f$ h^{\max} \f$ of the
 * goal is 0. The sum of the \f$ m \f$ is admissible, and it dominates
 * \f$ h^{\max} \f$.
 *
 * Among the preconditions of largest \f$ h^{\max} \f$ of an operator, the
 * one chosen when the goal zone is built is one already in the zone, else
 * one that no operator of cost zero adds, else the last in the sorted
 * order [see Lauer and Fickert, HSDIP 2020], which keeps the zone and the
 * cuts small; elsewhere it is the last. After a cut, \f$ h^{\max} \f$ is
 * not recomputed from scratch: since the costs only decrease, only the
 * facts whose value decreases, starting from the effects of the operators
 * of the cut, are settled again. With integer costs that are small w.r.t.
 * the number of facts, the queue of the Dijkstra algorithm is a bucket
 * queue. */

class LMCut {

 public:

 //! [planning-sig-lmcut]
 /// constructor, on the STRIPS view of a task, which must outlive it

 explicit LMCut( const StripsTask & task );

 /// the value on the state of the values s, one per variable

 [[nodiscard]] int operator()( const std::vector< int > & s ) const;
 //! [planning-sig-lmcut]

 private:

 const StripsTask & f_task;                  ///< the task
 int f_true;                                 ///< the fact that always holds
 int f_goal;                                 ///< the fact of the goal
 bool f_buckets;                             ///< a bucket queue
 std::vector< int > v_cost;                  ///< with the goal operator
 std::vector< int > v_pre_first;             ///< CSR of the preconditions
 std::vector< int > v_pre;                   ///< of each operator
 std::vector< int > v_add_first;             ///< CSR of the add lists
 std::vector< int > v_add;                   ///< of each operator
 std::vector< int > v_of_first;              ///< CSR of the operators
 std::vector< int > v_of;                    ///< by precondition
 std::vector< int > v_by_first;              ///< CSR of the operators
 std::vector< int > v_by;                    ///< by added fact

 };  // end( class( LMCut ) )

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS SASPatternDatabase ------------------------*/
/*--------------------------------------------------------------------------*/
/// the pattern database of a projection of a SAS+ task
/** The projection onto the pattern \f$ P \f$, a set of variables, keeps
 * the facts of the variables of \f$ P \f$ in the states, in the goal and
 * in the operators; the distances of all its abstract states to the
 * abstract goal, computed once by a Dijkstra search backward from the goal
 * states (each operator regressed, the variables of its effects with no
 * value before taking any value), are admissible and consistent estimates
 * of the distances of the states [see Edelkamp, ECP 2001]. The abstract
 * state of the values \f$ s \f$ is the index \f$ \sum_{ v \in P } s_v
 * m_v \f$, \f$ m_v \f$ being the product of the ranges of the variables
 * of \f$ P \f$ before \f$ v \f$. */

class SASPatternDatabase {

 public:

 //! [planning-sig-pdb]
 /// constructor, building the distances of the projection of task onto
 /// the given variables

 SASPatternDatabase( const SASTask & task , std::vector< int > pattern );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// a pattern of at most max_size abstract states
 /** The goal variables are added while the size allows, then, in the
  * order of their indices, the variables of the preconditions of the
  * operators that change a variable of the pattern (its parents in the
  * causal graph), as long as one of them fits. */

 [[nodiscard]] static std::vector< int > greedy_pattern(
                               const SASTask & task , std::size_t max_size );
 //! [planning-sig-pdb]

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the distance of the abstract state of the values s, one per variable

 [[nodiscard]] int operator()( const std::vector< int > & s ) const {
  std::size_t i = 0;
  for( std::size_t k = 0 ; k < v_pattern.size() ; ++k )
   i += std::size_t( s[ std::size_t( v_pattern[ k ] ) ] ) * v_mult[ k ];
  return( v_dist[ i ] );
  }

 /// the pattern

 [[nodiscard]] const std::vector< int > & pattern( void ) const noexcept {
  return( v_pattern );
  }

 /// the number of abstract states

 [[nodiscard]] std::size_t size( void ) const noexcept {
  return( v_dist.size() );
  }

 private:

 std::vector< int > v_pattern;              ///< the variables
 std::vector< std::size_t > v_mult;         ///< their multipliers
 std::vector< int > v_dist;                 ///< the distances

 };  // end( class( SASPatternDatabase ) )

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS SASMergeAndShrink -------------------------*/
/*--------------------------------------------------------------------------*/
/// the merge-and-shrink heuristic of a SAS+ task
/** An abstraction is a transition system whose states stand for sets of
 * states of the task, with a transition labeled by an operator \f$ o \f$
 * from \f$ a \f$ to \f$ b \f$ if \f$ o \f$ leads from a state of
 * \f$ a \f$ to one of \f$ b \f$; the distance of the abstract state of a
 * state to an abstract goal is an admissible and consistent estimate of its
 * distance to a goal [see Helmert, Haslum, Hoffmann and Nissim, JACM 2014].
 * The atomic abstraction of a variable has its values as states. The
 * abstraction is built by a linear merge: the variables are taken in the
 * order of the causal graph and of the goal (the first goal variable, then
 * repeatedly the variable of least index that is a parent, in the causal
 * graph, of one already taken, or else the next goal variable), and each
 * one is merged into the current abstraction by the synchronized product
 * with its atomic abstraction. Before each product the current abstraction
 * is shrunk to at most \f$ \lfloor N / | D_v | \rfloor \f$ states, so that
 * the product has at most \f$ N \f$, by the greedy bisimulation of
 * Nissim, Hoffmann and Helmert (IJCAI 2011): starting from the partition
 * of the states by their distance \f$ h \f$ to the goal, a block is split
 * by the labels and the blocks of the transitions \f$ ( a , o , b ) \f$
 * with \f$ h( a ) = c( o ) + h( b ) \f$, as long as the number of blocks
 * stays within the bound; a greedy bisimulation keeps \f$ h \f$ exact, and
 * any partition keeps it admissible. After each product the states that
 * reach no goal are pruned (they are dead ends), and so are, if
 * prune_unreachable, those not reachable from the initial one, which makes
 * the heuristic admissible only on the states reachable from the initial
 * state of the task: on another state it may return dead_end although a
 * goal is reachable from it. The variables that are not ancestors of the
 * goal in the causal graph are left out, which is a further abstraction.
 *
 * A state of the task is mapped to its abstract state by a table per merge
 * step, from the pair ( abstract state so far , value of the variable
 * merged ) to the abstract state after the step. */

class SASMergeAndShrink {

 public:

 //! [planning-sig-mas]
 /// constructor, building the abstraction of the task, of at most
 /// max_states states, with the abstract states not reachable from the
 /// abstract initial state pruned if prune_unreachable

 SASMergeAndShrink( const SASTask & task , std::size_t max_states ,
                    bool prune_unreachable = true );
 //! [planning-sig-mas]

 /// the distance of the abstract state of the values s, one per variable;
 /// dead_end if it reaches no abstract goal

 [[nodiscard]] int operator()( const std::vector< int > & s ) const {
  int a = 0;
  for( std::size_t k = 0 ; k < v_vars.size() ; ++k ) {
   a = v_table[ k ][ std::size_t( a ) * std::size_t( v_range[ k ] ) +
                     std::size_t( s[ std::size_t( v_vars[ k ] ) ] ) ];
   if( a < 0 )
    return( dead_end );
   }
  return( v_dist[ std::size_t( a ) ] );
  }

 /// the variables in the order of the merge

 [[nodiscard]] const std::vector< int > & variables( void ) const noexcept {
  return( v_vars );
  }

 /// the number of abstract states

 [[nodiscard]] std::size_t size( void ) const noexcept {
  return( v_dist.size() );
  }

 private:

 std::vector< int > v_vars;                 ///< the variables merged
 std::vector< int > v_range;                ///< their ranges
 std::vector< std::vector< int > > v_table; ///< the tables of the steps
 std::vector< int > v_dist;                 ///< the abstract distances

 };  // end( class( SASMergeAndShrink ) )

/*--------------------------------------------------------------------------*/
/*--------------------- CLASS SASCartesianAbstraction ----------------------*/
/*--------------------------------------------------------------------------*/
/// the Cartesian abstraction of a SAS+ task refined by counterexamples
/** An abstract state is a Cartesian set \f$ A_0 \times \cdots \times
 * A_{n-1} \f$, \f$ A_v \subseteq D_v \f$ nonempty, and the abstract states
 * partition the states of the task; there is a transition labeled by
 * \f$ o \f$ from \f$ a \f$ to \f$ b \neq a \f$ if \f$ o \f$ leads from a
 * state of \f$ a \f$ to one of \f$ b \f$, i.e., for each variable \f$ v
 * \f$, the value that \f$ o \f$ asks of \f$ v \f$, if any, is in \f$ A_v
 * \f$, and the value that it gives \f$ v \f$ is in \f$ B_v \f$, or, if
 * \f$ o \f$ does not change \f$ v \f$, \f$ A_v \cap B_v \neq \emptyset
 * \f$; an abstract state is a goal if it holds a state that satisfies the
 * goal. The abstraction starts from the single abstract state of all the
 * states and is refined by counterexample-guided abstraction refinement
 * (CEGAR) [see Seipp and Helmert, ICAPS 2013, and JAIR 2018]: an optimal
 * abstract plan from the abstract state of the initial state, found by
 * Dijkstra's algorithm, is traced on the task from the initial state, and
 * the first flaw met splits one abstract state in two along one variable.
 * The flaw is (i) an operator of the plan whose precondition \f$ v = p
 * \f$ does not hold in the current state \f$ s \f$, and the abstract state
 * of \f$ s \f$ is split into the values \f$ \{ p \} \f$ of \f$ v \f$ and
 * the others, (ii) a state \f$ o( s ) \f$ out of the next abstract state
 * \f$ b \f$ of the plan, on a variable \f$ v \f$ that \f$ o \f$ does not
 * change, and the abstract state \f$ a \f$ of \f$ s \f$ is split into the
 * values \f$ A_v \cap B_v \f$ and the others, or (iii) a last state that
 * misses the goal fact \f$ v = g \f$, and its abstract state is split into
 * \f$ \{ g \} \f$ and the others. Of the variables that offer a flaw of
 * the same step, the one whose abstract domain is the smallest fraction of
 * its domain is chosen (the most refined one), the least index on a tie.
 * The refinement stops when the plan traced is a plan of the task (the
 * value of the initial state is then exact), when the abstract initial
 * state reaches no abstract goal (the task is unsolvable), or when a limit
 * of the Limits is reached.
 *
 * The heuristic is the distance of the abstract state of a state to an
 * abstract goal, computed once by a Dijkstra search backward from the
 * abstract goals, admissible and consistent on every state, and dead_end
 * exactly on the abstract states that reach no abstract goal. A state is
 * mapped to its abstract state by the refinement hierarchy, a binary tree
 * whose inner nodes test whether the value of the variable of a split is
 * among those of the second part, in time \f$ O( k ) \f$ for a leaf of
 * depth \f$ k \f$.
 *
 * The goal and the costs of the operators may be given apart from those
 * of the task, which makes the abstraction one of a subtask [see
 * SASAdditiveCartesian]; saturated_costs() gives the least costs, not
 * above the costs used, that keep all its goal distances [see Seipp and
 * Helmert, ICAPS 2014]. The refinement is that of CartesianAbstraction
 * [see CartesianAbstraction.h] on the task seen as a FactoredDomain. */

class SASCartesianAbstraction {

 public:

 //! [planning-sig-cegar]
 /// the limits of the refinement
 struct Limits {
  std::size_t max_states = 1000;           ///< the most abstract states
  std::size_t max_transitions = 1000000;   ///< the most transitions
  double max_time = 0;                     ///< the seconds, 0 for no limit
  };

 /// constructor, refining the abstraction of the task within the limits

 explicit SASCartesianAbstraction( const SASTask & task ,
                                   const Limits & limits );

 /// constructor, refining the abstraction of the subtask of task with the
 /// given goal and costs, one per operator, within the limits

 SASCartesianAbstraction( const SASTask & task ,
                          std::span< const SASTask::Fact > goal ,
                          std::span< const int > cost ,
                          const Limits & limits );
 //! [planning-sig-cegar]

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the distance of the abstract state of the values s, one per variable;
 /// dead_end if it reaches no abstract goal

 [[nodiscard]] int operator()( const std::vector< int > & s ) const {
  return( v_dist[ std::size_t( state_of( s ) ) ] );
  }

 /// the abstract state of the values s, one per variable

 [[nodiscard]] int state_of( const std::vector< int > & s ) const {
  int k = 0;
  while( v_node[ std::size_t( k ) ].var >= 0 ) {
   const Node & x = v_node[ std::size_t( k ) ];
   k = v_split[ std::size_t( x.first + s[ std::size_t( x.var ) ] ) ] ?
       x.right : x.left;
   }
  return( v_node[ std::size_t( k ) ].left );
  }

 /// the number of abstract states

 [[nodiscard]] std::size_t size( void ) const noexcept {
  return( v_dist.size() );
  }

 /// the number of transitions between distinct abstract states

 [[nodiscard]] std::size_t transitions( void ) const noexcept {
  return( f_transitions );
  }

 /// true if the refinement found a plan of the (sub)task, whence the value
 /// of its initial state is its optimal cost

 [[nodiscard]] bool exact_init( void ) const noexcept { return( f_exact ); }

 /// the saturated costs, one per operator: the largest h( a ) - h( b ),
 /// and at least 0, over the transitions ( a , o , b ) with h( b ) finite

 [[nodiscard]] const std::vector< int > & saturated_costs( void ) const
  noexcept {
  return( v_saturated );
  }

 private:

 friend class SASAdditiveCartesian;

 SASCartesianAbstraction( void ) = default;

 /// takes the distances, the saturated costs and the hierarchy of the
 /// generic abstraction a [see CartesianAbstraction.h]
 template< class A >
 void assign( const A & a );

 struct Node {
  int var;                ///< the variable split, -1 on a leaf
  int first;              ///< its values in v_split
  int left;               ///< the child, or the abstract state of a leaf
  int right;              ///< the child of the values of the split
  };

 void build( const SASTask & task , std::span< const SASTask::Fact > goal ,
             std::span< const int > cost , const Limits & limits );

 std::vector< Node > v_node;           ///< the refinement hierarchy
 std::vector< char > v_split;          ///< the values of the splits
 std::vector< int > v_dist;            ///< the abstract goal distances
 std::vector< int > v_saturated;       ///< the saturated costs
 std::size_t f_transitions = 0;        ///< the transitions
 bool f_exact = false;                 ///< the plan traced is concrete

 };  // end( class( SASCartesianAbstraction ) )

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS SASAdditiveCartesian -----------------------*/
/*--------------------------------------------------------------------------*/
/// the Cartesian abstractions of the goal facts, under saturated cost
/// partitioning
/** For each fact \f$ g_i \f$ of the goal, in the order of the goal, a
 * SASCartesianAbstraction of the subtask whose goal is \f$ \{ g_i \} \f$
 * is refined with the remaining costs \f$ c_i \f$, \f$ c_1 = c \f$ the
 * costs of the task, and its saturated costs \f$ \sigma_i \leq c_i \f$
 * are subtracted, \f$ c_{i+1} = c_i - \sigma_i \f$ [see Seipp and
 * Helmert, ICAPS 2014, and JAIR 2018]. Since the distances of the
 * abstraction \f$ i \f$ are the same under \f$ \sigma_i \f$ as under \f$
 * c_i \f$, and \f$ \sum_i \sigma_i \leq c \f$, the sum \f$ h( s ) =
 * \sum_i h_i( s ) \f$ is admissible and consistent; it is dead_end if one
 * of the \f$ h_i \f$ is. The
 * limits on the abstract states and on the time are shared: each
 * abstraction gets those left divided by the number of the abstractions
 * left, the limit on the transitions holds for each one. An abstraction
 * whose initial state is a dead end ends the construction, since its
 * value alone is then dead_end. */

class SASAdditiveCartesian {

 public:

 //! [planning-sig-cegar-add]
 /// constructor, refining the abstractions of the goal facts of task
 /// within the limits, max_states and max_time being on their total

 SASAdditiveCartesian( const SASTask & task ,
                       const SASCartesianAbstraction::Limits & limits );
 //! [planning-sig-cegar-add]

 /// the sum of the distances of the abstract states of the values s, one
 /// per variable; dead_end if one of them is

 [[nodiscard]] int operator()( const std::vector< int > & s ) const {
  int h = 0;
  for( const auto & a : v_abs ) {
   const int x = a( s );
   if( x == dead_end )
    return( dead_end );
   h += x;
   }
  return( h );
  }

 /// the abstractions, in the order of the goal

 [[nodiscard]] const std::vector< SASCartesianAbstraction > &
  abstractions( void ) const noexcept {
  return( v_abs );
  }

 /// the number of abstract states of all the abstractions

 [[nodiscard]] std::size_t size( void ) const noexcept {
  std::size_t n = 0;
  for( const auto & a : v_abs )
   n += a.size();
  return( n );
  }

 private:

 std::vector< SASCartesianAbstraction > v_abs;   ///< the abstractions

 };  // end( class( SASAdditiveCartesian ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_SASHeuristics */

/*--------------------------------------------------------------------------*/
/*------------------------ End File SASHeuristics.h ------------------------*/
/*--------------------------------------------------------------------------*/
