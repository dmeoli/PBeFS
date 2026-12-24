/*--------------------------------------------------------------------------*/
/*----------------------------- File Domain.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the concepts a search problem has to satisfy in order to
 * be searched by the algorithms of the library, and for the few type
 * helpers built upon them.
 *
 * A domain describes an implicit state-space graph in the sense of
 * Edelkamp and Schroedl: an initial state, a goal predicate, and an
 * expansion procedure that enumerates the successors of a state together
 * with the cost of the edge and the heuristic value of the successor. All
 * the searches are templates over the domain, so that no virtual call is
 * paid in the inner loop [see Burns et al., SoCS 2012].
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

#ifndef __PBeFS_Domain
 #define __PBeFS_Domain
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <concepts>

#include <cstddef>

#include <cstdint>

#include <deque>

#include <limits>

#include <span>

#include <stdexcept>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/core/ModelEvents.h"

#include "PBeFS/core/SearchModel.h"

#include "PBeFS/core/SearchUtils.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// the direction of the changes of costs that a Domain makes: an
/// incremental search compiles out the repair of the direction that never
/// happens

enum class CostChanges {
 increase_only ,                                  ///< costs only go up
 decrease_only ,                                  ///< costs only go down
 both                                             ///< either way
 };

/*--------------------------------------------------------------------------*/
/// the counters of a successor pruning [see SuccessorPruning]

struct PruningStats {
 std::uint64_t states = 0;      ///< the states whose operators were counted
 std::uint64_t applicable = 0;  ///< their applicable operators
 std::uint64_t kept = 0;        ///< ... and those kept
 bool off = false;              ///< whether the pruning has been given up
 };

/*--------------------------------------------------------------------------*/
/// the switch-off of a successor pruning, shared by all its users
/** A pruning object [see SuccessorPruning] that may cost more than it
 * saves holds one: record( a , k ), called after pruning a state with
 * \f$ a \f$ applicable operators of which \f$ k \f$ are kept, adds them
 * to the counters, and once \f$ n \geq \f$ after states have been
 * recorded, the pruning is given up for good, off() turning true, if the
 * fraction pruned \f$ 1 - \sum k / \sum a \f$ is at most min_pruned
 * (the rule of the planners with stubborn sets, 1000 states and 0.2 [see
 * Röger et al., SoCS 2020, section 6]), or below it if strict. A state
 * with no applicable operator is not recorded: it counts neither among
 * the after states nor in the fraction, which is thus always defined at
 * the decision. counting() is true until the
 * decision (always false with enabled = false), so that the caller counts
 * the applicable operators only while they matter. The counters are
 * relaxed atomics: the copies of a Domain share the object, and so do the
 * workers of a parallel search, whence the moment of the decision depends
 * on their interleaving. The decision only ever turns the pruning off,
 * and since the pruning keeps, in each state on its own, what a search
 * needs [see SuccessorPruning], a search that sees some states pruned and
 * the others not stays exact. */

class PruningSwitchOff {

 public:

 /// constructor; throws std::invalid_argument if min_pruned is not in
 /// [ 0 , 1 ]

 explicit PruningSwitchOff( bool enabled = true , double min_pruned = 0.2 ,
                            std::uint64_t after = 1000 , bool strict = false )
  : f_enabled( enabled ) , f_strict( strict ) , f_min_pruned( min_pruned ) ,
    f_after( after ) {
  if( ! ( ( min_pruned >= 0 ) && ( min_pruned <= 1 ) ) )
   throw( std::invalid_argument( "PruningSwitchOff: min_pruned is not in "
                                 "[ 0 , 1 ]" ) );
  }

 /// whether the pruning has been given up

 [[nodiscard]] bool off( void ) const noexcept {
  return( f_off.load( std::memory_order_relaxed ) );
  }

 /// whether the states are still counted, i.e., the switch-off is enabled
 /// and has not decided yet

 [[nodiscard]] bool counting( void ) const noexcept {
  return( f_enabled && ! f_decided.load( std::memory_order_relaxed ) );
  }

 /// counts a state with a > 0 applicable operators, k of them kept, and
 /// decides once after states have been counted; nothing if a = 0;
 /// const, since the pruning objects call it from their const select()

 void record( std::uint64_t a , std::uint64_t k ) const noexcept {
  if( a == 0 )
   return;
  const std::uint64_t n = f_states.fetch_add( 1 , std::memory_order_relaxed )
                          + 1;
  const std::uint64_t na = f_applicable.fetch_add(
                            a , std::memory_order_relaxed ) + a;
  const std::uint64_t nk = f_kept.fetch_add( k , std::memory_order_relaxed )
                           + k;
  if( ( n >= f_after ) &&
      ! f_decided.exchange( true , std::memory_order_relaxed ) ) {
   const double pruned = 1 - double( nk ) / double( na );
   if( f_strict ? ( pruned < f_min_pruned ) : ( pruned <= f_min_pruned ) )
    f_off.store( true , std::memory_order_relaxed );
   }
  }

 /// the counters

 [[nodiscard]] PruningStats stats( void ) const noexcept {
  PruningStats r;
  r.states = f_states.load( std::memory_order_relaxed );
  r.applicable = f_applicable.load( std::memory_order_relaxed );
  r.kept = f_kept.load( std::memory_order_relaxed );
  r.off = off();
  return( r );
  }

 private:

 bool f_enabled;                                  ///< the options
 bool f_strict;
 double f_min_pruned;
 std::uint64_t f_after;
 mutable std::atomic< std::uint64_t > f_states{ 0 };      ///< the
 mutable std::atomic< std::uint64_t > f_applicable{ 0 };  ///< counters
 mutable std::atomic< std::uint64_t > f_kept{ 0 };
 mutable std::atomic< bool > f_decided{ false };  ///< whether decided
 mutable std::atomic< bool > f_off{ false };      ///< whether given up

 };  // end( class( PruningSwitchOff ) )

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS SuccessorBudget --------------------------*/
/*--------------------------------------------------------------------------*/
/// the budget of an expansion of a state s [see BudgetDomain]
/** value is \f$ L - g( s ) \f$, \f$ L \f$ being the largest f that the
 * search still expands, or the largest value of Cost (its infinity if it
 * has one) when the search has no such limit. */

template< class Cost >
struct SuccessorBudget {

 Cost value;                      ///< the budget on c( s , t ) + h( t )

 };  // end( struct( SuccessorBudget ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS WorkerIndex ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the index of the worker that expands a state [see WorkerDomain]

struct WorkerIndex {

 std::size_t value = 0;           ///< in [ 0 , p ) for p workers

 };  // end( struct( WorkerIndex ) )

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONCEPTS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

 /// a callable accepting a successor, used only to state the concepts
 template< class State , class Cost >
 struct successor_sink {
  void operator()( const State & , Cost , Cost ) const noexcept {}
  };

 /// a callable accepting a successor and its operator, used only to state
 /// the concepts
 template< class State , class Cost >
 struct op_sink {
  void operator()( const State & , Cost , Cost , std::uint8_t ) const
   noexcept {}
  };

 /// a callable accepting a predecessor, used only to state the concepts
 template< class State , class Cost >
 struct pred_sink {
  void operator()( const State & , Cost ) const noexcept {}
  };

 /// a callable accepting a successor without its heuristic, used only to
 /// state the concepts
 template< class State , class Cost >
 struct state_sink {
  void operator()( const State & , Cost ) const noexcept {}
  };

 /// a callable accepting a successor with its operator but no heuristic,
 /// used only to state the concepts
 template< class State , class Cost >
 struct deferred_op_sink {
  void operator()( const State & , Cost , std::uint8_t ) const noexcept {}
  };

 /// a callable accepting an index, used only to state the concepts
 struct index_sink {
  void operator()( std::size_t ) const noexcept {}
  };

 /// a callable accepting the events, used only to state the concepts
 template< class State , class Cost >
 struct event_sink {
  void operator()( const EdgeCostChanged< State , Cost > & ) const noexcept {}
  void operator()( const GoalChanged< State > & ) const noexcept {}
  };

 /// D declares, by its static member unit_undirected, that every edge costs
 /// 1 and has its opposite
 template< class D >
 concept UnitUndirected = requires { requires D::unit_undirected; };

 /// D declares, by its static member undirected or unit_undirected, that
 /// every edge has its opposite of the same cost
 template< class D >
 concept Undirected = UnitUndirected< D > ||
                      requires { requires bool( D::undirected ); };

 /// D declares, by its static member bipartite, that every cycle is even
 template< class D >
 concept Bipartite = requires { requires bool( D::bipartite ); };

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/// a search domain
/** A type D is a Domain if it provides:
 *
 * - the type state_type, a regular value type compared with ==;
 *
 * - the type cost_type, an arithmetic type for g, h and the edge costs;
 *
 * - initial_state(), the root of the search;
 *
 * - is_goal( s ), the goal predicate;
 *
 * - heuristic( s ), the estimate h( s ) of the cost from s to a goal,
 *   never negative (A* refuses a negative h at the initial state with
 *   std::invalid_argument, and with the contracts of ADS checks every h
 *   of a successor), 0 at a goal, infinite_cost() on a dead end;
 *
 * - hash( s ), a well spread 64-bit hash of s, used by the closed list;
 *
 * - for_each_successor( s , h_s , f ), which calls f( t , c , h_t ) for
 *   every successor t of s, c being the cost of the edge ( s , t ) and h_t
 *   = h( t ); the value h_s = h( s ) is passed in so that h_t can be
 *   computed incrementally. */

template< class D >
concept Domain = requires( const D & d , const typename D::state_type & s ,
                           typename D::cost_type h ) {
 typename D::state_type;
 typename D::cost_type;
 requires std::is_arithmetic_v< typename D::cost_type >;
 requires std::equality_comparable< typename D::state_type >;
 requires std::copyable< typename D::state_type >;
 { d.initial_state() } -> std::convertible_to< typename D::state_type >;
 { d.is_goal( s ) } -> std::convertible_to< bool >;
 { d.heuristic( s ) } -> std::convertible_to< typename D::cost_type >;
 { d.hash( s ) } -> std::convertible_to< std::uint64_t >;
 d.for_each_successor( s , h ,
                       detail::successor_sink< typename D::state_type ,
                                               typename D::cost_type >{} );
 };

/*--------------------------------------------------------------------------*/
/// a Domain whose states are described by a set of features
/** A state is a set of propositions x_0 , ... , x_n taken from a universe
 * of num_features() features, and for_each_feature( s , f ) calls f( i )
 * for every feature i that holds in s. This is what Zobrist hashing needs
 * [see Kishimoto, Fukunaga and Botea, AIJ 2013]. */

template< class D >
concept FeatureDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  { d.num_features() } -> std::convertible_to< std::size_t >;
  d.for_each_feature( s , detail::index_sink{} );
  };

/*--------------------------------------------------------------------------*/
/// a FeatureDomain that also gives the features changed by a move
/** for_each_feature_change( s , t , f ) calls f( i ) for every feature i
 * that holds in exactly one of s and of t, a successor of s: since a
 * Zobrist hash is the exclusive or of the entries of the features, the
 * hash of t is that of s with the entries of these features added, and it
 * costs as many lookups as the features that the move changes rather than
 * as the features of t [see Zobrist, 1970]. */

template< class D >
concept IncrementalFeatureDomain = FeatureDomain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  d.for_each_feature_change( s , s , detail::index_sink{} );
  };

/*--------------------------------------------------------------------------*/
/// a FeatureDomain that also provides a feature projection
/** abstract_feature( i ) maps the feature i to an abstract feature in
 * [ 0 , num_abstract_features() ): this is the projection A of Abstract
 * Zobrist hashing [see Jinnai and Fukunaga, JAIR 2017]. */

template< class D >
concept AbstractFeatureDomain = FeatureDomain< D > &&
 requires( const D & d , std::size_t i ) {
  { d.num_abstract_features() } -> std::convertible_to< std::size_t >;
  { d.abstract_feature( i ) } -> std::convertible_to< std::size_t >;
  };

/*--------------------------------------------------------------------------*/
/// a FeatureDomain whose features are split into groups
/** feature_group( i ) maps the feature i to a group in
 * [ 0 , num_feature_groups() ), the features of a group being mutually
 * exclusive, as the values of a variable of SAS+ (an atom group): a move
 * that deletes a feature of a group adds another one of the same group.
 * The automatic distributions [see AutoDistribution.h] partition the
 * transition graph of each group [see Jinnai and Fukunaga, JAIR 2017,
 * section 6]; without groups, they infer them from the moves. */

template< class D >
concept FeatureGroupDomain = FeatureDomain< D > &&
 requires( const D & d , std::size_t i ) {
  { d.num_feature_groups() } -> std::convertible_to< std::size_t >;
  { d.feature_group( i ) } -> std::convertible_to< std::size_t >;
  };

/*--------------------------------------------------------------------------*/
/// a FeatureDomain that lists its ground transitions
/** for_each_feature_transition( f ) calls f( i , j ) for every ground
 * operator and every feature i that it deletes and j that it adds in the
 * same group: the arcs of the domain transition graphs of SAS+, each
 * counted as many times as the operators that realize it, which are the
 * weights of the cut of GRAZHDA* [see Jinnai and Fukunaga, JAIR 2017,
 * section 6.2.1]. Without it, a FeatureModel counts the distinct operators
 * seen in its sample [see AutoDistribution.h]. */

template< class D >
concept FeatureTransitionDomain = FeatureDomain< D > &&
 requires( const D & d ) {
  d.for_each_feature_transition( []( std::size_t , std::size_t ) {} );
  };

/*--------------------------------------------------------------------------*/
/// a Domain with a state abstraction
/** abstract_state( s ) returns the image of s in an abstract space, coded
 * as an integer: it is the projection by which AHDA* keeps the successors
 * of a state on the same processor [see Burns et al., JAIR 2010]. */

template< class D >
concept AbstractStateDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  { d.abstract_state( s ) } -> std::convertible_to< std::uint64_t >;
  };

/*--------------------------------------------------------------------------*/
/// a Domain whose state space is partitioned into nblocks
/** Besides an abstraction with num_nblocks() abstract states, given by
 * nblock( s ), the Domain enumerates with for_each_nblock_successor( b , f )
 * the abstract successors of the nblock b, which define the duplicate
 * detection scope of Parallel Best-NBlock-First search [see Burns et al.,
 * JAIR 2010]. */

template< class D >
concept NBlockDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s , std::size_t b ) {
  { d.num_nblocks() } -> std::convertible_to< std::size_t >;
  { d.nblock( s ) } -> std::convertible_to< std::size_t >;
  d.for_each_nblock_successor( b , detail::index_sink{} );
  };

/*--------------------------------------------------------------------------*/
/// a Domain with a heuristic between any two states
/** pairwise_heuristic( s , t ) estimates the cost of a path from s to t; it
 * has to be forward-backward consistent, as required by PA*SE [see
 * Phillips, Likhachev and Koenig, ICAPS 2014]. */

template< class D >
concept PairwiseDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  { d.pairwise_heuristic( s , s ) }
   -> std::convertible_to< typename D::cost_type >;
  };

/*--------------------------------------------------------------------------*/
/// a Domain that estimates the number of edges from a state to a goal
/** distance( s ) estimates the number of edges of a cheapest path from s
 * to a goal, the \f$ d \f$ of the searches that prefer the nodes closer to
 * a goal in edges rather than in cost [see Thayer and Ruml, IJCAI 2011];
 * it need not be admissible, but it is never negative, and it is
 * \f$ h \f$ when every edge costs 1. */

template< class D >
concept DistanceDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  { d.distance( s ) } -> std::convertible_to< typename D::cost_type >;
  };

/*--------------------------------------------------------------------------*/
/// a Domain whose heuristic is computed for many states at once
/** heuristic_batch( s , h ) writes in h[ i ] the heuristic of the state
 * s[ i ], for the spans s and h of equal size: a learned heuristic on an
 * accelerator, or any heuristic whose cost per state falls with the
 * number of states, pays once per batch [see Agostinelli et al., Nature
 * Machine Intelligence 2019]. The searches that use it (BatchAStar, and
 * AStar and HDAStar with SearchOptions::batch_heuristic) ignore the h that
 * for_each_successor passes with each successor, which may then be 0. On
 * a DeadEndDomain, h[ i ] is heuristic_or_dead( s[ i ] ), i.e.,
 * infinite_cost() on a dead end. */

template< class D >
concept BatchHeuristicDomain = Domain< D > &&
 requires( const D & d , std::span< const typename D::state_type > s ,
           std::span< typename D::cost_type > h ) {
  d.heuristic_batch( s , h );
  };

/*--------------------------------------------------------------------------*/
/// the abstract feature of a feature that a projection ignores, i.e., whose
/// entry in the table of Zobrist hashing is 0

inline constexpr std::uint32_t no_abstract_feature = 0xFFFFFFFF;

/*--------------------------------------------------------------------------*/
/// the code of no operator: the op of the root, and of a state generated
/// by an operator that has no code; given as op, it skips no successor

inline constexpr std::uint8_t no_op = 0xFF;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain that knows the operator by which a state was generated
/** for_each_successor( s , h_s , op , f ) calls f( t , c , h_t , op_t ) for
 * every successor t of s except the one that the inverses of op lead to,
 * i.e., the parent, op being the code of the operator that generated s and
 * op_t that of the operator that generates t. With op = no_op (at the
 * root, or when the operator has no code) no successor is skipped, and a
 * Domain may give op_t = no_op to an operator it gives no code, e.g., one
 * without an inverse or beyond the codes below no_op [see Planning.h].
 * Since the costs are not negative, going back to the parent never gives
 * it a cheaper path, and the searches skip it without looking it up [see
 * Burns et al., SoCS 2012]. */

template< class D >
concept OperatorDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ,
           typename D::cost_type h , std::uint8_t op ) {
  d.for_each_successor( s , h , op , detail::op_sink<
                         typename D::state_type , typename D::cost_type >{} );
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// an OperatorDomain that undoes its operators
/** predecessor( s , op ) is the state that the operator op, of a code
 * other than no_op, turns into s, i.e., the parent of s when op is the
 * operator by which a search generated s. A node then needs no pointer to
 * its parent, since its operator gives the state of the parent, whose node
 * is found again in CLOSED, and the path is rebuilt from the goal backward
 * [see CompactNode]: the search tree is kept in the operators, a few bits
 * per node, instead of in pointers of 64 bits. A Domain is a
 * ReversibleDomain only if every operator it applies has a code below
 * no_op, as for the sliding-tile puzzles, the grids and the pancakes. */

template< class D >
concept ReversibleDomain = OperatorDomain< D > &&
 requires( const D & d , const typename D::state_type & s ,
           std::uint8_t op ) {
  { d.predecessor( s , op ) }
   -> std::convertible_to< typename D::state_type >;
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if every edge of the Domain d has its opposite of the same cost,
/// as D declares by its static member undirected (or unit_undirected), or
/// as d says by is_undirected() when it knows it only at run time (an
/// ExplicitGraph whose arcs are all edges); false if neither says so

template< class D >
[[nodiscard]] bool is_undirected( const D & d )
{
 if constexpr( detail::Undirected< D > )
  return( true );
 else
  if constexpr( requires { { d.is_undirected() }
                            -> std::convertible_to< bool >; } )
   return( bool( d.is_undirected() ) );
  else
   return( false );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// an OperatorDomain that prunes the moves a tree search need not try
/** for_each_tree_successor( s , h , op , f ) calls f( t , c , h_t , op_t )
 * as for_each_successor( s , h , op , f ), but it may skip more of the
 * successors: those of every sequence of two moves, op and op_t, that the
 * Domain declares redundant because another sequence, which it keeps,
 * reaches the same state at a cost not larger, such as two turns of the
 * same face of Rubik's cube or two moves of the same disk of the Towers of
 * Hanoi [see Korf, AAAI 1997]. Every path is then matched by a path of the
 * same end and of a cost not larger whose moves are all kept, so that a
 * search without duplicate detection (IDA*) stays complete and optimal;
 * the searches with a closed list do not use it, since the path kept may
 * go through a state closed with another operator. */

template< class D >
concept TreeOperatorDomain = OperatorDomain< D > &&
 requires( const D & d , const typename D::state_type & s ,
           typename D::cost_type h , std::uint8_t op ) {
  d.for_each_tree_successor( s , h , op , detail::op_sink<
                              typename D::state_type ,
                              typename D::cost_type >{} );
  };

/*--------------------------------------------------------------------------*/
/// a Domain whose moves all raise a level
/** level( s ) is a nonnegative integer that every move raises, and
 * max_level() the largest one, that of the goals: the state space is a
 * levelled graph, as the lattice of the alignment of several sequences,
 * whose level is the number of residues aligned. This is what the
 * hyperplane work distribution of Kobayashi, Kishimoto and Watanabe
 * (IJCAI 2011) needs [see HyperplaneDistribution]. */

template< class D >
concept LevelDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  { d.level( s ) } -> std::convertible_to< std::uint64_t >;
  { d.max_level() } -> std::convertible_to< std::uint64_t >;
  };

/*--------------------------------------------------------------------------*/
/// a Domain with a perfect hash of its states
/** perfect_hash( s ) is an injective map of the states to integers, used
 * by the HDA*[P] work distribution of Burns et al. (JAIR 2010). */

template< class D >
concept PerfectHashDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  { d.perfect_hash( s ) } -> std::convertible_to< std::uint64_t >;
  };

/*--------------------------------------------------------------------------*/
/// a Domain that enumerates the predecessors of a state
/** for_each_predecessor( s , f ) calls f( t , c ) for every state t with
 * an edge ( t , s ), c being its cost; the edges are those that
 * for_each_successor() gives at the same time. */

template< class D >
concept PredecessorDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  d.for_each_predecessor( s , detail::pred_sink< typename D::state_type ,
                                                 typename D::cost_type >{} );
  };

/*--------------------------------------------------------------------------*/
/// a source of the changes of the edges and goals of a Domain
/** drain_events( f ) calls f( e ) for every event e since the last call, an
 * EdgeCostChanged or a GoalChanged, and forgets them; the events of one
 * edge are coalesced into one, from the cost before the first change to
 * the cost after the last, and those that change nothing are dropped [see
 * Ramalingam and Reps, TR 1087, 1992, p. 2], but not across a change of a
 * goal told between them. It is the EventLog of an observable Domain
 * [see Modifications.h], the queue of the search that takes the events,
 * so that the Domain keeps none; the heuristic of the Domain must stay
 * consistent for every cost the edges take. */

template< class E >
concept EventSource = requires( E & e ) {
 typename E::state_type;
 typename E::cost_type;
 e.drain_events( detail::event_sink< typename E::state_type ,
                                     typename E::cost_type >{} );
 };

/*--------------------------------------------------------------------------*/
/// the direction of the changes of costs of D: its member cost_changes if
/// it declares one, CostChanges::both otherwise

template< class D >
[[nodiscard]] constexpr CostChanges cost_changes_of( void ) noexcept
{
 if constexpr( requires { { D::cost_changes } ->
                           std::convertible_to< CostChanges >; } )
  return( D::cost_changes );
 else
  return( CostChanges::both );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain that also enumerates the predecessors of a state, with the
/// heuristic of the backward search
/** Besides the Domain, D provides:
 *
 * - goal_state(), the one state for which is_goal() holds;
 *
 * - backward_heuristic( s ), an estimate of the cost of a path from the
 *   initial state to s;
 *
 * - for_each_predecessor( s , hb_s , f ), which calls f( t , c , hb_t ) for
 *   every state t with an edge ( t , s ) of cost c, hb_t being
 *   backward_heuristic( t ), computed incrementally from hb_s.
 *
 * This is what a bidirectional search needs: the backward search from the
 * goal follows the edges against their direction, guided by the backward
 * heuristic [see Chen et al., IJCAI 2017, section 3]. */

template< class D >
concept BidirectionalDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ,
           typename D::cost_type h ) {
  { d.goal_state() } -> std::convertible_to< typename D::state_type >;
  { d.backward_heuristic( s ) }
   -> std::convertible_to< typename D::cost_type >;
  d.for_each_predecessor( s , h , detail::successor_sink<
                           typename D::state_type , typename D::cost_type >{}
                          );
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a BidirectionalDomain that knows the operator by which a predecessor
/// was generated
/** for_each_predecessor( s , hb , op , f ) calls f( t , c , hb_t , op_t )
 * for every predecessor t of s but the one that the inverse of op leads
 * to, op being the operator by which the backward search generated s
 * (no_op at the goal), as OperatorDomain does for the successors. */

template< class D >
concept BackwardOperatorDomain = BidirectionalDomain< D > &&
 requires( const D & d , const typename D::state_type & s ,
           typename D::cost_type h , std::uint8_t op ) {
  d.for_each_predecessor( s , h , op , detail::op_sink<
                           typename D::state_type , typename D::cost_type >{}
                          );
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain with a positive lower bound on the costs of its edges
/** min_edge_cost() is the \f$ \epsilon > 0 \f$ of the bound
 * \f$ g_F( u ) + g_B( v ) + \epsilon \f$ of the bidirectional searches
 * [see Holte et al., AIJ 2017], 0 being allowed when no such bound is
 * known. */

template< class D >
concept MinCostDomain = Domain< D > && requires( const D & d ) {
 { d.min_edge_cost() } -> std::convertible_to< typename D::cost_type >;
 };

/*--------------------------------------------------------------------------*/
/// a Domain with more than one heuristic
/** num_heuristics() is the number \f$ m \geq 1 \f$ of heuristics, and
 * heuristic( s , i ) the value \f$ h_i( s ) \f$ of the i-th one, for
 * \f$ 0 \leq i < m \f$, \f$ h_0 \f$ being heuristic( s ). The greedy
 * searches alternate their queues over them, break the ties of one by
 * another, or keep the Pareto front of their vectors [see Röger and
 * Helmert, ICAPS 2010]. */

template< class D >
concept MultiHeuristicDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s , std::size_t i ) {
  { d.num_heuristics() } -> std::convertible_to< std::size_t >;
  { d.heuristic( s , i ) } -> std::convertible_to< typename D::cost_type >;
  };

/*--------------------------------------------------------------------------*/
/// a Domain that prefers some of the successors of a state
/** preferences( s ) returns a predicate p, computed once per expansion of
 * s, such that p( t ) is true if the successor t of s is preferred: the
 * helpful actions of the relaxed plan of FF [see Hoffmann and Nebel, JAIR
 * 2001], or the preferred operators of a heuristic [see Richter and
 * Helmert, ICAPS 2009], which the greedy searches put into queues of
 * their own and enforced hill-climbing may expand alone. */

template< class D >
concept PreferredDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  { d.preferences( s )( s ) } -> std::convertible_to< bool >;
  };

/*--------------------------------------------------------------------------*/
/// a Domain that generates the successors of a state without evaluating
/// them
/** for_each_successor_state( s , f ) calls f( t , c ) for every successor
 * t of s, c being the cost of the edge, without computing h( t ): the
 * search with deferred evaluation then computes h( t ) only for the
 * states that it selects [see Richter and Helmert, ICAPS 2009]. */

template< class D >
concept DeferredDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  d.for_each_successor_state( s , detail::state_sink<
                               typename D::state_type ,
                               typename D::cost_type >{} );
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a DeferredDomain that knows the operators
/** for_each_successor_state( s , op , f ) calls f( t , c , op_t ) for
 * every successor t of s but the one that the inverse of op leads to, op_t
 * being the operator of t, without computing h( t ) [see OperatorDomain]. */

template< class D >
concept DeferredOperatorDomain = DeferredDomain< D > && OperatorDomain< D > &&
 requires( const D & d , const typename D::state_type & s , std::uint8_t op ) {
  d.for_each_successor_state( s , op , detail::deferred_op_sink<
                               typename D::state_type ,
                               typename D::cost_type >{} );
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain whose heuristic proves dead ends
/** heuristic_or_dead( s ) is heuristic( s ), or infinite_cost() if the
 * heuristic proves that no goal is reachable from s. for_each_successor()
 * does not generate such states, and a search that evaluates the
 * successors itself [see DeferredDomain] stores them as closed. */

template< class D >
concept DeadEndDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  { d.heuristic_or_dead( s ) } -> std::convertible_to<
                                    typename D::cost_type >;
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain that tells whether its heuristic may be taken as consistent
/** consistent_heuristic() is false if \f$ h( s ) > c( s , t ) + h( t ) \f$
 * may hold on an edge of the graph that the searches see, and the domain
 * asks the searches not to rely on the consistency. The searches
 * that would drop the duplicates [see SearchOptions::drop_duplicates]
 * reopen them instead, as with the weight 1, since the dropping keeps the
 * bound \f$ w C^* \f$ only with a consistent heuristic [see Weight]; a
 * Domain that is not a ConsistencyDomain is taken as consistent. */

template< class D >
concept ConsistencyDomain = Domain< D > && requires( const D & d ) {
 { d.consistent_heuristic() } -> std::convertible_to< bool >;
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain whose states have a canonical order
/** order( s ) is a key of a totally ordered type, the same for the same
 * state at every call. When a path reaches a state v with the g that v
 * already has, AStar, BatchAStar and HDAStar make the end of that path the
 * parent of v if its key is smaller than that of the parent of v, without
 * reopening v; among the goals of the same g, the one of the smaller key
 * is kept. With the exhaustive termination [see SearchOptions::tie_gap_abs]
 * and a consistent heuristic, the path returned is then the canonical one
 * among the optimal paths, i.e., the one whose states, from the goal
 * backward, have the smallest keys, whatever the order of the expansions.
 * The edges of cost 0 must not close a cycle, which the parents would
 * otherwise do. A Domain without order() keeps the first parent of the
 * least g. The OPEN lists by default of AStar and BatchAStar on an
 * OrderedDomain break the ties of f and g by the smaller key [see
 * OrderedOpenList], so that the order of their expansions does not depend
 * on that of the successors. */

template< class D >
concept OrderedDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  { d.order( s ) } -> std::totally_ordered;
  };

/// the type of the keys of order() of an OrderedDomain D

template< OrderedDomain D >
using order_t = std::remove_cvref_t< decltype(
 std::declval< const D & >().order(
  std::declval< const typename D::state_type & >() ) ) >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain that lists the states that may dominate a state
/** dominators( s , out ) appends to out (which the search clears) the
 * states that may dominate s, in an order that depends on s alone; a
 * state a dominates s if every path from s to a goal has a counterpart
 * from a to a goal, not more costly, so that a reached with
 * \f$ g( a ) \leq g( s ) \f$ makes s useless. When AStar or BatchAStar
 * selects s, they look the candidates up in CLOSED in that order, and
 * drop s, counted in SearchStats::dominated, if one of them is stored with
 * a g not larger than that of s and has not been dropped itself. The
 * relation is the contract of the Domain: the search stays optimal if
 * every candidate a of s has the same rank as s, for a rank that grows
 * strictly along every edge (e.g., the depth in a layered graph), and the
 * counterpart from a of every path from s exists [see the manual, chapter
 * "Best-first search and A*"]. The sequential search of a B&B problem has
 * the same notion [see DominatingBranchAndBound], on nodes grouped by key
 * instead of states looked up. */

template< class D >
concept DominatingDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ,
           std::vector< typename D::state_type > & out ) {
  d.dominators( s , out );
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain whose expansion takes a budget
/** for_each_successor( s , b , f ) calls f( t , c , h_t ) as the
 * for_each_successor() of Domain does, but for a budget b on
 * \f$ c( s , t ) + h( t ) \f$, i.e., on \f$ f( t ) - g( s ) \f$: it may
 * skip a successor t of \f$ c( s , t ) + h( t ) > b.\mathrm{value} \f$,
 * strictly, and stop early the work that would produce only such
 * successors, but must give every successor within the budget. The
 * searches that take it [see for_each_child() with a budget] pass
 * \f$ L - g( s ) \f$, L being the largest f that they still expand, and
 * the largest value of the cost type when they have no such limit; they
 * drop themselves the successors beyond the budget that the Domain gives,
 * so that skipping them is never required. */

template< class D >
concept BudgetDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ,
           SuccessorBudget< typename D::cost_type > b ) {
  d.for_each_successor( s , b ,
                        detail::successor_sink< typename D::state_type ,
                                                typename D::cost_type >{} );
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain whose expansion takes the index of the worker
/** for_each_successor( s , w , f ) calls f( t , c , h_t ) as the
 * for_each_successor() of Domain does, w being the index of the worker
 * that expands s, 0 in a sequential search and in [ 0 , p ) in a search of
 * p workers, so that the Domain can keep a scratch space per worker. Two
 * calls with the same index never overlap in time. No state is expanded
 * by two workers at once, i.e., two calls of for_each_successor() (of any
 * variant) on the same state never overlap, in AStar, BatchAStar (whose
 * batch holds each node once) and FarmAStar (whose master puts aside a
 * node reopened while its expansion is out, until its task comes back),
 * and in HDAStar with HDAOptions::outsource 0 and a distribution that
 * gives each state one owner (not one with per_worker), since only the
 * owner of a state expands it; with outsource above 0 the owner may expand
 * again, reached by a cheaper path, a node that it has lent and that the
 * borrower is still expanding. The other parallel searches make no such
 * promise, and a Domain that keeps data per state must protect it. */

template< class D >
concept WorkerDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s , WorkerIndex w ) {
  d.for_each_successor( s , w ,
                        detail::successor_sink< typename D::state_type ,
                                                typename D::cost_type >{} );
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain whose expansion takes both the worker and the budget
/** for_each_successor( s , w , b , f ) is the expansion of WorkerDomain
 * with the budget of BudgetDomain. */

template< class D >
concept WorkerBudgetDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s , WorkerIndex w ,
           SuccessorBudget< typename D::cost_type > b ) {
  d.for_each_successor( s , w , b ,
                        detail::successor_sink< typename D::state_type ,
                                                typename D::cost_type >{} );
  };

/*--------------------------------------------------------------------------*/
/// the operators of a Domain D that a pruning object filters
/** D::operator_type [see PruningDomain]. */

template< class D >
using operator_t = typename D::operator_type;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the applicable operators of a state, generated at most once
/** The view that the searches give to SuccessorPruning::select(): get()
 * calls d.applicable_operators( s , v ) [see PruningDomain] at its first
 * call only, and gives v ever after, so that the operators applicable in
 * s are generated once per expansion, by the pruning object that needs
 * them, and not at all by the one that does not; computed() tells whether
 * they have been. When the pruning keeps all the operators after asking
 * for them, the searches apply those of get() instead of generating them
 * again. */

template< class D >
class ApplicableOperators {

 public:

 /// the view of the operators of s in d, kept in buf, which outlives it

 ApplicableOperators( const D & d , const typename D::state_type & s ,
                      std::vector< operator_t< D > > & buf ) noexcept
  : f_d( d ) , f_s( s ) , f_buf( buf ) {}

 /// the operators applicable in s, generated at the first call

 [[nodiscard]] std::span< const operator_t< D > > get( void ) const {
  if( ! f_done ) {
   f_buf.clear();
   f_d.applicable_operators( f_s , f_buf );
   f_done = true;
   }
  return( f_buf );
  }

 /// whether get() has generated them

 [[nodiscard]] bool computed( void ) const noexcept { return( f_done ); }

 private:

 const D & f_d;
 const typename D::state_type & f_s;
 std::vector< operator_t< D > > & f_buf;
 mutable bool f_done = false;

 };  // end( class( ApplicableOperators ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a pruning of the successors of the states of a Domain D
/** A type P is a SuccessorPruning of D if, for a const P p, a D d, a
 * state s of d and the view app of its applicable operators [see
 * ApplicableOperators], p.select( d , s , app , out ) either returns true
 * and fills out with operators applicable in s, the only ones whose
 * successors are then generated [see PruningDomain], or returns false, out
 * empty, and the successors of s are all generated (from app.get() if it
 * has been called); p.stats() gives its counters [see PruningStats], all
 * zero for a pruning that does not count. A pruning that needs the
 * applicable operators takes them from app.get(), which generates them
 * once for the pruning and the search; one that computes its set by
 * itself does not call it. The switch-off belongs to P [see
 * PruningSwitchOff], which then returns false once it has given up. Both
 * are called by many threads at once.
 *
 * The searches stay exact if the pruning is strongly safe [see Wehrle and
 * Helmert, ICAPS 2014, Proposition 1 and Theorem 1]: in each state s that
 * is not a goal and from which a goal is reachable, the operators kept
 * hold the first operator of a strongly optimal plan from s (an optimal
 * plan with the fewest operators of cost 0), and what is kept depends on
 * s only, or turns from pruned to all, as the switch-off does. Then every
 * search that sees the state space only through the successors of the
 * states it expands, with or without duplicate detection, with or without
 * reopening, finds a path as cheap as without the pruning, within the same
 * bound for a bounded suboptimal one; the orbit space search too, whose
 * states are canonical, when the pruning is evaluated on the canonical
 * state expanded [see Wehrle et al., IJCAI 2015, Theorem 1]. A pruning
 * that depends on the path to s, as the sleep sets do, is not of this
 * kind: select() sees s alone. The strong stubborn sets of planning are
 * strongly safe [see PlanningBase::stubborn()]. */

template< class P , class D >
concept SuccessorPruning = requires( const P & p , const D & d ,
                                     const typename D::state_type & s ,
                                     const ApplicableOperators< D > & app ,
                                     std::vector< operator_t< D > > & out ) {
 { p.select( d , s , app , out ) } -> std::convertible_to< bool >;
 { p.stats() } -> std::convertible_to< PruningStats >;
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain whose successors a pruning object may restrict
/** D::operator_type is the type of its operators, of its own choice (an
 * index, a pair, a pointer); pruning() is a pointer to its pruning
 * object, a SuccessorPruning of D, or nullptr if there is none (e.g.,
 * when an option turns it off); applicable_operators( s , v ) appends to
 * v the operators applicable in s, in the order of its successors; and
 * the successors by the operators of a span ops of them, applicable in s,
 * are given in one of two forms: for_each_successor_of( s , op , ops , f
 * ), which calls f( t , c , op_t ) but for the inverses of the operator
 * of code op [see DeferredOperatorDomain], or, for a Domain without the
 * codes of the operators, for_each_successor_of( s , ops , f ), which
 * calls f( t , c ); neither computes h( t ). The searches ask the pruning
 * object through for_each_child(), for_each_deferred_child() and
 * for_each_expanded_successor(), at no cost for a Domain that is not a
 * PruningDomain, and generate the applicable operators of a state at most
 * once [see ApplicableOperators]; the successors that the Domain itself
 * gives (by for_each_successor() and the others) are all of them, which
 * the path costs and the plans read. A search that also goes backward (the
 * bidirectional ones) or repairs its tree after a change of the costs (the
 * incremental ones) does not use the pruning. */

template< class D >
concept PruningDomain = Domain< D > &&
 requires { typename D::operator_type; } &&
 requires( const D & d , const typename D::state_type & s ,
           std::vector< typename D::operator_type > & v ) {
  { d.pruning() };
  requires std::is_pointer_v< decltype( d.pruning() ) >;
  requires SuccessorPruning< std::remove_cvref_t< decltype(
                              *d.pruning() ) > , D >;
  d.applicable_operators( s , v );
  } &&
 ( requires( const D & d , const typename D::state_type & s ,
             std::uint8_t op ,
             std::span< const typename D::operator_type > ops ) {
    d.for_each_successor_of( s , op , ops , detail::deferred_op_sink<
                              typename D::state_type ,
                              typename D::cost_type >{} );
    } ||
   requires( const D & d , const typename D::state_type & s ,
             std::span< const typename D::operator_type > ops ) {
    d.for_each_successor_of( s , ops , detail::state_sink<
                              typename D::state_type ,
                              typename D::cost_type >{} );
    } );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain with a cheap admissible heuristic besides its own
/** cheap_heuristic( s ) is a lower bound on the cost from s to a goal,
 * meant to be much cheaper to compute than heuristic( s ) (and weaker);
 * the lazy A* orders a new state by it until the state is selected [see
 * SearchOptions::lazy_heuristic]. */

template< class D >
concept CheapHeuristicDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  { d.cheap_heuristic( s ) } -> std::convertible_to<
                                  typename D::cost_type >;
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a value of the cheap heuristic, and whether it is the heuristic itself
/** value is a lower bound on the cost to a goal; if exact, it is
 * heuristic_or_dead() of the state [see DeadEndDomain], infinite_cost()
 * on a dead end, and a search need not compute that again. */

template< class Cost >
struct CheapEstimate {

 Cost value{};                    ///< the value
 bool exact = false;              ///< value is the heuristic of the state

 };  // end( struct( CheapEstimate ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a Domain whose cheap heuristic may tell that it is exact
/** cheap_estimate( s ) gives the value of the cheap heuristic of s [see
 * CheapHeuristicDomain], and true in CheapEstimate::exact when that value
 * is the heuristic of s itself, e.g., when a cheap test settles it; the
 * lazy A* then stores s with that value and does not compute the
 * heuristic of s when it selects s [see SearchOptions::lazy_heuristic].
 * A Domain without the member keeps the cheap heuristic as it is, never
 * exact [see cheap_estimate()]. */

template< class D >
concept ExactCheapHeuristicDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  { d.cheap_estimate( s ) } -> std::convertible_to<
                                 CheapEstimate< typename D::cost_type > >;
  };

/*--------------------------------------------------------------------------*/
/// a FeatureDomain whose goal is a conjunction of features
/** for_each_goal_feature( f ) calls f( i ) for every feature i of the goal,
 * a state being a goal if and only if it has all of them; the serialized
 * width search achieves them one at a time, and the width searches count
 * those still to achieve, \f$ \#g \f$ [see Lipovetzky and Geffner, ECAI
 * 2012 and AAAI 2017]. */

template< class D >
concept GoalFeatureDomain = FeatureDomain< D > &&
 requires( const D & d ) {
  d.for_each_goal_feature( detail::index_sink{} );
  };

/*--------------------------------------------------------------------------*/
/// a FeatureDomain that gives the relevant features of a state
/** for_each_relevant_feature( s , f ) calls f( i ) for every feature i of a
 * relaxed plan from s, the set R whose features reached on the path to a
 * state are counted by \f$ \#r \f$ in best-first width search [see
 * Lipovetzky and Geffner, AAAI 2017]. */

template< class D >
concept RelevantFeatureDomain = FeatureDomain< D > &&
 requires( const D & d , const typename D::state_type & s ) {
  d.for_each_relevant_feature( s , detail::index_sink{} );
  };

/*--------------------------------------------------------------------------*/
/// an OperatorDomain that generates the successors of a given
/// \f$ \Delta f \f$
/** for_each_successor_delta( s , h_s , op , delta , f ) calls f( t , c ,
 * h_t , op_t ) for those successors t of s, but the one that the inverse of
 * op leads to, whose \f$ \Delta f = c + h_t - h_s \f$ is delta (with real
 * costs, up to a slack such as that of cost_slack()), and returns the least
 * \f$ \Delta f \f$ above it of the others, or infinite_cost() if there is
 * none: the operator selection function of Enhanced Partial
 * Expansion A*, which never generates a successor that it does not put in
 * OPEN [see Goldenberg et al., JAIR 2014]. */

template< class D >
concept PartialExpansionDomain = OperatorDomain< D > &&
 requires( const D & d , const typename D::state_type & s ,
           typename D::cost_type h , std::uint8_t op ) {
  { d.for_each_successor_delta( s , h , op , h ,
                                detail::op_sink< typename D::state_type ,
                                               typename D::cost_type >{} ) }
   -> std::convertible_to< typename D::cost_type >;
  };

/*--------------------------------------------------------------------------*/
/// a Domain whose edges are evaluated one at a time
/** for_each_action( s , f ) calls f( a ) for every action a of s, an index
 * smaller than \f$ 2^{32} - 1 \f$, without evaluating the edge
 * \f$ ( s , a ) \f$, which costs little; evaluate_edge( s , h_s , a , f )
 * evaluates it, which may cost much (a collision check, a simulation), and
 * calls f( t , c , h_t ) if the edge exists, t being the state that a leads
 * to and c the cost of the edge, nothing otherwise. The successors given by
 * for_each_successor( s , h_s , f ) are those given by evaluate_edge on the
 * actions of s, so that a search by edges and one by states search the
 * same graph [see Mukherjee, Aine and Likhachev, SoCS 2022]. */

template< class D >
concept EdgeDomain = Domain< D > &&
 requires( const D & d , const typename D::state_type & s ,
           typename D::cost_type h , std::size_t a ) {
  d.for_each_action( s , detail::index_sink{} );
  d.evaluate_edge( s , h , a , detail::successor_sink<
                    typename D::state_type , typename D::cost_type >{} );
  };

/*--------------------------------------------------------------------------*/
/// an EdgeDomain whose edges are cheap or expensive to evaluate
/** expensive_edge( s , a ) tells, without evaluating it, whether the edge
 * \f$ ( s , a ) \f$ is expensive to evaluate: GePA*SE evaluates the cheap
 * edges of a state together, and each expensive one apart [see Mukherjee
 * and Likhachev, SoCS 2023]. */

template< class D >
concept HeterogeneousEdgeDomain = EdgeDomain< D > &&
 requires( const D & d , const typename D::state_type & s , std::size_t a ) {
  { d.expensive_edge( s , a ) } -> std::convertible_to< bool >;
  };

/*--------------------------------------------------------------------------*/
/// an EdgeDomain whose successors are known before the edges are evaluated
/** lazy_edge( s , h_s , a , f ) calls f( t , c , h_t ), at little cost, if
 * the edge \f$ ( s , a ) \f$ may exist, t being the state that a leads to
 * and c a lower bound on the cost of the edge, and nothing if the edge
 * surely does not exist; evaluate_edge then gives the same t and a cost not
 * smaller than c, or no edge. The heuristic has to be consistent also with
 * the costs c, as the lazy searches use them [see Mukherjee, Aine and
 * Likhachev, RA-L 2022]. */

template< class D >
concept LazyEdgeDomain = EdgeDomain< D > &&
 requires( const D & d , const typename D::state_type & s ,
           typename D::cost_type h , std::size_t a ) {
  d.lazy_edge( s , h , a , detail::successor_sink<
                typename D::state_type , typename D::cost_type >{} );
  };

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the state type of a Domain
template< Domain D >
using state_t = typename D::state_type;

/// the cost type of a Domain
template< Domain D >
using cost_t = typename D::cost_type;

namespace detail {

 /// the type of the costs stored in the nodes of D [see stored_cost_t]
 template< class D >
 struct StoredCost {
  using type = typename D::cost_type;
  };

 template< class D > requires requires { typename D::stored_cost_type; }
 struct StoredCost< D > {
  using type = typename D::stored_cost_type;
  };

 }  // end( namespace detail )

/// the type in which the nodes of the searches of a Domain D store g and
/// h: D::stored_cost_type if D declares it, cost_t< D > otherwise. A
/// Domain declares a type narrower than cost_t< D > (e.g., std::uint16_t
/// on the sliding-tile puzzles) only if the g and the finite h of its
/// stored states fit in it: a value that does not fit throws
/// std::overflow_error [see store_cost()], while the OPEN lists, the keys
/// and the arithmetic stay in cost_t< D >. An infinite h (a dead end, by
/// heuristic(), heuristic_or_dead() or a successor) is allowed: the
/// searches that store such nodes drop the state before the store, or
/// keep its node closed as a dead end without storing the value [see
/// dead_end_node()]

template< Domain D >
using stored_cost_t = typename detail::StoredCost< D >::type;

/// the operator that generated a state, kept in a message [see
/// OperatorDomain]; an empty type, with op always no_op, when D is not an
/// OperatorDomain, so that a message with [[no_unique_address]] on it does
/// not grow

template< class D >
struct OperatorOf {
 std::uint8_t op = no_op;                         ///< the operator
 constexpr OperatorOf( void ) = default;
 constexpr OperatorOf( std::uint8_t o ) : op( o ) {}
 };

template< class D > requires( ! OperatorDomain< D > )
struct OperatorOf< D > {
 static constexpr std::uint8_t op = no_op;        ///< no operator
 constexpr OperatorOf( void ) = default;
 constexpr OperatorOf( std::uint8_t ) {}
 };

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
namespace detail {

 /// the applicable operators and those kept by a pruning, one pair of
 /// buffers per depth of nesting, since the sink of a state may generate
 /// the successors of another
 template< class Op >
 class PrunedOps {
  public:
  PrunedOps( void ) : f_depth( depth() ) {
   if( buffers().size() <= f_depth )
    buffers().emplace_back();
   ++depth();
   }
  ~PrunedOps() { --depth(); }
  PrunedOps( const PrunedOps & ) = delete;
  PrunedOps & operator=( const PrunedOps & ) = delete;
  [[nodiscard]] std::vector< Op > & applicable( void ) const {
   return( buffers()[ f_depth ].first );
   }
  [[nodiscard]] std::vector< Op > & kept( void ) const {
   return( buffers()[ f_depth ].second );
   }
  private:
  using Pair = std::pair< std::vector< Op > , std::vector< Op > >;
  static std::deque< Pair > & buffers( void ) {
   thread_local std::deque< Pair > b;
   return( b );
   }
  static std::size_t & depth( void ) {
   thread_local std::size_t n = 0;
   return( n );
   }
  std::size_t f_depth;
  };

 /// calls f( t , c , op_t ) for the successors of s by the operators of
 /// ops, in the form that the PruningDomain D has, op_t = no_op for a D
 /// without the codes of the operators
 template< Domain D , class F >
 void for_each_successor_by( const D & d , const state_t< D > & s ,
                             std::uint8_t op ,
                             std::span< const operator_t< D > > ops ,
                             F && f ) {
  if constexpr( requires { d.for_each_successor_of( s , op , ops , f ); } )
   d.for_each_successor_of( s , op , ops , std::forward< F >( f ) );
  else
   d.for_each_successor_of( s , ops , [ & ]( const state_t< D > & t ,
                                             cost_t< D > c ) {
    f( t , c , no_op );
    } );
  }

 /// if D is a PruningDomain whose pruning keeps some operators of s, or
 /// has generated them all, calls f( t , c , op_t ) for their successors
 /// as for_each_successor_of() does and returns true; returns false
 /// otherwise, no operator of s having been generated
 template< Domain D , class F >
 bool for_each_pruned_child( const D & d , const state_t< D > & s ,
                             std::uint8_t op , F && f ) {
  if constexpr( PruningDomain< D > ) {
   if( const auto * p = d.pruning() ) {
    using Op = operator_t< D >;
    const PrunedOps< Op > buf;
    std::vector< Op > & kept = buf.kept();
    kept.clear();
    const ApplicableOperators< D > app( d , s , buf.applicable() );
    if( p->select( d , s , app , kept ) ) {
     for_each_successor_by( d , s , op , std::span< const Op >( kept ) ,
                            std::forward< F >( f ) );
     return( true );
     }
    if( app.computed() ) {             // all, already generated
     for_each_successor_by( d , s , op , app.get() ,
                            std::forward< F >( f ) );
     return( true );
     }
    }
   }
  else {
   static_cast< void >( d );
   static_cast< void >( s );
   static_cast< void >( op );
   static_cast< void >( f );
   }
  return( false );
  }

 /// as for_each_pruned_child(), calling f( t , c , h_t , op_t ) with h_t
 /// = heuristic_or_dead( t ), and not for a dead end [see DeadEndDomain]
 template< Domain D , class F >
 bool for_each_pruned_child_h( const D & d , const state_t< D > & s ,
                               std::uint8_t op , F & f ) {
  if constexpr( PruningDomain< D > ) {
   using Cost = cost_t< D >;
   constexpr Cost dead = std::numeric_limits< Cost >::has_infinity ?
                         std::numeric_limits< Cost >::infinity() :
                         std::numeric_limits< Cost >::max();
   return( for_each_pruned_child( d , s , op , [ & ](
                                   const state_t< D > & t , Cost c ,
                                   std::uint8_t ot ) {
            Cost ht;
            if constexpr( DeadEndDomain< D > ) {
             ht = Cost( d.heuristic_or_dead( t ) );
             if( ht == dead )
              return;
             }
            else
             ht = Cost( d.heuristic( t ) );
            f( t , c , ht , ot );
            } ) );
   }
  else {
   static_cast< void >( d );
   static_cast< void >( s );
   static_cast< void >( op );
   static_cast< void >( f );
   return( false );
   }
  }

 }  // end( namespace detail )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the successors of s but its parent, all of them
/** As for_each_child(), without the pruning of a PruningDomain: the
 * forward side of the bidirectional searches, whose backward side sees
 * all the edges, generates them all. */

template< Domain D , class F >
void for_each_unpruned_child( const D & d , const state_t< D > & s ,
                              cost_t< D > h , std::uint8_t op , F && f ) {
 if constexpr( OperatorDomain< D > )
  d.for_each_successor( s , h , op , std::forward< F >( f ) );
 else
  d.for_each_successor( s , h , [ & ]( const state_t< D > & t , cost_t< D > c ,
                                       cost_t< D > ht ) {
   f( t , c , ht , no_op );
   } );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the successors of s but its parent, when D knows the operators
/** Calls f( t , c , h_t , op_t ) for every successor t of s, s having been
 * generated by the operator op: without the one that the inverse of op
 * leads to and with op_t the operator of t if D is an OperatorDomain, with
 * all of them and op_t = no_op otherwise. If D is a PruningDomain, only
 * the successors of the operators that its pruning keeps [see
 * SuccessorPruning], h_t being then heuristic_or_dead( t ) and a dead end
 * not generated [see DeadEndDomain]. */

template< Domain D , class F >
void for_each_child( const D & d , const state_t< D > & s , cost_t< D > h ,
                     std::uint8_t op , F && f ) {
 if( ! detail::for_each_pruned_child_h( d , s , op , f ) )
  for_each_unpruned_child( d , s , h , op , std::forward< F >( f ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the successors of s but its parent, expanded by the worker w within
/// the budget b
/** As for_each_child( d , s , h , op , f ), but a Domain that is not an
 * OperatorDomain and whose pruning, if any, does not apply to s is
 * expanded by the variant of for_each_successor() that it has, in this
 * order of preference: with the worker and the budget [see
 * WorkerBudgetDomain], with the worker [see WorkerDomain], with the budget
 * [see BudgetDomain]; a Domain with none of them is expanded as by
 * for_each_child(). A Domain with both a worker and a budget variant but
 * not the joint one gets the worker only. */

template< Domain D , class F >
void for_each_child( const D & d , const state_t< D > & s , cost_t< D > h ,
                     std::uint8_t op , WorkerIndex w ,
                     SuccessorBudget< cost_t< D > > b , F && f ) {
 if constexpr( ( ! OperatorDomain< D > ) &&
               ( WorkerBudgetDomain< D > || WorkerDomain< D > ||
                 BudgetDomain< D > ) ) {
  static_cast< void >( h );
  if( detail::for_each_pruned_child_h( d , s , op , f ) )
   return;
  const auto g = [ & ]( const state_t< D > & t , cost_t< D > c ,
                        cost_t< D > ht ) { f( t , c , ht , no_op ); };
  if constexpr( WorkerBudgetDomain< D > )
   d.for_each_successor( s , w , b , g );
  else
   if constexpr( WorkerDomain< D > )
    d.for_each_successor( s , w , g );
   else
    d.for_each_successor( s , b , g );
  }
 else {
  static_cast< void >( w );
  static_cast< void >( b );
  for_each_child( d , s , h , op , std::forward< F >( f ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the successors of s but its parent, expanded by the worker w
/** As for_each_child() with the worker w and no limit on the budget, i.e.,
 * the largest value of the cost type (its infinity if it has one). */

template< Domain D , class F >
void for_each_child( const D & d , const state_t< D > & s , cost_t< D > h ,
                     std::uint8_t op , WorkerIndex w , F && f ) {
 using Cost = cost_t< D >;
 constexpr Cost none = std::numeric_limits< Cost >::has_infinity ?
                       std::numeric_limits< Cost >::infinity() :
                       std::numeric_limits< Cost >::max();
 for_each_child( d , s , h , op , w , SuccessorBudget< Cost >{ none } ,
                 std::forward< F >( f ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if the inverse of the operator of each successor of s leads back
/// to s, which the skip of the parent assumes [see OperatorDomain]
/** For each successor t of s, of operator op_t other than no_op, the
 * successors of t given op_t must be those of t given no_op but for
 * copies of s, i.e., what is skipped is the parent and nothing else; true
 * for a Domain that is not an OperatorDomain, which skips nothing. A
 * test of a Domain, of the cost of two expansions of each successor: the
 * searches do not call it. */

template< Domain D >
[[nodiscard]] bool inverse_leads_back( const D & d , const state_t< D > & s )
{
 if constexpr( OperatorDomain< D > ) {
  using S = state_t< D >;
  using C = cost_t< D >;
  std::vector< std::pair< S , C > > kids;
  std::vector< std::uint8_t > ops;
  d.for_each_successor( s , C( d.heuristic( s ) ) , no_op ,
                        [ & ]( const S & t , C , C ht , std::uint8_t ot ) {
   kids.emplace_back( t , ht );
   ops.push_back( ot );
   } );
  for( std::size_t i = 0 ; i < kids.size() ; ++i ) {
   if( ops[ i ] == no_op )
    continue;
   std::vector< S > all , kept;
   const auto & [ t , ht ] = kids[ i ];
   d.for_each_successor( t , ht , no_op ,
                         [ & ]( const S & u , C , C , std::uint8_t ) {
    all.push_back( u );
    } );
   d.for_each_successor( t , ht , ops[ i ] ,
                         [ & ]( const S & u , C , C , std::uint8_t ) {
    kept.push_back( u );
    } );
   for( const S & u : kept ) {     // kept within all, as a multiset
    const auto it = std::find( all.begin() , all.end() , u );
    if( it == all.end() )
     return( false );
    all.erase( it );
    }
   for( const S & u : all )        // what is skipped is the parent
    if( ! ( u == s ) )
     return( false );
   }
  }
 else {
  static_cast< void >( d );
  static_cast< void >( s );
  }
 return( true );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the successors of s that a search expands
/** Calls f( t , c , h_t ) for every successor t of s as
 * d.for_each_successor( s , h , f ) does, but only for the operators that
 * the pruning keeps if D is a PruningDomain [see for_each_child()]. */

template< Domain D , class F >
void for_each_expanded_successor( const D & d , const state_t< D > & s ,
                                  cost_t< D > h , F && f ) {
 auto g = [ & ]( const state_t< D > & t , cost_t< D > c , cost_t< D > ht ,
                 std::uint8_t ) { f( t , c , ht ); };
 if( ! detail::for_each_pruned_child_h( d , s , no_op , g ) )
  d.for_each_successor( s , h , std::forward< F >( f ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the successors of s but its parent, without their heuristic
/** Calls f( t , c , op_t ) for every successor t of s as for_each_child()
 * does, without computing h( t ) [see DeferredDomain], those of the
 * operators kept by the pruning if D is a PruningDomain. */

template< DeferredDomain D , class F >
void for_each_deferred_child( const D & d , const state_t< D > & s ,
                              std::uint8_t op , F && f ) {
 if( detail::for_each_pruned_child( d , s , op , f ) )
  return;
 if constexpr( DeferredOperatorDomain< D > )
  d.for_each_successor_state( s , op , std::forward< F >( f ) );
 else
  d.for_each_successor_state( s , [ & ]( const state_t< D > & t ,
                                         cost_t< D > c ) {
   f( t , c , no_op );
   } );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the heuristic of s, infinite_cost() if D proves s a dead end [see
/// DeadEndDomain]

template< Domain D >
[[nodiscard]] cost_t< D > heuristic_or_dead( const D & d ,
                                             const state_t< D > & s ) {
 if constexpr( DeadEndDomain< D > )
  return( cost_t< D >( d.heuristic_or_dead( s ) ) );
 else
  return( cost_t< D >( d.heuristic( s ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the cheap heuristic of s [see CheapHeuristicDomain], 0 if D has none

template< Domain D >
[[nodiscard]] cost_t< D > cheap_heuristic( const D & d ,
                                           const state_t< D > & s ) {
 if constexpr( CheapHeuristicDomain< D > )
  return( cost_t< D >( d.cheap_heuristic( s ) ) );
 else {
  static_cast< void >( d );
  static_cast< void >( s );
  return( cost_t< D >( 0 ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the cheap heuristic of s and whether it is exact: cheap_estimate() of an
/// ExactCheapHeuristicDomain, cheap_heuristic() not exact otherwise

template< Domain D >
[[nodiscard]] CheapEstimate< cost_t< D > > cheap_estimate(
 const D & d , const state_t< D > & s ) {
 if constexpr( ExactCheapHeuristicDomain< D > )
  return( CheapEstimate< cost_t< D > >( d.cheap_estimate( s ) ) );
 else
  return( CheapEstimate< cost_t< D > >{ cheap_heuristic( d , s ) ,
                                        false } );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the successors of s that a tree search tries
/** As for_each_child(), with the moves pruned by for_each_tree_successor()
 * if D is a TreeOperatorDomain [see TreeOperatorDomain], and then not by
 * the pruning of a PruningDomain. */

template< Domain D , class F >
void for_each_tree_child( const D & d , const state_t< D > & s ,
                          cost_t< D > h , std::uint8_t op , F && f ) {
 if constexpr( TreeOperatorDomain< D > )
  d.for_each_tree_successor( s , h , op , std::forward< F >( f ) );
 else
  for_each_child( d , s , h , op , std::forward< F >( f ) );
 }

/*--------------------------------------------------------------------------*/
/// the cost of the path from path.front() to path.back(), each step by the
/// cheapest edge between its two states (0 if the path is empty)
/** A search returns the cost of its path with it, and the g of a goal may
 * exceed the cost of the path that its parents give, when a node of the
 * path has been reached through a cheaper path after the goal was
 * generated: this is the cost of the path itself. The successors of a
 * DeferredDomain are generated without their heuristic, so that the
 * evaluations that the domain counts are those of the search alone. */

template< Domain D >
[[nodiscard]] cost_t< D > path_cost( const D & d ,
                                     const std::vector< state_t< D > > & path )
{
 cost_t< D > sum( 0 );
 for( std::size_t i = 1 ; i < path.size() ; ++i ) {
  bool found = false;
  cost_t< D > best( 0 );
  const auto edge = [ & ]( const state_t< D > & t , cost_t< D > c ) {
   if( ( t == path[ i ] ) && ( ! found || ( c < best ) ) ) {
    found = true;
    best = c;
    }
   };
  if constexpr( DeferredDomain< D > )
   d.for_each_successor_state( path[ i - 1 ] , edge );
  else
   d.for_each_successor( path[ i - 1 ] , cost_t< D >( d.heuristic(
                          path[ i - 1 ] ) ) ,
                         [ & ]( const state_t< D > & t , cost_t< D > c ,
                                cost_t< D > ) { edge( t , c ); } );
  sum += best;
  }
 return( sum );
 }

/*--------------------------------------------------------------------------*/
/// the predecessors of s but its child, when D knows the operators
/** Calls f( t , c , hb_t , op_t ) for every predecessor t of s, s having
 * been generated by the backward search by the operator op, as
 * for_each_child() does for the successors. */

template< BidirectionalDomain D , class F >
void for_each_parent( const D & d , const state_t< D > & s , cost_t< D > h ,
                      std::uint8_t op , F && f ) {
 if constexpr( BackwardOperatorDomain< D > )
  d.for_each_predecessor( s , h , op , std::forward< F >( f ) );
 else
  d.for_each_predecessor( s , h , [ & ]( const state_t< D > & t ,
                                         cost_t< D > c , cost_t< D > ht ) {
   f( t , c , ht , no_op );
   } );
 }

/*--------------------------------------------------------------------------*/
/// the number of heuristics of a Domain: num_heuristics() if it is a
/// MultiHeuristicDomain, 1 otherwise

template< Domain D >
[[nodiscard]] std::size_t heuristics_of( const D & d )
{
 if constexpr( MultiHeuristicDomain< D > )
  return( std::size_t( d.num_heuristics() ) );
 else {
  static_cast< void >( d );
  return( 1 );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the i-th heuristic of a Domain at s [see MultiHeuristicDomain], which
/// is heuristic( s ) for i = 0

template< Domain D >
[[nodiscard]] cost_t< D > heuristic_of( const D & d , const state_t< D > & s ,
                                        std::size_t i )
{
 if constexpr( MultiHeuristicDomain< D > )
  if( i != 0 )
   return( cost_t< D >( d.heuristic( s , i ) ) );
 static_cast< void >( i );
 return( cost_t< D >( d.heuristic( s ) ) );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Domain */

/*--------------------------------------------------------------------------*/
/*--------------------------- End File Domain.h ----------------------------*/
/*--------------------------------------------------------------------------*/
