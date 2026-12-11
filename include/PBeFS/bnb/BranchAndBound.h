/*--------------------------------------------------------------------------*/
/*------------------------- File BranchAndBound.h --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the best-first search with an incumbent, i.e., for
 * Branch-and-Bound (B&B): the concept BranchAndBound of a problem, its
 * options and its Solution, the queue of the open nodes, and the
 * sequential search BranchAndBoundSearch. The parallel searches are in
 * ParallelBranchAndBound.h, and the design is discussed in
 * docs/branch-and-bound.md.
 *
 * The values (bounds, feasible values, incumbent and absolute tolerance)
 * are of the value_type of the problem, double if it gives none: any signed
 * type with a total order for which BBValueTraits says what infinity is and
 * how large the tolerance of a gap is, e.g., a floating point type, an
 * integer one (whose bounds are then integer, which prunes the nodes whose
 * bound equals the incumbent) or a type of exact arithmetic for which the
 * caller specializes BBValueTraits; a maximization problem is solved by
 * negating them internally, so that the code below only minimizes.
 *
 * The sequential search is the following, with the notation of the page
 * "Branch-and-bound as best-first search" of the documentation and the
 * conventions of the pseudocode of the page "Best-first search and A*":
 * \f$ \beta( n ) \f$ is the bound of the node \f$ n \f$, inherited from its
 * parent until \f$ n \f$ is evaluated, \f$ z \f$ the incumbent value, Q the
 * queue of the open nodes, ordered by the key of the selection, \f$ \gamma \f$
 * the fraction plunge_gap of the dive, and the leaves are the nodes that the
 * search does not branch, which give the bound on the optimum:
 *
 * \code{.unparsed}
 *  1  procedure B&B(R)          ▷ the nodes to start from, {root} by default
 *  2     z ← the given incumbent, or ∞;  Q ← R;  d ← nil  ▷ d: the dive
 *  3     while Q ≠ ∅ or d ≠ nil do
 *  4        βmin ← the least bound of Q and of d
 *  5        if a limit is reached and not PRUNABLE(βmin) then break
 *  6        if PRUNABLE(βmin) then the nodes of Q and d are leaves;  break
 *  7        n ← d if d ≠ nil, else the first node of Q, removed;  d ← nil
 *  8        K ← PROCESS(n)
 *  9        if the selection is plunging and K ≠ ∅ then
 * 10           k ← the node of K of least bound
 * 11           βmin ← min(the least bound of Q, β(k))
 * 12           if z = ∞ or β(k) ≤ βmin + γ (z − βmin) then d ← k, taken from K
 * 13        push the nodes of K in Q
 * 14     the nodes left in Q and d are leaves             ▷ open by a limit
 * 15     return z, its node, and the bound min(z, least bound of the leaves)
 * 16  procedure PROCESS(n)
 * 17     if PRUNABLE(β(n)) then n is a leaf (pruned);  return ∅
 * 18     cutoff(z);  (β', infeasible, v) ← evaluate(n)
 * 19     if infeasible then n is a leaf (infeasible);  return ∅
 * 20     β(n) ← max(β(n), β')
 * 21     if v is given and v < z then z ← v;  n is the node of z
 * 22     if PRUNABLE(β(n)) then n is a leaf (pruned or feasible);  return ∅
 * 23     K ← ∅;  cutoff(z)
 * 24     for each child m of n, with its estimate e, given by branch(n) do
 * 25        β(m) ← max(β(n), e)
 * 26        if PRUNABLE(β(m)) then m is a leaf (pruned)
 * 27        else K ← K ∪ {m}
 * 28     if n has no child then n is a leaf
 * 29     return K
 * 30  procedure PRUNABLE(β)
 * 31     if z = ∞ then return β = ∞
 * 32     return β ≥ z − max(τ_a, τ_r |z|)
 * \endcode
 *
 * A node is pruned when it is generated (line 26), when it is extracted
 * (line 17, by an incumbent found after its generation) and after its
 * evaluation (line 22, by its own bound), with the absolute and relative
 * tolerances \f$ \tau_a \f$ and \f$ \tau_r \f$ (abs_gap and rel_gap); every
 * element of the set below \f$ z - \max \{ \tau_a , \tau_r |z| \} \f$ stays
 * in the subset of an open node, and hence the search may stop at line 6 as
 * soon as no open node can improve \f$ z \f$ by more than the tolerance. The
 * parallel searches use the same PROCESS, each with the incumbent it sees.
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

#ifndef __PBeFS_BranchAndBound
 #define __PBeFS_BranchAndBound
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <cmath>

#include <concepts>

#include <cstddef>

#include <cstdint>

#include <exception>

#include <functional>

#include <limits>

#include <memory>

#include <mutex>

#include <optional>

#include <type_traits>

#include <unordered_map>

#include <utility>

#include <vector>

#include "PBeFS/core/ModelEvents.h"

#include "PBeFS/core/SearchObserver.h"

#include "PBeFS/core/SearchUtils.h"

#include "PBeFS/bnb/BBLocality.h"

#include "ADS/priority/IndexedHeapPair.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// the order in which the open nodes are extracted
enum class Selection {
 best_first ,     ///< the least bound first
 depth_first ,    ///< the deepest node first
 breadth_first ,  ///< the shallowest node first, the oldest among those
 best_estimate ,  ///< the least estimate( n ) of the problem first
 plunging         ///< a dive into the children, then best-first
 };

/// how a B&B ended
enum class BBStatus {
 optimal ,      ///< the incumbent is optimal within the tolerance
 infeasible ,   ///< no feasible solution exists (nor was given)
 node_limit ,   ///< the limit on the evaluated nodes was reached first
 time_limit ,   ///< the time limit was reached first
 aborted        ///< an evaluation failed [see BasicEvaluation::error]
 };

/// the outcome of the evaluation of a node, with values of type V
/** With error, the evaluation failed (e.g., the solver of a relaxation
 * broke down) and the rest of the outcome is not read: the search stops
 * without an exception, every worker before its next node while those
 * evaluating a node finish it, and it returns the incumbent found so far
 * with BBStatus::aborted, the first failure (its node and the code of
 * the evaluator) in BBSolution::error and a bound that is not proven [see
 * BBSolution::bound_proven()]. */

template< class V = double >
struct BasicEvaluation {
 V bound = V( 0 );                ///< a bound on the values of the node
 bool infeasible = false;         ///< true if the node has no solution
 std::optional< V > feasible;     ///< a feasible value, n being its
                                  ///< solution, if there is one
 bool error = false;              ///< true if the evaluation failed
 std::int64_t error_code = 0;     ///< ... a code of the evaluator for it
 };

/// the outcome of the evaluation of a node, with values of type double
using Evaluation = BasicEvaluation<>;

/// why a node is a leaf of the tree explored
enum class BBLeafKind {
 open ,         ///< left open by a limit
 pruned ,       ///< its bound cannot improve the incumbent
 feasible ,     ///< evaluated with a feasible value, and not branched
 infeasible     ///< found infeasible
 };

/// what the search looks for
/** In the mode optimize the search seeks an optimal value, pruning the
 * nodes that cannot improve the incumbent. In the mode decide it seeks a
 * feasible value at least as good as the target of the options (any
 * feasible value if none is given): it prunes the nodes whose bound is
 * worse than the target, and it stops as soon as one is found. In the mode
 * enumerate it visits the whole tree, pruning only the infeasible nodes,
 * and counts the feasible values [see BBStats::solutions]; the incumbent is
 * then the best of them, and it prunes nothing. */
//! [branch-and-bound-sig-mode]
enum class BBMode {
 optimize ,     ///< an optimal value
 decide ,       ///< a value within the target, stopping at the first one
 enumerate      ///< every node, counting the feasible ones
 };
//! [branch-and-bound-sig-mode]

template< class V > struct BBValueTraits;

/// a leaf of the tree explored, or a node to start a search from
/** The bound is in the sense of the problem: \f$ -\infty \f$
 * (\f$ +\infty \f$ for a maximization) if none is known, \f$ +\infty \f$
 * (\f$ -\infty \f$) for an infeasible leaf. A pruned or open leaf may not
 * have been evaluated, its bound being then that of its parent or its
 * estimate. The bound of a feasible leaf with no child is its feasible
 * value, which is then the least of its subset, or the bound of its
 * evaluation if larger. value is the feasible value that
 * the evaluation of the leaf gave, i.e., the value of an element of its
 * subset, and none() of BBValueTraits if it gave none or if the leaf was
 * not evaluated; a search started from the leaf does not look at it. */

template< class Node , class V = double >
struct BBLeaf {
 Node node;                                ///< the node
 V bound;                                  ///< its bound
 unsigned depth = 0;                       ///< its depth in the tree
 BBLeafKind kind = BBLeafKind::open;       ///< why it is a leaf
 V value = BBValueTraits< V >::none();     ///< its feasible value, if any
 };

/// the first failed evaluation of a search [see BasicEvaluation::error]:
/// the node, its depth, the code of the evaluator and the worker (the rank
/// of the process in the searches over MPI) that evaluated it

template< class Node >
struct BBError {
 Node node;                   ///< the node whose evaluation failed
 unsigned depth = 0;          ///< its depth in the tree
 std::int64_t code = 0;       ///< the error_code of the evaluation
 unsigned worker = 0;         ///< the worker that evaluated it
 };

/// a child of a node, with its estimate and, if the evaluator found one
/// while branching, a feasible value of it [see BBEvaluator]
//! [branch-and-bound-sig-child]
template< class Node , class V = double >
struct BBChild {
 Node node;                   ///< the child
 V estimate;                  ///< a bound of it that is cheap to compute
 std::optional< V > feasible = std::nullopt;   ///< a value of an element
 };
//! [branch-and-bound-sig-child]

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS BBValueTraits ---------------------------*/
/*--------------------------------------------------------------------------*/
/// what the B&B needs to know of the type V of its values
/** The primary template serves the signed arithmetic types: infinity() is
 * the infinity of a floating point type and the largest value of an integer
 * one (whose opposite is then the least infinite value), none() the value
 * of a Solution with no feasible value (a quiet NaN, or infinity() if V has
 * none), and tolerance( z , a , r ) is \f$ \max \{ a , r |z| \} \f$, rounded
 * down for an integer type. within( b , l , z , g ) tells whether a bound
 * \f$ b \f$ is at most \f$ l + \gamma ( z - l ) \f$, false if \f$ l \f$ is
 * not finite, computed in V for a floating point type and in long double
 * for an integer one, which cannot overflow. A caller with another type of
 * values (e.g., the rationals of an exact arithmetic) specializes the
 * class with the same members. */

template< class V >
struct BBValueTraits {

 static_assert( std::is_arithmetic_v< V > && std::is_signed_v< V > ,
                "BBValueTraits: specialize it for a type that is not a "
                "signed arithmetic one" );

 /// the infinite value
 [[nodiscard]] static constexpr V infinity( void ) noexcept {
  if constexpr( std::numeric_limits< V >::has_infinity )
   return( std::numeric_limits< V >::infinity() );
  else
   return( std::numeric_limits< V >::max() );
  }

 /// the value of a Solution with no feasible value
 [[nodiscard]] static constexpr V none( void ) noexcept {
  if constexpr( std::numeric_limits< V >::has_quiet_NaN )
   return( std::numeric_limits< V >::quiet_NaN() );
  else
   return( infinity() );
  }

 /// true if v is finite
 [[nodiscard]] static constexpr bool finite( V v ) noexcept {
  return( ( v > - infinity() ) && ( v < infinity() ) );
  }

 /// the tolerance on the gap of the finite incumbent z, by the absolute
 /// tolerance a and the relative one r
 [[nodiscard]] static V tolerance( V z , V a , double r ) noexcept {
  if constexpr( std::is_floating_point_v< V > )
   return( std::max( a , V( r * std::abs( z ) ) ) );
  else {
   using L = long double;
   return( std::max( a , V( std::floor( L( r ) * std::abs( L( z ) ) ) ) ) );
   }
  }

 /// true if b is at most l + g ( z - l ), z being finite
 [[nodiscard]] static bool within( V b , V l , V z , double g ) noexcept {
  if( ! finite( l ) )
   return( false );
  if constexpr( std::is_floating_point_v< V > )
   return( b <= l + g * ( z - l ) );
  else {
   using L = long double;
   return( L( b ) <= L( l ) + L( g ) * ( L( z ) - L( l ) ) );
   }
  }

 };  // end( struct( BBValueTraits ) )

/*--------------------------------------------------------------------------*/
/// a type of values of a B&B: signed, totally ordered, made from an int,
/// and with its BBValueTraits

template< class V >
concept BBValue = std::totally_ordered< V > && std::copyable< V > &&
 std::constructible_from< V , int > &&
 requires( const V & a , double r ) {
  { - a } -> std::convertible_to< V >;
  { a - a } -> std::convertible_to< V >;
  { BBValueTraits< V >::infinity() } -> std::convertible_to< V >;
  { BBValueTraits< V >::none() } -> std::convertible_to< V >;
  { BBValueTraits< V >::finite( a ) } -> std::convertible_to< bool >;
  { BBValueTraits< V >::tolerance( a , a , r ) } -> std::convertible_to< V >;
  { BBValueTraits< V >::within( a , a , a , r ) }
   -> std::convertible_to< bool >;
  };

namespace detail {
 /// a callable accepting a child and its estimate, used only to state the
 /// concepts
 template< class N , class V >
 struct bb_sink {
  void operator()( const N & , V ) const noexcept {}
  void operator()( const N & , V , std::optional< V > ) const noexcept {}
  };

 /// the value_type of the problem P, double if it gives none
 template< class P >
 struct bb_value { using type = double; };

 template< class P > requires requires { typename P::value_type; }
 struct bb_value< P > { using type = typename P::value_type; };
 }  // end( namespace detail )

/// the type of the values of the B&B problem P: its value_type, or double
template< class P >
using bb_value_t = typename detail::bb_value< P >::type;

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONCEPTS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the children of a node, given one at a time
/** next() gives the next child of the node with its estimate, or nothing
 * when there are no more; a search that stops early (e.g., a depth-first
 * one that prunes the rest of the children) never asks for the others, so
 * that they are never built. */

//! [branch-and-bound-sig-cursor]
template< class C , class N , class V = double >
concept BBCursor = requires( C & c ) {
 { c.next() } -> std::convertible_to< std::optional< BBChild< N , V > > >;
 };
//! [branch-and-bound-sig-cursor]

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// what evaluates and branches the nodes of a B&B
/** evaluate( n ) returns the Evaluation of the node n, possibly storing in
 * n what the branching needs, and either branch( n , sink ) calls
 * sink( c , e ) for every child c of the evaluated node n, e being a bound
 * of c that is cheap to compute (typically the bound of n), or
 * children( n ) returns a BBCursor that gives the children one at a time
 * (the lazy children), so that a depth-first search builds only those it
 * visits; an evaluator may give both, and the searches that take all the
 * children at once use branch( n , sink ) when it is there.
 *
 * An evaluator that evaluates each child as soon as it generates it (the
 * eager evaluation, which makes e the bound of the child) may find a
 * feasible value v of the child on the way: it then calls
 * sink( c , e , v ), v being an std::optional of V, or gives v in the
 * member feasible of the BBChild, and the searches built on the procedure
 * PROCESS (all but the skeletons and the intervals) offer v to the
 * incumbent at once, the child being the node of the incumbent if v
 * improves it. The value is offered again when the child is evaluated, if
 * evaluate( c ) gives it, and it is counted among the solutions only then;
 * without it the incumbent waits for the extraction of the child, which a
 * best-first search delays until every node of smaller bound is evaluated.
 *
 * Optionally, the evaluator may give child( n , k ), which returns the
 * child k (counted from 0) of n as an std::optional of BBChild, empty if n
 * has fewer children, without n being evaluated: the searches that rebuild
 * a node from the path of the choices that lead to it [see
 * SkeletonBranchAndBound] then follow the path by it alone, and otherwise
 * they evaluate each node of the path and take its child k; either way, the
 * children of a node must come in an order that depends on the node alone,
 * and child( n , k ) must give the k-th of them.
 *
 * Optionally, the evaluator may give cutoff( z ), which the searches call
 * before each evaluate( n ) and branch( n , sink ) with the incumbent value
 * z (in the sense of the problem, infinite when there is none, and always
 * in the modes decide and enumerate [see BBMode]), e.g., to stop the
 * relaxation of a node as soon as it is proven not to improve z, the node
 * being then found infeasible. A worker should take z from here rather
 * than from a value it shares with the others: in the deterministic search
 * z is the incumbent of the start of the round [see
 * DeterministicBranchAndBound], so that the evaluation does not depend on
 * what the other workers find meanwhile.
 *
 * Optionally, the evaluator may give share( n ), n being a const node,
 * which a parallel search calls just before it puts the open node n where
 * another worker may take it (a hand-off): an evaluator whose state is
 * expensive to rebuild (e.g., the warm start of a relaxation) attaches to
 * n, in a member of its node type that the searches never read, what the
 * worker that takes n needs, and the evaluate( n ) and branch( n , sink )
 * of that worker, which has no hook of its own, find it there. The node
 * is the child that travels or, with the lazy children and the frames of
 * the skeletons, the parent that travels with the cursor of its children,
 * which the evaluator lets see the attachment of the parent (e.g., by a
 * pointer to a slot of the parent that share() fills). share() may change
 * the counts and the times of a search, never its correctness, the bounds
 * staying valid (as with move_cost( n )); a second call on the same node
 * has to be harmless; it is never called with one worker, nor by the
 * sequential and the MPI searches, nor by the deterministic one unless
 * share_deterministic of its options asks it; what it attaches,
 * and the memory of it, is the business of the evaluator. The evaluator
 * stands where it produced n (on the parent of a child, on the parent
 * itself) but in the hand-offs that come after its worker has moved on,
 * where share() takes what it attaches from n; section 13.24 of the manual
 * lists where each search calls it. */

template< class W , class N , class V = double >
concept BBEvaluator = requires( W & w , N & n ) {
 { w.evaluate( n ) } -> std::convertible_to< BasicEvaluation< V > >;
 } && ( requires( W & w , const N & cn ) {
         w.branch( cn , detail::bb_sink< N , V >{} );
         } ||
        requires( W & w , const N & cn ) {
         { w.children( cn ) } -> BBCursor< N , V >;
         } );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// an evaluator that gives the lazy children [see BBEvaluator]

//! [branch-and-bound-sig-lazy]
template< class W , class N , class V = double >
concept LazyBBEvaluator = BBEvaluator< W , N , V > &&
 requires( W & w , const N & cn ) {
  { w.children( cn ) } -> BBCursor< N , V >;
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// an evaluator that gives the child k of a node [see BBEvaluator]

template< class W , class N , class V = double >
concept IndexedBBEvaluator = BBEvaluator< W , N , V > &&
 requires( W & w , const N & cn , std::size_t k ) {
  { w.child( cn , k ) }
   -> std::convertible_to< std::optional< BBChild< N , V > > >;
  };
//! [branch-and-bound-sig-lazy]

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a B&B problem
/** A type P is a BranchAndBound problem if it provides the copyable type
 * node_type, the constant sense, the method root() giving the node of the
 * whole set, optionally the type value_type of its values [see BBValue],
 * double if it gives none, and either the methods evaluate( n ) and
 * branch( n , sink ) of a BBEvaluator, which have to be safe to call
 * concurrently in a parallel search, or make_worker( i ), which returns the
 * BBEvaluator of the worker i (e.g., one with its own copy of a model and
 * of a solver).
 *
 * Optionally, P may give hash( n ), which the distributed search uses to
 * send n to its owner, estimate( n ), the estimate of the best
 * feasible value under n that orders the nodes with
 * Selection::best_estimate, and move_cost( n ), the cost (a double, 1 if
 * not given) of moving an evaluator from the parent of n to n and back,
 * which the searches that weigh the moves between nodes use [see
 * BBLocality.h and BBLocalOptions].
 *
 * A copy of a node is a node of its own: the dive of the SelfSplit
 * evaluates and branches a copy of an open node [see split_dive], which
 * has to leave that node as it was; a node_type that shares its state
 * among its copies (e.g., a std::shared_ptr) has to copy that state. */

//! [branch-and-bound-sig-concept]
template< class P >
concept BranchAndBound = requires( const P & p , unsigned i ) {
 typename P::node_type;
 requires std::copyable< typename P::node_type >;
 requires BBValue< bb_value_t< P > >;
 { P::sense } -> std::convertible_to< Sense >;
 { p.root() } -> std::convertible_to< typename P::node_type >;
 } && ( BBEvaluator< const P , typename P::node_type , bb_value_t< P > > ||
        requires( const P & p , unsigned i ) {
         { p.make_worker( i ) }
          -> BBEvaluator< typename P::node_type , bb_value_t< P > >;
         } );
//! [branch-and-bound-sig-concept]

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a B&B problem that gives a hash of its nodes

template< class P >
concept HashedBranchAndBound = BranchAndBound< P > &&
 requires( const P & p , const typename P::node_type & n ) {
  { p.hash( n ) } -> std::convertible_to< std::uint64_t >;
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a B&B problem that estimates the best feasible value under a node

template< class P >
concept EstimatingBranchAndBound = BranchAndBound< P > &&
 requires( const P & p , const typename P::node_type & n ) {
  { p.estimate( n ) } -> std::convertible_to< bb_value_t< P > >;
  };

namespace detail {
 /// the state by which the dominance of P compares the node n:
 /// dominance_state( n ) if P gives it, a copy of n otherwise
 template< class P >
 auto bb_dominance_state( const P & p , const typename P::node_type & n ) {
  if constexpr( requires { p.dominance_state( n ); } )
   return( p.dominance_state( n ) );
  else {
   ( void ) p;
   return( typename P::node_type( n ) );
   }
  }
 }  // end( namespace detail )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a B&B problem that gives a dominance between its nodes
/** dominance_key( n ) groups the nodes, and dominates( a , b ) tells, for
 * the states a and b of two nodes of the same key, that the first
 * dominates the second; the state of a node is dominance_state( n ) if P
 * gives it (e.g., the part of the node that the test reads), the node
 * itself otherwise. With BasicBBOptions::dominance, the sequential search
 * keeps the states of the nodes it pushes, discards a child dominated by
 * one of them when it is generated and an open node strictly dominated by
 * one of them when it is extracted [see BranchAndBoundSearch]. It stays
 * exact if (D1) when dominates( a , b ), each element of the subset of
 * the node of b has a value not better than that of some element of the
 * subset of the node of a, (D2) dominates() is a preorder (reflexive and
 * transitive), and (D3) dominates( a , b ) holds only if the two nodes have
 * the same rank, for a rank of the nodes that grows strictly from a node
 * to each of its children (e.g., the depth); nodes of different keys are
 * never compared. */

template< class P >
concept DominatingBranchAndBound = BranchAndBound< P > &&
 requires( const P & p , const typename P::node_type & n ) {
  { p.dominance_key( n ) } -> std::convertible_to< std::uint64_t >;
  { p.dominates( detail::bb_dominance_state( p , n ) ,
                 detail::bb_dominance_state( p , n ) ) }
   -> std::convertible_to< bool >;
  };

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS BBLocalOptions --------------------------*/
/*--------------------------------------------------------------------------*/
/// the selection by locality of a B&B with values of type V
/** With select, a worker extracts, among the open nodes it can choose from
 * whose bound is at most \f$ \underline{\beta} + w \f$, the one of least
 * move cost \f$ d \f$ from the last node it evaluated [see BBLocality.h],
 * the ties going by the order of the selection, where
 * \f$ \underline{\beta} \f$ is the least of their bounds and
 * \f$ w = \max \{ \omega_a , \omega_r ( z - \underline{\beta} ) \} \f$
 * the window, \f$ \omega_a \f$ being abs and \f$ \omega_r \f$ gap
 * (\f$ w = \omega_a \f$ while there is no incumbent \f$ z \f$); at most
 * scan nodes, taken in the order of the selection, are looked at in a
 * queue of a single worker (in a local queue of the affinity, its nodes in
 * the window, at most batch), and at most locked_scan in a queue under a lock
 * (the shared queue and the pool of the affinity), where the scan is made
 * only by a worker that finds the lock free and, with the default 1, never,
 * since the nodes looked at are popped and pushed back while the other
 * workers wait. With \f$ w = 0 \f$ the selection is still exact
 * best-first, the distance breaking only the ties of the bound. With count,
 * the move costs between the nodes evaluated one after the other by each
 * worker are summed in BBStats::moved, with no change of the selection. The
 * selection applies to best-first and to the extractions of plunging from
 * the queue, in the sequential search, the shared queue and the affinity
 * [see AffinityBranchAndBound.h], while count applies to them and to the
 * work stealing. */

//! [branch-and-bound-sig-local]
template< class V = double >
struct BBLocalOptions {
 bool select = false;          ///< the nodes chosen by their move cost
 bool count = false;           ///< the move costs counted
 V abs = V( 0 );               ///< the absolute part of the window
 double gap = 0;               ///< the part of the window relative to the gap
 std::size_t scan = 16;        ///< the most nodes looked at
 std::size_t locked_scan = 1;  ///< ... in a queue under a lock
 };
//! [branch-and-bound-sig-local]

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS BBOptions -----------------------------*/
/*--------------------------------------------------------------------------*/
/// the options of a B&B with values of type V
/** A node is pruned when its bound cannot improve the incumbent \f$ z \f$
 * by more than the tolerance \f$ \max \{ \tau_a , \tau_r |z| \} \f$,
 * \f$ \tau_a \f$ being abs_gap and \f$ \tau_r \f$ rel_gap, and the search
 * ends when no open node can. With Selection::plunging, the best child of
 * the node just branched is extracted next (a dive) if its bound is at most
 * \f$ \underline{\beta} + \gamma ( z - \underline{\beta} ) \f$,
 * \f$ \gamma \f$ being plunge_gap and \f$ \underline{\beta} \f$ the least
 * open bound, and always while there is no incumbent. With keep_frontier,
 * the Solution holds the leaves of the tree explored [see BBSolution], from
 * which a later search can start again [see BranchAndBoundSearch::solve()],
 * and with keep_open_only too it holds only those left open by a limit,
 * which is what a checkpoint needs [see BBCheckpoint.h]. With prune_level,
 * the children of a node are taken to come in the order of their estimates,
 * the best first, so that once a child is pruned when it is generated so
 * are the children after it, which the depth-first searches with the lazy
 * children then never build [see BBEvaluator]. With lazy_children, the
 * sequential search takes the children of a lazy evaluator one at a time
 * as well, keeping in its queue only the next child of each node branched
 * [see BranchAndBoundSearch], and so do the shared, the stealing and the
 * affinity searches [see SharedBranchAndBound, StealingBranchAndBound and
 * AffinityBranchAndBound] (the other parallel searches ignore it). The
 * mode says what the search looks for
 * [see BBMode], and target is the value of the mode decide. With
 * dominance, the sequential search of a DominatingBranchAndBound discards
 * the nodes dominated by those it has pushed, in the modes optimize and
 * decide (the parallel searches, and the mode enumerate, ignore it). */

//! [branch-and-bound-sig-options]
template< class V = double >
struct BasicBBOptions {

 Selection selection = Selection::best_first;   ///< the order of the nodes
 BBMode mode = BBMode::optimize;   ///< what the search looks for
 std::optional< V > target;     ///< the value sought by the mode decide
 V abs_gap = V( 0 );           ///< the absolute tolerance on the gap
 double rel_gap = 0;           ///< the relative tolerance on the gap
 double plunge_gap = 0.5;      ///< how far from the best bound a dive goes
 std::optional< V > incumbent;  ///< a known feasible value, if any
 /// a value that the search reads at each extraction and prunes by when it
 /// is better than its incumbent, e.g., the incumbent of other searches
 /// running at the same time; the Solution has only the feasible values
 /// that the search itself finds (or incumbent), so that it is infeasible
 /// when none of them is better than the values read, and its bound is
 /// still that of the subtrees searched
 std::function< V( void ) > shared_incumbent;
 std::size_t node_limit = 0;   ///< evaluated nodes (0 = no limit)
 double time_limit = 0;        ///< seconds (0 = no limit)
 bool keep_frontier = false;   ///< keep the leaves of the tree explored
 bool keep_open_only = false;  ///< ... only those left open by a limit
 bool prune_level = false;     ///< the children come by their estimates
 bool lazy_children = false;   ///< the children taken one at a time
 bool dominance = false;       ///< the dominated nodes discarded
 /// the ties of the key of the selection broken by the depth, the deeper
 /// first, and then by the push, the last first (with breadth-first, the
 /// first pushed first, whatever this option); false for the push alone
 bool ties_by_depth = true;
 /// called with every new incumbent value (in a parallel search, by the
 /// worker that finds it, under a lock)
 std::function< void( V ) > on_incumbent;
 /// called with a bound on the optimum, in the sense of the problem as the
 /// bound of the Solution (that of the subtrees of the nodes the search
 /// starts from), each time a finite one improves on the last passed: the
 /// least bound of the open nodes, of those being evaluated or traveling
 /// between the workers and of the leaves pruned, and the incumbent, read
 /// every bound_period evaluations of a worker (in a parallel search, by
 /// that worker, under a lock) and once at the end; the sequential search
 /// and the shared, distributed and stealing ones call it, as do the race
 /// and the checkpoints around them, while the other searches do not
 std::function< void( V ) > on_bound;
 /// the evaluations of a worker between two readings of on_bound
 std::size_t bound_period = 64;
 /// a bound (in the sense of the problem) valid for every node of the
 /// search, read at each extraction, e.g., the bound of a root that the
 /// caller keeps tightening while the search runs: a node extracted takes
 /// it as its bound if it is better, the termination test compares it with
 /// the incumbent, and the bound of the Solution is at least it (when it
 /// is not above the incumbent); the sequential search, the shared queue,
 /// the work stealing and the affinity read it, the other searches do not
 std::function< V( void ) > shared_bound;
 /// the selection by locality and the count of the moves
 BBLocalOptions< V > locality;

 };  // end( struct( BasicBBOptions ) )
//! [branch-and-bound-sig-options]

/// the options of a B&B with values of type double
using BBOptions = BasicBBOptions<>;

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS BBStats ------------------------------*/
/*--------------------------------------------------------------------------*/
/// the counters of a B&B
/** A node is pruned when it is generated, when it is extracted (by the
 * incumbent found after its generation) or after its evaluation (by its
 * own bound); the vector has one entry per worker. A feasible value
 * counts among solutions whenever an evaluation gives one, which in the
 * mode enumerate is the number of the feasible nodes of the tree, and
 * recomputed counts the evaluations made only to rebuild a node from the
 * path that leads to it [see SkeletonBranchAndBound], which evaluated
 * does not count; sent and messages count the nodes and the batches that
 * travel between the workers, or the steals of the searches by stealing;
 * dominated counts the nodes discarded by the dominance [see
 * DominatingBranchAndBound], when generated or extracted. */

struct BBStats {

 std::uint64_t evaluated = 0;         ///< nodes evaluated
 std::uint64_t branched = 0;          ///< nodes branched
 std::uint64_t generated = 0;         ///< children generated
 std::uint64_t infeasible = 0;        ///< nodes found infeasible
 std::uint64_t pruned_generated = 0;  ///< children pruned when generated
 std::uint64_t pruned_extracted = 0;  ///< nodes pruned when extracted
 std::uint64_t pruned_evaluated = 0;  ///< nodes pruned by their bound
 std::uint64_t dominated = 0;         ///< nodes discarded as dominated
 std::uint64_t incumbents = 0;        ///< improvements of the incumbent
 std::uint64_t solutions = 0;         ///< feasible values found
 std::uint64_t recomputed = 0;        ///< evaluations that rebuild nodes
 std::uint64_t sent = 0;              ///< nodes sent to another worker
 std::uint64_t messages = 0;          ///< batches of nodes sent
 /// the move costs between the nodes evaluated one after the other by
 /// each worker, summed, with BBLocalOptions::count or select
 double moved = 0;
 /// the nodes looked at by the selection by locality, summed over the
 /// extractions [see BBLocalOptions]
 std::uint64_t scanned = 0;
 std::size_t max_open = 0;            ///< the most open nodes of a queue
 /// with adaptive_granularity, the largest last budget of the workers of
 /// the budget skeleton, or spawn depth of the depth-bounded one; 0
 /// otherwise [see BasicParallelBBOptions]
 std::uint64_t grain = 0;
 double seconds = 0;                  ///< wall-clock time of the search
 std::vector< std::uint64_t > evaluated_by;  ///< evaluations per worker

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// adds the counters of a worker

 void add( const BBStats & o ) {
  evaluated += o.evaluated;
  branched += o.branched;
  generated += o.generated;
  infeasible += o.infeasible;
  pruned_generated += o.pruned_generated;
  pruned_extracted += o.pruned_extracted;
  pruned_evaluated += o.pruned_evaluated;
  dominated += o.dominated;
  incumbents += o.incumbents;
  solutions += o.solutions;
  recomputed += o.recomputed;
  sent += o.sent;
  messages += o.messages;
  moved += o.moved;
  scanned += o.scanned;
  max_open = std::max( max_open , o.max_open );
  grain = std::max( grain , o.grain );
  evaluated_by.push_back( o.evaluated );
  }

 };  // end( struct( BBStats ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS BBSolution ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the outcome of a B&B
/** value is the incumbent value and bound a bound on the optimum, both in
 * the sense of the problem, and the gap, value minus bound in absolute
 * value, is valid whatever
 * the status; value is none() of BBValueTraits if no feasible value is
 * known, and node is the incumbent node, empty if no feasible node was
 * found (even when an initial incumbent value was given).
 *
 * With BBOptions::keep_frontier, frontier holds the leaves of the tree
 * explored, in no particular order: the nodes pruned, feasible or
 * infeasible, and those left open by a limit. Their subtrees cover the
 * subtrees of the nodes the search started from, so that a search started
 * from them [see BranchAndBoundSearch::solve()] explores the same region,
 * e.g., after a change of the data that leaves the branching valid. With
 * BBOptions::keep_open_only, frontier holds only the leaves left open, and
 * closed_bound is the least bound of the others (pruned by the tolerance),
 * so that the bound of the region they cover is known without them.
 *
 * In the mode decide [see BBMode] the status is optimal if a value within
 * the target was found, value being then that value, and infeasible
 * otherwise.
 *
 * With BBStatus::aborted, error is the first failed evaluation [see
 * BasicEvaluation::error] and value and node are the incumbent found before
 * the search stopped, while bound, gap and the frontier cover only the
 * nodes that the search still held when it stopped, so that bound is not
 * proven to be a bound on the optimum. */

template< class Node , class V = double >
struct BBSolution {

 BBStatus status = BBStatus::infeasible;   ///< how the search ended
 std::optional< Node > node;               ///< the incumbent node
 V value = BBValueTraits< V >::none();     ///< its value
 V bound = BBValueTraits< V >::none();     ///< the bound
 V gap = BBValueTraits< V >::infinity();   ///< the gap
 /// the least bound of the leaves that are not open
 V closed_bound = BBValueTraits< V >::none();
 BBStats stats;                            ///< the counters
 std::vector< BBLeaf< Node , V > > frontier;  ///< the leaves, if kept
 std::optional< BBError< Node > > error;   ///< the first failure, if any

 /// true if a feasible value is known
 [[nodiscard]] bool feasible( void ) const noexcept {
  return( BBValueTraits< V >::finite( value ) );
  }

 /// true if bound is a bound on the optimum, i.e., unless the search was
 /// aborted
 [[nodiscard]] bool bound_proven( void ) const noexcept {
  return( status != BBStatus::aborted );
  }

 };  // end( struct( BBSolution ) )

namespace detail {

/// the second part of the order of the open nodes, which breaks the ties of
/// their keys: the push seq first if fifo, else the deeper first if deep
/// and the last pushed first among those of the same depth

inline std::uint64_t bb_tie( std::uint64_t seq , unsigned depth , bool fifo ,
                             bool deep ) noexcept
{
 if( fifo )
  return( seq );
 if( ! deep )
  return( ~seq );
 constexpr std::uint64_t low = ( std::uint64_t( 1 ) << 40 ) - 1;
 const std::uint64_t d = std::min( std::uint64_t( depth ) ,
                                   std::uint64_t( 0xFFFFFF ) );
 return( ( ( 0xFFFFFF - d ) << 40 ) | ( ~seq & low ) );
 }

}  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS BBQueue ------------------------------*/
/*--------------------------------------------------------------------------*/
/// the open nodes of a B&B, ordered by a key
/** The nodes are kept in slots with a free list, since a node is destroyed
 * when it is branched, and two indexed heaps on the same slots, one by the
 * key and one by the bound [see ADS::IndexedHeapPair], give the next one,
 * the least key first and, among equal keys, the deepest and then the last
 * pushed (the last pushed alone if not deep, the first pushed with
 * Selection::breadth_first), and the least bound of the open
 * nodes, which the termination test needs when the key of the selection is
 * not the bound. When the slots outgrow the heaps, the heaps are rebuilt
 * on \f$ 2 i + 16 \f$ slots, \f$ i \f$ being the slots in use. A node may
 * be pushed with its trail [see BBTrail] and with the worker that pushed
 * it, which pop() gives back, and pop_near() extracts, among the first
 * nodes in the order of the keys whose bound is within a limit, the one of
 * least move cost from a given trail [see BBLocalOptions]. */

template< class Node , class V = double >
class BBQueue {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 /// an open node
 struct Item {
  Node node;          ///< the node
  V bound;            ///< its bound, in the minimization
  unsigned depth;     ///< its depth in the tree
  };

 /// the worker of a node pushed without one
 static constexpr std::uint32_t no_worker = ~std::uint32_t( 0 );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// constructor, taking the selection the keys are made by and whether the
 /// ties go by the depth [see BasicBBOptions::ties_by_depth]

 explicit BBQueue( Selection s = Selection::best_first , bool deep = true )
  : f_fifo( s == Selection::breadth_first ) ,
    f_deep( deep && ( s != Selection::depth_first ) ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// adds a node with its bound, its depth, its key and, if any, its trail
 /// and the worker that pushed it; seq is its place in the order of the
 /// pushes, the next one if 0, or else one of those given by reserve()

 void push( Node && n , V bound , unsigned depth , V key ,
            BBTrailPtr t = nullptr , std::uint64_t seq = 0 ,
            std::uint32_t by = no_worker ) {
  std::size_t i;
  if( v_free.empty() ) {
   i = v_slot.size();
   v_slot.emplace_back();
   if( i >= std::size_t( f_q.ids() ) )
    grow( 2 * i + 16 );
   }
  else {
   i = v_free.back();
   v_free.pop_back();
   }
  if( ! seq )
   seq = ++f_seq;
  v_slot[ i ].emplace( Item{ std::move( n ) , bound , depth } );
  if( t || ( i < v_trail.size() ) ) {
   if( v_trail.size() < v_slot.size() )
    v_trail.resize( v_slot.size() );
   v_trail[ i ] = std::move( t );
   }
  if( ( by != no_worker ) || ( i < v_by.size() ) ) {
   if( v_by.size() < v_slot.size() )
    v_by.resize( v_slot.size() , no_worker );
   v_by[ i ] = by;
   }
  f_q.push( int( i ) , Order( key , detail::bb_tie( seq , depth , f_fifo ,
                                                    f_deep ) ) , bound );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// reserves the next k places in the order of the pushes, returning the
 /// first: a node pushed later in one of them is ordered on ties as if it
 /// had been pushed now

 std::uint64_t reserve( std::uint64_t k ) {
  const std::uint64_t s = f_seq + 1;
  f_seq += k;
  return( s );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the next node, which stays in the queue (there must be one)

 [[nodiscard]] const Item & top( void ) const {
  return( *v_slot[ std::size_t( f_q.top() ) ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// removes and returns the next node, moving its trail to *t if t is
 /// given and writing in *by the worker that pushed it if by is given

 Item pop( BBTrailPtr * t = nullptr , std::uint32_t * by = nullptr ) {
  return( take( std::size_t( f_q.pop() ) , t , by ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// removes and returns, among the first scan nodes in the order of the
 /// keys (at least one), stopping at the first whose bound b has
 /// near( b ) false, the one of least move cost from the trail from, the
 /// first in the order on ties, moving its trail to *t if t is given and
 /// adding to *looked the nodes looked at; the others keep their places in
 /// the order (there must be a node). The move cost of a node is computed
 /// only if the lower bound of bb_near_bound() is below the least found,
 /// so that a scan costs \f$ O( s \log | Q | + s \log \delta ) \f$ for
 /// \f$ s \f$ nodes looked at and the depth \f$ \delta \f$ [see
 /// bb_meet()]

 template< class F >
 Item pop_near( F && near , std::size_t scan , const BBTrail * from ,
                BBTrailPtr * t = nullptr , std::uint64_t * looked = nullptr ) {
  v_cand.clear();
  std::size_t best = 0;
  double dist = 0;
  const std::size_t s = std::max( scan , std::size_t( 1 ) );
  while( ( ! f_q.empty() ) && ( v_cand.size() < s ) ) {
   const int i = f_q.top();
   if( ( ! v_cand.empty() ) && ! near( v_slot[ std::size_t( i ) ]->bound ) )
    break;
   v_cand.push_back( Cand{ i , f_q.key( i ) , f_q.bound( i ) } );
   ( void ) f_q.pop();
   const BBTrail * c = trail( std::size_t( i ) );
   if( v_cand.size() == 1 )
    dist = bb_distance( from , c );
   else
    if( bb_near_bound( from , c ) < dist ) {
     const double d = bb_distance( from , c );
     if( d < dist ) {
      best = v_cand.size() - 1;
      dist = d;
      }
     }
   }
  if( looked )
   *looked += v_cand.size();
  for( std::size_t j = 0 ; j < v_cand.size() ; ++j )
   if( j != best )
    f_q.push( v_cand[ j ].id , v_cand[ j ].key , v_cand[ j ].bound );
  return( take( std::size_t( v_cand[ best ].id ) , t ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the least bound of the open nodes (\f$ +\infty \f$ if there is none)

 [[nodiscard]] V best_bound( void ) const {
  return( f_q.empty() ? BBValueTraits< V >::infinity() : f_q.minBound() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// removes all the nodes, returning how many there were

 std::size_t clear( void ) {
  const std::size_t n = f_q.size();
  v_slot.clear();
  v_free.clear();
  v_trail.clear();
  v_by.clear();
  f_q.clear();
  return( n );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// removes all the nodes, giving each to f( item ), and returns how many
 /// there were

 template< class F >
 std::size_t drain( F && f ) {
  for( auto & x : v_slot )
   if( x )
    f( std::move( *x ) );
  return( clear() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( item ) for every open node, in no particular order

 template< class F >
 void for_each( F && f ) const {
  for( const auto & x : v_slot )
   if( x )
    f( *x );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// true if there is no open node

 [[nodiscard]] bool empty( void ) const noexcept { return( f_q.empty() ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the number of open nodes

 [[nodiscard]] std::size_t size( void ) const noexcept {
  return( f_q.size() );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// the order of the selection: the key, then the push, reversed (the
 /// last pushed first) unless first in, first out
 using Order = std::pair< V , std::uint64_t >;

 /// the heaps of the keys and of the bounds, on the slots
 using Queue = ADS::IndexedHeapPair< Order , V >;

 /// a node looked at by pop_near(): its slot, its key and its bound
 struct Cand {
  int id;
  Order key;
  V bound;
  };

 // the trail of the slot i, nullptr if none
 [[nodiscard]] const BBTrail * trail( std::size_t i ) const {
  return( i < v_trail.size() ? v_trail[ i ].get() : nullptr );
  }

 // removes the node of the slot i, which is no longer in the heaps, moving
 // its trail to *t if t is given and its worker to *by if by is given
 Item take( std::size_t i , BBTrailPtr * t , std::uint32_t * by = nullptr ) {
  if( by )
   *by = i < v_by.size() ? v_by[ i ] : no_worker;
  Item it = std::move( *v_slot[ i ] );
  v_slot[ i ].reset();
  v_free.push_back( i );
  if( i < v_trail.size() ) {
   if( t )
    *t = std::move( v_trail[ i ] );
   v_trail[ i ].reset();
   }
  else
   if( t )
    t->reset();
  return( it );
  }

 // the heaps on n slots, with the nodes they hold
 void grow( std::size_t n ) {
  Queue q{ int( n ) };
  for( std::size_t j = 0 ; j < v_slot.size() ; ++j )
   if( v_slot[ j ] && f_q.contains( int( j ) ) )
    q.push( int( j ) , f_q.key( int( j ) ) , f_q.bound( int( j ) ) );
  f_q = std::move( q );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 bool f_fifo;                          ///< first in, first out on ties
 bool f_deep;                          ///< the deeper first on ties
 std::uint64_t f_seq = 0;              ///< the pushes so far
 std::vector< std::optional< Item > > v_slot;   ///< the slots
 std::vector< std::size_t > v_free;    ///< the free slots
 std::vector< BBTrailPtr > v_trail;    ///< the trails, by slot, if any
 std::vector< std::uint32_t > v_by;    ///< the workers, by slot, if any
 std::vector< Cand > v_cand;           ///< the nodes of pop_near()
 Queue f_q;                            ///< the heaps of the open nodes

 };  // end( class( BBQueue ) )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

/// the evaluator of a problem without make_worker(): the problem itself

template< class P >
struct BBSelf {
 using Node = typename P::node_type;
 const P & p;
 BasicEvaluation< bb_value_t< P > > evaluate( Node & n ) {
  return( p.evaluate( n ) );
  }
 template< class F >
 void branch( const Node & n , F && f )
  requires requires( const P & q ) { q.branch( n , f ); } {
  p.branch( n , std::forward< F >( f ) );
  }
 auto children( const Node & n )
  requires requires( const P & q ) { q.children( n ); } {
  return( p.children( n ) );
  }
 auto child( const Node & n , std::size_t k )
  requires requires( const P & q ) { q.child( n , k ); } {
  return( p.child( n , k ) );
  }
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// adds the counters of b to those of a, but for max_open, seconds and
/// evaluated_by

inline void bb_add_counters( BBStats & a , const BBStats & b )
{
 a.evaluated += b.evaluated;
 a.branched += b.branched;
 a.generated += b.generated;
 a.infeasible += b.infeasible;
 a.pruned_generated += b.pruned_generated;
 a.pruned_extracted += b.pruned_extracted;
 a.pruned_evaluated += b.pruned_evaluated;
 a.dominated += b.dominated;
 a.incumbents += b.incumbents;
 a.solutions += b.solutions;
 a.recomputed += b.recomputed;
 a.sent += b.sent;
 a.messages += b.messages;
 a.moved += b.moved;
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the evaluator of the worker i: make_worker( i ), or the problem itself

template< BranchAndBound P >
auto bb_worker( const P & p , unsigned i ) {
 if constexpr( requires { p.make_worker( i ); } )
  return( p.make_worker( i ) );
 else {
  ( void ) i;
  return( BBSelf< P >{ p } );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the value v turned from the sense of P to the minimization, or back: v
/// itself for a minimization, - v for a maximization

template< BranchAndBound P , class V >
constexpr V bb_signed( const V & v ) {
 if( P::sense == Sense::minimize )
  return( v );
 return( - v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the bounds passed to on_bound: the finite ones (in the minimization)
/// that improve on the last passed, one call at a time
/** A value offered has to be a bound on the optimum when it is offered, so
 * that the greatest of those offered is one too. */

template< class V >
class BBBoundReport {

 public:

 /// offers the bound v (in the minimization) of the problem P to f, which
 /// gets it in the sense of P if it improves on the last passed

 template< class P >
 void offer( V v , const std::function< void( V ) > & f ) {
  if( ( ! f ) || ( ! BBValueTraits< V >::finite( v ) ) )
   return;
  std::lock_guard< std::mutex > guard( f_m );
  if( ! ( v > f_last ) )
   return;
  f_last = v;
  f( bb_signed< P >( v ) );
  }

 private:

 std::mutex f_m;                                 ///< one call at a time
 V f_last = - BBValueTraits< V >::infinity();    ///< the last passed

 };  // end( class( BBBoundReport ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if the incumbent inc (in the minimization) is what the mode decide
/// seeks: a feasible value, within the target if one is given

template< BranchAndBound P , class V >
bool bb_met( const V & inc , const BasicBBOptions< V > & o )
{
 return( BBValueTraits< V >::finite( inc ) &&
         ( ( ! o.target ) || ( inc <= bb_signed< P >( *o.target ) ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if a node of the given bound cannot improve the incumbent inc (both
/// in the minimization) by more than the tolerance; in the mode enumerate,
/// if the bound is infinite, and in the mode decide, if it is worse than
/// the target or the target is met [see BBMode]

template< BranchAndBound P , class V >
bool bb_prunable( const V & bound , const V & inc ,
                  const BasicBBOptions< V > & o )
{
 using Tr = BBValueTraits< V >;
 if( o.mode == BBMode::enumerate )
  return( bound == Tr::infinity() );
 if( o.mode == BBMode::decide )
  return( bb_met< P >( inc , o ) || ( bound == Tr::infinity() ) ||
          ( o.target && ( bound > bb_signed< P >( *o.target ) ) ) );
 if( ! Tr::finite( inc ) )
  return( bound == Tr::infinity() );
 return( bound >= inc - Tr::tolerance( inc , o.abs_gap , o.rel_gap ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the status of a search that ended without a limit with the incumbent z
/// (in the minimization)

template< BranchAndBound P , class V >
BBStatus bb_status( const V & z , const BasicBBOptions< V > & o )
{
 if( o.mode == BBMode::decide )
  return( bb_met< P >( z , o ) ? BBStatus::optimal : BBStatus::infeasible );
 return( BBValueTraits< V >::finite( z ) ? BBStatus::optimal
                                         : BBStatus::infeasible );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// what unwinds a worker whose evaluation failed up to its search, which
/// keeps the error, stops the other workers and returns BBStatus::aborted
/// [see BasicEvaluation::error]; it never leaves a search

template< class Node >
struct BBAbortSignal {
 BBError< Node > error;                 ///< the failure
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// unwinds the worker i whose evaluation of the node n, of depth depth,
/// failed with the code c [see BBAbortSignal]

template< class Node >
[[noreturn]] void bb_throw_abort( const Node & n , unsigned depth ,
                                  std::int64_t c , unsigned i )
{
 throw( BBAbortSignal< Node >{ BBError< Node >{ Node( n ) , depth , c ,
                                                i } } );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the failure that e, the first exception of the workers of a search,
/// holds, and nothing if e is null; e is thrown again if it holds another
/// exception

template< class Node >
std::optional< BBError< Node > > bb_abort_of( const std::exception_ptr & e )
{
 if( ! e )
  return( std::nullopt );
 try {
  std::rethrow_exception( e );
  }
 catch( const BBAbortSignal< Node > & a ) {
  return( a.error );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the first failure of the workers of a search, and whether there is one,
/// which a worker reads before each node without a lock

template< class Node >
class BBAbort {

 public:

 /// keeps e if it is the first failure
 void keep( BBError< Node > && e ) {
  std::lock_guard< std::mutex > guard( f_m );
  if( ! f_e )
   f_e.emplace( std::move( e ) );
  f_on.store( true , std::memory_order_release );
  }

 /// true if a failure is kept
 [[nodiscard]] bool on( void ) const noexcept {
  return( f_on.load( std::memory_order_acquire ) );
  }

 /// moves out the failure kept, if any
 std::optional< BBError< Node > > take( void ) {
  std::lock_guard< std::mutex > guard( f_m );
  return( std::move( f_e ) );
  }

 private:

 std::mutex f_m;                                 ///< protects f_e
 std::optional< BBError< Node > > f_e;           ///< the first failure
 std::atomic< bool > f_on{ false };              ///< f_e is set

 };  // end( class( BBAbort ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// marks the Solution of a search stopped by the failure e, if there is
/// one: BBStatus::aborted, and e in BBSolution::error

template< class Node , class V >
void bb_set_abort( BBSolution< Node , V > & sol ,
                   std::optional< BBError< Node > > && e )
{
 if( ! e )
  return;
 sol.status = BBStatus::aborted;
 sol.error = std::move( e );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the leaves of the part of the tree explored by a worker
/** low is the least bound (in the minimization) of the nodes pruned by the
 * tolerance or left open, so that \f$ \min \{ \mathrm{low} , z \} \f$,
 * \f$ z \f$ being the incumbent, is a bound on the optimum, and closed the
 * least of those that are not open; the leaves themselves are kept only if
 * keep, and only the open ones if open_only. */

template< class Node , class V = double >
struct BBFrontier {

 explicit BBFrontier( bool k = false , bool o = false )
  : keep( k ) , open_only( o ) {}

 explicit BBFrontier( const BasicBBOptions< V > & o )
  : keep( o.keep_frontier ) , open_only( o.keep_open_only ) {}

 /// true if a leaf of the given kind is kept
 [[nodiscard]] bool kept( BBLeafKind kind ) const noexcept {
  return( keep && ( ( ! open_only ) || ( kind == BBLeafKind::open ) ) );
  }

 /// lowers low, and closed unless kind is open, by the bound b of a leaf
 void note( V b , BBLeafKind kind ) {
  low = std::min( low , b );
  if( kind != BBLeafKind::open )
   closed = std::min( closed , b );
  }

 /// adds the leaf n of bound b (in the minimization), lowering low unless
 /// the subtree of n holds no better solution than its own, with the
 /// feasible value v (in the minimization) of its evaluation, if any
 void add( Node && n , V b , unsigned depth , BBLeafKind kind ,
           bool lower = true , V v = BBValueTraits< V >::none() ) {
  if( lower )
   note( b , kind );
  if( kept( kind ) )
   leaves.push_back( BBLeaf< Node , V >{ std::move( n ) , b , depth ,
                                         kind , v } );
  }

 /// adds all the nodes of q as leaves of the given kind, returning their
 /// number
 std::size_t add( BBQueue< Node , V > & q , BBLeafKind kind ) {
  if( ! q.empty() )
   note( q.best_bound() , kind );
  if( ! kept( kind ) )
   return( q.clear() );
  return( q.drain( [ & ]( auto && it ) {
   leaves.push_back( BBLeaf< Node , V >{ std::move( it.node ) , it.bound ,
                                     it.depth , kind } );
   } ) );
  }

 /// appends the leaves of another worker
 void merge( BBFrontier && o ) {
  low = std::min( low , o.low );
  closed = std::min( closed , o.closed );
  leaves.insert( leaves.end() , std::make_move_iterator( o.leaves.begin() ) ,
                 std::make_move_iterator( o.leaves.end() ) );
  o.leaves.clear();
  }

 /// moves the leaves, with their bounds and values turned to the sense of
 /// P, into v
 template< class P >
 void take( std::vector< BBLeaf< Node , V > > & v ) {
  for( auto & l : leaves ) {
   l.bound = bb_signed< P >( l.bound );
   if( BBValueTraits< V >::finite( l.value ) )
    l.value = bb_signed< P >( l.value );
   }
  v = std::move( leaves );
  leaves.clear();
  }

 bool keep;                                     ///< true if leaves is kept
 bool open_only;                                ///< ... only the open ones
 V low = BBValueTraits< V >::infinity();        ///< the least bound
 V closed = BBValueTraits< V >::infinity();     ///< ... of those not open
 std::vector< BBLeaf< Node , V > > leaves;      ///< the leaves

 };  // end( struct( BBFrontier ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the nodes a search starts from: the given leaves, with their bounds
/// turned to the minimization, or the root if none given

template< BranchAndBound P , class Seeds >
std::vector< BBLeaf< typename P::node_type , bb_value_t< P > > > bb_starts(
                                                   const P & p ,
                                                          Seeds && seeds )
{
 using Node = typename P::node_type;
 using V = bb_value_t< P >;
 std::vector< BBLeaf< Node , V > > v;
 if( ! seeds )
  v.push_back( BBLeaf< Node , V >{ p.root() ,
                                   - BBValueTraits< V >::infinity() ,
                               0 , BBLeafKind::open } );
 else {
  v = std::move( *seeds );
  for( auto & l : v )
   l.bound = bb_signed< P >( l.bound );
  }
 return( v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the key of a child in the queue, by the selection

template< BranchAndBound P >
bb_value_t< P > bb_key( const P & p , const typename P::node_type & n ,
                       const bb_value_t< P > & bound ,
               unsigned depth , Selection s )
{
 switch( s ) {
  case( Selection::depth_first ):
   return( - bb_value_t< P >( int( depth ) ) );
  case( Selection::breadth_first ):
   return( bb_value_t< P >( int( depth ) ) );
  case( Selection::best_estimate ):
   if constexpr( EstimatingBranchAndBound< P > )
    return( bb_signed< P >( bb_value_t< P >( p.estimate( n ) ) ) );
   else
    return( bound );
  default:
   return( bound );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// calls cutoff( z ) of the evaluator w, if it has one, with the incumbent
/// inc (in the minimization) turned to the sense of P, or with infinity in
/// the modes decide and enumerate

template< BranchAndBound P , class W , class V >
void bb_cutoff( W & w , const V & inc , const BasicBBOptions< V > & o )
{
 if constexpr( requires { w.cutoff( inc ); } )
  w.cutoff( bb_signed< P >( o.mode == BBMode::optimize ?
                            inc : BBValueTraits< V >::infinity() ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if the evaluator W gives share( n ) for the nodes N [see
/// BBEvaluator]

template< class W , class N >
inline constexpr bool bb_shares = requires( W & w , const N & n ) {
 w.share( n );
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// calls share( n ) of the evaluator w, if it has one, before the open node
/// n is handed to where another worker may take it [see BBEvaluator]

template< class W , class N >
void bb_share( W & w , const N & n )
{
 if constexpr( bb_shares< W , N > )
  w.share( n );
 else {
  ( void ) w;
  ( void ) n;
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// shares, with lazy children, the parent pa if it travels with its child
/// c, and c otherwise, when a hand-off is asked [see bb_share()]

template< class W , class Ptr , class N >
void bb_share_lazy( W & w , const Ptr & pa , const N & c , bool hand )
{
 if constexpr( bb_shares< W , N > ) {
  if( ! hand )
   return;
  if( pa->keep )
   w.share( std::as_const( pa->node ) );
  else
   w.share( c );
  }
 else {
  ( void ) w;
  ( void ) pa;
  ( void ) c;
  ( void ) hand;
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a cursor on the children that an evaluator gives all at once by
/// branch( n , sink ), for the searches that take them one at a time

template< class Node , class V >
struct BBEagerCursor {

 std::optional< BBChild< Node , V > > next( void ) {
  if( at == kids.size() )
   return( std::nullopt );
  return( std::move( kids[ at++ ] ) );
  }

 std::vector< BBChild< Node , V > > kids;       ///< the children
 std::size_t at = 0;                            ///< the next one
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// gives each child of the evaluated node n, with its estimate (in the
/// sense of P) and possibly its feasible value, to f( child , estimate )
/// or f( child , estimate , value ): by branch( n , f ) if the evaluator
/// has it, by the cursor of children( n ) otherwise

template< BranchAndBound P , class W , class F >
void bb_branch( W & w , const typename P::node_type & n , F && f )
{
 if constexpr( requires { w.branch( n , f ); } )
  w.branch( n , f );
 else {
  auto c = w.children( n );
  while( auto x = c.next() )
   f( std::move( x->node ) , bb_value_t< P >( x->estimate ) ,
      x->feasible ? std::optional< bb_value_t< P > >( *x->feasible )
                  : std::nullopt );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the cursor of the children of the evaluated node n: children( n ) if
/// the evaluator has it, else one on all those given by branch( n , sink )

template< BranchAndBound P , class W >
auto bb_children( W & w , const typename P::node_type & n )
{
 using Node = typename P::node_type;
 using V = bb_value_t< P >;
 if constexpr( LazyBBEvaluator< W , Node , V > )
  return( w.children( n ) );
 else {
  BBEagerCursor< Node , V > c;
  w.branch( n , [ & ]( auto && x , V e ,
                       std::optional< V > f = std::nullopt ) {
   if( c.kids.empty() )   // a node that branches has two children at least
    c.kids.reserve( 4 );
   c.kids.push_back( BBChild< Node , V >{
                      Node( std::forward< decltype( x ) >( x ) ) , e , f } );
   } );
  return( c );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// prunes an extracted node by the incumbent, evaluates it, updates the
/// incumbent and prunes it by its bound; returns the bound of n (in the
/// minimization) if it is to be branched, nothing if it is a leaf
/** inc is the incumbent value (in the minimization), improve( v , n ) offers
 * the feasible value v of the node n, and n is moved to fr if it is a leaf
 * [see BBFrontier], with its feasible value if it gave one; kind is set to
 * the kind of leaf that n is if it has no child, feasible if it gave a
 * feasible value and pruned otherwise, and *value, if value is given, to
 * that feasible value (in the minimization), none() if there is none.
 * The observer obs is called with the index i of the worker at the
 * pruning, the evaluation (with the bound \f$ \infty \f$ if n is
 * infeasible) and the improvement of the incumbent, all the values in the
 * sense of P [see SearchObserver.h]. If the evaluation fails [see
 * BasicEvaluation::error], n is a leaf left open and the worker is
 * unwound to its search [see BBAbortSignal]. */

template< BranchAndBound P , class W , class Inc , class Improve ,
          class Obs = NullObserver >
std::optional< bb_value_t< P > > bb_evaluate( typename P::node_type & n ,
                                              bb_value_t< P > bound ,
                                              unsigned depth , W & w ,
                                              Inc && inc ,
                                              Improve && improve ,
                    const BasicBBOptions< bb_value_t< P > > & o ,
                                              BBStats & st ,
                BBFrontier< typename P::node_type , bb_value_t< P > > & fr ,
                                              BBLeafKind & kind ,
                                              bb_value_t< P > * value =
                                                                   nullptr ,
                                              Obs && obs = Obs() ,
                                              unsigned i = 0 )
{
 using V = bb_value_t< P >;
 const V inf = BBValueTraits< V >::infinity();
 if( value )
  *value = BBValueTraits< V >::none();
 if( bb_prunable< P >( bound , inc() , o ) ) {
  ++st.pruned_extracted;
  if constexpr( observes< Obs > )
   obs.on_prune( i , bb_signed< P >( bound ) , depth );
  fr.add( std::move( n ) , bound , depth , BBLeafKind::pruned );
  return( std::nullopt );
  }
 bb_cutoff< P >( w , inc() , o );
 const BasicEvaluation< V > e = w.evaluate( n );
 ++st.evaluated;
 if( e.error ) [[unlikely]] {
  BBError< typename P::node_type > x{ n , depth , e.error_code , i };
  fr.add( std::move( n ) , bound , depth , BBLeafKind::open );
  throw( BBAbortSignal< typename P::node_type >{ std::move( x ) } );
  }
 if( e.infeasible ) {
  ++st.infeasible;
  if constexpr( observes< Obs > )
   obs.on_evaluate( i , std::as_const( n ) , bb_signed< P >( inf ) , depth );
  fr.add( std::move( n ) , inf , depth , BBLeafKind::infeasible , false );
  return( std::nullopt );
  }
 const V b = std::max( bound , bb_signed< P >( e.bound ) );
 V fv = BBValueTraits< V >::none();
 if constexpr( observes< Obs > )
  obs.on_evaluate( i , std::as_const( n ) , bb_signed< P >( b ) , depth );
 if( e.feasible ) {
  ++st.solutions;
  fv = bb_signed< P >( V( *e.feasible ) );
  if( value )
   *value = fv;
  if( improve( fv , n ) ) {
   ++st.incumbents;
   if constexpr( observes< Obs > )
    obs.on_solution( i , *e.feasible );
   }
  }
 kind = e.feasible ? BBLeafKind::feasible : BBLeafKind::pruned;
 if( bb_prunable< P >( b , inc() , o ) ) {
  ++st.pruned_evaluated;
  if constexpr( observes< Obs > )
   obs.on_prune( i , bb_signed< P >( b ) , depth );
  fr.add( std::move( n ) , b , depth , kind , true , fv );
  return( std::nullopt );
  }
 return( b );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the bound (in the minimization) of a child of estimate est (in the
/// sense of P) of a node of bound b, if the child survives, nothing if it
/// is pruned, its bound lowering then the bounds of fr unless fr keeps it,
/// which is left to the caller; cut is set when the child is pruned with
/// prune_level, and then all the children after it are pruned too

template< BranchAndBound P >
std::optional< bb_value_t< P > > bb_child_bound( bb_value_t< P > b ,
                                                 bb_value_t< P > est ,
                                                 const bb_value_t< P > & inc ,
                    const BasicBBOptions< bb_value_t< P > > & o ,
                                                 bool & cut , BBStats & st ,
                BBFrontier< typename P::node_type , bb_value_t< P > > & fr )
{
 ++st.generated;
 const bb_value_t< P > cb = std::max( b , bb_signed< P >( est ) );
 if( cut || bb_prunable< P >( cb , inc , o ) ) {
  ++st.pruned_generated;
  cut = cut || o.prune_level;
  if( ! fr.kept( BBLeafKind::pruned ) )
   fr.note( cb , BBLeafKind::pruned );
  return( std::nullopt );
  }
 return( cb );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// offers the child m of estimate est (in the sense of P) of a node of
/// bound b and depth depth, with the feasible value fv of m (in the sense
/// of P) if the evaluator gave one: fv goes first to improve( v , m ), and
/// then m is pruned when generated or not [see bb_child_bound()], m going
/// to fr if fr keeps it; returns the bound of m (in the minimization) if m
/// survives, nothing otherwise

template< BranchAndBound P , class Inc , class Improve , class Obs >
std::optional< bb_value_t< P > > bb_offer( typename P::node_type & m ,
                                           bb_value_t< P > b ,
                                           bb_value_t< P > est ,
                                    std::optional< bb_value_t< P > > fv ,
                                           unsigned depth ,
                                           Inc && inc , Improve && improve ,
                    const BasicBBOptions< bb_value_t< P > > & o ,
                                           bool & cut , BBStats & st ,
                BBFrontier< typename P::node_type , bb_value_t< P > > & fr ,
                                           Obs && obs , unsigned i )
{
 using V = bb_value_t< P >;
 if( fv && improve( bb_signed< P >( V( *fv ) ) , std::as_const( m ) ) ) {
  ++st.incumbents;
  if constexpr( observes< Obs > )
   obs.on_solution( i , V( *fv ) );
  }
 const std::optional< V > cb = bb_child_bound< P >( b , est , inc() , o ,
                                                    cut , st , fr );
 if( ! cb ) {
  const V pb = std::max( b , bb_signed< P >( est ) );
  if constexpr( observes< Obs > )
   obs.on_prune( i , bb_signed< P >( pb ) , depth + 1 );
  if( fr.kept( BBLeafKind::pruned ) )
   fr.add( std::move( m ) , pb , depth + 1 , BBLeafKind::pruned );
  }
 return( cb );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// processes an extracted node: prunes it by the incumbent, evaluates it,
/// updates the incumbent, prunes it by its bound, and branches it, giving
/// each child that survives to push( child , bound , depth )
/** inc is the incumbent value (in the minimization), improve( v , n ) offers
 * the feasible value v of the node n, and the leaves (n itself, or its
 * children pruned when generated) go to fr [see BBFrontier], n being moved
 * there if it is one; the feasible value of a child given with it [see
 * BBEvaluator] is offered before the child is pruned or pushed. The
 * children that survive are given to push in the reverse of the order of
 * the evaluator, so that, as the queues extract the last pushed among equal
 * keys, the first child is the first extracted, as in the depth-first
 * searches that take the children one at a time. The observer obs is
 * called with the index i of the worker as by bb_evaluate(), at the
 * pruning of the children when they are generated and at the branching of
 * n [see SearchObserver.h]. */

template< BranchAndBound P , class W , class Inc , class Improve ,
          class Push , class Obs = NullObserver >
void bb_process( typename P::node_type & n , bb_value_t< P > bound ,
                 unsigned depth ,
                 W & w , Inc && inc , Improve && improve , Push && push ,
                 const BasicBBOptions< bb_value_t< P > > & o , BBStats & st ,
                 BBFrontier< typename P::node_type , bb_value_t< P > > & fr ,
                 Obs && obs = Obs() , unsigned i = 0 )
{
 using Node = typename P::node_type;
 using V = bb_value_t< P >;
 BBLeafKind kind = BBLeafKind::pruned;
 V fv;
 const std::optional< V > ob = bb_evaluate< P >( n , bound , depth , w , inc ,
                                                 improve , o , st , fr ,
                                                 kind , & fv , obs , i );
 if( ! ob )
  return;
 const V b = *ob;
 ++st.branched;
 const std::uint64_t g = st.generated;
 [[maybe_unused]] std::size_t kept = 0;     // the children pushed
 bool cut = false;
 std::vector< std::pair< Node , V > > kids;   // the children that survive
 bb_cutoff< P >( w , inc() , o );
 bb_branch< P >( w , std::as_const( n ) ,
                 [ & ]( auto && c , V est ,
                        std::optional< V > fv = std::nullopt ) {
  Node m( std::forward< decltype( c ) >( c ) );
  const std::optional< V > cb = bb_offer< P >( m , b , est , fv , depth ,
                                               inc , improve , o , cut , st ,
                                               fr , obs , i );
  if( ! cb )
   return;
  if constexpr( observes< Obs > )
   ++kept;
  kids.emplace_back( std::move( m ) , *cb );
  } );
 if constexpr( observes< Obs > )
  obs.on_branch( i , std::as_const( n ) , bb_signed< P >( b ) , depth ,
                 kept );
 for( auto k = kids.rbegin() ; k != kids.rend() ; ++k )
  push( std::move( k->first ) , k->second , depth + 1 );
 if( st.generated == g ) {   // no children: its subtree is n, and its
  const bool f = BBValueTraits< V >::finite( fv );  // value is the least
  fr.add( std::move( n ) , f ? std::max( b , fv ) : b , depth , kind ,
          false , fv );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the move cost of the edge from the parent of n to n: move_cost( n ) of
/// the problem, or 1 if it gives none

template< BranchAndBound P >
double bb_edge_cost( const P & p , const typename P::node_type & n )
{
 if constexpr( requires { { p.move_cost( n ) }
                           -> std::convertible_to< double >; } )
  return( double( p.move_cost( n ) ) );
 else {
  ( void ) p;
  ( void ) n;
  return( 1 );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if the bound b (in the minimization) is in the window of the
/// selection by locality whose least bound is base, with the incumbent inc
/// [see BBLocalOptions]

template< class V >
bool bb_near( const V & b , const V & base , const V & inc ,
              const BBLocalOptions< V > & l )
{
 using Tr = BBValueTraits< V >;
 if( b <= base )
  return( true );
 if( ! Tr::finite( base ) )
  return( false );
 return( ( V( b - base ) <= l.abs ) ||
         ( Tr::finite( inc ) && ( l.gap > 0 ) &&
           Tr::within( b , base , inc , l.gap ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the bound of shared_bound (in the minimization), \f$ -\infty \f$ if
/// the options give none

template< BranchAndBound P >
bb_value_t< P > bb_shared_bound( const BasicBBOptions< bb_value_t< P > > &
                                  o )
{
 using V = bb_value_t< P >;
 if( ! o.shared_bound )
  return( - BBValueTraits< V >::infinity() );
 const V b = bb_signed< P >( V( o.shared_bound() ) );
 return( b == b ? b : - BBValueTraits< V >::infinity() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a node branched by a search with lazy_children: the node, its bound (in
/// the minimization) and depth, its trail, if any, the cursor on its
/// children, which refers to the node, the first of the places reserved
/// for its children in the order of the pushes of the queue, the children
/// pushed so far, whether a child has been pruned with prune_level, the
/// next children that survive, with their bounds, taken from the cursor
/// ahead of time, and whether it is kept by the child pushed last [see
/// BranchAndBoundSearch, bb_lazy_next()]

template< class Node , class V , class Cursor >
struct BBLazyParent {
 Node node;                     ///< the node
 V bound;                       ///< its bound
 unsigned depth;                ///< its depth
 BBTrailPtr trail;              ///< its trail, if any
 std::optional< Cursor > cur;   ///< the cursor on its children
 std::uint64_t seq = 0;         ///< its places in the order of the pushes
 std::uint64_t taken = 0;       ///< its children pushed so far
 bool stop = false;             ///< a child pruned with prune_level
 std::vector< std::pair< Node , V > > ahead{};   ///< its next children
 bool keep = false;             ///< kept by its child pushed last
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// an open node of a search with lazy_children: the node, its own bound
/// (in the minimization) and, unless the search starts from it, its
/// parent, whose children after it are not built yet

template< class Node , class V , class Cursor >
struct BBLazyItem {
 Node node;                     ///< the node
 V bound;                       ///< its bound
 std::unique_ptr< BBLazyParent< Node , V , Cursor > > parent;  ///< ...
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the places in the order of the pushes that a node branched with
/// lazy_children reserves for its children [see BranchAndBoundSearch]

inline constexpr std::uint64_t bb_lazy_places = 1024;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the children that survive after the one pushed up to which a node
/// branched with lazy_children is not kept, they being pushed with it
/// [see bb_lazy_next()]

inline constexpr std::size_t bb_lazy_ahead = 0;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the place in the order of the pushes of the next child of pa, the one
/// that PROCESS gives it among the ties

template< class Parent >
std::uint64_t bb_lazy_seq( Parent & pa )
{
 return( pa.seq + bb_lazy_places -
         std::min( ++pa.taken , bb_lazy_places - 1 ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if a search whose workers have the evaluator W takes the children
/// lazily by the options o: W gives children( n ), o asks for it, and
/// neither plunging nor the dominance is on

template< BranchAndBound P , class W >
bool bb_lazy( const BasicBBOptions< bb_value_t< P > > & o )
{
 using Node = typename P::node_type;
 return( LazyBBEvaluator< W , Node , bb_value_t< P > > && o.lazy_children &&
         ( o.selection != Selection::plunging ) &&
         ! ( DominatingBranchAndBound< P > && o.dominance &&
             ( o.mode != BBMode::enumerate ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the bound by which the child of bound cb of pa stands in a queue: that
/// of pa, which covers the children after it, or, with prune_level or if pa
/// has no more children, its own, which does too

template< class Parent , class V >
V bb_lazy_cover( const Parent & pa , V cb , bool prune_level )
{
 return( ( prune_level || ! pa.keep ) ? cb : pa.bound );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the next child of pa in its cursor that survives [see bb_offer()],
/// with its bound; none if pa has no more or, with prune_level, if the rest
/// are pruned (and not kept by fr)

template< BranchAndBound P , class Parent , class Inc , class Improve ,
          class Obs >
std::optional< std::pair< typename P::node_type , bb_value_t< P > > >
bb_lazy_scan( Parent & pa , Inc && inc , Improve && improve ,
              const BasicBBOptions< bb_value_t< P > > & o , BBStats & st ,
              BBFrontier< typename P::node_type , bb_value_t< P > > & fr ,
              Obs && obs , unsigned i )
{
 using Node = typename P::node_type;
 using V = bb_value_t< P >;
 while( ( ! pa.stop ) || fr.kept( BBLeafKind::pruned ) ) {
  auto x = pa.cur->next();
  if( ! x )
   break;
  Node m( std::move( x->node ) );
  const std::optional< V > cb = bb_offer< P >( m , pa.bound ,
    V( x->estimate ) ,
    x->feasible ? std::optional< V >( V( *x->feasible ) ) : std::nullopt ,
    pa.depth , inc , improve , o , pa.stop , st , fr , obs , i );
  if( cb )
   return( std::pair< Node , V >( std::move( m ) , *cb ) );
  }
 return( std::nullopt );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the next child of pa that survives, with its bound, as by
/// bb_lazy_scan(), pa then taking ahead of time up to bb_lazy_ahead + 1 of
/// the children after it [see BBLazyParent]: if it gets them, pa is kept
/// by the child, and otherwise those it gets are pushed with the child and
/// pa is dropped [see bb_lazy_emit()]
/** A child taken ahead of time has been offered, and it is pruned when
 * its turn comes if the incumbent has improved since then, or if a child
 * before it has been pruned with prune_level, as bb_offer() would do. */

template< BranchAndBound P , class Parent , class Inc , class Improve ,
          class Obs >
std::optional< std::pair< typename P::node_type , bb_value_t< P > > >
bb_lazy_next( Parent & pa , Inc && inc , Improve && improve ,
              const BasicBBOptions< bb_value_t< P > > & o , BBStats & st ,
              BBFrontier< typename P::node_type , bb_value_t< P > > & fr ,
              Obs && obs , unsigned i )
{
 std::optional< std::pair< typename P::node_type , bb_value_t< P > > > c;
 while( ( ! c ) && ! pa.ahead.empty() ) {
  c.emplace( std::move( pa.ahead.front() ) );
  pa.ahead.erase( pa.ahead.begin() );
  if( pa.stop || bb_prunable< P >( c->second , inc() , o ) ) {
   ++st.pruned_generated;
   pa.stop = pa.stop || o.prune_level;
   if constexpr( observes< Obs > )
    obs.on_prune( i , bb_signed< P >( c->second ) , pa.depth + 1 );
   if( fr.kept( BBLeafKind::pruned ) )
    fr.add( std::move( c->first ) , c->second , pa.depth + 1 ,
            BBLeafKind::pruned );
   else
    fr.note( c->second , BBLeafKind::pruned );
   c.reset();
   }
  }
 if( ! c )
  c = bb_lazy_scan< P >( pa , inc , improve , o , st , fr , obs , i );
 while( c && ( pa.ahead.size() <= bb_lazy_ahead ) ) {
  auto x = bb_lazy_scan< P >( pa , inc , improve , o , st , fr , obs , i );
  if( ! x )
   break;
  pa.ahead.push_back( std::move( *x ) );
  }
 pa.keep = pa.ahead.size() > bb_lazy_ahead;
 return( c );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the pointer pa, moved, if the parent is kept by the child pushed last,
/// and a null one otherwise, pa being left to bb_lazy_emit()

template< class Ptr >
Ptr bb_lazy_kept( Ptr & pa )
{
 return( pa->keep ? std::move( pa ) : Ptr() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// pushes the child c (with its bound) of pa, given by bb_lazy_next(), by
/// push( pa , child , bound ), which keeps pa (moving it) if pa->keep; if
/// it does not, the children taken ahead of time are pushed after c, in
/// their order, and pa is left to the caller to drop

template< class Ptr , class Child , class Push >
void bb_lazy_emit( Ptr & pa , Child && c , Push && push )
{
 push( pa , std::move( c.first ) , c.second );
 if( ( ! pa ) || pa->keep )
  return;
 auto v = std::move( pa->ahead );
 pa->ahead.clear();
 for( auto & x : v )
  push( pa , std::move( x.first ) , x.second );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// drops an open node of a search with lazy_children as a leaf of the
/// given kind: n, of bound own, stands in its queue with the bound cover,
/// which covers the children left in the cursor of its parent pa (null if
/// none), and these are built and added as leaves too if fr keeps the
/// leaves of that kind; returns the number of the nodes dropped, those
/// built included

template< BranchAndBound P , class Parent , class Inc , class Improve ,
          class Obs >
std::uint64_t bb_lazy_drop( typename P::node_type && n , bb_value_t< P > own ,
                            bb_value_t< P > cover , unsigned depth ,
                            Parent * pa , BBLeafKind kind , Inc && inc ,
                            Improve && improve ,
                    const BasicBBOptions< bb_value_t< P > > & o ,
                            BBStats & st ,
                BBFrontier< typename P::node_type , bb_value_t< P > > & fr ,
                            Obs && obs , unsigned i )
{
 using Node = typename P::node_type;
 using V = bb_value_t< P >;
 fr.note( cover , kind );
 if( ! fr.kept( kind ) )
  return( 1 );
 fr.add( std::move( n ) , own , depth , kind , false );
 std::uint64_t k = 1;
 if( pa ) {
  for( auto & x : pa->ahead ) {
   fr.add( std::move( x.first ) , x.second , pa->depth + 1 , kind , false );
   ++k;
   }
  pa->ahead.clear();
  }
 if( pa )
  while( auto x = pa->cur->next() ) {
   Node m( std::move( x->node ) );
   const std::optional< V > cb = bb_offer< P >( m , pa->bound ,
     V( x->estimate ) , std::nullopt , pa->depth , inc , improve , o ,
     pa->stop , st , fr , obs , i );
   if( cb ) {
    fr.add( std::move( m ) , *cb , pa->depth + 1 , kind , false );
    ++k;
    }
   }
 return( k );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// drops all the open nodes of the queue lq of a search with lazy_children
/// [see BBLazyItem] as leaves of the given kind, building the children
/// left in their cursors if fr keeps the leaves [see bb_lazy_drop()];
/// returns the number of the nodes dropped, those built included

template< BranchAndBound P , class Lazy , class Inc , class Improve ,
          class Obs >
std::uint64_t bb_lazy_drop( BBQueue< Lazy , bb_value_t< P > > & lq ,
                            BBLeafKind kind , Inc && inc ,
                            Improve && improve ,
                    const BasicBBOptions< bb_value_t< P > > & o ,
                            BBStats & st ,
                BBFrontier< typename P::node_type , bb_value_t< P > > & fr ,
                            Obs && obs , unsigned i )
{
 if( lq.empty() )
  return( 0 );
 fr.note( lq.best_bound() , kind );
 if( ! fr.kept( kind ) )
  return( lq.clear() );
 std::uint64_t k = 0;
 lq.drain( [ & ]( auto && it ) {
  k += bb_lazy_drop< P >( std::move( it.node.node ) , it.node.bound ,
                          it.bound , it.depth , it.node.parent.get() , kind ,
                          inc , improve , o , st , fr , obs , i );
  } );
 return( k );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// processes an extracted node n of a search with lazy_children, of bound
/// bound (its own, in the minimization), depth depth and trail t, whose
/// parent up (null if none) holds the cursor on the children after n
/** The node is evaluated as by bb_evaluate(); if it is branched, it
 * becomes a parent of the pointer type Ptr (std::unique_ptr or
 * std::shared_ptr of a BBLazyParent), whose cursor is made by the
 * evaluator w, whose places are given by reserve() and whose first child
 * that survives goes to push( pa , child , bound ), and then the next
 * child of up that survives goes to push( up , child , bound ) too [see
 * bb_lazy_emit()]; push moves the pointer it is given only if the parent
 * is kept. A
 * node branched with no child is a leaf, as in PROCESS, and on_branch() is
 * told 1 child if the first one survives and 0 otherwise. */

template< BranchAndBound P , class Ptr , class W , class Inc ,
          class Improve , class Reserve , class Push , class Obs >
void bb_lazy_process( typename P::node_type & n , bb_value_t< P > bound ,
                      unsigned depth , BBTrailPtr t , Ptr up , W & w ,
                      Inc && inc , Improve && improve , Reserve && reserve ,
                      Push && push ,
                      const BasicBBOptions< bb_value_t< P > > & o ,
                      BBStats & st ,
                BBFrontier< typename P::node_type , bb_value_t< P > > & fr ,
                      Obs && obs , unsigned i )
{
 using V = bb_value_t< P >;
 using Parent = typename Ptr::element_type;
 BBLeafKind kind = BBLeafKind::pruned;
 V fv;
 const std::optional< V > ob = bb_evaluate< P >( n , bound , depth , w , inc ,
                                                 improve , o , st , fr ,
                                                 kind , & fv , obs , i );
 if( ob ) {
  ++st.branched;
  Ptr pa( new Parent{ std::move( n ) , *ob , depth , std::move( t ) ,
                      std::nullopt } );
  bb_cutoff< P >( w , inc() , o );
  pa->cur.emplace( bb_children< P >( w , std::as_const( pa->node ) ) );
  pa->seq = reserve();
  const std::uint64_t g = st.generated;
  auto c = bb_lazy_next< P >( *pa , inc , improve , o , st , fr , obs , i );
  if constexpr( observes< Obs > )
   obs.on_branch( i , std::as_const( pa->node ) , bb_signed< P >( *ob ) ,
                  depth , std::size_t( c ? 1 : 0 ) );
  if( c )
   bb_lazy_emit( pa , std::move( *c ) , push );
  else
   if( st.generated == g ) {   // no children: a leaf, as in PROCESS
    const bool f = BBValueTraits< V >::finite( fv );
    fr.add( std::move( pa->node ) , f ? std::max( *ob , fv ) : *ob , depth ,
            kind , false , fv );
    }
  }
 if( up )
  if( auto c = bb_lazy_next< P >( *up , inc , improve , o , st , fr , obs ,
                                  i ) )
   bb_lazy_emit( up , std::move( *c ) , push );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the states of the nodes pushed by a search, by which it discards the
/// dominated ones [see DominatingBranchAndBound]
/** admit( n ) is false if a state kept dominates that of n, and otherwise
 * keeps the state of n, dropping those that it dominates;
 * strictly_dominated( n ) is true if a state kept dominates that of n and
 * is not dominated by it. Both take \f$ O( s ) \f$ tests for the
 * \f$ s \f$ states kept with the key of n. */

template< DominatingBranchAndBound P >
class BBDominance {

 public:

 explicit BBDominance( const P & p ) : f_p( p ) {}

 /// true, keeping the state of n, if no state kept dominates it
 bool admit( const typename P::node_type & n ) {
  const std::uint64_t key = std::uint64_t( f_p.dominance_key( n ) );
  State s = bb_dominance_state( f_p , n );
  const auto [ b , e ] = f_kept.equal_range( key );
  for( auto i = b ; i != e ; ++i )
   if( f_p.dominates( std::as_const( i->second ) , std::as_const( s ) ) )
    return( false );
  for( auto i = b ; i != e ; )
   if( f_p.dominates( std::as_const( s ) , std::as_const( i->second ) ) )
    i = f_kept.erase( i );
   else
    ++i;
  f_kept.emplace( key , std::move( s ) );
  return( true );
  }

 /// true if a state kept dominates that of n and is not dominated by it
 [[nodiscard]] bool strictly_dominated( const typename P::node_type & n )
  const {
  const std::uint64_t key = std::uint64_t( f_p.dominance_key( n ) );
  const auto [ b , e ] = f_kept.equal_range( key );
  if( b == e )
   return( false );
  const State s = bb_dominance_state( f_p , n );
  for( auto i = b ; i != e ; ++i )
   if( f_p.dominates( i->second , s ) && ! f_p.dominates( s , i->second ) )
    return( true );
  return( false );
  }

 private:

 using State = decltype( bb_dominance_state(
                          std::declval< const P & >() ,
                          std::declval< const typename P::node_type & >() ) );

 const P & f_p;                                          ///< the problem
 std::unordered_multimap< std::uint64_t , State > f_kept;  ///< the states

 };  // end( class( BBDominance ) )

/// the BBDominance of P, an empty type if P gives no dominance
template< class P >
struct bb_dominance { struct type {}; };

template< DominatingBranchAndBound P >
struct bb_dominance< P > { using type = BBDominance< P >; };

}  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS BranchAndBoundSearch -----------------------*/
/*--------------------------------------------------------------------------*/
/// the sequential best-first search with an incumbent
/** The nodes are extracted by the Selection of the options and evaluated
 * only when they are extracted, a child inheriting until then the bound of
 * its parent or its own estimate, whichever is larger; a node is pruned
 * when it is generated, when it is extracted and after its evaluation, and
 * the search ends when no open node can improve the incumbent by more than
 * the tolerance [see docs/branch-and-bound.md]. With the selection by
 * locality [see BBLocalOptions] the node extracted from the queue is the
 * closest to the last one evaluated among those of the window, and with a
 * BBFeed [see set_feed()] the search also takes the nodes that the caller
 * hands to it while it runs. Observer is called at the events of the
 * search [see SearchObserver.h], OPEN being the queue (the node of the
 * dive is not in it), with the index of the worker given to the
 * constructor; the nodes that the search drops all at once from the queue
 * at its end, when none of them can improve the incumbent, are not
 * reported as pruned. With BasicBBOptions::dominance and a
 * DominatingBranchAndBound, the states of the children pushed are kept, a
 * child dominated by one of them is discarded when generated and an open
 * node strictly dominated by one of them when extracted; the nodes
 * discarded are leaves of kind pruned that do not lower the bound, and
 * they are not reported to the observer.
 *
 * With lazy_children and an evaluator that gives children( n ) [see
 * LazyBBEvaluator], the queue holds, for each node branched, only its next
 * child that survives, together with the node and its cursor: once the
 * child is extracted and processed, the next one is taken from the cursor,
 * so that each child is generated against the incumbent of the extraction
 * of the one before it and, with prune_level, the children after one
 * pruned when generated are never built. The child is ordered by its own
 * key, and it stands in the queue with the bound of its parent, which
 * covers the children after it, or with prune_level with its own, which
 * does too. Among the nodes of equal key the child has the place that the
 * eager search gives it (for the first 1023 children of a node, the rest
 * sharing the last place), which takes 1024 places in the order of the
 * pushes for each node branched, so that the search extracts the nodes in
 * the same order and evaluates the same ones; on_branch() is told 1 child
 * if the first one survives and 0 otherwise. The option is ignored with
 * plunging, with the selection by locality and with the dominance. The
 * parallel searches that take the option keep in the same way the node
 * and its cursor with the child, which moves with it from a worker to
 * another; the cursor must therefore not refer to the evaluator of the
 * worker that made it (those of the domains of PBeFS refer to the problem
 * and to the node only). */

template< BranchAndBound P , class Observer = NullObserver >
class BranchAndBoundSearch {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using Node = typename P::node_type;            ///< the node type
 using Value = bb_value_t< P >;                 ///< the value type
 using Options = BasicBBOptions< Value >;       ///< the options type
 using Leaf = BBLeaf< Node , Value >;           ///< the leaf type
 using SolutionT = BBSolution< Node , Value >;  ///< the solution type
 using Feed = BBFeed< Node , Value >;           ///< the feed type

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the problem (which must outlive the search) and
 /// the worker whose evaluator the search uses [see make_worker()], so that
 /// sequential searches can run at the same time on different workers

 explicit BranchAndBoundSearch( const P & problem ,
                                const Options & options = {} ,
                                unsigned worker = 0 )
  : f_p( problem ) , f_options( options ) , f_worker( worker ) {}

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the feed whose nodes the searches take while they run, nullptr
 /// for none [see BBFeed]: solve() then starts from the nodes of the feed
 /// rather than from the root, and solve( seeds ) from both; the feed must
 /// outlive the searches

 void set_feed( Feed * feed ) noexcept { f_feed = feed; }

 /// sets the observer of the searches, which must outlive them

 void set_observer( Observer & o ) noexcept { f_obs.set( o ); }

 /// sets the flag, nullptr for none, read at each extraction: once another
 /// thread sets it, the search stops there with BBStatus::aborted and no
 /// error of its own, its open nodes being left open as by a limit (e.g.,
 /// when a search that runs at the same time has failed); the flag must
 /// outlive the searches

 void set_stop( const std::atomic< bool > * stop ) noexcept {
  f_stop = stop;
  }

/*-------------------------------- SOLVING ---------------------------------*/
 /// searches the tree from the root, or from the nodes of the feed if one
 /// is set, returning the Solution

 [[nodiscard]] SolutionT solve( void ) const {
  if( f_feed )
   return( run( std::vector< Leaf >() ) );
  return( run( std::nullopt ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// searches the subtrees of the given nodes, returning the Solution
 /** The nodes (the kind of a BBLeaf is not looked at) are open nodes with
  * their bounds and depths, evaluated only when extracted, e.g., the
  * leaves of a previous search [see BBSolution::frontier] whose bounds are
  * still valid, or set to the unknown bound where they are not; with none
  * (and no feed), the search ends at once. The bound of the Solution is
  * that of their subtrees, so that the caller combines it with the bounds
  * of whatever nodes it leaves out. */

 [[nodiscard]] SolutionT solve( std::vector< Leaf > seeds ) const {
  return( run( std::move( seeds ) ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 SolutionT run( std::optional< std::vector< Leaf > > seeds ) const
 {
  using Tr = BBValueTraits< Value >;
  const Value inf = Tr::infinity();
  const Options & o = f_options;
  const Selection sel = o.selection;
  Stopwatch clock;
  Observer & obs = f_obs.get( "BranchAndBoundSearch" );
  obs.on_start( f_worker + 1 );
  SolutionT sol;
  BBStats & st = sol.stats;
  auto w = detail::bb_worker( f_p , f_worker );
  using W = decltype( w );
  using Cursor = decltype( detail::bb_children< P >(
                            std::declval< W & >() ,
                            std::declval< const Node & >() ) );
  using Parent = detail::BBLazyParent< Node , Value , Cursor >;
  using Lazy = detail::BBLazyItem< Node , Value , Cursor >;

  Value inc = o.incumbent ? detail::bb_signed< P >( *o.incumbent ) : inf;
  Value cut = inc;          // what prunes: inc, or shared_incumbent if less
  std::optional< Node > inc_node;
  const auto improve = [ & ]( Value v , const Node & n ) {
   if( v >= cut )
    return( false );
   inc = cut = v;
   inc_node = n;
   if( o.on_incumbent )
    o.on_incumbent( detail::bb_signed< P >( v ) );
   return( true );
   };

  // with the trails, the position of each node in the tree [see BBTrail]
  const bool track = o.locality.select || o.locality.count;
  const bool local = o.locality.select &&
   ( ( sel == Selection::best_first ) || ( sel == Selection::plunging ) );
  const bool dominating = DominatingBranchAndBound< P > && o.dominance &&
                          ( o.mode != BBMode::enumerate );
  const bool lazy = detail::bb_lazy< P , W >( o ) && ! local;
  using Item = typename BBQueue< Node , Value >::Item;
  BBQueue< Node , Value > q( sel , o.ties_by_depth );
  std::optional< Item > dive;              // the node of the dive, if any
  BBTrailPtr dive_t;                       // ... its trail
  BBTrailPtr last;                         // that of the last evaluated
  std::vector< Item > kids;                // the children of a node
  detail::BBFrontier< Node , Value > fr( o );  // the leaves

  // with the dominance, the states of the children pushed, and the test
  // that discards a node, which is a leaf that does not lower the bound
  std::optional< Dominance > dom;
  if constexpr( DominatingBranchAndBound< P > )
   if( dominating )
    dom.emplace( f_p );
  [[maybe_unused]] const auto discard = [ & ]( Node && n , Value b ,
                                               unsigned d ) {
   ++st.dominated;
   if( fr.kept( BBLeafKind::pruned ) )
    fr.add( std::move( n ) , b , d , BBLeafKind::pruned , false );
   };

  const auto push = [ & ]( Item && it , BBTrailPtr t ) {
   const Value key = detail::bb_key( f_p , it.node , it.bound , it.depth ,
                                      sel );
   q.push( std::move( it.node ) , it.bound , it.depth , key ,
           std::move( t ) );
   obs.on_open_push( f_worker , q.size() );
   st.max_open = std::max( st.max_open , q.size() );
   };
  // with lazy_children, the open nodes [see detail::BBLazyItem], pushed
  // with the bound b, which covers the children after them
  BBQueue< Lazy , Value > lq( sel , o.ties_by_depth );
  const auto lpush = [ & ]( Lazy && x , Value b , unsigned d ,
                            BBTrailPtr t , std::uint64_t seq = 0 ) {
   const Value key = detail::bb_key( f_p , x.node , x.bound , d , sel );
   lq.push( std::move( x ) , b , d , key , std::move( t ) , seq );
   obs.on_open_push( f_worker , lq.size() );
   st.max_open = std::max( st.max_open , lq.size() );
   };
  const auto start = [ & ]( Node && n , Value b , unsigned d ) {
   BBTrailPtr t = track ? bb_trail( nullptr , d ) : nullptr;
   if( lazy )
    lpush( Lazy{ std::move( n ) , b , nullptr } , b , d , std::move( t ) );
   else
    push( Item{ std::move( n ) , b , d } , std::move( t ) );
   };
  const auto cutf = [ & ] { return( cut ); };
  // pushes the child c of bound cb of pa, with pa, in the place that
  // PROCESS gives it among the ties, the one before for the next child
  const auto push_next = [ & ]( std::unique_ptr< Parent > & pa , Node && c ,
                                Value cb ) {
   const unsigned d = pa->depth + 1;
   const Value b = detail::bb_lazy_cover( *pa , cb , o.prune_level );
   BBTrailPtr t = track ? bb_trail( pa->trail , d ,
                                    detail::bb_edge_cost( f_p , c ) )
                        : nullptr;
   const std::uint64_t seq = detail::bb_lazy_seq( *pa );
   auto kept = detail::bb_lazy_kept( pa );
   lpush( Lazy{ std::move( c ) , cb , std::move( kept ) } , b , d ,
          std::move( t ) , seq );
   };
  // drops the open nodes of lq as leaves of the given kind
  const auto ldrop = [ & ]( BBLeafKind kind ) -> std::uint64_t {
   return( detail::bb_lazy_drop< P >( lq , kind , cutf , improve , o , st ,
                                      fr , obs , f_worker ) );
   };

  for( auto & l : detail::bb_starts( f_p , std::move( seeds ) ) )
   start( std::move( l.node ) , l.bound , l.depth );
  bool open = f_feed != nullptr;           // the feed may give more nodes
  Value pend = - inf;                      // a bound on those to come
  const auto absorb = [ & ] {
   const auto r = f_feed->take( [ & ]( auto && x ) {
    start( std::move( x.node ) , detail::bb_signed< P >( x.bound ) ,
           x.depth );
    } );
   open = ! r.first;
   pend = r.second ? detail::bb_signed< P >( *r.second ) : - inf;
   };
  sol.status = BBStatus::optimal;
  detail::BBBoundReport< Value > rep;      // the bounds passed to on_bound
  const std::size_t period = std::max( o.bound_period , std::size_t( 1 ) );
  std::uint64_t read = 0;                  // the next reading of on_bound
  Value sb = - inf;                        // the shared bound

  try {
   for( ;; ) {
    if( open && f_feed->ready() )
     absorb();
    if( o.shared_incumbent )
     cut = std::min( cut , detail::bb_signed< P >( o.shared_incumbent() ) );
    if( o.shared_bound )
     sb = std::max( sb , detail::bb_shared_bound< P >( o ) );
    // the search is over, at a limit too, when no node is open (nor can
    // come) or none can improve, which the limits are tested after
    if( q.empty() && lq.empty() && ! dive ) {
     if( ! open )
      break;
     if( ( o.time_limit > 0 ) && ( clock.seconds() >= o.time_limit ) ) {
      sol.status = BBStatus::time_limit;
      break;
      }
     f_feed->wait( std::chrono::milliseconds( 1 ) );
     continue;
     }
    Value best = std::min( { q.best_bound() , lq.best_bound() ,
                             dive ? dive->bound : inf } );
    if( open )
     best = std::min( best , pend );
    best = std::max( best , sb );
    if( o.on_bound && ( st.evaluated >= read ) ) {
     read = st.evaluated + period;
     rep.template offer< P >( std::min( { best , fr.low , inc } ) ,
                              o.on_bound );
     }
    if( detail::bb_prunable< P >( best , cut , o ) ) {   // nothing can improve
     st.pruned_extracted += fr.add( q , BBLeafKind::pruned );
     st.pruned_extracted += ldrop( BBLeafKind::pruned );
     if( dive ) {
      ++st.pruned_extracted;
      fr.add( std::move( dive->node ) , dive->bound , dive->depth ,
              BBLeafKind::pruned );
      dive.reset();
      }
     break;
     }
    if( o.node_limit && ( st.evaluated >= o.node_limit ) ) {
     sol.status = BBStatus::node_limit;
     break;
     }
    if( ( o.time_limit > 0 ) && ( clock.seconds() >= o.time_limit ) ) {
     sol.status = BBStatus::time_limit;
     break;
     }
    if( f_stop && f_stop->load( std::memory_order_relaxed ) ) {
     sol.status = BBStatus::aborted;
     break;
     }

    BBTrailPtr t;                           // the trail of the node
    if( lazy ) {   // the next child, then the next of its parent
     auto it = lq.pop( & t );
     obs.on_open_pop( f_worker , lq.size() );
     const std::uint64_t before = st.evaluated;
     detail::bb_lazy_process< P >( it.node.node ,
                                   std::max( it.node.bound , sb ) ,
                                   it.depth , t ,
                                   std::move( it.node.parent ) , w , cutf ,
                                   improve , [ & ] {
                                    return( lq.reserve(
                                             detail::bb_lazy_places ) );
                                    } , push_next , o , st , fr , obs ,
                                   f_worker );
     if( track && ( st.evaluated != before ) ) {
      st.moved += bb_distance( last.get() , t.get() );
      last = t;
      }
     continue;
     }
    Item it = [ & ]( void ) -> Item {
     if( dive ) {
      t = std::move( dive_t );
      return( std::move( *dive ) );
      }
     if( ! local ) {
      Item x = q.pop( & t );
      obs.on_open_pop( f_worker , q.size() );
      return( x );
      }
     const Value base = q.best_bound();
     Item x = q.pop_near( [ & ]( const Value & b ) {
                           return( detail::bb_near( b , base , cut ,
                                                    o.locality ) );
                           } , o.locality.scan , last.get() , & t ,
                           & st.scanned );
     obs.on_open_pop( f_worker , q.size() );
     return( x );
     }();
    dive.reset();
    it.bound = std::max( it.bound , sb );
    if constexpr( DominatingBranchAndBound< P > )
     if( dom && dom->strictly_dominated( it.node ) ) {
      discard( std::move( it.node ) , it.bound , it.depth );
      continue;
      }
    kids.clear();
    const std::uint64_t before = st.evaluated;
    detail::bb_process< P >( it.node , it.bound , it.depth , w ,
                             [ & ] { return( cut ); } , improve ,
                             [ & ]( Node && c , Value b , unsigned d ) {
                              if constexpr( DominatingBranchAndBound< P > )
                               if( dom && ! dom->admit( c ) ) {
                                discard( std::move( c ) , b , d );
                                return;
                                }
                              kids.push_back( Item{ std::move( c ) , b , d } );
                              } , o , st , fr , obs , f_worker );
    if( track && ( st.evaluated != before ) ) {
     st.moved += bb_distance( last.get() , t.get() );
     last = t;
     }
    if( kids.empty() )
     continue;

    // with plunging, the best child dives if it is close to the best bound
    std::size_t k = kids.size();
    if( sel == Selection::plunging ) {
     std::size_t c = 0;
     for( std::size_t j = 1 ; j < kids.size() ; ++j )
      if( kids[ j ].bound <= kids[ c ].bound )
       c = j;
     const Value b0 = std::min( q.best_bound() , kids[ c ].bound );
     if( ! Tr::finite( cut ) ||
         Tr::within( kids[ c ].bound , b0 , cut , o.plunge_gap ) )
      k = c;
     }
    for( std::size_t j = 0 ; j < kids.size() ; ++j ) {
     BBTrailPtr kt = track ? bb_trail( t , kids[ j ].depth ,
                                       detail::bb_edge_cost( f_p ,
                                                           kids[ j ].node ) )
                           : nullptr;
     if( j == k ) {
      dive.emplace( std::move( kids[ j ] ) );
      dive_t = std::move( kt );
      }
     else
      push( std::move( kids[ j ] ) , std::move( kt ) );
     }
    }
   }
  catch( detail::BBAbortSignal< Node > & a ) {   // a failed evaluation
   sol.status = BBStatus::aborted;
   sol.error.emplace( std::move( a.error ) );
   sol.error->worker = f_worker;
   }

  // the open nodes left by a limit bound the optimum too, and so do those
  // of the feed (pruned with the rest if the search is over)
  fr.add( q , BBLeafKind::open );
  ldrop( BBLeafKind::open );
  if( dive )
   fr.add( std::move( dive->node ) , dive->bound , dive->depth ,
           BBLeafKind::open );
  if( f_feed ) {
   const BBLeafKind kind = sol.status == BBStatus::optimal ?
                           BBLeafKind::pruned : BBLeafKind::open;
   const auto r = f_feed->take( [ & ]( auto && x ) {
    fr.add( std::move( x.node ) , detail::bb_signed< P >( x.bound ) ,
            x.depth , kind );
    } );
   if( ! r.first )
    fr.note( r.second ? detail::bb_signed< P >( *r.second ) : - inf ,
             kind );
   }
  if( sol.status == BBStatus::optimal )
   sol.status = detail::bb_status< P >( inc , o );
  sol.node = std::move( inc_node );
  if( Tr::finite( inc ) )
   sol.value = detail::bb_signed< P >( inc );
  const Value lb = std::min( inc , std::max( fr.low , sb ) );
  sol.bound = detail::bb_signed< P >( lb );
  sol.gap = Tr::finite( inc ) && Tr::finite( lb ) ? Value( inc - lb ) : inf;
  sol.closed_bound = detail::bb_signed< P >( fr.closed );
  fr.template take< P >( sol.frontier );
  if( sol.bound_proven() )
   rep.template offer< P >( lb , o.on_bound );
  st.evaluated_by = { st.evaluated };
  st.seconds = clock.seconds();
  obs.on_finish();
  return( sol );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 /// the states of the dominance, if P gives one
 using Dominance = typename detail::bb_dominance< P >::type;

 const P & f_p;                                      ///< the problem
 Options f_options;                                   ///< the options
 unsigned f_worker;                                   ///< the worker
 Feed * f_feed = nullptr;                             ///< the feed, if any
 const std::atomic< bool > * f_stop = nullptr;        ///< the stop, if any
 [[no_unique_address]] ObserverSlot< Observer > f_obs;  ///< the observer

 };  // end( class( BranchAndBoundSearch ) )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the sequential B&B of a problem, with the given options

template< BranchAndBound P >
[[nodiscard]] BBSolution< typename P::node_type , bb_value_t< P > >
 branch_and_bound( const P & problem ,
                   const BasicBBOptions< bb_value_t< P > > & o = {} )
{
 return( BranchAndBoundSearch< P >( problem , o ).solve() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the sequential B&B of the subtrees of the given nodes [see
/// BranchAndBoundSearch::solve()], with the given options

template< BranchAndBound P >
[[nodiscard]] BBSolution< typename P::node_type , bb_value_t< P > >
 branch_and_bound( const P & problem ,
                   std::vector< BBLeaf< typename P::node_type ,
                                        bb_value_t< P > > > seeds ,
                   const BasicBBOptions< bb_value_t< P > > & o = {} )
{
 return( BranchAndBoundSearch< P >( problem , o ).solve(
                                                       std::move( seeds ) ) );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_BranchAndBound */

/*--------------------------------------------------------------------------*/
/*----------------------- End File BranchAndBound.h ------------------------*/
/*--------------------------------------------------------------------------*/
