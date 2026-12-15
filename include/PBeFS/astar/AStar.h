/*--------------------------------------------------------------------------*/
/*------------------------------ File AStar.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template AStar, the sequential A* search of
 * Hart, Nilsson and Raphael (1968).
 *
 * The search follows Algorithm 1 of Fukunaga et al. (2017), with the
 * notation and the conventions of the page "Best-first search and A*" of
 * the documentation: CLOSED is the table of the generated states, each one
 * with its node and a flag that tells whether the node is closed, i.e.,
 * expanded with its current \f$ g \f$, and OPEN is a priority queue of
 * entries \f$ ( f , g , u ) \f$ ordered by increasing \f$ f \f$ and, for
 * equal \f$ f \f$, by decreasing \f$ g \f$:
 *
 * \code{.unparsed}
 *  1  procedure A*(s₀)
 *  2     CLOSED ← {s₀}, with g(s₀) ← 0 and parent(s₀) ← nil
 *  3     OPEN ← {(f(s₀), g(s₀), s₀)}
 *  4     while OPEN ≠ ∅ do
 *  5        (f, g, u) ← the first entry of OPEN; remove it from OPEN
 *  6        if u is closed or g ≠ g(u) then continue      ▷ a stale entry
 *  7        close u
 *  8        if u is a goal then return the path to u, of cost g(u)
 *  9        for each successor v of u do
 * 10           g' ← g(u) + c(u, v)
 * 11           if v ∉ CLOSED then
 * 12              add v to CLOSED, with g(v) ← g' and parent(v) ← u
 * 13              push (g' + h(v), g', v) in OPEN
 * 14           else if g' < g(v) then           ▷ a cheaper path: reopen v
 * 15              g(v) ← g';  parent(v) ← u;  v is not closed
 * 16              push (g' + h(v), g', v) in OPEN
 * 17     return unsolvable
 * \endcode
 *
 * With SearchOptions::goal_at_generation (off by default) the search also
 * keeps the incumbent \f$ \hat{u} \f$, the goal of least \f$ g \f$ among
 * those generated with \f$ h = 0 \f$ (every goal, if \f$ h \f$ is
 * admissible), and line 5 is preceded by
 *
 * \code{.unparsed}
 *  4' if û exists and no entry of OPEN has f < g(û) then
 *        return the path to û, of cost g(û)
 * \endcode
 *
 * where the stale entries at the top of OPEN are dropped first, and with
 * the keys rounded [see QuantizedOpenList] f and \f$ g( \hat{u} ) \f$
 * are compared rounded alike. If
 * \f$ h \f$ is admissible the returned path is optimal: as long as the
 * search runs, OPEN holds an entry \f$ ( f , g , v ) \f$ of a node of an
 * optimal path with \f$ g = g^*( v ) \f$, whence \f$ f \leq C^* \f$
 * [see Hart, Nilsson and Raphael, 1968, lemma 1 and its corollary, which
 * hold with the reopening of lines 14 to 16], and therefore
 * \f$ g( \hat{u} ) \leq f_{\min} \leq C^* \f$ at line 4', while
 * \f$ g( \hat{u} ) \geq C^* \f$ since it is the cost of a path. If the
 * parent of a goal on an optimal path has \f$ f < C^* \f$ (e.g., with the
 * blind heuristic and positive costs), that goal is the incumbent before
 * any node of \f$ f = C^* \f$ is selected, and the search expands only
 * nodes of \f$ f < C^* \f$, which every A* expands; the goal test of
 * line 8 alone also expands the nodes of \f$ f = C^* \f$ that come before
 * a goal in the order of the ties. A goal selected at line 8 still ends the
 * search. The goals that improve \f$ \hat{u} \f$ are counted in
 * SearchStats::goals_generated, and a successor is tested only if its
 * \f$ h \f$ is 0, so that a domain whose heuristic is informative pays
 * nothing for it. With a weight \f$ w > 1 \f$ line 4' compares the keys
 * \f$ f' = g + w h \f$ with \f$ g( \hat{u} ) \f$ on their scale [see
 * Weight::live], and the path keeps the bound \f$ w C^* \f$: the node of
 * the optimal path in OPEN has \f$ f' \leq w C^* \f$, whence
 * \f$ g( \hat{u} ) \leq f'_{\min} \leq w C^* \f$.
 *
 * Neither OPEN list decreases a key: line 16 pushes a second entry of
 * \f$ v \f$, and the first one, which records the old \f$ g \f$, is
 * dropped at line 6 when it reaches the top. The goal test at line 8, when
 * a node is selected and not when it is generated, makes the first goal
 * selected an optimal one if \f$ h \f$ is admissible, and the reopening
 * at lines 14 to 16 keeps the search optimal when \f$ h \f$ is admissible
 * but not consistent; with a consistent \f$ h \f$ no closed node is ever
 * reopened. The successors of \f$ u \f$ are generated first, with the slots
 * of their lookups in CLOSED prefetched, and looked up afterwards, so that
 * the cache misses of the lookups overlap.
 *
 * With a weight \f$ w > 1 \f$ [see SearchOptions] this is weighted A*
 * [see Pohl, AIJ 1970]: OPEN is ordered by \f$ f' = g + w h \f$ at lines 13
 * and 16, the first goal selected costs at most \f$ w C^* \f$, and with
 * duplicate dropping the test of line 14 is that of Weight::improves(),
 * which reopens a closed node only when the saving exceeds what the weight
 * allows [see Weight.h].
 *
 * With SearchOptions::tie_gap_abs, tie_gap_rel or upper_bound off their
 * defaults the termination is exhaustive [see TieGapLimit]: with
 * \f$ L = B + \epsilon \f$, \f$ B = \min\{ U , z \} \f$ and z the cost of
 * the best goal selected (or generated, with goal_at_generation), line 4
 * reads "while OPEN has an entry of \f$ f \leq L \f$", a goal selected at
 * line 8 lowers z instead of ending the search and is not expanded, and a
 * successor of \f$ f > L \f$ is stored but not pushed at lines 13 and 16.
 * The value z is kept apart from the g of the node of its goal, so that a
 * cheaper path to the goal recorded, which lowers that g, lowers z and L
 * too. Every node of \f$ f \leq L \f$ is then expanded, L being taken at
 * the end, and the search returns the best goal if it is cheaper than U,
 * ending otherwise with Status::bound_held, the path empty and the bound
 * the cost of the best goal found or, if none, L. With a consistent
 * heuristic z is then \f$ C^* \f$ whenever a goal is found, since the
 * nodes of an optimal path have \f$ f \leq C^* \leq L \f$.
 *
 * With SearchOptions::bound_mode set to BoundMode::prove and a finite
 * upper bound U, the cost of a path that the caller holds, the search is
 * not exhaustive: the root is not pushed if \f$ h( s_0 ) \geq U \f$, a
 * successor of \f$ g' \geq U \f$ or \f$ g' + h( v ) \geq U \f$ is
 * dropped at line 11 before it is looked up in CLOSED (on a
 * DeferredDomain, the one of \f$ g' \geq U \f$ before its heuristic is
 * computed, and the other one is stored but not pushed), a lazy node whose
 * heuristic computed at its selection gives \f$ g + h \geq U \f$ is not
 * pushed again, and line 17 returns Status::bound_optimal, with no path
 * and the cost U, instead of unsolvable. A goal selected is cheaper than
 * U and, h being admissible, optimal: the search is A* on the graph of
 * the nodes of \f$ f < U \f$, and if it ends with no goal no path is
 * cheaper than U, since a node of a path of cost \f$ C < U \f$ with its
 * g at most that along the path would have \f$ f \leq C < U \f$ and stay
 * in OPEN. The test \f$ \geq U \f$ uses the slack of the real costs
 * [see TieGapLimit::cuts()] and h, not the key \f$ g + w h \f$, so that
 * with a weight \f$ w > 1 \f$ the path found costs at most
 * \f$ \min\{ w C^* , U \} \f$, the reopening staying that of every
 * cheaper path (duplicate dropping is refused).
 *
 * On an OrderedDomain, line 14 is followed by "else if g' = g(v) and
 * order(u) < order(parent(v)) then parent(v) ← u", which does not reopen
 * v; among the goals of the same g the one of the smaller order is
 * kept, and the OPEN list by default breaks the ties of f and g by the
 * smaller order [see astar_open_t]. On a DominatingDomain, line 6 is
 * followed by "if a candidate dominator of u is in CLOSED with g not
 * larger than g(u), and has not been dropped, then drop u (closed, not
 * expanded) and continue" [see DominatingDomain]. A Domain with a
 * variant of for_each_successor() that takes the worker or the budget [see
 * WorkerDomain and BudgetDomain] gets the worker 0 and the budget
 * \f$ L - g( u ) \f$, infinite unless the search is exhaustive.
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

#ifndef __PBeFS_AStar
 #define __PBeFS_AStar
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cmath>

#include <limits>

#include <memory>

#include <span>

#include <stdexcept>

#include <string>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/Node.h"

#include "PBeFS/astar/NodeTable.h"

#include "PBeFS/astar/OpenList.h"

#include "PBeFS/core/SearchObserver.h"

#include "PBeFS/core/SearchUtils.h"

#include "PBeFS/astar/Solution.h"

#include "PBeFS/astar/Weight.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// the OPEN list by default of the searches of D whose nodes point to
/// their parents (SPAStar, FarmAStar, SafePBNF): BucketOpenList for integer
/// costs, HeapOpenList otherwise [see OpenList.h], to be named when a later
/// template parameter, e.g., the observer, is given

template< Domain D >
using default_open_t = std::conditional_t<
 std::is_integral_v< cost_t< D > > ,
 BucketOpenList< Node< state_t< D > , cost_t< D > > > ,
 HeapOpenList< Node< state_t< D > , cost_t< D > > > >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the OPEN list by default of HDAStar, of the nodes of search_node_t< D >
/// [see Node.h], to be named as default_open_t: for integer costs the
/// bucket queue of the indices of the nodes in their pool, 8 bytes an
/// entry [see IndexBucketOpenList]

template< Domain D >
using search_open_t = std::conditional_t<
 std::is_integral_v< cost_t< D > > ,
 IndexBucketOpenList< search_node_t< D > > ,
 HeapOpenList< search_node_t< D > > >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
namespace detail {

 /// the OPEN list of AStar over the nodes NodeT, for a Domain D that is
 /// not an OrderedDomain
 template< Domain D , class NodeT , bool = OrderedDomain< D > >
 struct AStarOpen {
  using type = std::conditional_t<
   std::is_integral_v< cost_t< D > > , IndexBucketOpenList< NodeT > ,
   QuantizedOpenList< HeapOpenList< NodeT > > >;
  };

 /// the OPEN list of AStar over the nodes NodeT, for an OrderedDomain D
 template< Domain D , class NodeT >
 struct AStarOpen< D , NodeT , true > {
  using O = OrderedOpenList< NodeT , order_t< D > >;
  using type = std::conditional_t< std::is_integral_v< cost_t< D > > , O ,
                                   QuantizedOpenList< O > >;
  };

 }  // end( namespace detail )

/// the OPEN list by default of AStar: search_open_t for integer costs, and
/// otherwise the heap with the keys rounded [see QuantizedOpenList], whose
/// ties of f up to the rounding go to the larger g; on an OrderedDomain,
/// the heap whose ties of f and g go to the smaller order() [see
/// OrderedOpenList], its keys rounded likewise for real costs

template< Domain D >
using astar_open_t = typename detail::AStarOpen< D , search_node_t< D > >
                      ::type;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the OPEN list by default of the nblocks of SafePBNF, PSDD and BFPSDD:
/// that of default_open_t, its keys stored less an offset for integer
/// costs [see OffsetOpenList], so that each of the many short lists keeps
/// the layers of its own band of f only

template< Domain D >
using nblock_open_t = std::conditional_t<
 std::is_integral_v< cost_t< D > > ,
 OffsetOpenList< BucketOpenList< Node< state_t< D > , cost_t< D > > > > ,
 HeapOpenList< Node< state_t< D > , cost_t< D > > > >;

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS TieGapLimit ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the limit \f$ L = B + \epsilon \f$ of the exhaustive termination, and
/// the cut of BoundMode::prove
/** With the options of SearchOptions::tie_gap_abs, \f$ B = \min\{ U , z
 * \} \f$ and \f$ \epsilon = \epsilon_a + \epsilon_r | B | \f$, computed
 * again whenever z improves [see set_incumbent()]; L is infinite while B
 * is. on() tells whether the search is exhaustive, i.e., whether one of
 * the three options is not at its default and SearchOptions::bound_mode
 * is BoundMode::enumerate. With BoundMode::prove the search is not
 * exhaustive, and proving() tells whether U is finite: a node is then cut
 * if \f$ g + h \geq U' \f$ [see cuts()], U' being U rounded up with
 * integer costs and \f$ U - \tau \max\{ 1 , | U | \} \f$ with real
 * ones, \f$ \tau \f$ being SearchOptions::cost_tolerance, so that a cost
 * not cheaper than U [see cheaper()] is cut; the budget is that of
 * \f$ L = U \f$. The constructor throws std::invalid_argument for a
 * negative or NaN tie gap or a NaN bound, for a negative or NaN
 * SearchOptions::cost_tolerance, the slack of the real costs of the
 * budget, and for a tie gap other than 0 with BoundMode::prove. */

template< class Cost >
class TieGapLimit {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the options and the name of the search
 TieGapLimit( const SearchOptions & o , const char * who )
  : f_abs( o.tie_gap_abs ) , f_rel( o.tie_gap_rel ) , f_u( o.upper_bound ) ,
    f_tol( o.cost_tolerance ) {
  if( ! ( f_abs >= 0 ) || ! ( f_rel >= 0 ) || std::isnan( f_u ) )
   throw( std::invalid_argument( std::string( who ) + ": the tie gaps "
                                 "must be at least 0 and the upper bound "
                                 "a number" ) );
  if( ! ( f_tol >= 0 ) )
   throw( std::invalid_argument( std::string( who ) + ": the cost "
                                 "tolerance must be at least 0" ) );
  f_prove = o.bound_mode == BoundMode::prove;
  if( f_prove && ( ( f_abs != 0 ) || ( f_rel != 0 ) ) )
   throw( std::invalid_argument( std::string( who ) + ": the prove mode "
                                 "takes no tie gap" ) );
  f_on = ( ! f_prove ) &&
         ( ( f_abs != 0 ) || ( f_rel != 0 ) ||
           ( f_u != std::numeric_limits< double >::infinity() ) );
  update();
  set_cut();
  }

/*---------------------- METHODS FOR READING THE DATA ----------------------*/

 /// true if the search is exhaustive
 [[nodiscard]] bool on( void ) const noexcept { return( f_on ); }

 /// the upper bound U given by the caller
 [[nodiscard]] double upper_bound( void ) const noexcept { return( f_u ); }

 /// true if U is finite
 [[nodiscard]] bool bounded( void ) const noexcept {
  return( f_u < std::numeric_limits< double >::infinity() );
  }

 /// L, as a double
 [[nodiscard]] double limit( void ) const noexcept { return( f_l ); }

 /// the tolerance of the real costs [see SearchOptions::cost_tolerance]
 [[nodiscard]] double tolerance( void ) const noexcept { return( f_tol ); }

 /// true if the key k of an OPEN list Open is beyond L, i.e., if a node of
 /// that key is dropped: k > L on the scale of the keys of Open [see
 /// open_key()], so that a key equal to L is kept
 template< class Open >
 [[nodiscard]] bool beyond( Cost k ) const noexcept {
  if( f_none )
   return( true );
  return( f_finite && ( open_key< Open >( k ) > open_key< Open >( f_lc ) ) );
  }

 /// the budget of the expansion of a state of cost g: \f$ L - g \f$ (with
 /// the slack of the real costs), 0 if g exceeds L with unsigned costs,
 /// infinite_cost() if L is infinite
 [[nodiscard]] SuccessorBudget< Cost > budget( Cost g ) const noexcept {
  if( ! f_finite )
   return( SuccessorBudget< Cost >{ f_none ? Cost( 0 )
                                            : infinite_cost< Cost >() } );
  if constexpr( std::is_floating_point_v< Cost > )
   return( SuccessorBudget< Cost >{
            Cost( f_l - double( g ) +
                  cost_slack( Cost( f_l ) , f_tol ) ) } );
  else
   if constexpr( std::is_unsigned_v< Cost > )
    return( SuccessorBudget< Cost >{ g >= f_lc ? Cost( 0 )
                                               : Cost( f_lc - g ) } );
   else
    return( SuccessorBudget< Cost >{ Cost( f_lc - g ) } );
  }

 /// L as a cost: the largest cost not above L with integer costs
 [[nodiscard]] Cost limit_cost( void ) const noexcept { return( f_lc ); }

 /// true if the mode is BoundMode::prove and U is finite
 [[nodiscard]] bool proving( void ) const noexcept { return( f_cut_on ); }

 /// U', the least cost cut in BoundMode::prove [see cuts()]; infinite
 /// unless proving()
 [[nodiscard]] Cost cut_cost( void ) const noexcept { return( f_cut ); }

 /// U as a cost, rounded up with integer costs: the cost and the bound of
 /// Status::bound_optimal
 [[nodiscard]] Cost bound_cost( void ) const noexcept { return( f_uc ); }

 /// true if proving() and a node of cost g and heuristic h is cut:
 /// \f$ g + h \geq U' \f$, h infinite included
 [[nodiscard]] bool cuts( Cost g , Cost h ) const noexcept {
  if( ( ! f_cut_on ) || ( g >= f_cut ) || ( h >= f_cut ) )
   return( f_cut_on );
  return( h >= Cost( f_cut - g ) );
  }

/*------------------------- METHODS FOR CHANGING --------------------------*/

 /// z, the cost of the best goal found so far, set to z
 void set_incumbent( Cost z ) {
  f_z = double( z );
  update();
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// L computed again from U and z
 void update( void ) {
  const double b = std::min( f_u , f_z );
  f_none = false;
  f_finite = std::isfinite( b );
  f_l = f_finite ? b + f_abs + f_rel * std::abs( b )
                 : std::numeric_limits< double >::infinity();
  if( f_finite && ! std::isfinite( f_l ) )
   f_finite = false;
  if( ! f_finite ) {
   if( b == - std::numeric_limits< double >::infinity() )
    f_none = true;
   f_lc = infinite_cost< Cost >();
   return;
   }
  if constexpr( std::is_floating_point_v< Cost > )
   f_lc = Cost( f_l );
  else {
   const double fl = std::floor( f_l );
   if( fl >= double( std::numeric_limits< Cost >::max() ) ) {
    f_finite = false;
    f_lc = infinite_cost< Cost >();
    }
   else
    if( fl < double( std::numeric_limits< Cost >::lowest() ) ) {
     f_finite = false;
     f_none = true;
     f_lc = Cost( 0 );
     }
    else
     f_lc = Cost( fl );
   }
  }

 /// U' and U as costs, for BoundMode::prove
 void set_cut( void ) {
  if( ! ( f_prove &&
          ( f_u < std::numeric_limits< double >::infinity() ) ) )
   return;
  if constexpr( std::is_floating_point_v< Cost > ) {
   f_uc = Cost( f_u );
   f_cut = Cost( f_u - cost_slack( f_u , f_tol ) );
   }
  else {
   const double cu = std::ceil( f_u );
   if( cu > double( std::numeric_limits< Cost >::max() ) )
    return;                         // no cost reaches U: nothing is cut
   f_uc = cu < double( std::numeric_limits< Cost >::lowest() )
          ? std::numeric_limits< Cost >::lowest() : Cost( cu );
   f_cut = f_uc;
   }
  f_cut_on = true;
  }

 double f_abs;                      ///< the absolute tie gap
 double f_rel;                      ///< the relative tie gap
 double f_u;                        ///< the upper bound U
 double f_tol;                      ///< the tolerance of the real costs
 double f_z = std::numeric_limits< double >::infinity();  ///< z
 double f_l = std::numeric_limits< double >::infinity();  ///< L
 Cost f_lc = infinite_cost< Cost >();  ///< L as a cost
 bool f_on = false;                 ///< whether the search is exhaustive
 bool f_finite = false;             ///< whether L is finite
 bool f_none = false;               ///< whether no cost is within L
 bool f_prove = false;              ///< whether the mode is prove
 bool f_cut_on = false;             ///< whether U' cuts
 Cost f_cut = infinite_cost< Cost >();  ///< U'
 Cost f_uc = infinite_cost< Cost >();   ///< U as a cost

 };  // end( class( TieGapLimit ) )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
namespace detail {

 /// true if the state of order key k is a better parent of n than the
 /// one n has, for an OrderedDomain D: n is not the root and k is smaller
 /// than the order of the parent of n
 template< class D , class NodeT , class K >
 [[nodiscard]] bool better_parent( const D & d , const NodeT & n ,
                                   const K & k ) {
  bool b = false;
  with_parent_state( d , n , [ & ]( const state_t< D > * p ) {
   b = p && ( k < d.order( *p ) );
   } );
  return( b );
  }

 /// pushes the node n of the state of a Domain d in open, with g and the
 /// key k, and with the key order() of its state if open takes it [see
 /// OrderedOpenList]
 template< class Open , class D , class NodeT , class Cost >
 void push_open( Open & open , const D & d , NodeT * n , Cost g , Cost k ) {
  if constexpr( requires { open.push( n , g , k , d.order( n->state ) ); } )
   open.push( n , g , k , d.order( n->state ) );
  else {
   static_cast< void >( d );
   open.push( n , g , k );
   }
  }

 /// true if g and old are the same cost, i.e., neither is cheaper with
 /// the tolerance tol of the real costs
 template< class Cost >
 [[nodiscard]] constexpr bool same_cost( Cost g , Cost old ,
                                         double tol = real_cost_tolerance )
  noexcept {
  return( ( ! cheaper( g , old , tol ) ) && ( ! cheaper( old , g , tol ) ) );
  }

 /// true if the node n, of state s and cost g, is dominated: a candidate
 /// of d.dominators( s ) [see DominatingDomain], listed in buf, is stored
 /// in table with a cost not larger than g and has not been dropped
 /// itself (a node closed and not expanded, a dead end included); tol is
 /// the tolerance of the real costs
 template< class D , class Table , class Cost >
 [[nodiscard]] bool dominated( const D & d , const Table & table ,
                               const state_t< D > & s , Cost g ,
                               std::vector< state_t< D > > & buf ,
                               double tol = real_cost_tolerance ) {
  buf.clear();
  d.dominators( s , buf );
  for( const state_t< D > & a : buf ) {
   if( a == s )
    continue;
   const auto * x = table.find( a , d.hash( a ) );
   if( x && ( ( ! x->closed ) || x->expanded ) &&
       ( ! cheaper( g , Cost( x->g ) , tol ) ) )
    return( true );
   }
  return( false );
  }

 /// the states of a call of heuristic_batch() of a Domain D [see
 /// BatchHeuristicDomain], each once, and their values
 template< Domain D >
 class HeuristicBatch {

  public:

  /// the place of no state
  static constexpr std::size_t none = std::size_t( -1 );

  /// the batch emptied, its memory kept
  void clear( void ) noexcept {
   f_s.clear();
   f_hash.clear();
   }

  /// the place of the state t, of hash k, which is added if it is not
  /// in the batch yet
  std::size_t add( const state_t< D > & t , std::uint64_t k ) {
   for( std::size_t j = 0 ; j < f_s.size() ; ++j )
    if( ( f_hash[ j ] == k ) && ( f_s[ j ] == t ) )
     return( j );
   f_s.push_back( t );
   f_hash.push_back( k );
   return( f_s.size() - 1 );
   }

  /// the number of the states
  [[nodiscard]] std::size_t size( void ) const noexcept {
   return( f_s.size() );
   }

  /// the heuristic of the states, by one call of d.heuristic_batch(),
  /// none if the batch is empty
  void evaluate( const D & d ) {
   if constexpr( BatchHeuristicDomain< D > ) {
    if( f_s.empty() )
     return;
    f_h.assign( f_s.size() , cost_t< D >( 0 ) );
    d.heuristic_batch( std::span< const state_t< D > >( f_s ) ,
                       std::span< cost_t< D > >( f_h ) );
    }
   else
    static_cast< void >( d );
   }

  /// the heuristic of the state of place j, after evaluate()
  [[nodiscard]] cost_t< D > operator[]( std::size_t j ) const {
   return( f_h[ j ] );
   }

  /// the address of the heuristic of the state of place j, nullptr if j
  /// is none
  [[nodiscard]] const cost_t< D > * value( std::size_t j ) const {
   return( j == none ? nullptr : & f_h[ j ] );
   }

  private:

  std::vector< state_t< D > > f_s;          ///< the states
  std::vector< std::uint64_t > f_hash;      ///< their hashes
  std::vector< cost_t< D > > f_h;           ///< their heuristic

  };  // end( class( HeuristicBatch ) )

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*------------------------------ CLASS AStar -------------------------------*/
/*--------------------------------------------------------------------------*/
/// sequential A* over a Domain, with the OPEN list Open
/** This is Algorithm 1 of Fukunaga et al. (2017): the goal test is done
 * when a node is selected for expansion, so that the first goal expanded is
 * optimal if h is admissible. A node reached through a cheaper path is
 * reopened even if it is closed, so that the search stays admissible with
 * an admissible but inconsistent heuristic; with a consistent one no node
 * is ever reopened. The weight and the duplicate dropping of the
 * SearchOptions make it weighted A*, whose path costs at most
 * \f$ w C^* \f$; the anytime search is AnytimeAStar, and the constructor
 * throws std::invalid_argument if the options ask for it. With real costs
 * a path is cheaper only by more than cost_slack(), with the tolerance
 * SearchOptions::cost_tolerance [see cheaper()], so that
 * the rounding of two sums of the same costs does not reopen a node. On a
 * DeferredDomain the successors come without their heuristic, which is
 * computed only for the states not yet in CLOSED, once each (the counter
 * evaluated); a dead end [see DeadEndDomain] is then stored closed and not
 * counted as generated, as if for_each_successor() had dropped it. With
 * SearchOptions::lazy_heuristic, a new state is stored instead with a
 * lower bound of its heuristic, the larger of the cheap heuristic [see
 * CheapHeuristicDomain] and of f of the parent less its g, and the
 * heuristic is computed when the state is selected: if it raises the key,
 * the state goes back to OPEN instead of being expanded, and a dead end is
 * then closed (it was counted as generated). The states left in OPEN at the
 * end are thus never evaluated [see Tolpin et al., IJCAI 2013]. A cheap
 * value that the Domain marks exact [see ExactCheapHeuristicDomain] is
 * the heuristic of the state, which is then not computed at its selection
 * nor counted in evaluated. With SearchOptions::batch_heuristic, on a
 * BatchHeuristicDomain and without the lazy A*, the successors of an
 * expansion are looked up in CLOSED before any of them is stored, and the
 * states not found, each once, are evaluated in one call of
 * heuristic_batch(), those cut by their g alone in BoundMode::prove
 * excluded; a duplicate takes the h of its node, the h given with the
 * successors is ignored, and a dead end of the batch is generated but not
 * stored (on a DeferredDomain, stored closed and not generated, as above).
 * Nothing that decides which states are evaluated changes during the
 * expansion, so that with a batch that gives the values of the heuristic
 * the search, its path and its counters are those without the option.
 *
 * Open defaults to IndexBucketOpenList, the bucket queue whose entries
 * hold the index of the node in its pool (8 bytes, instead of the 16 of the
 * pointer in BucketOpenList), for integer costs and otherwise to
 * HeapOpenList with the keys rounded to the multiples of \f$ 2^{-24} \f$
 * [see astar_open_t and QuantizedOpenList], so that the values of f equal
 * but for the rounding of their sums are ties broken by the larger g, and
 * its entries give the type of the nodes:
 * by default CompactNode for a ReversibleDomain, whose path is rebuilt from
 * the goal backward by the predecessors of the states [see trace_back()],
 * and Node, with the pointer to the parent, otherwise, both with their
 * costs in stored_cost_t< D > and no key [see search_node_t], which A*
 * never reads (16 bytes on the 15-puzzle). CLOSED has the
 * places S, of 8 bytes by default [see ClosedSlots]; Node and
 * ClosedSlots::wide are the layout of the nodes and of CLOSED with the
 * pointers, the same search in more memory. The counter bytes of the
 * Solution is that of the nodes, of the places of CLOSED and of the
 * entries of OPEN at its largest, which bytes_nodes, bytes_closed and
 * bytes_open give apart. With SearchOptions::expected_nodes CLOSED is
 * built at the start with the places of that many nodes at the load
 * 7 / 10, and does not grow if the search stores no more. Observer is
 * called at the events of the search [see SearchObserver.h].
 *
 * solve() builds the structures of the search and frees them at its end;
 * search() gives the same Solution, counters included, on structures that
 * the object keeps from one search to the next, emptied by reset() with
 * their memory [see reset()], and set_domain() changes the Domain of the
 * next searches, of the same type: a search repeated many times on small
 * problems (e.g., a heuristic computed by a search) then allocates nothing
 * and pays neither the zeroing of the 1024 slots of CLOSED nor the
 * allocations of the pool and of OPEN. */

template< Domain D ,
          class Open = astar_open_t< D > ,
          ClosedSlots S = ClosedSlots::index ,
          class Observer = NullObserver >
class AStar {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using State = state_t< D >;                       ///< the state type
 using Cost = cost_t< D >;                         ///< the cost type
 using NodeT = std::remove_pointer_t< decltype(
  std::declval< Open & >().top().node ) >;        ///< the node type
 using SolutionT = Solution< State , Cost >;       ///< the solution type

 static_assert( ParentNode< NodeT > || ReversibleDomain< D > ,
                "AStar: nodes without the parent need a ReversibleDomain" );

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the Domain (which must outlive the AStar)

 explicit AStar( const D & domain , const SearchOptions & options = {} )
  : f_domain( & domain ) , f_options( options ) , f_w( domain , options ) {
  validate( f_w , options );
  }

 /// copy constructor: the Domain, the options, the observer and the stop
 /// flag, not the structures kept by search()

 AStar( const AStar & o )
  : f_domain( o.f_domain ) , f_options( o.f_options ) , f_w( o.f_w ) ,
    f_obs( o.f_obs ) , f_stop( o.f_stop ) {}

 /// move constructor, the structures kept by search() included

 AStar( AStar && ) noexcept = default;

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the observer of the searches, which must outlive them

 void set_observer( Observer & o ) noexcept { f_obs.set( o ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the flag, nullptr for none, read with the time limit: once
 /// another thread sets it, the search ends with Status::time_limit [see
 /// SearchOptions::time_limit]; the flag must outlive the searches

 void set_stop( const std::atomic< bool > * stop ) noexcept {
  f_stop = stop;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the Domain of the next searches, which must outlive them; the
 /// structures kept by search() stay, those of a Domain of the same type

 void set_domain( const D & domain ) {
  f_domain = & domain;
  f_w = Weight< Cost >( domain , f_options );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the options of the next searches (e.g., another upper bound or
 /// tie gap), checked as the constructor checks them, which throws the
 /// same std::invalid_argument and leaves the object as it was; the
 /// structures kept by search() stay, and SearchOptions::expected_nodes
 /// sizes CLOSED only when they are first built

 void set_options( const SearchOptions & options ) {
  Weight< Cost > w( *f_domain , options );
  validate( w , options );
  f_options = options;
  f_w = w;
  }

/*-------------------------------- SOLVING ---------------------------------*/
 /// searches the Domain, returning the Solution, on structures of its own

 [[nodiscard]] SolutionT solve( void ) const {
  Work wk( first_slots() );
  return( run( wk ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// searches the Domain as solve() does, with the same Solution, its
 /// counters included, on the structures kept by the object: CLOSED, the
 /// pool of the nodes, OPEN and the buffer of the successors, built at the
 /// first call and emptied by reset() at the start of each other one, so
 /// that a search repeated many times allocates nothing once its
 /// structures have the room it needs [see reset()]

 [[nodiscard]] SolutionT search( void ) {
  if( f_work )
   f_work->reset();
  else
   f_work = std::make_unique< Work >( first_slots() );
  return( run( *f_work ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// empties the structures kept by search(), keeping their memory: OPEN
 /// is emptied with its capacity, the pool rewound to its first chunk and
 /// CLOSED emptied in the slots of the nodes of the last search if they
 /// are at most a sixteenth of its slots, in all of them otherwise, and
 /// built again with its first slots if it has grown, so that its bytes
 /// are those of a new table [see NodeTable.h]; the nodes, and the
 /// pointers to them, die. search() calls it, and calling it earlier only
 /// moves the work; nothing if search() has never been called

 void reset( void ) {
  if( f_work )
   f_work->reset();
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// the closed list
 using Table = closed_table_t< NodeT , S >;

 /// a successor: its state, the cost of its edge, its h, its hash
 struct Kid {
  State s;
  Cost c;
  Cost h;
  std::uint64_t hash;
  std::uint8_t op;
  };

 /// the structures of a search: the nodes, CLOSED, OPEN and the buffers
 struct Work {
  explicit Work( std::size_t slots )
   : table( slots , pool ) , open( make_open< Open >( pool ) ) {}
  /// all of them emptied, their memory kept [see AStar::reset()]
  void reset( void ) {
   open.clear();
   table.reset();
   pool.clear();
   kids.clear();
   doms.clear();
   batch.clear();
   at.clear();
   }
  NodePool< NodeT > pool;                  // the nodes
  Table table;                             // CLOSED
  Open open;                               // OPEN
  std::vector< Kid > kids;                 // the successors of a node
  std::vector< State > doms;               // the candidate dominators
  detail::HeuristicBatch< D > batch;       // the new successors
  std::vector< std::size_t > at;           // the place of each in batch
  };

 /// the slots of CLOSED at the start: for the expected nodes, if given
 [[nodiscard]] std::size_t first_slots( void ) const noexcept {
  return( f_options.expected_nodes
          ? Table::slots_for( f_options.expected_nodes ) : 1024 );
  }

 /// throws std::invalid_argument if the options o, of the weight w, ask
 /// for the anytime search, for the exhaustive one with a weight other
 /// than 1, for BoundMode::prove with duplicate dropping, or for a tie
 /// gap or a tolerance that TieGapLimit refuses
 static void validate( const Weight< Cost > & w , const SearchOptions & o ) {
  if( w.anytime() )
   throw( std::invalid_argument( "AStar: the anytime search is "
                                 "AnytimeAStar" ) );
  if( TieGapLimit< Cost >( o , "AStar" ).on() && ! w.unit() )
   throw( std::invalid_argument( "AStar: the exhaustive search takes the "
                                 "weight 1" ) );
  if( ( o.bound_mode == BoundMode::prove ) && ! w.unit() &&
      o.drop_duplicates )
   throw( std::invalid_argument( "AStar: the prove mode reopens every "
                                 "cheaper path, with no duplicate "
                                 "dropping" ) );
  }

 /// the search on the structures wk, empty
 [[nodiscard]] SolutionT run( Work & wk ) const {
  // the weight 1 known at compile time, so that A* pays nothing for it
  return( f_w.unit() ? run( UnitWeight< Cost >( f_w.tolerance() ) , wk )
                      : run( f_w , wk ) );
  }

 /// the search with the rules of w [see Weight and UnitWeight], on the
 /// structures wk, empty

 template< class W >
 [[nodiscard]] SolutionT run( const W & w , Work & wk ) const
 {
  Stopwatch clock;
  detail::SearchBudget budget( f_options , f_stop , clock );
  Observer & obs = f_obs.get( "AStar" );
  obs.on_start( 1 );
  const D & dom = *f_domain;            // the Domain
  SolutionT sol;
  SearchStats & st = sol.stats;
  NodePool< NodeT > & pool = wk.pool;
  Table & table = wk.table;
  Open & open = wk.open;
  std::size_t open_peak = 1;               // the largest size of OPEN
  std::vector< Kid > & kids = wk.kids;     // the successors of a node
  const auto path = [ & ]( const NodeT * goal ) {
   return( path_to( dom , goal , [ & ]( const State & s ) {
    return( table.find( s , dom.hash( s ) ) );
    } ) );
   };

  const State s0 = dom.initial_state();
  const Cost h0 = Cost( dom.heuristic( s0 ) );
  NodeT * root = table.find_or_insert( s0 , dom.hash( s0 ) , [ & ] {
   NodeT * n = pool.allocate();
   *n = make_node< NodeT >( s0 , Cost( 0 ) , h0 , nullptr );
   return( n );
   } ).first;
  TieGapLimit< Cost > lim( f_options , "AStar" );
  const bool exh = lim.on();               // the exhaustive termination
  const bool prv = lim.proving();          // the cut of BoundMode::prove
  // the new successors of an expansion evaluated in one batch [see
  // SearchOptions::batch_heuristic]
  const bool bat = BatchHeuristicDomain< D > && f_options.batch_heuristic &&
                   ! ( DeferredDomain< D > && f_options.lazy_heuristic );
  if( h0 == infinite_cost< Cost >() )
   root->closed = true;           // a dead end, kept closed
  else
   if( ! ( prv && lim.cuts( Cost( 0 ) , h0 ) ) ) {
    detail::push_open( open , dom , root , Cost( root->g ) ,
                       w.key( root->g , root->h ) );
    obs.on_open_push( 0 , open.size() );
    }
  NodeT * best = nullptr;                  // the incumbent goal, if any
  const double tol = f_options.cost_tolerance;  // of the real costs
  NodeT * zgoal = nullptr;                 // its best goal, if any
  // z, kept apart from the g of zgoal, which a cheaper path to the same
  // goal lowers before the goal is compared with z
  Cost z = infinite_cost< Cost >();
  std::vector< State > & doms = wk.doms;   // the candidate dominators
  // true if the goal m, of cost g, is better than zgoal
  const auto better_goal = [ & ]( const NodeT * m , Cost g ) {
   if( ! zgoal )
    return( true );
   if( cheaper( g , z , tol ) )
    return( true );
   if constexpr( OrderedDomain< D > )
    return( detail::same_cost( g , z , tol ) &&
            ( dom.order( m->state ) < dom.order( zgoal->state ) ) );
   else
    return( false );
   };
  // m, of cost g, recorded as the best goal
  const auto record_goal = [ & ]( NodeT * m , Cost g ) {
   zgoal = m;
   z = g;
   lim.set_incumbent( g );
   obs.on_solution( 0 , g );
   };

  for( ; ; ) {
   if( exh ) {                             // no node of f <= L in OPEN
    while( ! open.empty() && open.top().stale() ) {
     ( void ) open.pop();
     obs.on_open_pop( 0 , open.size() );
     }
    if( open.empty() || lim.template beyond< Open >( open.top_f() ) )
     break;
    }
   else
   if( best ) {                            // line 4'
    while( ! open.empty() && open.top().stale() ) {
     ( void ) open.pop();
     obs.on_open_pop( 0 , open.size() );
     }
    if( open.empty() ||
        ! w.live( open.top_f() , open_key< Open >( Cost( best->g ) ) ) ) {
     sol.status = Status::solved;
     sol.bound = f_w.lower_bound( best->g );
     sol.path = path( best );
     sol.cost = std::min( Cost( best->g ) ,
                          Cost( path_cost( dom , sol.path ) ) );
     break;
     }
    }
   if( open.empty() )
    break;
   const OpenEntry< NodeT > e = open.pop();
   obs.on_open_pop( 0 , open.size() );
   if( e.stale() )
    continue;

   NodeT * n = e.node;
   if constexpr( DeferredDomain< D > )
    if( n->cheap ) {     // the lazy A*: the heuristic at the selection
     n->cheap = false;
     const Cost h = heuristic_or_dead( dom , n->state );
     ++st.evaluated;
     if( h == infinite_cost< Cost >() ) {
      n->closed = true;  // a dead end, kept closed
      continue;
      }
     if( h > n->h ) {
      store_h( *n , h );
      if( prv && lim.cuts( Cost( n->g ) , h ) )
       continue;         // stored, pushed if reached by a cheaper path
      detail::push_open( open , dom , n , Cost( n->g ) , w.key( n->g , h ) );
      obs.on_open_push( 0 , open.size() );
      continue;
      }
     }
   if constexpr( DominatingDomain< D > )
    if( detail::dominated( dom , table , n->state , Cost( n->g ) ,
                           doms , tol ) ) {
     n->closed = true;   // dropped: closed and not expanded
     ++st.dominated;
     continue;
     }
   n->closed = true;
   ++st.expanded;
   if( n->expanded )
    ++st.reexpanded;
   n->expanded = true;
   if constexpr( observes< Observer > )
    with_parent_state( dom , *n , [ & ]( const State * ps ) {
     obs.on_expand( 0 , n->state , Cost( n->g ) , Cost( n->h ) ,
                    w.key( n->g , n->h ) , ps );
     } );

   if( dom.is_goal( n->state ) ) {
    if( exh ) {          // recorded, not expanded, and the search goes on
     if( better_goal( n , Cost( n->g ) ) )
      record_goal( n , Cost( n->g ) );
     continue;
     }
    obs.on_solution( 0 , Cost( n->g ) );
    sol.status = Status::solved;
    sol.bound = f_w.lower_bound( n->g );
    sol.path = path( n );
    sol.cost = std::min( Cost( n->g ) ,
                         Cost( path_cost( dom , sol.path ) ) );
    break;
    }

   // first the successors, with the slots of their lookups prefetched,
   // then the lookups, whose cache misses thus overlap
   kids.clear();
   const auto kid = [ & ]( const State & t , Cost c , Cost ht ,
                           std::uint8_t op ) {
    const std::uint64_t hash = dom.hash( t );
    table.prefetch( hash );
    kids.push_back( Kid{ t , c , ht , hash , op } );
    };
   if constexpr( DeferredDomain< D > )
    for_each_deferred_child( dom , n->state , n->op ,
                             [ & ]( const State & t , Cost c ,
                                    std::uint8_t op ) {
     kid( t , c , Cost( 0 ) , op );
     } );
   else
    if constexpr( WorkerBudgetDomain< D > || WorkerDomain< D > ||
                  BudgetDomain< D > )
     for_each_child( dom , n->state , n->h , n->op , WorkerIndex{ 0 } ,
                     lim.budget( Cost( n->g ) ) , kid );
    else
     for_each_child( dom , n->state , n->h , n->op , kid );
   st.generated += kids.size();
   if( bat ) {
    // the states not cut by g alone nor in CLOSED, each once, evaluated
    // in one batch; a duplicate takes the h of its node
    detail::HeuristicBatch< D > & hb = wk.batch;
    std::vector< std::size_t > & at = wk.at;
    hb.clear();
    at.assign( kids.size() , hb.none );
    for( std::size_t i = 0 ; i < kids.size() ; ++i ) {
     Kid & k = kids[ i ];
     k.h = Cost( 0 );
     if( prv && lim.cuts( Cost( n->g + k.c ) , Cost( 0 ) ) )
      continue;
     if( const NodeT * m = table.find( k.s , k.hash ) )
      k.h = Cost( m->h );
     else
      at[ i ] = hb.add( k.s , k.hash );
     }
    hb.evaluate( dom );
    if constexpr( DeferredDomain< D > )
     st.evaluated += hb.size();
    for( std::size_t i = 0 ; i < kids.size() ; ++i )
     if( at[ i ] != hb.none )
      kids[ i ].h = hb[ at[ i ] ];
    }
   for( const Kid & k : kids ) {
    if constexpr( ! DeferredDomain< D > )
     if( ( narrow_node< NodeT > || bat ) &&
         ( k.h == infinite_cost< Cost >() ) )
      continue;           // a dead end, generated but not stored
    const Cost g = n->g + k.c;
    Cost h = k.h;
    bool exact = false;    // the cheap heuristic is h [see CheapEstimate]
    // the cut of BoundMode::prove before the lookup: g alone on a
    // DeferredDomain, whose h is not yet known
    if( prv && lim.cuts( g , DeferredDomain< D > ? Cost( 0 ) : h ) )
     continue;
    auto [ m , fresh ] = table.find_or_insert( k.s , k.hash , [ & ] {
     if constexpr( DeferredDomain< D > ) {
      if( f_options.lazy_heuristic ) {
       const CheapEstimate< Cost > ce = cheap_estimate( dom , k.s );
       h = ce.value;
       exact = ce.exact;
       if( n->g + n->h > g )
        h = std::max( h , Cost( n->g + n->h - g ) );
       }
      else
       if( ! bat ) {      // otherwise the h of the batch
        h = heuristic_or_dead( dom , k.s );
        ++st.evaluated;
        }
      }
     NodeT * x = pool.allocate();
     *x = make_node< NodeT >( k.s , g , h , n , k.op );
     if constexpr( DeferredDomain< D > )
      x->cheap = f_options.lazy_heuristic && ! exact;
     return( x );
     } );
    if constexpr( DeferredDomain< D > ) {
     const bool dead = fresh ? ( h == infinite_cost< Cost >() )
                             : dead_end_node( *m );
     if( ! fresh )
      h = m->h;
     if( dead ) {
      m->closed = true;   // a dead end, kept closed and not generated
      --st.generated;
      continue;
      }
     }
    obs.on_generate( 0 , k.s , & n->state , g , h );
    // with the exhaustive termination, a node beyond L is stored but not
    // pushed, and pushed if a cheaper path brings it within L; the same
    // for a node cut by BoundMode::prove on a DeferredDomain
    const bool out = exh ? lim.template beyond< Open >( w.key( g , h ) )
                         : ( prv && lim.cuts( g , h ) );
    if( fresh ) {
     if( ! out ) {
      detail::push_open( open , dom , m , g , w.key( g , h ) );
      obs.on_open_push( 0 , open.size() );
      }
     }
    else
     if( w.improves( m->g , g , m->closed ,
                     [ & ] { return( n->h ); } , h ) ) {
      store_g( *m , g );  // a cheaper path: reopen
      set_parent( *m , n , k.op );
      m->closed = false;
      if( ! out ) {
       detail::push_open( open , dom , m , g , w.key( g , h ) );
       obs.on_open_push( 0 , open.size() );
       }
      }
     else {
      // a path of the same g: the parent of the smaller order, and a
      // closed node is not reopened
      if constexpr( OrderedDomain< D > )
       if( detail::same_cost( g , Cost( m->g ) , tol ) &&
           detail::better_parent( dom , *m ,
                                  dom.order( n->state ) ) )
        set_parent( *m , n , k.op );
      ++st.duplicates;
      obs.on_duplicate( 0 , k.s , g );
      continue;
      }
    if( f_options.goal_at_generation && ( h == Cost( 0 ) ) ) {
     if( exh ) {
      if( ( ! out ) && better_goal( m , g ) && dom.is_goal( k.s ) ) {
       record_goal( m , g );
       ++st.goals_generated;
       }
      }
     else
      if( ( ! out ) && ( ( ! best ) || ( m->g < best->g ) ) &&
          dom.is_goal( k.s ) ) {
       best = m;
       ++st.goals_generated;
       obs.on_solution( 0 , Cost( m->g ) );
       }
     }
    }

   open_peak = std::max( open_peak , open.size() );

   if( budget.exhausted( pool.size() ) ) {
    sol.status = budget.status();
    break;
    }
   }

  // the exhaustive search: the best goal if cheaper than U, otherwise the
  // bound held if U is finite, and a lower bound on C* in both cases
  if( exh && ! detail::at_limit( sol.status ) ) {
   if( zgoal && ( ( ! lim.bounded() ) ||
                  cheaper( double( zgoal->g ) , lim.upper_bound() ,
                           tol ) ) ) {
    sol.status = Status::solved;
    sol.bound = Cost( zgoal->g );
    sol.path = path( zgoal );
    sol.cost = std::min( Cost( zgoal->g ) ,
                         Cost( path_cost( dom , sol.path ) ) );
    }
   else
    if( lim.bounded() ) {
     sol.status = Status::bound_held;
     sol.bound = zgoal ? Cost( zgoal->g ) : lim.limit_cost();
     }
   }
  // BoundMode::prove: no path cheaper than U, which is then optimal
  if( prv && ( sol.status == Status::unsolvable ) ) {
   sol.status = Status::bound_optimal;
   sol.cost = sol.bound = lim.bound_cost();
   }

  st.stored = pool.size();
  st.bytes_nodes = pool.bytes();
  st.bytes_closed = table.bytes();
  st.bytes_open = open_peak * open_entry_bytes< Open >();
  st.bytes = st.bytes_nodes + st.bytes_closed + st.bytes_open;
  st.expanded_by = { st.expanded };
  st.stored_by = { st.stored };
  st.seconds = clock.seconds();
  obs.on_finish();
  return( sol );
  }

 const D * f_domain;                                 ///< the Domain
 SearchOptions f_options;                            ///< the options
 Weight< Cost > f_w;                                 ///< the weight
 [[no_unique_address]] ObserverSlot< Observer > f_obs;  ///< the observer
 std::unique_ptr< Work > f_work;          ///< the structures of search()
 const std::atomic< bool > * f_stop = nullptr;       ///< the stop, if any

 };  // end( class( AStar ) )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// searches a Domain with A*, choosing the OPEN list and the layout at run
/// time
/** Searches \p domain with A*; the OPEN list is the bucket queue for
 * integer costs and otherwise the heap with the keys rounded [see
 * QuantizedOpenList], unless \p open asks for the heap, whose real keys
 * are then compared as they are, or for the heap whose ties go to the
 * smaller g [see LowGOpenList]; OpenKind::heap_qkey is the heap with the
 * keys rounded for any cost type. On an OrderedDomain the automatic list
 * is the one of astar_open_t, whose ties of f and g go to the smaller
 * order() [see OrderedOpenList]. The
 * nodes and CLOSED are those of AStar by default, with \p layout
 * NodeLayout::wide the nodes with the pointer to the parent and CLOSED in
 * places of 16 bytes, and with NodeLayout::compact_full the nodes of the
 * default with their costs in cost_t< D > and the key [see NodeKey], so
 * that the layouts can be compared [see AStar]; the bucket queue holds
 * the indices of the nodes with the default layout [see
 * IndexBucketOpenList], and their pointers with the other two. */

template< Domain D >
[[nodiscard]] Solution< state_t< D > , cost_t< D > > astar(
 const D & domain , OpenKind open = OpenKind::automatic ,
 const SearchOptions & options = {} ,
 NodeLayout layout = NodeLayout::compact )
{
 const auto run = [ & ]< class NodeT , ClosedSlots S >( void ) {
  if( open == OpenKind::heap_low_g )
   return( AStar< D , LowGOpenList< HeapOpenList< NodeT > > , S >(
            domain , options ).solve() );
  if constexpr( OrderedDomain< D > )
   if( open == OpenKind::automatic )
    return( AStar< D , typename detail::AStarOpen< D , NodeT >::type , S >(
             domain , options ).solve() );
  if constexpr( std::is_integral_v< cost_t< D > > ) {
   if( ( open != OpenKind::heap ) && ( open != OpenKind::heap_qkey ) ) {
    if( layout == NodeLayout::compact )
     return( AStar< D , IndexBucketOpenList< NodeT > , S >( domain ,
                                                            options )
             .solve() );
    return( AStar< D , BucketOpenList< NodeT > , S >( domain , options )
            .solve() );
    }
   }
  else
   if( open != OpenKind::heap )
    return( AStar< D , QuantizedOpenList< HeapOpenList< NodeT > > , S >(
             domain , options ).solve() );
  return( AStar< D , HeapOpenList< NodeT > , S >( domain , options )
          .solve() );
  };
 if( layout == NodeLayout::wide )
  return( run.template operator()< Node< state_t< D > , cost_t< D > > ,
                                   ClosedSlots::wide >() );
 if( layout == NodeLayout::compact_full )
  return( run.template operator()< layout_node_t< D , cost_t< D > , true > ,
                                   ClosedSlots::index >() );
 return( run.template operator()< search_node_t< D > ,
                                  ClosedSlots::index >() );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_AStar */

/*--------------------------------------------------------------------------*/
/*---------------------------- End File AStar.h ----------------------------*/
/*--------------------------------------------------------------------------*/
