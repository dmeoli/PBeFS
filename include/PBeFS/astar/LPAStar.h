/*--------------------------------------------------------------------------*/
/*----------------------------- File LPAStar.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template LPAStar, the Lifelong Planning A* of
 * Koenig, Likhachev and Furcy (AIJ 2004): an incremental search, which
 * after a change of the costs of some edges finds the new shortest path by
 * repairing the g values of the previous search instead of searching again;
 * for the class template DStarLite, the D* Lite of Koenig and Likhachev
 * (AAAI 2002), which is LPAStar on the reversed Domain with a target that
 * moves; for the class template RobotDomain, that reversed Domain; for
 * the queues of their keys, LPAHeap and LPABuckets; and for
 * IncrementalOptions, the choice between the repair and a restart of an
 * incremental search and the order of its overconsistent states, which
 * HDLPAStar takes too [see HDLPAStar.h].
 *
 * Every state \f$ s \f$ has the value \f$ g( s ) \f$ and the one-step
 * lookahead \f$ \mathrm{rhs}( s ) = \min_{ s' \in \mathrm{pred}( s ) }
 * g( s' ) + c( s' , s ) \f$ (0 at the start \f$ s_0 \f$); \f$ s \f$ is
 * locally consistent if \f$ g( s ) = \mathrm{rhs}( s ) \f$, and the queue U
 * holds the inconsistent states with the key \f$ k( s ) = [ \min( g ,
 * \mathrm{rhs} ) + h + k_m ; \min( g , \mathrm{rhs} ) ] \f$, compared
 * lexicographically, \f$ k_m \f$ being 0 until the target moves. The goals
 * are those of the Domain, joined to a virtual target \f$ t^* \f$ by edges
 * of cost 0, so that \f$ B = \min_t g( t ) \f$ over the goals is the g of
 * \f$ t^* \f$, kept consistent at once, whose key is \f$ [ B + k_m ; B ]
 * \f$; a goal has \f$ h = 0 \f$, and an inconsistent goal of key equal to
 * that of \f$ t^* \f$ has to be repaired too, since the edge to \f$ t^* \f$
 * costs 0:
 *
 * \code{.unparsed}
 *  1  procedure UPDATEVERTEX(u)
 *  2     if u ≠ s₀ then rhs(u) ← min over the predecessors s' of u of
 *           g(s') + c(s', u), parent(u) ← the s' of the minimum
 *  3     U ← U ∖ {u};  if g(u) ≠ rhs(u) then insert u in U with k(u)
 *  4  procedure COMPUTESHORTESTPATH()
 *  5     while the least key of U < [B + k_m; B] or an inconsistent goal t
 *           has min(g(t), rhs(t)) ≤ B do
 *  6        u ← that state, removed from U;  if its key in U is below
 *           k(u) then insert u with k(u) and go back to line 5
 *  7        if g(u) > rhs(u) then                       ▷ overconsistent
 *  8           g(u) ← rhs(u)
 *  9           for each successor v ≠ s₀ of u do
 * 10              if g(u) + c(u, v) < rhs(v) then
 * 11                 rhs(v) ← g(u) + c(u, v);  parent(v) ← u
 * 12              fix the place of v in U, as at line 3
 * 13        else                                         ▷ underconsistent
 * 14           g(u) ← ∞
 * 15           for each v ∈ {u} ∪ the successors of u with parent(v) = u
 *                 or v = u do UPDATEVERTEX(v)
 * 16  procedure EDGECHANGED(u, v, from, to)
 * 17     if to < from and v ≠ s₀ and g(u) + to < rhs(v) then
 *           rhs(v) ← g(u) + to;  parent(v) ← u;  fix the place of v in U
 * 18     if to > from and parent(v) = u then UPDATEVERTEX(v)
 * 19  procedure LPA*()
 * 20     rhs(s₀) ← 0;  U ← {s₀};  COMPUTESHORTESTPATH()
 * 21     forever: wait for edge costs to change;  for each edge (u, v)
 *           changed, EDGECHANGED(u, v, from, to);  COMPUTESHORTESTPATH()
 * \endcode
 *
 * This is the optimized version of figure 7 of the paper (section 6), with
 * lines 10 and 11 in place of a full UPDATEVERTEX for an overconsistent
 * state, line 15 recomputing rhs only where the parent was u, and lines 17
 * and 18 those of {33'}-{44'}, which need the old cost of the edge: a
 * decrease costs \f$ O( 1 ) \f$, an increase a scan of the predecessors
 * only where the edge was the one of the parent. With a consistent
 * heuristic a search expands each state at most twice, once overconsistent
 * and once underconsistent [see Theorem 4 of the paper]. The states are
 * created when they are first reached, with \f$ g = \mathrm{rhs} = \infty
 * \f$, or when a change names them: a state never reached has no
 * predecessor of finite g, so that its rhs is \f$ \infty \f$ as if it had
 * been created, until an edge into it appears. The goals of finite g are
 * in an indexed heap by g, whose least key is B, and the inconsistent ones
 * in another by \f$ \min( g , \mathrm{rhs} ) \f$, so that the test of line
 * 5 costs \f$ O( 1 ) \f$ whatever the number of goals.
 *
 * U has no decrease-key: a state moved or removed leaves its entry, which
 * is stale when the state is no longer in U or when its key in U is no
 * longer the last one it was pushed with; the latter is kept in the state,
 * so that line 6, that of D* Lite [see figure 5 of Koenig and Likhachev,
 * IEEE T-RO 2005, lines {13''}-{14''}], finds an entry whose key the growth of
 * \f$ k_m \f$ and the change of the heuristic have raised, and pushes it
 * again.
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

#ifndef __PBeFS_LPAStar
 #define __PBeFS_LPAStar
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cmath>

#include <cstdint>

#include <limits>

#include <optional>

#include <stdexcept>

#include <type_traits>

#include <utility>

#include <vector>

#include "ADS/Portable.h"

#include "ADS/priority/BucketQueue.h"

#include "ADS/priority/DaryHeap.h"

#include "ADS/priority/IndexedDaryHeap.h"

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/Modifications.h"

#include "PBeFS/astar/Node.h"

#include "PBeFS/astar/NodeTable.h"

#include "PBeFS/astar/Solution.h"

#include "PBeFS/core/SearchObserver.h"

#include "PBeFS/core/SearchUtils.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// \f$ a + b \f$, \f$ \infty \f$ if either is [see infinite_cost()]

template< class Cost >
[[nodiscard]] constexpr Cost add_cost( Cost a , Cost b ) noexcept
{
 if( ( a == infinite_cost< Cost >() ) || ( b == infinite_cost< Cost >() ) )
  return( infinite_cost< Cost >() );
 return( Cost( a + b ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// sets the key of id in the ADS::IndexedDaryHeap h to k, inserting it if
/// absent, the ids grown to id + 1 if fewer

template< class Heap , class K >
void set_heap_key( Heap & h , int id , const K & k )
{
 if( id >= h.ids() )
  h.grow( id + 1 );
 if( h.contains( id ) )
  h.update( id , k );
 else
  h.push( id , k );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// removes id from h if it is there

template< class Heap >
void erase_heap_key( Heap & h , int id )
{
 if( ( id >= 0 ) && ( id < h.ids() ) && h.contains( id ) )
  h.erase( id );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------ CLASS LPAKey ------------------------------*/
/*--------------------------------------------------------------------------*/
/// a key \f$ [ k_1 ; k_2 ] \f$ of LPA*, compared lexicographically

template< class Cost >
struct LPAKey {

 Cost k1;                                          ///< the first key
 Cost k2;                                          ///< the second key

 /// the equality of both keys
 bool operator==( const LPAKey & ) const = default;

 /// the lexicographic order
 [[nodiscard]] bool operator<( const LPAKey & o ) const noexcept {
  return( ( k1 < o.k1 ) || ( ( k1 == o.k1 ) && ( k2 < o.k2 ) ) );
  }

 /// the lexicographic order or the equality
 [[nodiscard]] bool operator<=( const LPAKey & o ) const noexcept {
  return( ! ( o < *this ) );
  }

 };  // end( struct( LPAKey ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if, with real costs, the first key k1 is above the first key kt1
/// of t* by no more than cost_slack() with the tolerance tol [see
/// SearchOptions::cost_tolerance]; always false with integer costs

template< class Cost >
[[nodiscard]] bool lpa_band( Cost k1 , Cost kt1 ,
                             double tol = real_cost_tolerance ) noexcept
{
 if constexpr( std::is_floating_point_v< Cost > )
  return( double( k1 ) <= double( kt1 ) + cost_slack( kt1 , tol ) );
 else {
  static_cast< void >( k1 );
  static_cast< void >( kt1 );
  static_cast< void >( tol );
  return( false );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if k < kt or, with real costs, if the first key of k is in the band
/// of lpa_band() and its second key is below: the rounding of the sums of
/// real costs may give such a key to a state of a cheapest path to a goal,
/// with a heuristic that is consistent but for it, and that state has to
/// be expanded. The test is not monotone in the lexicographic order (a key
/// of the band with a second key not below comes before one that is), and
/// thus the searches that use it look for the least key below kt past a
/// first entry of U that is not, through the band

template< class Cost >
[[nodiscard]] bool lpa_below( const LPAKey< Cost > & k ,
                              const LPAKey< Cost > & kt ,
                              double tol = real_cost_tolerance ) noexcept
{
 if( k < kt )
  return( true );
 return( ( k.k2 < kt.k2 ) && lpa_band( k.k1 , kt.k1 , tol ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS IncrementalOptions ------------------------*/
/*--------------------------------------------------------------------------*/
/// the choice between repairing a search and restarting it, and the order
/// of the overconsistent states
/** With the policy adaptive an episode restarts when the changes that
 * matter (the decreases that lower an rhs and the increases of a parent edge)
 * are more than rho times \f$ \hat S \f$, the mean of the expansions of the
 * restarts, or when the expansions that the repair is predicted to cost exceed
 * gamma times \f$ \hat S \f$ (\f$ \infty \f$, the default, turns the
 * prediction off); a repair that expands more than beta times \f$ \hat S \f$
 * is stopped and restarted, so that with \f$ \hat S \f$ exact an episode
 * costs \f$ R \f$ expansions if \f$ R \leq \beta S \f$ and
 * \f$ ( 1 + \beta ) S \f$ otherwise, \f$ R \f$ the repair and \f$ S \f$
 * the restart, i.e., at most
 * \f$ ( 1 + \beta ) \max( 1 , 1 / \beta ) \min( R , S ) \f$ (3 with
 * beta = 2, the default, and with beta = 1 the deterministic bound 2 of ski
 * rental). The prediction sums over the heads of the changes an estimate
 * learned from the past repairs, by the place of the head between the start
 * and the goal in 8 buckets: with Predictor::bucket one estimate per bucket
 * and per direction of the change, fitted to the expansions of each repair by
 * a normalized least-mean-squares step (and, after a repair stopped by the
 * budget, raised toward its expansions if below them); with
 * Predictor::uniform, the default, the same mean per head to all the buckets
 * touched. A repair is also stopped in phase 1 when its underconsistent
 * expansions exceed kappa times the prediction and its expansions so far,
 * counted with them, exceed \f$ \hat S \f$, since each underconsistent
 * expansion is usually followed by an overconsistent one in phase 2
 * (\f$ \infty \f$ by default, never). The means weigh the last value by
 * mean_weight. The policies repair and restart
 * always do that. The choice is made by a recompute policy of ADS [see
 * ADS::ReoptPolicy], whose events are the changes that matter, whose work of
 * a computation from scratch is \f$ \hat S \f$ and which records the
 * expansions of each restart. ties is the order of the overconsistent
 * states with integer costs: with Ties::deep, among those of
 * equal first key the one of largest g comes first, after the
 * underconsistent ones, and an overconsistent state is eligible only if its
 * first key is below that of \f$ t^* \f$, so that a search from scratch
 * expands as A* with its ties broken toward the larger g, leaving in U the
 * states of first key equal to the cost found (the underconsistent ones keep
 * the order and the rule of LPA*); Ties::lpa is the order of LPA* for
 * all; Ties::automatic, the default, is Ties::deep with deep_from workers
 * or more and Ties::lpa with fewer, chosen when the search is built, and
 * deep_from = deep_never makes it Ties::lpa at any number of workers.
 * deep_from = 0, the default, takes the threshold of the search:
 * HDLPAStar::deep_ties_from (2, i.e., every parallel search) and
 * HDDStarLite::deep_ties_from (deep_never, since with the robot the deep
 * ties expand more than those of LPA* on average, mostly when the changes
 * lie far from the path), LPAStar and DStarLite keeping the ties of LPA*
 * with their one worker. The options are
 * those of HDLPAStar [see HDLPAStar.h] and of LPAStar, which has one worker
 * and reads policy, rho, beta, mean_weight, ties and deep_from only (the
 * prediction needs the heads that the workers of HDLPAStar count). */

//! [bounded-suboptimal-sig-incremental]
struct IncrementalOptions {

 /// the choice of an episode
 enum class Policy {
  adaptive ,                                     ///< by the prediction
  repair ,                                       ///< always repair
  restart                                        ///< always restart
  };

 /// the order of the overconsistent states among those of equal first key
 enum class Ties {
  lpa ,                                          ///< least g first, as LPA*
  deep ,                                         ///< largest g first, as A*
  automatic                                      ///< deep from deep_from
  };

 /// the estimate of the expansions per head of a change
 enum class Predictor {
  uniform ,                                      ///< one mean for all
  bucket                                         ///< one per bucket
  };

 Policy policy = Policy::adaptive;               ///< the choice
 Ties ties = Ties::automatic;                    ///< of equal first key
 unsigned deep_from = 0;                         ///< workers of deep ties
 Predictor predictor = Predictor::uniform;       ///< of the repair
 double rho = 0.5;                               ///< the bound on changes
 double gamma = HUGE_VAL;                        ///< on the predicted work
 double beta = 2;                                ///< on the repair
 double kappa = HUGE_VAL;                        ///< on its phase 1
 double mean_weight = 0.5;                       ///< of the last value

 /// the deep_from of no deep ties: Ties::automatic is then Ties::lpa
 static constexpr unsigned deep_never = std::numeric_limits< unsigned >::max();

 };  // end( struct( IncrementalOptions ) )
//! [bounded-suboptimal-sig-incremental]

/*--------------------------------------------------------------------------*/

namespace detail {

 /// the choice of an episode of LPAStar and HDLPAStar as a recompute policy
 /// of ADS [see ADS::ReoptPolicy and IncrementalOptions]: the events are
 /// the changes that matter, the work of a scratch is the mean of the
 /// expansions of the restarts, predicted the expansions that the repair is
 /// predicted to cost, and record() of a restart updates that mean
 struct incremental_reopt {
  using P = IncrementalOptions::Policy;
  P policy;                                     ///< the choice
  double rho , gamma , beta , kappa , weight;   ///< of the options
  double mean = 0;                              ///< of the restarts
  double predicted = 0;                         ///< of the repair

  explicit incremental_reopt( const IncrementalOptions & o )
   : policy( o.policy ) , rho( o.rho ) , gamma( o.gamma ) , beta( o.beta ) ,
     kappa( o.kappa ) , weight( o.mean_weight ) {}

  /// whether to restart
  [[nodiscard]] bool scratch( const ADS::ReoptStats & s ) const {
   if( policy == P::restart )
    return( true );
   if( ( policy == P::repair ) || ( s.lastScratch <= 0 ) )
    return( false );
   if( double( s.events ) > rho * s.lastScratch )
    return( true );
   return( predicted > gamma * s.lastScratch );
   }

  /// whether to stop a repair that expanded w states
  [[nodiscard]] bool abandon( const ADS::ReoptStats & s , double w ) const {
   return( ( policy == P::adaptive ) && ( s.lastScratch > 0 ) &&
           ( w > beta * s.lastScratch ) );
   }

  /// the expansions of a repair before abandon() stops it, \f$ \infty \f$
  /// if none stops it
  [[nodiscard]] double allowance( const ADS::ReoptStats & s ) const {
   return( ( policy == P::adaptive ) && ( s.lastScratch > 0 ) ?
           beta * s.lastScratch : HUGE_VAL );
   }

  /// whether to stop in phase 1 a repair that expanded w states, u of them
  /// underconsistent
  [[nodiscard]] bool abandon_early( const ADS::ReoptStats & s , double w ,
                                    double u ) const {
   return( ( policy == P::adaptive ) && ( s.lastScratch > 0 ) &&
           ( predicted > 0 ) && ( u > kappa * predicted ) &&
           ( w + u > s.lastScratch ) );
   }

  /// the mean of the restarts, after one of w expansions
  void record( int outcome , double w ) {
   if( outcome == ADS::Reopt::SCRATCH )
    mean = mean > 0 ? ( 1 - weight ) * mean + weight * w : w;
   }
  };

 static_assert( ADS::ReoptPolicy< incremental_reopt > );

 /// the statistics of the choice of an episode: up increases of a parent
 /// edge and down decreases that lower an rhs, mean the mean of the
 /// expansions of the restarts
 inline ADS::ReoptStats reopt_stats( std::uint64_t up , std::uint64_t down ,
                                     double mean ) {
  ADS::ReoptStats s;
  s.events = std::size_t( up + down );
  s.effects = ( up > 0 ? ADS::mod::effect::up : 0u ) |
              ( down > 0 ? ADS::mod::effect::down : 0u );
  s.byEffect = { 0 , 0 , std::size_t( up ) , std::size_t( down ) };
  s.lastScratch = mean;
  return( s );
  }

 /// whether the ties of the options o in a search of p workers are
 /// Ties::deep, which needs integer costs; from is the threshold of
 /// Ties::automatic of the search, which o.deep_from overrides if positive
 /// [see IncrementalOptions]
 template< class Cost >
 [[nodiscard]] constexpr bool lpa_deep_ties( const IncrementalOptions & o ,
                                             unsigned p ,
                                             unsigned from ) noexcept {
  using T = IncrementalOptions::Ties;
  const unsigned d = o.deep_from > 0 ? o.deep_from : from;
  return( std::is_integral_v< Cost > &&
          ( ( o.ties == T::deep ) ||
            ( ( o.ties == T::automatic ) && ( p >= d ) ) ) );
  }

 /// the key in U of a state of key \f$ k = ( k_1 , m ) \f$: k, that of
 /// LPA*, or with the ties deep and an overconsistent state (over) the
 /// second key made \f$ 2 k_1 - m + 1 = m + 2 ( h + k_m ) + 1 \f$, above
 /// the second keys \f$ m \leq k_1 - k_m \f$ of the underconsistent states
 /// of equal first key and decreasing with g among the overconsistent ones;
 /// it depends on k only, so that it does not change while \f$ k_1 \f$
 /// does not when the robot moves and \f$ k_m \f$ grows by what h falls,
 /// and the key stored in U stays at most the current one, as the lazy
 /// update of U needs
 template< class Cost >
 [[nodiscard]] constexpr LPAKey< Cost > lpa_queue_key(
                                  const LPAKey< Cost > & k , bool deep ,
                                  bool over ) noexcept {
  if( ! deep || ! over || ( k.k2 == infinite_cost< Cost >() ) )
   return( k );
  return( LPAKey< Cost >{ k.k1 , Cost( 2 * k.k1 - k.k2 + 1 ) } );
  }

 /// whether a state of key k is eligible below the key kt of t*: an
 /// overconsistent state (over) with the ties deep if its first key is
 /// below, the others by lpa_below() with the tolerance tol
 template< class Cost >
 [[nodiscard]] bool lpa_eligible( const LPAKey< Cost > & k ,
                                  const LPAKey< Cost > & kt , bool deep ,
                                  bool over , double tol ) noexcept {
  if( deep && over )
   return( k.k1 < kt.k1 );
  return( lpa_below( k , kt , tol ) );
  }

 /// the bucket of a head of a change of value m (its least of g and rhs)
 /// between the start and B, in 8 parts
 template< class Cost >
 [[nodiscard]] std::size_t lpa_head_bucket( Cost m , Cost b ) noexcept {
  if( ( b == infinite_cost< Cost >() ) || ( m == infinite_cost< Cost >() ) ||
      ! ( b > Cost( 0 ) ) )
   return( 7 );
  return( std::min( std::size_t( 7 ) ,
                    std::size_t( 8.0 * double( m ) / double( b ) ) ) );
  }

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS LPAHeap ------------------------------*/
/*--------------------------------------------------------------------------*/
/// the queue of the keys of LPA*, a 4-ary heap with no decrease-key
/** push( x , k ), top() and pop() of the entries \f$ ( k , x ) \f$, least
 * key first, the ties of the key in no particular order. */

template< class T , class Cost >
class LPAHeap {

 public:

 /// an entry
 struct Entry {
  LPAKey< Cost > k;                                ///< its key
  T x;                                             ///< its item
  };

 /// pushes x with the key k
 void push( T x , LPAKey< Cost > k ) { f_h.push( Entry{ k , x } ); }

 /// the entry of least key
 [[nodiscard]] const Entry & top( void ) const { return( f_h.top() ); }

 /// removes the entry of least key
 void pop( void ) { static_cast< void >( f_h.pop() ); }

 /// whether there is no entry
 [[nodiscard]] bool empty( void ) const { return( f_h.empty() ); }

 /// the number of the entries
 [[nodiscard]] std::size_t size( void ) const { return( f_h.size() ); }

 /// removes every entry
 void clear( void ) { f_h.clear(); }

 private:

 // the smaller key first
 struct Better {
  bool operator()( const Entry & a , const Entry & b ) const noexcept {
   return( a.k < b.k );
   }
  };

 ADS::DaryHeap< Entry , Better , 4 > f_h;          ///< the heap

 };  // end( class( LPAHeap ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS LPABuckets ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the queue of the keys of LPA* with integer costs, by buckets
/** The ADS::BucketQueue of the least first key and, among them, of the
 * least second key (ADS::LeastSecondKey), the order of theorem 6 of
 * Koenig, Likhachev and Furcy (AIJ 2004), the last pushed first among
 * equal keys; the least first key is found by a scan that only moves
 * forward between two pushes of a smaller one, so that the pushes below
 * the last key extracted, which the decreases of an incremental search
 * make, cost nothing more. */

template< class T , class Cost >
 requires std::is_integral_v< Cost >
class LPABuckets {

 public:

 /// an entry
 struct Entry {
  LPAKey< Cost > k;                                ///< its key
  T x;                                             ///< its item
  };

 /// pushes x with the key k, \f$ k_1 , k_2 \geq 0 \f$
 void push( T x , LPAKey< Cost > k ) { f_q.push( x , k.k1 , k.k2 ); }

 /// the entry of least key
 [[nodiscard]] Entry top( void ) {
  const auto e = f_q.topEntry();
  return( Entry{ LPAKey< Cost >{ e.f , e.g } , e.item } );
  }

 /// removes the entry of least key
 void pop( void ) { static_cast< void >( f_q.pop() ); }

 /// whether there is no entry
 [[nodiscard]] bool empty( void ) const { return( f_q.empty() ); }

 /// the number of the entries
 [[nodiscard]] std::size_t size( void ) const { return( f_q.size() ); }

 /// removes every entry
 void clear( void ) { f_q.clear(); }

 private:

 ADS::BucketQueue< T , Cost , ADS::LeastSecondKey > f_q;   ///< the queue

 };  // end( class( LPABuckets ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS RobotDomain ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the Domain D with its edges reversed, from a goal to a target that moves
/** The successors of a state are its predecessors in D and vice versa, with
 * the same costs; the initial state is the goal \f$ s_g \f$ of the robot,
 * the only goal is the state \f$ s_r \f$ of the robot, and the heuristic of
 * \f$ s \f$ is pairwise_heuristic( \f$ s_r , s \f$ ) of D, an estimate of
 * the cost from \f$ s_r \f$ to \f$ s \f$ in D, which has to be consistent
 * and to satisfy the triangle inequality, so that the keys stored before a
 * move of the robot stay lower bounds once \f$ k_m \f$ grows by the
 * estimate of the move [see Koenig and Likhachev, IEEE T-RO 2005, figure
 * 5, line {30''}].
 * The hashes, the features, the abstract states and the perfect hash are
 * those of D. This
 * is the search space of D* Lite [see DStarLite]. */

template< class D >
 requires PredecessorDomain< D > && PairwiseDomain< D >
class RobotDomain {

 public:

 using state_type = state_t< D >;                 ///< the state type
 using cost_type = cost_t< D >;                   ///< the cost type

 /// constructor, taking D (which must outlive the RobotDomain), the goal
 /// of the robot and its state

 RobotDomain( D & d , const state_type & goal , const state_type & robot )
  : f_d( & d ) , f_goal( goal ) , f_robot( robot ) {}

 /// the goal of the robot

 [[nodiscard]] state_type initial_state( void ) const { return( f_goal ); }

 /// true if s is the state of the robot

 [[nodiscard]] bool is_goal( const state_type & s ) const {
  return( s == f_robot );
  }

 /// the hash of s in D

 [[nodiscard]] std::uint64_t hash( const state_type & s ) const {
  return( f_d->hash( s ) );
  }

 /// the estimate of the cost from the robot to s in D

 [[nodiscard]] cost_type heuristic( const state_type & s ) const {
  return( cost_type( f_d->pairwise_heuristic( f_robot , s ) ) );
  }

 /// the estimate of the cost from t to s in D

 [[nodiscard]] cost_type pairwise_heuristic( const state_type & s ,
                                             const state_type & t ) const {
  return( cost_type( f_d->pairwise_heuristic( t , s ) ) );
  }

 /// calls f( t , c , h( t ) ) for each predecessor t of s in D, c being
 /// the cost of ( t , s )

 template< class F >
 void for_each_successor( const state_type & s , cost_type , F && f ) const
 {
  f_d->for_each_predecessor( s , [ & ]( const state_type & t , cost_type c ) {
   f( t , c , heuristic( t ) );
   } );
  }

 /// calls f( t , c ) for each successor t of s in D

 template< class F >
 void for_each_predecessor( const state_type & s , F && f ) const {
  f_d->for_each_successor( s , cost_type( f_d->heuristic( s ) ) ,
                           [ & ]( const state_type & t , cost_type c ,
                                  cost_type ) {
   f( t , c );
   } );
  }

 /// the number of features of D

 [[nodiscard]] std::size_t num_features( void ) const
  requires FeatureDomain< D > {
  return( f_d->num_features() );
  }

 /// the features of s in D

 template< class F >
 void for_each_feature( const state_type & s , F && f ) const
  requires FeatureDomain< D > {
  f_d->for_each_feature( s , std::forward< F >( f ) );
  }

 /// the perfect hash of s in D

 [[nodiscard]] std::uint64_t perfect_hash( const state_type & s ) const
  requires PerfectHashDomain< D > {
  return( f_d->perfect_hash( s ) );
  }

 /// the abstract state of s in D

 [[nodiscard]] std::uint64_t abstract_state( const state_type & s ) const
  requires AbstractStateDomain< D > {
  return( f_d->abstract_state( s ) );
  }

 /// the state of the robot

 [[nodiscard]] const state_type & robot( void ) const { return( f_robot ); }

 /// moves the robot to r

 void set_robot( const state_type & r ) { f_robot = r; }

 /// the Domain reversed

 [[nodiscard]] D & domain( void ) const { return( *f_d ); }

 private:

 D * f_d;                                          ///< the Domain
 state_type f_goal;                                ///< the goal
 state_type f_robot;                               ///< the robot

 };  // end( class( RobotDomain ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS LPAStar ------------------------------*/
/*--------------------------------------------------------------------------*/
/// Lifelong Planning A*: a search that is repaired after a change of costs
/** The first solve() is a search from scratch; then the caller changes the
 * costs of some edges in the Domain (which LPAStar reads, and does not
 * copy), tells LPAStar of each change by edge_changed( u , v , from , to )
 * (or by take_events() on an EventLog of the Domain, or by its on() when
 * attached to the subject of an observable Domain), and of each
 * goal added or removed by goal_changed(), and the next solve() repairs the
 * search and returns the shortest path with the new costs. The changes of
 * one edge are told once, from the cost before the first to the cost after
 * the last, after all of them are made in the Domain; update( v ), which
 * recomputes rhs( v ) over all the predecessors, serves when the old costs
 * are not known. The start is the initial state of the Domain when the
 * LPAStar is built; the heuristic must stay consistent with the new costs
 * for the repair to expand few states, and admissible for the path to be
 * optimal. shift_keys( delta ) adds delta to \f$ k_m \f$ and tells that
 * the heuristic has changed, so that each state computes its h again: the
 * move of the target of D* Lite [see DStarLite]. The counters of a Solution
 * are those of its solve() and of the changes told before it, but stored,
 * which counts all the states created; reexpanded and under count the
 * underconsistent expansions (line 13), rescans the calls of
 * UPDATEVERTEX, delta the states whose g differs from the one before. The
 * IncrementalOptions, if given, choose between the repair and a restart
 * [see restart()] before each solve() but the first, from the changes that
 * matter (the decreases that lower an rhs, the increases of the edge of a
 * parent and the calls of update()) and the mean of the expansions of the
 * searches from scratch, stop a repair that expands more than beta times
 * that mean (checked at each expansion) and restart it, and give the order
 * of the overconsistent states; without them, or with Policy::repair and
 * Ties::lpa, solve() always repairs, in the order of LPA*. Then restarts
 * is 1 if the policy restarted the search, aborts 1 if it stopped a repair,
 * aborted_work the expansions of that repair, and heads and head_place the
 * changes that matter and the mean of the buckets of their heads [see
 * SearchStats]. Queue is LPAHeap (the default) or, for integer costs,
 * LPABuckets. The costs of the edges must be positive, and with real costs
 * the keys of line 5 are compared by lpa_below(), and the state of line 6
 * is the least of U below \f$ [B + k_m; B] \f$, which may follow in U
 * states of the band of lpa_band() that are not. The constructor throws
 * std::invalid_argument if the options give a weight other than 1.
 * Observer is called at the events of each solve() [see SearchObserver.h]:
 * the expansions, with the g that they give, the generations, and the
 * right-hand sides set by UPDATEVERTEX and by the expansions; the changes
 * told between two solve() are seen in the events of the next one. */

template< PredecessorDomain D ,
          template< class , class > class Queue = LPAHeap ,
          class Observer = NullObserver >
class LPAStar {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using State = state_t< D >;                       ///< the state type
 using Cost = cost_t< D >;                         ///< the cost type
 using SolutionT = Solution< State , Cost >;       ///< the solution type

 /// the workers from which Ties::automatic is Ties::deep, more than the
 /// one of LPAStar [see IncrementalOptions::deep_from]
 static constexpr unsigned deep_ties_from = 2;

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the Domain (which must outlive the LPAStar): each
 /// solve() repairs the search, in the order of LPA*

 explicit LPAStar( const D & domain , const SearchOptions & options = {} )
  : LPAStar( domain , options , repairing() ) {}

 /// constructor, taking the Domain (which must outlive the LPAStar) and the
 /// choice between repair and restart [see IncrementalOptions]

 LPAStar( const D & domain , const SearchOptions & options ,
          const IncrementalOptions & incremental )
  : f_domain( domain ) , f_options( options ) ,
    f_table( options.expected_nodes
             ? NodeTable< LNode >::slots_for( options.expected_nodes )
             : 1024 ) ,
    f_reopt( incremental ) ,
    f_deep( detail::lpa_deep_ties< Cost >( incremental , 1u ,
                                          deep_ties_from ) ) {
  if( options.weight != 1 )
   throw( std::invalid_argument( "LPAStar: no weight" ) );
  const State s0 = domain.initial_state();
  f_start = node( s0 , Cost( domain.heuristic( s0 ) ) );
  f_start->rhs = Cost( 0 );
  enqueue( f_start );
  }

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

/*-------------------------------- SOLVING ---------------------------------*/
 /// finds the shortest path with the current costs, repairing the last
 /// search after the changes told

 [[nodiscard]] SolutionT solve( void ) {
  Stopwatch clock;
  f_budget.emplace( f_options , f_stop , clock );
  SolutionT sol;
  if constexpr( observes< Observer > ) {
   f_run = & f_obs.get( "LPAStar" );
   f_run->on_start( 1 );
   }
  if( f_rebuilt )
   restart();
  const ADS::ReoptStats rs = detail::reopt_stats( f_up , f_down ,
                                                  f_reopt.mean );
  f_st.heads = f_up + f_down;
  if( f_st.heads > 0 )
   f_st.head_place = double( f_place ) / double( f_st.heads );
  f_up = f_down = f_place = 0;
  if( ! f_fresh && f_reopt.scratch( rs ) ) {
   restart();
   f_st.restarts = 1;
   }
  if( ! f_fresh && ! compute( & rs ) ) {        // stopped by the budget
   f_st.aborted_work = f_st.expanded;
   f_st.aborts = f_st.restarts = 1;
   restart();
   }
  if( f_fresh ) {                              // from scratch
   const std::uint64_t e0 = f_st.expanded;
   static_cast< void >( compute( nullptr ) );
   f_fresh = false;
   if( ! f_limit_hit )
    f_reopt.record( ADS::Reopt::SCRATCH , double( f_st.expanded - e0 ) );
   }
  if( f_limit_hit )
   sol.status = f_limit;
  else
   if( ! f_mu.empty() ) {
    const LNode * goal = v_goals[ std::size_t( f_mu.top().id ) ];
    sol.status = Status::solved;
    sol.cost = goal->g;
    sol.bound = goal->g;
    for( const LNode * n = goal ; n ; n = n->parent ) {
     sol.path.push_back( n->state );
     if( n == f_start )
      break;
     if( sol.path.size() > f_pool.size() )
      throw( std::logic_error( "LPAStar::solve: a cycle of parents" ) );
     }
    std::reverse( sol.path.begin() , sol.path.end() );
    }
  for( LNode * n : v_touched ) {
   if( n->g != n->g0 )
    ++f_st.delta;
   n->touched = false;
   }
  v_touched.clear();
  f_st.stored = f_pool.size();
  f_st.one_worker();
  f_st.seconds = clock.seconds();
  sol.stats = f_st;
  f_st = SearchStats();
  if constexpr( observes< Observer > ) {
   f_run->on_finish();
   f_run = nullptr;
   }
  return( sol );
  }

/*------------------------------ THE CHANGES -------------------------------*/
 /// tells that the cost of the edge ( u , v ) has changed from from to to,
 /// \f$ \infty \f$ standing for an absent edge [see lines 16 to 18]

 void edge_changed( const State & u , const State & v , Cost from , Cost to )
 {
  if( from == to )
   return;
  LNode * un = cur( f_table.find( u , f_domain.hash( u ) ) );
  if( to < from ) {
   if( ! un || ( un->g == infinite_cost< Cost >() ) )
    return;
   LNode * vn = node( v , Cost( f_domain.heuristic( v ) ) );
   const Cost x = add_cost( un->g , to );
   if( ( vn != f_start ) && ( x < vn->rhs ) ) {
    vn->rhs = x;
    vn->parent = un;
    enqueue( vn );
    count_head( vn , f_down );
    }
   return;
   }
  LNode * vn = cur( f_table.find( v , f_domain.hash( v ) ) );
  if( vn && un && ( vn->parent == un ) ) {
   update_vertex( vn );
   count_head( vn , f_up );
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// edge_changed() for each change of an edge of the EventSource d (an
 /// EventLog of the Domain), and goal_changed() for each goal added or
 /// removed, in the order of d

 template< class E >
 void take_events( E & d ) requires EventSource< E > {
  d.drain_events( [ & ]( const auto & e ) {
   if constexpr( requires { e.from; } )
    edge_changed( e.u , e.v , e.from , e.to );
   else
    goal_changed( e.t , e.added );
   } );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// tells that the costs of some edges entering v have changed, with no
 /// old cost: UPDATEVERTEX( v ), v being created if it is new

 void update( const State & v ) {
  LNode * n = node( v , Cost( f_domain.heuristic( v ) ) );
  update_vertex( n );
  count_head( n , f_up );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// tells that t has become a goal of the Domain (added) or no longer is

 void goal_changed( const State & t , bool added ) {
  LNode * n = added ? node( t , Cost( f_domain.heuristic( t ) ) )
                    : cur( f_table.find( t , f_domain.hash( t ) ) );
  if( ! n || ( n->goal == added ) )
   return;
  if( added && ( n->gid < 0 ) ) {
   n->gid = int( v_goals.size() );
   v_goals.push_back( n );
   }
  n->goal = added;
  if( added )
   set_g( n , n->g );
  else {
   erase_heap_key( f_mu , n->gid );
   erase_heap_key( f_gu , n->gid );
   }
  enqueue( n );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// forgets the last search, so that the next solve() searches from
 /// scratch with the current costs: in O(1), each state reached before
 /// being made new (g = rhs = ∞, no parent, h and goal read again) at its
 /// next use

 void restart( void ) {
  f_rebuilt = false;
  f_fresh = true;
  f_up = f_down = f_place = 0;
  ++f_gen;
  ++f_hv;
  f_u.clear();
  f_mu.clear();
  f_gu.clear();
  v_goals.clear();
  v_touched.clear();
  f_km = Cost( 0 );
  const State s0 = f_domain.initial_state();
  f_start = node( s0 , Cost( f_domain.heuristic( s0 ) ) );
  f_start->rhs = Cost( 0 );
  enqueue( f_start );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// anything of the Domain may have changed: restart() at the next solve()

 void on( const ADS::mod::Rebuilt & ) noexcept { f_rebuilt = true; }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// adds delta to \f$ k_m \f$ and computes h again at the next use of each
 /// state: the target of D* Lite has moved [see DStarLite]

 void shift_keys( Cost delta ) {
  f_km = add_cost( f_km , delta );
  ++f_hv;
  }

/*------------------------- THE TYPED MODIFICATIONS ------------------------*/
 /// the observer of an observable Domain [see Modifications.h], attached
 /// to its subject: each event is told as by edge_changed() and
 /// goal_changed(), the rises and the falls by two functions, of which a
 /// Domain whose costs change in one direction [see CostChanges] has only
 /// one; the start stays the one of the construction

 void on( const EdgeCostRaised< State , Cost > & e )
  requires( cost_changes_of< D >() != CostChanges::decrease_only ) {
  edge_changed( e.h.u , e.h.v , e.from , e.to );
  }

 /// the fall of the cost of an edge [see on( EdgeCostRaised )]

 void on( const EdgeCostLowered< State , Cost > & e )
  requires( cost_changes_of< D >() != CostChanges::increase_only ) {
  edge_changed( e.h.u , e.h.v , e.from , e.to );
  }

 /// a goal added [see on( EdgeCostRaised )]

 void on( const GoalAdded< State > & e ) { goal_changed( e.t , true ); }

 /// a goal removed [see on( EdgeCostRaised )]

 void on( const GoalRemoved< State > & e ) { goal_changed( e.t , false ); }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 using Key = LPAKey< Cost >;

 // the options that always repair, in the order of LPA*
 static IncrementalOptions repairing( void ) {
  IncrementalOptions o;
  o.policy = IncrementalOptions::Policy::repair;
  o.ties = IncrementalOptions::Ties::lpa;
  return( o );
  }

 // calls f on the observer while a solve() runs
 template< class F >
 void observe( F && f ) {
  if constexpr( observes< Observer > )
   if( f_run )
    f( *f_run );
  }

 /// a state with its g, rhs, h and parent, the key it was last pushed in
 /// U with, its g before the solve() and whether it is in U and a goal
 struct LNode {
  State state;
  Cost g;
  Cost rhs;
  Cost h;
  Key q;                                          // the key pushed last
  Cost g0;                                        // g before the solve()
  LNode * parent;
  std::uint32_t hv;                               // the version of h
  std::uint32_t gen;                              // ... of the search
  int gid;                                        // the index of a goal
  bool inq;
  bool goal;
  bool touched;                                   // g0 is set
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 // h of n, computed again if the heuristic changed since
 Cost heur( LNode * n ) {
  if( n->hv != f_hv ) {
   n->h = Cost( f_domain.heuristic( n->state ) );
   n->hv = f_hv;
   }
  return( n->h );
  }

 // the key of n
 Key key( LNode * n ) {
  const Cost m = std::min( n->g , n->rhs );
  if( m == infinite_cost< Cost >() )
   return( Key{ m , m } );
  return( Key{ add_cost( Cost( m + heur( n ) ) , f_km ) , m } );
  }

 // the key of n in U, of key k [see detail::lpa_queue_key()]
 Key qkey( LNode * n , const Key & k ) {
  return( detail::lpa_queue_key( k , f_deep , n->g > n->rhs ) );
  }

 // the head n of a change that matters, counted in c, its bucket between
 // the start and B summed [see detail::lpa_head_bucket()]
 void count_head( const LNode * n , std::uint64_t & c ) {
  ++c;
  f_place += detail::lpa_head_bucket( std::min( n->g , n->rhs ) ,
                                      f_mu.empty() ? infinite_cost< Cost >()
                                                   : f_mu.top().key );
  }

 // the node of s, created with g = rhs = ∞ and the heuristic h
 LNode * node( const State & s , Cost h ) {
  auto [ n , fresh ] = f_table.find_or_insert( s , f_domain.hash( s ) ,
                                               [ & ] {
   LNode * x = f_pool.allocate();
   *x = LNode{ s , infinite_cost< Cost >() , infinite_cost< Cost >() , h ,
               Key{} , Cost() , nullptr , f_hv , f_gen , -1 , false ,
               bool( f_domain.is_goal( s ) ) , false };
   return( x );
   } );
  if( ! fresh )
   return( cur( n ) );
  if( n->goal ) {
   n->gid = int( v_goals.size() );
   v_goals.push_back( n );
   }
  return( n );
  }

 // n, made new (g = rhs = ∞, no parent, h and goal read again) if it was
 // reached before the last restart() [see restart()]
 LNode * cur( LNode * n ) {
  if( n && ( n->gen != f_gen ) ) {
   n->g = n->rhs = infinite_cost< Cost >();
   n->parent = nullptr;
   n->inq = n->touched = false;
   n->gen = f_gen;
   n->goal = bool( f_domain.is_goal( n->state ) );
   n->gid = -1;
   if( n->goal ) {
    n->gid = int( v_goals.size() );
    v_goals.push_back( n );
    }
   }
  return( n );
  }

 // g( n ) ← x, kept in the heap of the goals
 void set_g( LNode * n , Cost x ) {
  if( ! n->touched ) {
   n->touched = true;
   n->g0 = n->g;
   v_touched.push_back( n );
   }
  n->g = x;
  if( n->goal ) {
   if( x == infinite_cost< Cost >() )
    erase_heap_key( f_mu , n->gid );
   else
    set_heap_key( f_mu , n->gid , x );
   }
  }

 // puts n in U if it is inconsistent, with its key [see line 3], and a
 // goal in the heap of the inconsistent ones
 void enqueue( LNode * n ) {
  const bool inc = n->g != n->rhs;
  if( inc ) {
   const Key k = qkey( n , key( n ) );
   if( ! n->inq || ! ( k == n->q ) ) {
    f_u.push( n , k );
    n->q = k;
    }
   }
  n->inq = inc;
  if( n->goal ) {
   if( inc )
    set_heap_key( f_gu , n->gid , std::min( n->g , n->rhs ) );
   else
    erase_heap_key( f_gu , n->gid );
   }
  }

 // UPDATEVERTEX [see lines 1 to 3]
 void update_vertex( LNode * n ) {
  ++f_st.rescans;
  if( n != f_start ) {
   n->rhs = infinite_cost< Cost >();
   n->parent = nullptr;
   f_domain.for_each_predecessor( n->state , [ & ]( const State & t ,
                                                    Cost c ) {
    LNode * p = cur( f_table.find( t , f_domain.hash( t ) ) );
    if( ! p )
     return;
    const Cost x = add_cost( p->g , c );
    if( x < n->rhs ) {
     n->rhs = x;
     n->parent = p;
     }
    } );
   }
  observe( [ & ]( Observer & o ) {
   o.on_update( 0u , n->state , n->g , n->rhs );
   } );
  enqueue( n );
  }

 // the least valid entry of U, the stale ones dropped and those whose key
 // has risen pushed again [see line 6]; nullptr if none, k its key
 LNode * top( Key & k ) {
  while( ! f_u.empty() ) {
   const auto & e = f_u.top();
   LNode * n = e.x;
   if( ! n->inq || ! ( e.k == n->q ) ) {
    f_u.pop();
    continue;
    }
   k = key( n );
   const Key q = qkey( n , k );
   if( n->q < q ) {
    f_u.pop();
    f_u.push( n , q );
    n->q = q;
    continue;
    }
   return( n );
   }
  return( nullptr );
  }

 // whether u, of key k, is eligible below the key kt of t* [see
 // detail::lpa_eligible()]
 bool eligible( const LNode * u , const Key & k , const Key & kt ) const {
  return( detail::lpa_eligible( k , kt , f_deep , u->g > u->rhs ,
                                f_options.cost_tolerance ) );
  }

 // the least state of U eligible below the key kt of t* past u, of key
 // k, at the top of U, not eligible and in the band of lpa_band(): the
 // states of the band on the way set aside and then put back in U; true,
 // and that state in u, out of U, with its key in k, if any
 [[gnu::cold , gnu::noinline]] bool band( LNode *& u , Key & k ,
                                          const Key & kt ) {
  bool ok = false;
  do {
   f_u.pop();
   v_band.push_back( u );
   u = top( k );
   ok = u && eligible( u , k , kt );
   } while( u && ! ok &&
            lpa_band( k.k1 , kt.k1 , f_options.cost_tolerance ) );
  if( ok )
   f_u.pop();
  for( LNode * v : v_band )
   f_u.push( v , v->q );
  v_band.clear();
  return( ok );
  }

 // COMPUTESHORTESTPATH [see lines 4 to 15], with the eligibility of the
 // ties [see detail::lpa_eligible()]; false if the budget of a repair of
 // the statistics rs (nullptr for none) stopped it
 bool compute( const ADS::ReoptStats * rs ) {
  const std::uint64_t e0 = f_st.expanded;
  for( ; ; ) {
   const Cost b = f_mu.empty() ? infinite_cost< Cost >() : f_mu.top().key;
   const Key kt{ add_cost( b , f_km ) , b };
   Key k;
   LNode * u = top( k );
   bool ok = u && eligible( u , k , kt );
   if( ok )
    f_u.pop();
   else
    if constexpr( std::is_floating_point_v< Cost > )
     if( u && lpa_band( k.k1 , kt.k1 , f_options.cost_tolerance ) )
      [[unlikely]]
      ok = band( u , k , kt );
   if( ! ok ) {
    if( ! f_gu.empty() && ( f_gu.top().key <= b ) )
     u = v_goals[ std::size_t( f_gu.top().id ) ];
    else
     return( true );
    }
   u->inq = false;
   if( u->goal )
    erase_heap_key( f_gu , u->gid );
   ++f_st.expanded;
   v_succ.clear();
   f_domain.for_each_successor( u->state , heur( u ) ,
                                [ & ]( const State & t , Cost c , Cost ht ) {
    v_succ.push_back( { node( t , ht ) , c } );
    } );
   f_st.generated += v_succ.size();
   const bool over = u->g > u->rhs;
   observe( [ & ]( Observer & o ) {         // with the g that it takes
    const Cost gu = over ? u->rhs : infinite_cost< Cost >();
    const Cost hu = heur( u );
    o.on_expand( 0u , u->state , gu , hu , add_cost( gu , hu ) ,
                 u->parent ? & u->parent->state : nullptr );
    for( auto [ v , c ] : v_succ )
     o.on_generate( 0u , v->state , & u->state , add_cost( gu , c ) ,
                    heur( v ) );
    } );
   if( over ) {                                 // overconsistent
    set_g( u , u->rhs );
    for( auto [ v , c ] : v_succ ) {
     if( v == f_start )
      continue;
     const Cost x = add_cost( u->g , c );
     if( x < v->rhs ) {
      v->rhs = x;
      v->parent = u;
      const auto w = v;              // no binding captured under OpenMP
      observe( [ & ]( Observer & o ) {
       o.on_update( 0u , w->state , w->g , w->rhs );
       } );
      enqueue( v );
      }
     }
    }
   else {                                       // underconsistent
    ++f_st.reexpanded;
    ++f_st.under;
    set_g( u , infinite_cost< Cost >() );
    update_vertex( u );
    for( auto [ v , c ] : v_succ )
     if( v->parent == u )
      update_vertex( v );
    }
   if( f_budget->exhausted( f_pool.size() ) ) {
    f_limit_hit = true;
    f_limit = f_budget->status();
    return( true );
    }
   if( rs && f_reopt.abandon( *rs , double( f_st.expanded - e0 ) ) )
    return( false );
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const D & f_domain;                                 ///< the Domain
 SearchOptions f_options;                            ///< the options
 NodePool< LNode > f_pool;                           ///< the states
 NodeTable< LNode > f_table;                         ///< their table
 Queue< LNode * , Cost > f_u;                        ///< the queue U
 ADS::IndexedDaryHeap< Cost > f_mu;                  ///< g of the goals
 ADS::IndexedDaryHeap< Cost > f_gu;                  ///< inconsistent goals
 std::vector< LNode * > v_goals;                     ///< the goals reached
 std::vector< std::pair< LNode * , Cost > > v_succ;  ///< of an expansion
 std::vector< LNode * > v_touched;                   ///< g0 set
 std::vector< LNode * > v_band;                      ///< set aside in U
 LNode * f_start = nullptr;                          ///< the start
 SearchStats f_st;                                   ///< the counters
 Cost f_km = Cost( 0 );                              ///< k_m
 std::uint32_t f_hv = 0;                             ///< version of h
 std::uint32_t f_gen = 0;                            ///< ... of the search
 bool f_rebuilt = false;                             ///< restart() to do
 bool f_limit_hit = false;                           ///< the limit is hit
 Status f_limit = Status::node_limit;                ///< which one
 detail::incremental_reopt f_reopt;                  ///< repair or restart
 bool f_deep = false;                                ///< Ties::deep in use
 bool f_fresh = true;                                ///< from scratch next
 std::uint64_t f_up = 0;                             ///< increases of a parent
 std::uint64_t f_down = 0;                           ///< decreases that lower
 std::uint64_t f_place = 0;                          ///< buckets of the heads
 std::optional< detail::SearchBudget > f_budget;     ///< the limits
 const std::atomic< bool > * f_stop = nullptr;       ///< the stop, if any
 ADS_NO_UNIQUE_ADDRESS ObserverSlot< Observer > f_obs;  ///< the observer
 Observer * f_run = nullptr;               ///< the observer of a solve()

 };  // end( class( LPAStar ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS DStarLite -----------------------------*/
/*--------------------------------------------------------------------------*/
/// D* Lite: the shortest path of a robot that moves, repaired after each
/// move and change of costs
/** LPAStar on the RobotDomain of D, from the goal of the robot to its
 * state [see Koenig and Likhachev, AAAI 2002, figure 4, the optimized
 * version]: solve() returns the shortest path from the robot to its goal
 * with the current costs, which the caller changes in D and tells as to
 * LPAStar, with the edges of D; move_to( r ) moves the robot to r, which
 * adds the estimate of the move to \f$ k_m \f$ and makes r the target of
 * the search. The heuristic of D must be pairwise [see RobotDomain].
 * Observer is called as by LPAStar, the states being those of D [see
 * RobotDomain]. */

template< class D , template< class , class > class Queue = LPAHeap ,
          class Observer = NullObserver >
 requires PredecessorDomain< D > && PairwiseDomain< D >
class DStarLite {

 public:

 using State = state_t< D >;                       ///< the state type
 using Cost = cost_t< D >;                         ///< the cost type
 using SolutionT = Solution< State , Cost >;       ///< the solution type

 /// constructor, taking D (which must outlive the DStarLite), the goal and
 /// the state of the robot

 DStarLite( D & d , const State & goal , const State & robot ,
            const SearchOptions & options = {} )
  : f_r( d , goal , robot ) , f_lpa( f_r , options ) {}

 /// constructor, taking also the choice between repair and restart [see
 /// LPAStar]

 DStarLite( D & d , const State & goal , const State & robot ,
            const SearchOptions & options ,
            const IncrementalOptions & incremental )
  : f_r( d , goal , robot ) , f_lpa( f_r , options , incremental ) {}

 /// sets the observer of the searches, which must outlive them

 void set_observer( Observer & o ) noexcept { f_lpa.set_observer( o ); }

 /// sets the flag of the searches [see LPAStar::set_stop()]

 void set_stop( const std::atomic< bool > * stop ) noexcept {
  f_lpa.set_stop( stop );
  }

 /// the shortest path from the robot to its goal, path.front() being the
 /// robot

 [[nodiscard]] SolutionT solve( void ) {
  SolutionT s = f_lpa.solve();
  std::reverse( s.path.begin() , s.path.end() );
  return( s );
  }

 /// tells that the cost of the edge ( u , v ) of D has changed

 void edge_changed( const State & u , const State & v , Cost from , Cost to )
 {
  f_lpa.edge_changed( v , u , from , to );
  }

 /// edge_changed() for each change of an edge of the EventSource d (an
 /// EventLog of D), whose goals are not those of the robot

 template< class E >
 void take_events( E & d ) requires EventSource< E > {
  d.drain_events( [ & ]( const auto & e ) {
   if constexpr( requires { e.from; } )
    edge_changed( e.u , e.v , e.from , e.to );
   } );
  }

 /// the observer of the observable D [see Modifications.h]: the changes
 /// of its edges, reversed, and the moves of the robot, i.e., of the start
 /// of D, by move_to(); the goal stays the one of the construction

 void on( const EdgeCostRaised< State , Cost > & e )
  requires( cost_changes_of< D >() != CostChanges::decrease_only ) {
  edge_changed( e.h.u , e.h.v , e.from , e.to );
  }

 /// the fall of the cost of an edge of D [see on( EdgeCostRaised )]

 void on( const EdgeCostLowered< State , Cost > & e )
  requires( cost_changes_of< D >() != CostChanges::increase_only ) {
  edge_changed( e.h.u , e.h.v , e.from , e.to );
  }

 /// the robot moved [see on( EdgeCostRaised )]

 void on( const TargetMoved< State > & e ) { move_to( e.to ); }

 /// anything of the Domain may have changed: the next solve() searches
 /// from scratch [see LPAStar::restart()]

 void on( const ADS::mod::Rebuilt & e ) noexcept { f_lpa.on( e ); }

 /// forgets the last search [see LPAStar::restart()]

 void restart( void ) { f_lpa.restart(); }

 /// moves the robot to r

 void move_to( const State & r ) {
  const State a = f_r.robot();
  if( a == r )
   return;
  const Cost delta = Cost( f_r.domain().pairwise_heuristic( a , r ) );
  f_r.set_robot( r );
  f_lpa.goal_changed( a , false );
  f_lpa.goal_changed( r , true );
  f_lpa.shift_keys( delta );
  }

 /// the state of the robot

 [[nodiscard]] const State & robot( void ) const { return( f_r.robot() ); }

 private:

 RobotDomain< D > f_r;                             ///< the search space
 LPAStar< RobotDomain< D > , Queue , Observer > f_lpa;  ///< the search

 };  // end( class( DStarLite ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_LPAStar */

/*--------------------------------------------------------------------------*/
/*--------------------------- End File LPAStar.h ---------------------------*/
/*--------------------------------------------------------------------------*/
