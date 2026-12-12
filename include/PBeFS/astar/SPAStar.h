/*--------------------------------------------------------------------------*/
/*----------------------------- File SPAStar.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template SPAStar, Simple Parallel A*: all the
 * workers share one OPEN and one CLOSED list.
 *
 * The search follows Algorithm 2 of Fukunaga et al. (2017), with the
 * notation of the page "Best-first search and A*" of the documentation; the
 * lock \f$ L \f$ protects OPEN and the counter busy of the workers that are
 * expanding, the fields of the nodes that change are protected by the
 * locks of CLOSED [see ConcurrentClosed.h], and the incumbent \f$ z \f$ is
 * atomic:
 *
 * \code{.unparsed}
 *  1  procedure SPA*(s₀, p)
 *  2     CLOSED ← {s₀}, with g(s₀) ← 0;  OPEN ← {(f(s₀), g(s₀), s₀)}
 *  3     z ← ∞;  busy ← 0;  done ← false
 *  4     in parallel, on each worker i = 0, ..., p − 1 do
 *  5        while not done do
 *  6           lock L
 *  7           if OPEN has an entry of f < z then
 *  8              (f, g, u) ← the first entry of OPEN, removed
 *  9              busy ← busy + 1
 * 10           else if busy = 0 then done ← true
 * 11           unlock L
 * 12           if no entry was removed then wait a little;  continue
 * 13           F ← ∅;  lock u
 * 14           if u is closed or g ≠ g(u) then u is not expanded  ▷ stale
 * 15           else close u
 * 16           unlock u
 * 17           if u is expanded and u is a goal then
 * 18              z ← min(z, g(u)), recording u if g(u) < z
 * 19           else if u is expanded then
 * 20              for each successor v of u with g(u) + c(u,v) + h(v) < z do
 * 21                 g' ← g(u) + c(u, v);  lock v
 * 22                 if v ∉ CLOSED or g' < g(v) then
 * 23                    g(v) ← g';  parent(v) ← u;  v is not closed
 * 24                    F ← F ∪ {(g' + h(v), g', v)}
 * 25                 unlock v
 * 26           lock L;  push the entries of F in OPEN;  busy ← busy − 1
 * 27           unlock L
 * 28     return the path to the goal of cost z, if z < ∞
 * \endcode
 *
 * The expansion at lines 20 to 25 runs without the lock of OPEN, and
 * therefore \f$ p \f$ nodes are expanded at once, some of them before the
 * node that would give them a cheaper path; this is why a node may be
 * reopened at lines 22 and 23 also with a consistent heuristic. The test at
 * line 10 is exact, since OPEN and busy are read under the same lock and a
 * worker lowers busy only after having pushed its successors (line 26):
 * OPEN without a node of \f$ f < z \f$ and no worker busy mean that no node
 * of \f$ f < z \f$ exists anywhere, which is the condition of the page
 * "Parallel A*" for an optimal \f$ z \f$.
 *
 * The weight, the duplicate dropping and the anytime search change the
 * tests of lines 7, 14 (a node pruned by \f$ z \f$ is not expanded), 20
 * and 22 as in HDAStar, whose rules make the bound independent of the
 * order of the expansions [see HDAStar.h and Weight.h].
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

#ifndef __PBeFS_SPAStar
 #define __PBeFS_SPAStar
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <atomic>

#include <memory>

#include <mutex>

#include <type_traits>

#include <vector>

#include "PBeFS/astar/ConcurrentClosed.h"

#include "PBeFS/astar/HDAStar.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS SPAStar ------------------------------*/
/*--------------------------------------------------------------------------*/
/// Simple Parallel A*: one OPEN and one CLOSED list shared by the workers
/** This is Algorithm 2 of Fukunaga et al. (2017), due to Irani and Shih
 * (1986): each worker takes the best node from the shared OPEN list,
 * expands it, and puts the successors back; the incumbent prunes the nodes
 * with f not smaller, and the search ends when OPEN has no node with f
 * smaller than the incumbent and no worker is expanding. A node may be
 * expanded before its g is optimal, and then re-expanded, as with most
 * parallel A* variants.
 *
 * OPEN is protected by one lock. CLOSED is the ConcurrentClosed of the
 * data structures chosen [see ConcurrentClosed.h]: with those of ADS a
 * lock-free set of the nodes, whose fields that change are protected by
 * 256 locks chosen by the address of the node, taken at line 21 only when
 * \f$ v \f$ is in CLOSED and \f$ g' \f$ is smaller than its g read without
 * the lock; with the others 256 shards, each with its own lock, which
 * also protects the nodes of its states. The stale test of an entry popped
 * from OPEN is done under the lock of its node. The expansion itself runs
 * with no lock held. The survey reports that, when the expansions are as
 * fast as on the sliding-tile puzzle, the lock of OPEN makes SPA* slower
 * than A*; it pays when the expansions are slow. Observer is called at the
 * events of the search [see SearchObserver.h], those of OPEN under its
 * lock, the root being pushed by the worker 0. */

template< Domain D , ADS::WorkerExecutor Executor = ADS::ThreadPool ,
          class Open = std::conditional_t<
           std::is_integral_v< cost_t< D > > ,
           BucketOpenList< Node< state_t< D > , cost_t< D > > > ,
           HeapOpenList< Node< state_t< D > , cost_t< D > > > > ,
          class Observer = NullObserver >
class SPAStar {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using State = state_t< D >;                       ///< the state type
 using Cost = cost_t< D >;                         ///< the cost type
 using NodeT = Node< State , Cost >;               ///< the node type
 using SolutionT = Solution< State , Cost >;       ///< the solution type

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the Domain (which must outlive the SPAStar)

 explicit SPAStar( const D & domain , const ParallelOptions & options = {} )
  : f_domain( domain ) , f_options( options ) , f_w( domain , options ) {
  f_options.normalize();
  }

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the Executor that runs the workers, which must outlive the
 /// searches; without it, each search builds one of as many threads as
 /// there are workers

 void set_executor( Executor & ex ) noexcept { f_ex = &ex; }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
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
 /// searches the Domain, returning the Solution

 [[nodiscard]] SolutionT solve( void ) const
 {
  const unsigned p = f_options.threads;
  Stopwatch clock;
  Observer & obs = f_obs.get( "SPAStar" );
  obs.on_start( p );
  Shared sh( f_domain , clock );
  std::vector< std::unique_ptr< Worker > > w( p );
  for( unsigned i = 0 ; i < p ; ++i )
   w[ i ] = std::make_unique< Worker >( *this , sh , i , obs );

  {  // the root, inserted by the first worker before the start
   const State s0 = f_domain.initial_state();
   sh.h0 = Cost( f_domain.heuristic( s0 ) );
   NodeT * root = w[ 0 ]->update( s0 , Cost( 0 ) , sh.h0 , nullptr , no_op );
   sh.open.push( root , Cost( 0 ) , f_w.key( Cost( 0 ) , sh.h0 ) );
   obs.on_open_push( 0 , sh.open.size() );
   }

  if( f_w.unit() )               // the weight 1 known at compile time
   run_workers( f_ex , p , [ & ]( unsigned i ) {
    w[ i ]->run( UnitWeight< Cost >( f_w.tolerance() ) );
    } );
  else
   run_workers( f_ex , p , [ & ]( unsigned i ) { w[ i ]->run( f_w ); } );

  SolutionT sol;
  SearchStats & st = sol.stats;
  for( auto & x : w ) {
   st.expanded += x->f_st.expanded;
   st.reexpanded += x->f_st.reexpanded;
   st.generated += x->f_st.generated;
   st.duplicates += x->f_st.duplicates;
   st.stored += x->f_local.stored();
   st.expanded_by.push_back( x->f_st.expanded );
   st.stored_by.push_back( x->f_local.stored() );
   }
  sol.improvements = std::move( sh.improvements );
  finish_solution( sol , sh.goal , sh.limit_hit.load() , sh.h0 ,
                   f_w , f_domain );
  if( sol.status == Status::node_limit )   // or the time, or the flag
   sol.status = sh.limit_status.load();
  st.seconds = clock.seconds();
  obs.on_finish();
  return( sol );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 using Lock = typename Executor::lock_type;

 using Closed = ConcurrentClosed< D , Lock >;      ///< the CLOSED list

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the data shared by the workers

 struct Shared {
  Shared( const D & d , const Stopwatch & c ) : closed( d ) , clock( c ) {}
  alignas( cache_line ) Lock open_lock;         // protects open and busy
  Open open;                                    // the OPEN list
  unsigned busy = 0;                            // workers expanding
  Closed closed;                                // the CLOSED list
  alignas( cache_line ) std::atomic< Cost > incumbent{
                                                   infinite_cost< Cost >() };
  std::atomic< bool > done{ false };
  std::atomic< bool > limit_hit{ false };
  std::atomic< Status > limit_status{ Status::node_limit };  // which one
  std::mutex goal_mutex;                        // protects goal
  NodeT * goal = nullptr;                       // the best goal found
  // the incumbents of an anytime search, under goal_mutex
  std::vector< typename SolutionT::Improvement > improvements;
  const Stopwatch & clock;                      // started at the start
  Cost h0{};                                    // the h of the root
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // a worker: its pool of nodes and its counters

 struct alignas( cache_line ) Worker {

  Worker( const SPAStar & a , Shared & s , unsigned i , Observer & o )
   : f_a( a ) , f_sh( s ) , f_obs( o ) , f_id( i ) {}

  // the main loop
  template< class W >
  void run( const W & w ) {
   ADS::Backoff backoff;
   std::vector< OpenEntry< NodeT > > fresh;
   while( ! f_sh.done.load( std::memory_order_acquire ) ) {
    OpenEntry< NodeT > e{ nullptr , Cost( 0 ) };
    {
     std::lock_guard< Lock > guard( f_sh.open_lock );
     if( ! f_sh.open.empty() && w.live( f_sh.open.top_f() ,
                                              f_sh.incumbent.load() ) ) {
      e = f_sh.open.pop();
      f_obs.on_open_pop( f_id , f_sh.open.size() );
      ++f_sh.busy;
      }
     else
      if( f_sh.busy == 0 ) {
       f_sh.done.store( true , std::memory_order_release );
       break;
       }
     }
    if( ! e.node ) {
     backoff.pause();
     continue;
     }
    backoff.reset();
    fresh.clear();
    expand( w , e , fresh );
    std::lock_guard< Lock > guard( f_sh.open_lock );
    for( const auto & x : fresh ) {
     f_sh.open.push( x.node , x.g , w.key( x.g , x.node->h ) );
     f_obs.on_open_push( f_id , f_sh.open.size() );
     }
    --f_sh.busy;
    }
   }

  // expands the node of e unless the entry is stale; the nodes to put in
  // OPEN, with the g they had under their lock, are appended to fresh
  template< class W >
  void expand( const W & w , const OpenEntry< NodeT > & e ,
               std::vector< OpenEntry< NodeT > > & fresh ) {
   NodeT * n = e.node;
   State s;
   Cost g , h;
   std::uint8_t op;
   {
    std::lock_guard< Lock > guard( f_sh.closed.lock( n ) );
    if( e.stale() || w.prunes( e.g , n->h , f_sh.incumbent.load(
                                               std::memory_order_relaxed ) ) )
     return;
    n->closed = true;
    if( n->expanded )
     ++f_st.reexpanded;
    n->expanded = true;
    s = n->state;
    g = n->g;
    h = n->h;
    op = n->op;
    }
   ++f_st.expanded;
   f_obs.on_expand( f_id , s , g , h , w.key( g , h ) );

   if( f_a.f_domain.is_goal( s ) ) {
    std::lock_guard< std::mutex > guard( f_sh.goal_mutex );
    if( g < f_sh.incumbent.load() ) {
     f_obs.on_solution( f_id , g );
     f_sh.incumbent.store( g );
     f_sh.goal = n;
     if( f_a.f_w.anytime() )
      f_sh.improvements.push_back( { g , f_sh.h0 , f_st.expanded ,
                                     f_sh.clock.seconds() } );
     }
    return;
    }

   // the successors first, but the parent [see OperatorDomain], with the
   // places of CLOSED that their updates read prefetched, so that the
   // misses of all of them overlap
   f_succ.clear();
   if constexpr( observes< Observer > )    // the parent, which the lambda
    v_parent = n;                          // reads so as not to capture n
   for_each_child( f_a.f_domain , s , h , op , WorkerIndex{ f_id } ,
                   [ & ]( const State & t , Cost c , Cost ht ,
                          std::uint8_t ot ) {
    ++f_st.generated;
    const Cost gt = g + c;
    if constexpr( observes< Observer > )
     f_obs.on_generate( f_id , t , & v_parent->state , gt , ht );
    if( w.prunes( gt , ht , f_sh.incumbent.load(
                                           std::memory_order_relaxed ) ) )
     return;
    const std::uint64_t hash = f_a.f_domain.hash( t );
    f_sh.closed.prefetch( hash );
    f_succ.push_back( { t , gt , ht , hash , ot } );
    } );
   for( const auto & v : f_succ )
    if( NodeT * x = f_sh.closed.update( v.state , v.hash , v.g , v.h , n ,
                                        v.op , f_local , f_st.duplicates ,
                                        w ) )
     fresh.push_back( OpenEntry< NodeT >{ x , v.g } );
    else
     f_obs.on_duplicate( f_id , v.state , v.g );

   if( f_budget.exhausted( f_local.stored() ) ) {
    f_sh.limit_status.store( f_budget.status() );
    f_sh.limit_hit.store( true );
    f_sh.done.store( true , std::memory_order_release );
    }
   }

  // records the path to t of cost g through parent and op; returns the
  // node of t if it has to go into OPEN, nullptr if it is a duplicate
  NodeT * update( const State & t , Cost g , Cost h , NodeT * parent ,
                  std::uint8_t op ) {
   return( f_sh.closed.update( t , f_a.f_domain.hash( t ) , g , h ,
                               parent , op , f_local , f_st.duplicates ,
                               f_a.f_w ) );
   }

  const SPAStar & f_a;                          // the search
  Shared & f_sh;                                // the shared data
  typename Closed::Local f_local;               // the nodes it allocated
  std::vector< typename Closed::Successor > f_succ;  // of the expansion
  SearchStats f_st;                             // its counters
  [[no_unique_address]] observer_ref< Observer > f_obs;  // the observer
  unsigned f_id;                                // the index of the worker
  const NodeT * v_parent = nullptr;             // the node expanded
  detail::SearchBudget f_budget{ f_a.f_options , f_a.f_stop ,
                                 f_sh.clock };  // its limits
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const D & f_domain;                                   ///< the Domain
 ParallelOptions f_options;                            ///< the options
 Weight< Cost > f_w;                                   ///< the weight
 Executor * f_ex = nullptr;                            ///< given, or nullptr
 [[no_unique_address]] ObserverSlot< Observer > f_obs;  ///< the observer
 const std::atomic< bool > * f_stop = nullptr;         ///< the stop, if any

 };  // end( class( SPAStar ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_SPAStar */

/*--------------------------------------------------------------------------*/
/*--------------------------- End File SPAStar.h ---------------------------*/
/*--------------------------------------------------------------------------*/
