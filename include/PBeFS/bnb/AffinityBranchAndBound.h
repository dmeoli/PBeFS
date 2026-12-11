/*--------------------------------------------------------------------------*/
/*--------------------- File AffinityBranchAndBound.h ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for AffinityBranchAndBound, the parallel Branch-and-Bound
 * (B&B) whose workers keep the nodes close to the best of their own part of
 * the tree in a small queue of their own and hand the others to a pool
 * shared by all, so that a worker goes on near the node it evaluated last
 * (which matters when moving its evaluator between distant nodes costs) as
 * long as the best nodes of the pool are not better than its own by more
 * than a window. The problem, the options and the Solution are those of
 * BranchAndBound.h and ParallelBranchAndBound.h, and the design is
 * discussed in docs/branch-and-bound.md.
 *
 * The search is the following, with the notation of the page "Parallel
 * branch-and-bound" of the documentation, the procedures of the sequential
 * search [see BranchAndBound.h], DIVE of the parallel ones [see
 * ParallelBranchAndBound.h] and the window \f$ w \f$ and the move cost
 * \f$ d \f$ of the selection by locality [see BBLocalOptions]; each worker
 * \f$ i \f$ has a local queue \f$ L_i \f$ of at most \f$ c \f$ nodes (the
 * batch of the options) and its last node \f$ \ell_i \f$, and the pool
 * \f$ Q \f$ is under the lock of the search:
 *
 * \code{.unparsed}
 *  1  procedure AFFINITY(R)
 *  2     Q ← R
 *  3     in parallel, on each worker i = 0, ..., p − 1 do
 *  4        d ← nil
 *  5        loop
 *  6           if d ≠ nil and its bound is at most b + w, b as at line 14,
 *                 then n ← d
 *  7           else move d, if any, to Q;  n ← NEXT(i)
 *                 if n = nil then return
 *  8           if a limit is reached then n is a leaf (open); stop; return
 *  9           K ← PROCESS(n);  ℓ_i ← n;  d ← DIVE(K)
 * 10           put the nodes of K but d in L_i
 * 11           b ← min(the least bound of L_i, the least bound of Q)
 * 12           move to Q the nodes of L_i of bound above b + w, the
 *                 farthest from ℓ_i beyond the first c, and the farthest
 *                 half of L_i if a worker waits and Q = ∅
 * 13  procedure NEXT(i)
 * 14     b ← min(the least bound of L_i, the least bound of Q)
 * 15     if L_i holds a node of bound at most b + w then
 * 16        return the one of least d(ℓ_i, ·) among them, removed
 * 17     if Q ≠ ∅ then return the one of least d(ℓ_i, ·) among the first
 *              of Q of bound at most b + w, removed
 * 18     wait for Q ≠ ∅, or for the end (Q = ∅ and every L_j = ∅)
 * \endcode
 *
 * A worker evaluates therefore a node within \f$ w \f$ of the least bound
 * of the nodes it can see, i.e., of its own and of those of the pool, the
 * dive included, which with \f$ w = 0 \f$ it takes only if no node it
 * sees has a lower bound, and a node of another worker is out of its sight
 * only if it is within \f$ w \f$ of the best of that worker, which
 * evaluates it before any other of its own; with \f$ w = 0 \f$ and
 * without the selection by locality the search is the shared queue in
 * which each worker keeps the ties of its best bound. The pool gives the
 * best nodes to the idle workers, which the work stealing reaches only by
 * the randomness of its victims, and the search ends, as the shared one
 * does, when the pool is empty and no worker holds a node, which a counter
 * under the lock tells. The incumbent is shared; the counter sent of the
 * statistics holds the nodes moved to the pool.
 *
 * The pool is by default the MultiQueue of ADS [see
 * MultiQueueBranchAndBound.h], of \f$ 2 p \f$ queues each under its own
 * lock (one exact queue for \f$ p = 1 \f$), so that no lock is taken by
 * all the workers; then \f$ Q \f$ at lines 11, 14 and 17 is relaxed: the
 * least bound of \f$ Q \f$ is the least of the minima of its queues, read
 * with no lock once in \f$ s \f$ evaluations (\f$ s \f$ the stickiness
 * of ParallelParams) and lowered by the pushes of the worker in between,
 * and line 17 pops the better of the first nodes of two queues, with no
 * selection by locality in the pool (the local queue keeps it), and puts
 * the node back if the best local node is as good. The end is told by an
 * atomic counter of the nodes in the pool or held by a worker, as in the
 * MultiQueue search, which a worker changes once per node evaluated (by
 * the children it keeps less the node) and whose decrements it may keep
 * back [see PendingShare]; the half of line 12 goes to the pool when a
 * worker waits and the pool looks empty. The pool under the lock of the
 * search is kept for the values or the nodes that the MultiQueue does not
 * take [see MultiQueueValue], for a feed, for on_bound, whose bounds read
 * the pool and the nodes of the workers at one instant, and with
 * BasicParallelBBOptions::locked_pool.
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

#ifndef __PBeFS_AffinityBranchAndBound
 #define __PBeFS_AffinityBranchAndBound
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <chrono>

#include <concepts>

#include <cstdint>

#include <exception>

#include <memory>

#include <mutex>

#include <optional>

#include <ranges>

#include <utility>

#include <vector>

#include "PBeFS/bnb/MultiQueueBranchAndBound.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

namespace detail {

/// the MultiQueue of ADS that holds the pool of AffinityBranchAndBound, of
/// the entries E with the keys V, and the handle of a worker on it; int for
/// both when the values or the entries do not fit it [see MultiQueueValue]
template< bool B , class V , class E >
struct bb_affinity_mq {
 using type = int;
 using handle = int;
 };

template< class V , class E >
struct bb_affinity_mq< true , V , E > {
 using type = ADS::MultiQueue< V , E >;
 using handle = typename type::Handle;
 };

}  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS AffinityBranchAndBound ----------------------*/
/*--------------------------------------------------------------------------*/
/// the parallel B&B with a local queue per worker and a shared pool
/** Each worker keeps at most batch of the children it generates, those
 * whose bound is within the window \f$ w \f$ of the selection by locality
 * [see BBLocalOptions] from the least bound it sees, and hands the others
 * to the pool, from which a worker takes a node when it has none within
 * the window; among the nodes within the window a worker takes the one of
 * least move cost from the last node it evaluated, if
 * BBLocalOptions::select, and the one of least bound (the last pushed on
 * ties) otherwise. A worker that waits makes the others hand half of their
 * nodes, the farthest from their last ones, to the pool. The selection is
 * best-first (with depth-first or plunging, the child of the dive, chosen
 * with the least bound the worker sees, is evaluated next if it is within
 * the window, and goes to the pool otherwise), the incumbent is shared,
 * and the search ends when the pool is empty and no worker holds a node;
 * with a BBFeed [see set_feed()] it also takes the nodes that the caller
 * hands to it while it runs, and it does not end before the feed is
 * closed. Observer is called at the events of the search [see
 * SearchObserver.h], OPEN being the pool (the local queues of the workers
 * are not seen), the starting nodes being pushed by the worker 0. With
 * BasicBBOptions::lazy_children and a lazy evaluator, the local queues and
 * the pool hold, for each node branched, only its next child that
 * survives, with the node and its cursor [see BranchAndBoundSearch]: a
 * child handed to the pool takes the cursor on its siblings with it, and
 * the dive is not used. The pool is the MultiQueue of ADS unless
 * BasicParallelBBOptions::locked_pool, a feed or on_bound asks for the
 * pool under one lock [see the pseudocode above]. */

template< BranchAndBound P , ADS::WorkerExecutor Executor = ADS::ThreadPool ,
          class Observer = NullObserver >
class AffinityBranchAndBound {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using Node = typename P::node_type;            ///< the node type
 using Value = bb_value_t< P >;                 ///< the value type
 using Options = BasicParallelBBOptions< Value >; ///< the options
 using Leaf = BBLeaf< Node , Value >;           ///< the leaf type
 using SolutionT = BBSolution< Node , Value >;  ///< the solution type
 using Feed = BBFeed< Node , Value >;           ///< the feed type

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the problem (which must outlive the search)

 explicit AffinityBranchAndBound( const P & problem ,
                                  const Options & options = {} )
  : f_p( problem ) , f_options( options ) {
  f_options.normalize();
  }

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the Executor that runs the workers, which must outlive the
 /// searches; without it, each search builds one of as many threads as
 /// there are workers

 void set_executor( Executor & ex ) noexcept { f_ex = &ex; }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the feed whose nodes the searches take while they run, nullptr
 /// for none [see BBFeed and BranchAndBoundSearch::set_feed()]

 void set_feed( Feed * feed ) noexcept { f_feed = feed; }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the observer of the searches, which must outlive them

 void set_observer( Observer & o ) noexcept { f_obs.set( o ); }

/*-------------------------------- SOLVING ---------------------------------*/
 /// searches the tree from the root, or from the nodes of the feed if one
 /// is set, returning the Solution

 [[nodiscard]] SolutionT solve( void ) const {
  if( f_feed )
   return( run( std::vector< Leaf >() ) );
  return( run( std::nullopt ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// searches the subtrees of the given nodes, returning the Solution [see
 /// BranchAndBoundSearch::solve()]

 [[nodiscard]] SolutionT solve( std::vector< Leaf > seeds ) const {
  return( run( std::move( seeds ) ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 using Lock = typename Executor::lock_type;
 using Item = typename BBQueue< Node , Value >::Item;

 // the evaluator of a worker, the cursor on the children it makes, a node
 // branched with lazy_children and an open node of the pool of the lazy
 // children [see detail::BBLazyParent and detail::BBLazyItem]
 using W = decltype( detail::bb_worker( std::declval< const P & >() ,
                                        0u ) );
 using Cursor = decltype( detail::bb_children< P >(
                           std::declval< W & >() ,
                           std::declval< const Node & >() ) );
 using Parent = detail::BBLazyParent< Node , Value , Cursor >;
 using Lazy = detail::BBLazyItem< Node , Value , Cursor >;

 // a node of a local queue: the node, its bound, its depth, its trail and
 // the order of its push; with lazy_children, also its own bound and its
 // parent, if any, whose children after it are not built yet and are
 // covered by bound
 struct Entry {
  Node node;
  Value bound;
  unsigned depth;
  BBTrailPtr t;
  std::uint64_t seq;
  Value own{};
  std::unique_ptr< Parent > parent{};
  // the own bound: own with a parent, bound otherwise
  [[nodiscard]] Value mine( void ) const { return( parent ? own : bound ); }
  };

 // the pool on the MultiQueue of ADS, of the entries keyed by their bounds,
 // when the values and the entries fit it, and the handle of a worker
 static constexpr bool c_mq = MultiQueueValue< Value > &&
                              std::default_initializable< Entry >;
 using Mq = typename detail::bb_affinity_mq< c_mq , Value , Entry >::type;
 using Handle = typename detail::bb_affinity_mq< c_mq , Value ,
                                                 Entry >::handle;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // true if the pool is the MultiQueue: not asked to be locked, with no feed
 // and no on_bound, and the values and the entries fit it

 [[nodiscard]] bool pool_mq( void ) const {
  if constexpr( c_mq )
   return( ( ! f_options.locked_pool ) && ( ! f_feed ) &&
           ( ! f_options.on_bound ) );
  else
   return( false );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 SolutionT run( std::optional< std::vector< Leaf > > seeds ) const
 {
  const Value inf = BBValueTraits< Value >::infinity();
  const unsigned p = f_options.threads;
  Stopwatch clock;
  Observer & obs = f_obs.get( "AffinityBranchAndBound" );
  obs.on_start( p );
  const Value start = f_options.incumbent ?
                      detail::bb_signed< P >( *f_options.incumbent ) : inf;
  Shared sh( start , p , f_feed , f_options.ties_by_depth ,
             detail::bb_lazy< P , W >( f_options ) );
  const bool track = f_options.locality.select || f_options.locality.count;
  std::optional< Handle > hd;          // the handle of the starts
  if constexpr( c_mq )
   if( pool_mq() ) {   // one exact queue for one worker
    sh.mq = std::make_unique< Mq >( p > 1 ? 2 * std::size_t( p ) : 1 ,
                                    f_options.stickiness , f_options.seed );
    hd.emplace( sh.mq->handle() );
    }
  std::size_t starts = 0;
  for( auto & l : detail::bb_starts( f_p , std::move( seeds ) ) ) {
   BBTrailPtr t = track ? bb_trail( nullptr , l.depth ) : nullptr;
   ++starts;
   if constexpr( c_mq )
    if( hd ) {
     const Value b = l.bound;
     hd->push( b , Entry{ std::move( l.node ) , b , l.depth , std::move( t ) ,
                          0 } );
     obs.on_open_push( 0 , starts );
     continue;
     }
   sh.push( std::move( l.node ) , l.bound , l.depth , std::move( t ) );
   obs.on_open_push( 0 , sh.size() );
   }
  sh.sync();
  sh.alive.store( starts );
  sh.max_open = sh.mq ? starts : sh.size();

  std::vector< std::unique_ptr< Worker > > w( p );
  for( unsigned i = 0 ; i < p ; ++i )
   w[ i ] = std::make_unique< Worker >( *this , sh , i , clock , obs );
  std::exception_ptr error;
  std::mutex error_m;
  run_workers( f_ex , p , [ & ]( unsigned i ) {
   try {
    w[ i ]->run();
    }
   catch( ... ) {
    std::lock_guard< std::mutex > guard( error_m );
    if( ! error )
     error = std::current_exception();
    sh.done.store( true , std::memory_order_release );
    }
   } );
  auto abort = detail::bb_abort_of< Node >( error );

  // the nodes left open by a limit bound the optimum too, and so do those
  // of the feed (pruned with the rest if the search is over)
  SolutionT sol;
  detail::BBFrontier< Node , Value > fr( f_options );
  const BBLeafKind kind = sh.limit.load() ? BBLeafKind::open
                                          : BBLeafKind::pruned;
  const auto cinc = [ & ] { return( sh.inc.value() ); };
  const auto none = []( Value , const Node & ) { return( false ); };
  fr.add( sh.q , BBLeafKind::open );
  detail::bb_lazy_drop< P >( sh.lq , BBLeafKind::open , cinc , none ,
                             f_options , sol.stats , fr , obs , 0 );
  if constexpr( c_mq )
   if( sh.mq ) {
    auto h = sh.mq->handle();
    for( auto e = h.tryPop() ; e ; e = h.tryPop() )
     detail::bb_lazy_drop< P >( std::move( e->item.node ) , e->item.mine() ,
                                e->item.bound , e->item.depth ,
                                e->item.parent.get() , BBLeafKind::open ,
                                cinc , none , f_options , sol.stats , fr ,
                                obs , 0 );
    }
  for( auto & x : w ) {
   sol.stats.add( x->f_st );
   fr.merge( std::move( x->f_fr ) );
   for( Entry & e : x->v_local )
    detail::bb_lazy_drop< P >( std::move( e.node ) , e.mine() , e.bound ,
                               e.depth , e.parent.get() , BBLeafKind::open ,
                               cinc , none , f_options , sol.stats , fr , obs ,
                               0 );
   if( x->f_dive )
    fr.add( std::move( x->f_dive->node ) , x->f_dive->bound ,
            x->f_dive->depth , BBLeafKind::open );
   }
  if( f_feed ) {
   const auto r = f_feed->take( [ & ]( auto && x ) {
    fr.add( std::move( x.node ) , detail::bb_signed< P >( x.bound ) ,
            x.depth , kind );
    } );
   if( ! r.first )
    fr.note( r.second ? detail::bb_signed< P >( *r.second ) : - inf ,
             kind );
   }
  sol.stats.max_open = std::max( sol.stats.max_open , sh.max_open );
  fr.low = std::max( fr.low , sh.sb.load() );
  detail::bb_finish< P >( sol , sh.inc , fr , sh.limit.load() ,
                          sh.time.load() , f_options , std::move( abort ) );
  if( sol.bound_proven() )
   sh.rep.template offer< P >( detail::bb_signed< P >( sol.bound ) ,
                               f_options.on_bound );
  sol.stats.seconds = clock.seconds();
  obs.on_finish();
  return( sol );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the data shared by the workers

 struct Shared {

  Shared( Value z , unsigned p , Feed * f , bool deep , bool l )
   : inc( z ) , lazy( l ) , q( Selection::best_first , deep ) ,
     lq( Selection::best_first , deep ) ,
     held( p , BBValueTraits< Value >::infinity() ) , feed( f ) ,
     open_feed( f != nullptr ) {}

  // under the lock: pushes the starting node n, of bound b, in lq with
  // lazy_children
  void push( Node && n , Value b , unsigned d , BBTrailPtr t ) {
   if( lazy )
    lq.push( Lazy{ std::move( n ) , b , nullptr } , b , d , b ,
             std::move( t ) );
   else
    q.push( std::move( n ) , b , d , b , std::move( t ) );
   }

  // under the lock: pushes the entry e of a worker, with lazy_children a
  // child (with its parent, if any) in the place among the ties that it
  // has in the local queue, which the places of its parent were reserved
  // in lq for
  void push( Entry && e ) {
   if( lazy ) {
    const Value own = e.mine();
    const std::uint64_t seq = e.seq;
    lq.push( Lazy{ std::move( e.node ) , own , std::move( e.parent ) } ,
             e.bound , e.depth , own , std::move( e.t ) , seq );
    }
   else
    q.push( std::move( e.node ) , e.bound , e.depth , e.bound ,
            std::move( e.t ) );
   }

  // under the lock: whether the pool is empty, its size and its least
  // bound
  [[nodiscard]] bool empty( void ) const { return( q.empty() &&
                                                   lq.empty() ); }
  [[nodiscard]] std::size_t size( void ) const {
   return( q.size() + lq.size() );
   }
  [[nodiscard]] Value least( void ) const {
   return( std::min( q.best_bound() , lq.best_bound() ) );
   }

  // under the lock: the size and the least bound of the pool, read
  // without it, the latter only when the values are atomic with no lock
  void sync( void ) {
   open.store( size() );
   if constexpr( c_atomic )
    best.store( least() , std::memory_order_relaxed );
   }

  // the least bound of the pool, read without the lock if possible
  Value best_bound( void ) {
   if constexpr( c_atomic )
    return( best.load( std::memory_order_relaxed ) );
   else {
    std::lock_guard< Lock > guard( lock );
    return( least() );
    }
   }

  // under the lock: the nodes of the feed moved to the pool
  void absorb( bool track ) {
   const auto r = feed->take( [ & ]( auto && x ) {
    push( std::move( x.node ) , detail::bb_signed< P >( x.bound ) , x.depth ,
          track ? bb_trail( nullptr , x.depth ) : nullptr );
    } );
   open_feed = open_feed && ! r.first;
   pend = r.second ? detail::bb_signed< P >( *r.second )
                   : - BBValueTraits< Value >::infinity();
   max_open = std::max( max_open , size() );
   sync();
   }

  static constexpr bool c_atomic = detail::bb_lock_free< Value >::value;

  BBIncumbent< Node , Value > inc;             // the incumbent
  std::unique_ptr< Mq > mq;                    // the pool, if a MultiQueue
  const bool lazy;                             // with lazy_children
  alignas( cache_line ) Lock lock;              // protects q to pend
  BBQueue< Node , Value > q;                   // the pool
  // with lazy_children, the pool instead, its nodes pushed with a bound
  // that covers the children after them [see detail::BBLazyItem]
  BBQueue< Lazy , Value > lq;
  std::size_t max_open = 0;                    // the most nodes of q
  // for on_bound, by worker, a bound of the nodes it holds and of its
  // leaves (+infinity if none)
  std::vector< Value > held;
  Feed * feed;                                 // the feed, if any
  bool open_feed;                              // it may give more nodes
  Value pend = - BBValueTraits< Value >::infinity();   // ... their bound
  detail::BBBoundReport< Value > rep;          // the bounds of on_bound
  alignas( cache_line ) std::conditional_t< c_atomic ,
                         std::atomic< Value > , Value > best{
                          BBValueTraits< Value >::infinity() };
  alignas( cache_line ) std::atomic< std::size_t > open{ 0 };   // q.size()
  alignas( cache_line ) std::atomic< unsigned > busy{ 0 };  // holding nodes
  alignas( cache_line ) std::atomic< unsigned > idle{ 0 };  // waiting
  alignas( cache_line ) std::atomic< std::uint64_t > evaluated{ 0 };
  alignas( cache_line ) std::atomic< bool > done{ false };
  std::atomic< bool > limit{ false };          // stopped by a limit
  std::atomic< bool > time{ false };           // ... the time limit
  // with the MultiQueue, the entries in the pool or held by a worker, at
  // least [see PendingShare]
  alignas( cache_line ) std::atomic< std::size_t > alive{ 0 };
  // the shared bound, the greatest read (in the minimization)
  struct SB {
   std::mutex m;
   Value v = - BBValueTraits< Value >::infinity();
   Value load( void ) {
    std::lock_guard< std::mutex > guard( m );
    return( v );
    }
   void raise( Value x ) {
    std::lock_guard< std::mutex > guard( m );
    v = std::max( v , x );
    }
   } sb;
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // a worker

 struct alignas( cache_line ) Worker {

  Worker( const AffinityBranchAndBound & a , Shared & s , unsigned i ,
          const Stopwatch & c , Observer & obs )
   : f_a( a ) , f_sh( s ) , f_id( i ) , f_clock( c ) ,
     f_fr( a.f_options ) ,
     f_track( a.f_options.locality.select || a.f_options.locality.count ) ,
     f_cap( std::max( a.f_options.batch , std::size_t( 1 ) ) ) ,
     f_m( s.alive , a.f_options.pending_batch ) , f_obs( obs ) {
   if constexpr( c_mq )
    if( s.mq )
     f_hd.emplace( s.mq->handle() );
   }

  // the main loop
  void run( void ) {
   auto w = detail::bb_worker( f_a.f_p , f_id );
   f_w = &w;
   const auto & o = f_a.f_options;
   const auto inc = [ & ] { return( f_sh.inc.value() ); };
   const auto improve = [ & ]( Value v , const Node & n ) {
    return( f_sh.inc.template improve< P >( v , n , o ) );
    };
   const std::size_t period = std::max( o.bound_period , std::size_t( 1 ) );
   std::uint64_t read = 0;                   // the next reading of on_bound
   // with lazy_children, the child c of bound cb of pa goes to the local
   // queue with pa, with the bound of pa, which covers the children after
   // it, or with prune_level with its own, which does too
   const auto push_next = [ & ]( std::unique_ptr< Parent > & pa ,
                                 Node && c ,
                                 Value cb ) {
    const unsigned d = pa->depth + 1;
    const Value b = detail::bb_lazy_cover( *pa , cb , o.prune_level );
    BBTrailPtr kt = f_track ? bb_trail( pa->trail , d ,
                                        detail::bb_edge_cost( f_a.f_p , c ) )
                            : nullptr;
    const std::uint64_t seq = detail::bb_lazy_seq( *pa );
    auto kept = detail::bb_lazy_kept( pa );
    v_local.push_back( Entry{ std::move( c ) , b , d , std::move( kt ) , seq ,
                              cb , std::move( kept ) } );
    };
   const auto reserve = [ & ]() -> std::uint64_t {   // in the order of
    if( f_sh.mq ) {                                  // the local queue
     const std::uint64_t s0 = f_seq + 1;             // or of the pool
     f_seq += detail::bb_lazy_places;
     return( s0 );
     }
    std::lock_guard< Lock > guard( f_sh.lock );
    return( f_sh.lq.reserve( detail::bb_lazy_places ) );
    };

   for( ;; ) {
    std::optional< Entry > it = next();
    if( ! it )
     return;
    if( stop() ) {                     // the node stays open
     detail::bb_lazy_drop< P >( std::move( it->node ) , it->mine() ,
                                it->bound ,
                                it->depth , it->parent.get() ,
                                BBLeafKind::open , inc , improve , o , f_st ,
                                f_fr , f_obs , f_id );
     return;
     }

    v_kids.clear();
    const auto before = f_st.evaluated;
    const std::size_t held = v_local.size();   // the dive is empty
    if( f_sh.lazy )   // the next child, then the next of its parent
     detail::bb_lazy_process< P >( it->node ,
                                   std::max( it->mine() , it->bound ) ,
                                   it->depth , it->t ,
                                   std::move( it->parent ) , w , inc ,
                                   improve , reserve , push_next , o , f_st ,
                                   f_fr , f_obs , f_id );
    else
     detail::bb_process< P >( it->node , it->bound , it->depth , w , inc ,
                              improve , [ & ]( Node && c , Value b ,
                                               unsigned d ) {
                               v_kids.push_back( Item{ std::move( c ) , b ,
                                                       d } );
                               } , o , f_st , f_fr , f_obs , f_id );
    if( f_st.evaluated != before ) {   // not a node pruned when extracted
     f_sh.evaluated.fetch_add( 1 );
     if( f_track ) {
      f_st.moved += bb_distance( f_last.get() , it->t.get() );
      f_last = it->t;
      }
     }

    refresh();
    const std::size_t k = detail::bb_dive( v_kids ,
                                           std::min( local_best() ,
                                                     pool_best() ) ,
                                           inc() , o );
    for( std::size_t j = 0 ; j < v_kids.size() ; ++j ) {
     // the trail before the node is moved into the entry
     BBTrailPtr kt = f_track ? bb_trail( it->t , v_kids[ j ].depth ,
                                         detail::bb_edge_cost( f_a.f_p ,
                                                       v_kids[ j ].node ) )
                             : nullptr;
     Entry e{ std::move( v_kids[ j ].node ) , v_kids[ j ].bound ,
              v_kids[ j ].depth , std::move( kt ) , ++f_seq };
     if( j == k )
      f_dive.emplace( std::move( e ) );
     else
      v_local.push_back( std::move( e ) );
     }
    // with the MultiQueue, the entries made counted and the one processed
    // dropped, before any of them goes to the pool [see PendingShare]
    if( f_sh.mq )
     f_st.max_open = std::max( f_st.max_open , f_m.change(
                                v_local.size() + ( f_dive ? 1 : 0 ) - held ,
                                1 ) );
    hand( o.on_bound && ( f_st.evaluated >= read ) );
    if( o.on_bound && ( f_st.evaluated >= read ) )
     read = f_st.evaluated + period;
    }
   }

  // the least bound of the local queue, +infinity if empty
  [[nodiscard]] Value local_best( void ) const {
   Value b = BBValueTraits< Value >::infinity();
   for( const Entry & e : v_local )
    b = std::min( b , e.bound );
   return( b );
   }

  // the least bound of the pool: with the MultiQueue, the least of its
  // minima as last read [see refresh()], lowered by the pushes of the
  // worker since
  [[nodiscard]] Value pool_best( void ) {
   return( f_sh.mq ? f_pmin : f_sh.best_bound() );
   }

  // with the MultiQueue, the least of its minima read again once in
  // stickiness evaluations, each read looking at all the queues
  void refresh( void ) {
   if constexpr( c_mq )
    if( f_sh.mq && ( ++f_tick >= f_a.f_options.stickiness ) ) {
     f_tick = 0;
     const std::optional< Value > b = f_sh.mq->minKey();
     f_pmin = b ? *b : BBValueTraits< Value >::infinity();
     }
   }

  // true if the pool looks empty
  [[nodiscard]] bool pool_empty( void ) const {
   if constexpr( c_mq )
    if( f_sh.mq )
     return( ! f_sh.mq->minKey() );
   return( f_sh.open.load( std::memory_order_relaxed ) == 0 );
   }

  // true if the bound b is within the window from base
  [[nodiscard]] bool near( const Value & b , const Value & base ) const {
   return( detail::bb_near( b , base , f_sh.inc.value() ,
                            f_a.f_options.locality ) );
   }

  // the index in the local queue of the node to extract within the window
  // from base, by the move cost or by the bound, v_local.size() if none;
  // the move cost of a node is computed only if its lower bound does not
  // exceed the least found
  [[nodiscard]] std::size_t pick( const Value & base ) {
   const bool select = f_a.f_options.locality.select;
   std::size_t c = v_local.size();
   double dc = 0;
   for( std::size_t j = 0 ; j < v_local.size() ; ++j ) {
    const Entry & e = v_local[ j ];
    if( ! near( e.bound , base ) )
     continue;
    double d = 0;
    if( select ) {
     ++f_st.scanned;
     if( ( c != v_local.size() ) &&
         ( bb_near_bound( f_last.get() , e.t.get() ) > dc ) )
      continue;
     d = bb_distance( f_last.get() , e.t.get() );
     }
    if( ( c == v_local.size() ) || ( d < dc ) ||
        ( ( d == dc ) && before( e , v_local[ c ] ) ) ) {
     c = j;
     dc = d;
     }
    }
   return( c );
   }

  // true if a comes before b in the order of the selection: the least
  // bound, then the deeper (if the ties go by the depth), then the last
  // pushed
  [[nodiscard]] bool before( const Entry & a , const Entry & b ) const {
   if( a.bound != b.bound )
    return( a.bound < b.bound );
   if( f_a.f_options.ties_by_depth && ( a.depth != b.depth ) )
    return( a.depth > b.depth );
   return( a.seq > b.seq );
   }

  // removes and returns the node j of the local queue
  Entry take( std::size_t j ) {
   Entry e = std::move( v_local[ j ] );
   if( j + 1 != v_local.size() )
    v_local[ j ] = std::move( v_local.back() );
   v_local.pop_back();
   return( e );
   }

  // the bound of an extracted node raised to the shared bound
  Entry raise( Entry && e ) {
   if( f_a.f_options.shared_bound ) {
    const Value s = detail::bb_shared_bound< P >( f_a.f_options );
    f_sh.sb.raise( s );
    e.bound = std::max( e.bound , s );
    }
   return( std::move( e ) );
   }

  // hands to the pool the local nodes out of the window, those beyond the
  // first f_cap by move cost, and half of them if a worker waits; leaves
  // the count of the busy workers if none is left, and reads on_bound if
  // report
  void hand( bool report ) {
   const Value inf = BBValueTraits< Value >::infinity();
   const Value lb = local_best();
   const Value base = std::min( lb , pool_best() );
   v_out.clear();
   for( std::size_t j = 0 ; j < v_local.size() ; )
    if( ! near( v_local[ j ].bound , base ) )
     v_out.push_back( take( j ) );
    else
     ++j;
   std::size_t keep = f_cap;
   if( ( f_sh.idle.load( std::memory_order_relaxed ) > 0 ) &&
       ( v_local.size() + ( f_dive ? 1 : 0 ) >= 2 ) && pool_empty() )
    keep = std::min( keep , v_local.size() / 2 );
   if( v_local.size() > keep ) {
    // the farthest from the last node go, the nearest stay, each move
    // cost computed once
    v_far.clear();
    for( std::size_t j = 0 ; j < v_local.size() ; ++j )
     v_far.emplace_back( bb_distance( f_last.get() , v_local[ j ].t.get() ) ,
                         j );
    std::stable_sort( v_far.begin() , v_far.end() ,
                      []( const auto & a , const auto & b ) {
                       return( a.first < b.first );
                       } );
    v_keep.clear();
    for( std::size_t j = 0 ; j < v_far.size() ; ++j )
     if( j < keep )
      v_keep.push_back( std::move( v_local[ v_far[ j ].second ] ) );
     else
      v_out.push_back( std::move( v_local[ v_far[ j ].second ] ) );
    v_local.swap( v_keep );
    v_keep.clear();
    }
   share_out();
   if constexpr( c_mq )
    if( f_sh.mq ) {   // under the lock of one queue, with no report
     if( v_out.empty() )
      return;
     for( const Entry & e : v_out ) {
      f_pmin = std::min( f_pmin , e.bound );
      f_obs.on_open_push( f_id , f_sh.alive.load(
                                  std::memory_order_relaxed ) );
      }
     auto out = v_out | std::views::transform( []( Entry & e ) {
      const Value b = e.bound;
      return( typename Mq::Entry{ b , std::move( e ) } );
      } );
     f_hd->pushAll( out.begin() , out.end() );
     f_st.sent += v_out.size();
     v_out.clear();
     return;
     }
   const bool empty = v_local.empty() && ! f_dive;
   if( v_out.empty() && ! empty && ! report )
    return;
   std::optional< Value > bound;      // read for on_bound
   {
    std::lock_guard< Lock > guard( f_sh.lock );
    for( Entry & e : v_out ) {
     f_sh.push( std::move( e ) );
     f_obs.on_open_push( f_id , f_sh.size() );
     }
    f_st.sent += v_out.size();
    f_sh.max_open = std::max( f_sh.max_open , f_sh.size() );
    f_sh.sync();
    if( empty && f_holding ) {
     f_holding = false;
     f_sh.busy.fetch_sub( 1 );
     }
    if( f_a.f_options.on_bound ) {
     f_sh.held[ f_id ] = std::min( { f_fr.low , local_best() ,
                                     f_dive ? f_dive->bound : inf } );
     if( report ) {
      Value b = f_sh.least();
      for( const Value & h : f_sh.held )
       b = std::min( b , h );
      if( f_sh.open_feed )
       b = std::min( b , f_sh.pend );
      bound = std::max( b , f_sh.sb.load() );
      }
     }
    }
   v_out.clear();
   if( bound )                        // the incumbent read after the rest
    f_sh.rep.template offer< P >( std::min( *bound , f_sh.inc.value() ) ,
                                  f_a.f_options.on_bound );
   }

  // the nodes going to the pool shared by the evaluator [see
  // BBEvaluator]: with lazy_children the parent that goes with its child,
  // else the node itself; none with one worker
  void share_out( void ) {
   if constexpr( detail::bb_shares< W , Node > )
    if( f_a.f_options.threads > 1 )
     for( const Entry & e : v_out )
      detail::bb_share( *f_w , e.parent ? std::as_const( e.parent->node )
                                        : e.node );
   }

  // the next node: the dive if it is within the window, the best local one
  // within the window, or one of the pool; none when the search is over
  std::optional< Entry > next( void ) {
   if( f_dive ) {
    std::optional< Entry > e( std::move( f_dive ) );
    f_dive.reset();
    if( near( e->bound , std::min( local_best() , pool_best() ) ) )
     return( raise( std::move( *e ) ) );
    v_local.push_back( std::move( *e ) );   // out of the window: to the pool
    hand( false );
    }
   if constexpr( c_mq )
    if( f_sh.mq )
     return( next_mq() );
   const auto & o = f_a.f_options;
   ADS::Backoff backoff;
   bool waiting = false;
   const auto leave = [ & ] {
    if( waiting ) {
     f_sh.idle.fetch_sub( 1 );
     waiting = false;
     }
    };
   for( ;; ) {
    if( f_sh.done.load( std::memory_order_acquire ) ) {
     leave();
     return( std::nullopt );
     }
    // the local nodes, dropped if none can improve the incumbent
    const Value lb = local_best();
    if( ( ! v_local.empty() ) &&
        detail::bb_prunable< P >( std::max( lb , f_sh.sb.load() ) ,
                                  f_sh.inc.value() , o ) ) {
     for( Entry & e : v_local )
      f_st.pruned_extracted += detail::bb_lazy_drop< P >(
        std::move( e.node ) , e.mine() , e.bound , e.depth , e.parent.get() ,
        BBLeafKind::pruned , [ & ] { return( f_sh.inc.value() ); } ,
        []( Value , const Node & ) { return( false ); } , o , f_st , f_fr ,
        f_obs , f_id );
     v_local.clear();
     continue;
     }
    if( ! v_local.empty() ) {
     // pick() reads the window again, with the incumbent that another
     // worker may have lowered since near(): no node may be left in it,
     // and then the pool is looked at as if none had been
     const Value base = std::min( lb , f_sh.best_bound() );
     if( near( lb , base ) )
      if( const std::size_t c = pick( base ) ; c < v_local.size() ) {
       leave();
       return( raise( take( c ) ) );
       }
     }
    if( f_sh.feed && f_sh.feed->ready() ) {
     std::lock_guard< Lock > guard( f_sh.lock );
     f_sh.absorb( f_track );
     }
    if( f_sh.open.load() == 0 ) {
     if( ! v_local.empty() ) {        // its own nodes, whatever the bound
      leave();
      return( raise( take( pick( lb ) ) ) );
      }
     if( f_holding ) {
      std::lock_guard< Lock > guard( f_sh.lock );
      f_holding = false;
      f_sh.busy.fetch_sub( 1 );
      }
     if( ! waiting ) {
      f_sh.idle.fetch_add( 1 );
      waiting = true;
      }
     if( f_sh.busy.load() == 0 ) {      // the end, or the feed to wait
      bool feed = false;
      {
       std::lock_guard< Lock > guard( f_sh.lock );
       if( f_sh.feed && f_sh.feed->ready() )
        f_sh.absorb( f_track );
       if( f_sh.empty() && ( f_sh.busy.load() == 0 ) ) {
        if( f_sh.open_feed )
         feed = true;
        else
         f_sh.done.store( true , std::memory_order_release );
        }
       }
      if( feed )
       f_sh.feed->wait( std::chrono::milliseconds( 1 ) );
      continue;
      }
     backoff.pause();
     continue;
     }
    // the selection by locality in the pool only with the lock found free
    std::unique_lock< Lock > guard( f_sh.lock , std::try_to_lock );
    const bool free = guard.owns_lock();
    if( ! free )
     guard.lock();
    if( f_sh.empty() )
     continue;
    Value best = f_sh.least();
    if( f_sh.open_feed )
     best = std::min( best , f_sh.pend );
    if( detail::bb_prunable< P >( std::max( best , f_sh.sb.load() ) ,
                                  f_sh.inc.value() , o ) ) {
     f_st.pruned_extracted += f_fr.add( f_sh.q , BBLeafKind::pruned );
     f_st.pruned_extracted += detail::bb_lazy_drop< P >( f_sh.lq ,
       BBLeafKind::pruned , [ & ] { return( f_sh.inc.value() ); } ,
       []( Value , const Node & ) { return( false ); } , o , f_st , f_fr ,
       f_obs , f_id );
     f_sh.open_feed = false;          // nor what may come can improve
     f_sh.sync();
     if( o.on_bound )
      f_sh.held[ f_id ] = std::min( f_sh.held[ f_id ] , f_fr.low );
     continue;
     }
    if( ( ! v_local.empty() ) && ( lb <= f_sh.least() ) ) {
     leave();                         // its own is as good
     return( raise( take( pick( lb ) ) ) );
     }
    if( ! f_holding ) {
     f_holding = true;
     f_sh.busy.fetch_add( 1 );
     }
    BBTrailPtr t;
    const Value base = f_sh.least();
    const bool scan = o.locality.select && free &&
                      ( o.locality.locked_scan > 1 );
    const auto pop = [ & ]( auto & q ) {
     return( scan ? q.pop_near( [ & ]( const Value & b ) {
                                 return( near( b , base ) );
                                 } , o.locality.locked_scan , f_last.get() ,
                                 & t , & f_st.scanned )
                  : q.pop( & t ) );
     };
    if( f_sh.lazy ) {   // its own bound and its parent kept apart
     auto x = pop( f_sh.lq );
     f_obs.on_open_pop( f_id , f_sh.size() );
     f_sh.sync();
     if( o.on_bound )
      f_sh.held[ f_id ] = std::min( { f_sh.held[ f_id ] , f_fr.low ,
                                      x.bound } );
     leave();
     return( raise( Entry{ std::move( x.node.node ) , x.bound , x.depth ,
                           std::move( t ) , ++f_seq , x.node.bound ,
                           std::move( x.node.parent ) } ) );
     }
    Item it = pop( f_sh.q );
    f_obs.on_open_pop( f_id , f_sh.q.size() );
    f_sh.sync();
    if( o.on_bound )
     f_sh.held[ f_id ] = std::min( { f_sh.held[ f_id ] , f_fr.low ,
                                     it.bound } );
    leave();
    return( raise( Entry{ std::move( it.node ) , it.bound , it.depth ,
                          std::move( t ) , ++f_seq } ) );
    }
   }

  // the next node with the MultiQueue: the best local one within the window
  // of the least bound it sees, else the one popped from the pool, unless
  // its own nodes are as good, else one of its own whatever the bound;
  // none when the counter of the entries falls to 0 [see PendingShare]
  std::optional< Entry > next_mq( void ) {
   const auto & o = f_a.f_options;
   const auto inc = [ & ] { return( f_sh.inc.value() ); };
   const auto none = []( Value , const Node & ) { return( false ); };
   ADS::Backoff backoff;
   bool waiting = false;
   const auto leave = [ & ] {
    if( waiting ) {
     f_sh.idle.fetch_sub( 1 );
     waiting = false;
     }
    };
   for( ;; ) {
    if( f_sh.done.load( std::memory_order_acquire ) ) {
     leave();
     return( std::nullopt );
     }
    // the local nodes, dropped if none can improve the incumbent
    const Value lb = local_best();
    if( ( ! v_local.empty() ) &&
        detail::bb_prunable< P >( std::max( lb , f_sh.sb.load() ) ,
                                  f_sh.inc.value() , o ) ) {
     const std::size_t n = v_local.size();
     for( Entry & e : v_local )
      f_st.pruned_extracted += detail::bb_lazy_drop< P >(
        std::move( e.node ) , e.mine() , e.bound , e.depth , e.parent.get() ,
        BBLeafKind::pruned , inc , none , o , f_st , f_fr , f_obs , f_id );
     v_local.clear();
     f_m.change( 0 , n );
     continue;
     }
    if( ! v_local.empty() ) {
     const Value base = std::min( lb , f_pmin );
     if( near( lb , base ) )
      if( const std::size_t c = pick( base ) ; c < v_local.size() ) {
       leave();
       return( raise( take( c ) ) );
       }
     }
    if( auto e = f_hd->tryPop() ) {
     backoff.reset();
     if( detail::bb_prunable< P >( std::max( e->key , f_sh.sb.load() ) ,
                                   f_sh.inc.value() , o ) ) {
      f_st.pruned_extracted += detail::bb_lazy_drop< P >(
        std::move( e->item.node ) , e->item.mine() , e->item.bound ,
        e->item.depth , e->item.parent.get() , BBLeafKind::pruned , inc ,
        none , o , f_st , f_fr , f_obs , f_id );
      f_m.change( 0 , 1 );
      continue;
      }
     leave();
     if( ( ! v_local.empty() ) && ( lb <= e->key ) ) {   // its own is as
      const Value b = e->key;                           // good: back
      f_hd->push( b , std::move( e->item ) );
      return( raise( take( pick( lb ) ) ) );
      }
     f_obs.on_open_pop( f_id , f_sh.alive.load(
                                std::memory_order_relaxed ) );
     f_pmin = std::max( f_pmin , e->key );   // the least is gone
     Entry x = std::move( e->item );
     x.seq = ++f_seq;
     return( raise( std::move( x ) ) );
     }
    if( ! v_local.empty() ) {          // its own nodes, whatever the bound
     leave();
     return( raise( take( pick( lb ) ) ) );
     }
    if( ! waiting ) {
     f_sh.idle.fetch_add( 1 );
     waiting = true;
     }
    if( f_m.settled() == 0 ) {          // the end
     f_sh.done.store( true , std::memory_order_release );
     continue;
     }
    backoff.pause();
    }
   }

  // true if the search is over (by an exception of another worker) or a
  // limit is reached, which ends it
  bool stop( void ) {
   if( f_sh.done.load( std::memory_order_acquire ) )
    return( true );
   if( ! detail::bb_limit( f_a.f_options , f_sh.evaluated.load() , f_clock ,
                           f_sh.limit , f_sh.time ) )
    return( false );
   f_sh.done.store( true , std::memory_order_release );
   return( true );
   }

  const AffinityBranchAndBound & f_a;           // the search
  Shared & f_sh;                                // the shared data
  unsigned f_id;                                // the index of the worker
  const Stopwatch & f_clock;                    // the clock of the search
  BBStats f_st;                                 // its counters
  detail::BBFrontier< Node , Value > f_fr;      // its leaves
  bool f_track;                                 // with the trails
  std::size_t f_cap;                            // the most local nodes
  bool f_holding = false;                       // counted as busy
  std::uint64_t f_seq = 0;                      // the pushes so far
  BBTrailPtr f_last;                            // its last node
  std::optional< Entry > f_dive;                // the node of its dive
  W * f_w = nullptr;                            // its evaluator
  std::optional< Handle > f_hd;                 // its handle on the pool
  PendingShare f_m;                             // its share of alive
  Value f_pmin = BBValueTraits< Value >::infinity();   // the pool's least
  unsigned f_tick = 0;                          // evaluations since
  std::vector< Entry > v_local;                 // its local queue
  std::vector< Entry > v_out;                   // the nodes to hand
  std::vector< Item > v_kids;                   // the children of a node
  std::vector< Entry > v_keep;                  // the nodes kept by hand()
  // the move costs of the local nodes, with their indices, in hand()
  std::vector< std::pair< double , std::size_t > > v_far;
  [[no_unique_address]] observer_ref< Observer > f_obs;  // the observer
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const P & f_p;                                       ///< the problem
 Options f_options;                           ///< the options
 Executor * f_ex = nullptr;                   ///< given, or nullptr
 Feed * f_feed = nullptr;                     ///< the feed, if any
 [[no_unique_address]] ObserverSlot< Observer > f_obs;  ///< the observer

 };  // end( class( AffinityBranchAndBound ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_AffinityBranchAndBound */

/*--------------------------------------------------------------------------*/
/*------------------- End File AffinityBranchAndBound.h --------------------*/
/*--------------------------------------------------------------------------*/
