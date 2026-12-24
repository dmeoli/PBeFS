/*--------------------------------------------------------------------------*/
/*--------------------- File ParallelBranchAndBound.h ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the parallel best-first searches with an incumbent, i.e.,
 * the parallel Branch-and-Bound (B&B) on an executor of ADS (the pool of C++
 * threads, OpenMP or FastFlow): SharedBranchAndBound, whose workers extract
 * the nodes from one queue as the workers of SPA* do, and
 * DistributedBranchAndBound, whose workers have a queue each and send the
 * children to their owners as the workers of HDA* do. The problem, the
 * options and the Solution are those of BranchAndBound.h, and the design is
 * discussed in docs/branch-and-bound.md.
 *
 * The two searches are the following, with the notation of the page
 * "Parallel branch-and-bound" of the documentation and the procedures
 * PROCESS and PRUNABLE of the sequential search [see BranchAndBound.h]; the
 * incumbent \f$ z \f$ is shared (BBIncumbent), DIVE(K) is the child of
 * \f$ K \f$ that the worker goes on with (the last one with depth-first, the
 * one of least bound with plunging if it is close enough to the least open
 * bound, none otherwise), and \f$ p \f$ is the number of workers:
 *
 * \code{.unparsed}
 *  1  procedure SHARED(R)       ▷ one queue Q, under the lock L, for all
 *  2     Q ← R;  busy ← 0;  done ← false
 *  3     in parallel, on each worker i = 0, ..., p − 1 do
 *  4        d ← nil
 *  5        loop
 *  6           if d ≠ nil then n ← d;  d ← nil
 *  7           else n ← NEXT();  if n = nil then return
 *  8           if done or a limit is reached then
 *  9              n is a leaf (open);  busy ← busy − 1;  done ← true;  return
 * 10           K ← PROCESS(n)
 * 11           lock L;  d ← DIVE(K);  push the nodes of K but d in Q
 * 12           if d = nil then busy ← busy − 1
 * 13           unlock L
 * 14  procedure NEXT()
 * 15     loop
 * 16        if done then return nil
 * 17        if Q = ∅ then                             ▷ read without the lock
 * 18           if busy = 0 then
 * 19              lock L;  if Q = ∅ and busy = 0 then done ← true;  unlock L
 * 20           else wait a little
 * 21           continue
 * 22        lock L
 * 23        if PRUNABLE(the least bound of Q) then
 * 24           the nodes of Q are leaves (pruned);  Q ← ∅;  unlock L
 * 25           continue
 * 26        busy ← busy + 1;  n ← the first node of Q, removed;  unlock L
 * 27        return n
 * 28  procedure DISTRIBUTED(R)  ▷ a queue Q_i per worker, nodes to the owners
 * 29     put each node of R in the queue of its owner
 * 30     in parallel, on each worker i = 0, ..., p − 1 do
 * 31        d ← nil
 * 32        while the search is not over do
 * 33           push the nodes received in Q_i
 * 34           if d ≠ nil then n ← d;  d ← nil
 * 35           else if Q_i ≠ ∅ and not PRUNABLE(the least bound of Q_i) then
 * 36              n ← the first node of Q_i, removed
 * 37           else
 * 38              the nodes of Q_i are leaves (pruned);  Q_i ← ∅
 * 39              send all the outboxes;  wait for mail or the end; continue
 * 40           if a limit is reached then n is a leaf (open); stop all; return
 * 41           K ← PROCESS(n);  d ← DIVE(K)
 * 42           for each m ∈ K but d do
 * 43              j ← hash(m) mod p, or a random worker without hash(m)
 * 44              if j = i then push m in Q_i else send m to j
 * 45           every k evaluations, send the outboxes not yet full
 * \endcode
 *
 * The counter busy of the shared search is raised under the lock when a node
 * is extracted (line 26) and lowered only after the children of the node
 * have been pushed (line 12), so that \f$ Q = \emptyset \f$ and busy
 * \f$ = 0 \f$, read under the lock at line 19, mean that no node is open
 * anywhere. The distributed search detects its end at line 39 by the
 * mailbox of ADS, when no worker has a node and no node is traveling; since
 * a tree has no duplicates, the owner of line 43 only balances the load. An
 * exception of PROCESS sets done (stops the mailbox, in the distributed
 * search), and the search throws the first one once all the workers have
 * returned.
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

#ifndef __PBeFS_ParallelBranchAndBound
 #define __PBeFS_ParallelBranchAndBound
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <chrono>

#include <cmath>

#include <exception>

#include <memory>

#include <mutex>

#include <random>

#include <stdexcept>

#include <string>

#include <type_traits>

#include "ADS/Portable.h"

#include "PBeFS/bnb/BranchAndBound.h"

#include "PBeFS/core/Incumbent.h"

#include "ADS/parallel/Channels.h"

#include "ADS/parallel/Mailbox.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS ParallelBBOptions -------------------------*/
/*--------------------------------------------------------------------------*/
/// the options of the parallel B&B with values of type V
/** Those of the sequential search, and the parameters of the parallel ones
 * [see ParallelParams], with batches of 16 nodes flushed at every
 * evaluation, since an evaluation is usually "expensive"; node_limit
 * bounds the evaluations of all the workers together (a node pruned when
 * extracted is not evaluated), which the asynchronous searches may exceed
 * by up to p - 1 (p batch in the farm), batch is used by the
 * searches that send nodes (the distributed, the farm and the MPI ones),
 * flush_period by the distributed and the MPI ones, and seed gives the
 * owners of the nodes when the problem gives no hash( n ) and the victims
 * of the steals, while round is used by the deterministic search only,
 * split by the SelfSplit one, spawn_depth, budget, steal_all, discrepancy
 * and indexed by the skeletons [see SkeletonBranchAndBound], share_depth
 * by two of them and by the work stealing, and the parameters of the race
 * by the racing ramp-up [see RacingBranchAndBound.h]. */

template< class V = double >
struct BasicParallelBBOptions : public BasicBBOptions< V > ,
                                public ParallelParams {

 BasicParallelBBOptions( void ) {
  batch = 16;
  flush_period = 1;
  }

 /// the nodes evaluated at each round of the deterministic search, 0 for
 /// one per worker [see DeterministicBranchAndBound]
 std::size_t round = 0;

 /// true if the deterministic search calls share( n ) of the evaluator at
 /// its hand-offs, i.e., on each node of a round given to a worker other
 /// than the one that produced it, by the producer before the round; the
 /// outcome is then the same at each run with the same workers and round,
 /// but it may depend on them, while with false (the default) the workers
 /// never share and the outcome does not depend on their number [see
 /// BBEvaluator and DeterministicBranchAndBound]
 bool share_deterministic = false;

 /// the open nodes per worker at which the sampling of the SelfSplit search
 /// stops, 0 for 4 [see SelfSplitBranchAndBound]
 std::size_t split = 0;

 /// true if the sampling of the SelfSplit search ends with a dive from its
 /// first open node to a leaf, whose incumbent the workers start from [see
 /// SelfSplitBranchAndBound]
 bool split_dive = true;

 /// true if the workers of the SelfSplit search share their incumbent,
 /// which prunes more but makes the nodes evaluated depend on the timing
 /// [see SelfSplitBranchAndBound]
 bool split_shared = false;

//! [branch-and-bound-sig-skeleton-options]
 /// the depth above which the nodes spawn their children as tasks, with
 /// the depth-bounded skeleton, and the depth of the ordered tasks [see
 /// SkeletonBranchAndBound]
 unsigned spawn_depth = 2;

 /// the backtracks of a worker of the budget skeleton after which the
 /// children left on its stack become tasks
 std::uint64_t budget = 10000;

 /// true if a steal from a stack takes all the children of the lowest
 /// level, rather than the next one
 bool steal_all = false;

 /// true if the ordered tasks go by discrepancy, false if left to right
 bool discrepancy = true;

 /// true if a task of the skeletons is the path of the choices that lead
 /// to its node, which the worker that takes it rebuilds
 bool indexed = false;

 /// the depth above which the frames of the stack stealing and of the
 /// budget skeletons, and the nodes pushed by the work stealing, are given
 /// to share( n ) of the evaluator, 0 for none [see BBEvaluator]
 unsigned share_depth = 0;

 /// true if the budget skeleton sets its budget, and the depth-bounded one
 /// its spawn depth, from the time of an evaluation that each worker
 /// measures as it goes, so that a task takes about adaptive_task_ms;
 /// false (the default) for budget and spawn_depth as given. The other
 /// searches, the deterministic one included, ignore it; with it, the
 /// tasks, and hence the counts, depend on the timing [see BBGrain]
 bool adaptive_granularity = false;

 /// the milliseconds of a task aimed at by adaptive_granularity, taken in
 /// [0.01 , 10000] (10 if not finite)
 double adaptive_task_ms = 10;
//! [branch-and-bound-sig-skeleton-options]

 /// true for the pool of the affinity search under one lock, false for the
 /// MultiQueue of ADS, which the search uses when the values are atomic
 /// with no lock [see MultiQueueValue], the nodes default constructible, no
 /// feed is set and on_bound is empty, and the lock otherwise [see
 /// AffinityBranchAndBound]
 bool locked_pool = false;

 /// the workers of a group of the work stealing, \f$ g \f$: the worker
 /// \f$ i \f$ is in the group of the workers \f$ j \f$ with
 /// \f$ \lfloor j / g \rfloor = \lfloor i / g \rfloor \f$ (e.g., those of
 /// a socket when PBEFS_PIN places the workers in the order of the CPUs),
 /// whose queues a thief tries first, \f$ g - 1 \f$ attempts in its group
 /// for one at random among all; 0 or 1 for victims drawn at random among
 /// all [see StealingBranchAndBound]
 unsigned steal_group = 0;

//! [branch-and-bound-sig-race-options]
 /// the settings that race on the root (the selection, the dive and the
 /// prune_level of each, the rest being those of the options), the racer
 /// k using the evaluator of the worker k; none for no race [see
 /// RacingBranchAndBound.h]
 std::vector< BasicBBOptions< V > > race;

 /// the nodes each racer evaluates at most, 0 for 100 times the workers
 std::size_t race_nodes = 0;
//! [branch-and-bound-sig-race-options]

 };  // end( struct( BasicParallelBBOptions ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the parameters of BasicParallelBBOptions [see Params.h]

template< class V >
struct params< BasicParallelBBOptions< V > > {
 using O = BasicParallelBBOptions< V >;
 static constexpr auto table = std::tuple(
  param( "round" , &O::round , "the nodes of a deterministic round" ) ,
  param( "split" , &O::split , "the nodes of the sampling of SelfSplit" ) ,
  param( "split_dive" , &O::split_dive , "SelfSplit samples by dives" ) ,
  param( "split_shared" , &O::split_shared ,
         "SelfSplit shares the incumbent" ) ,
  param( "spawn_depth" , &O::spawn_depth ,
         "the depth above which a skeleton spawns" ) ,
  param( "budget" , &O::budget , "the backtracks before a spawn" ) ,
  param( "steal_all" , &O::steal_all , "a steal takes all the tasks" ) ,
  param( "discrepancy" , &O::discrepancy ,
         "the ordered tasks by discrepancy" ) ,
  param( "indexed" , &O::indexed , "the tasks as paths of indices" ) ,
  param( "locked_pool" , &O::locked_pool ,
         "the pool of the open nodes under a lock" ) ,
  param( "steal_group" , &O::steal_group ,
         "the workers of a group of the steals" ) ,
  param( "race_nodes" , &O::race_nodes , "the nodes of each racer" ) );
 using bases = std::tuple< BasicBBOptions< V > , ParallelParams >;
 };

/// the options of the parallel B&B with values of type double
using ParallelBBOptions = BasicParallelBBOptions<>;

namespace detail {

/// true if std::atomic< V > exists and is always lock-free [see
/// lock_free_value]
template< class V >
using bb_lock_free = lock_free_value< V >;

/// throws std::invalid_argument, naming who, if the Executor ex is given
/// and has fewer threads than the p workers that a search runs on it at
/// once (with no Executor, the search builds one of p threads)
template< ADS::WorkerExecutor Executor >
void bb_check_executor( const Executor * ex , std::size_t p ,
                        const char * who ) {
 if( ex && ( ex->concurrency() < p ) )
  throw( std::invalid_argument( std::string( who ) + ": the Executor has " +
                                std::to_string( ex->concurrency() ) +
                                " threads, fewer than the " +
                                std::to_string( p ) + " workers of the "
                                "search" ) );
 }

}  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS BBGrain ------------------------------*/
/*--------------------------------------------------------------------------*/
/// the grain of the tasks of a worker [see
/// BasicParallelBBOptions::adaptive_granularity]
/** The worker tells tick( n ) the evaluations that it has made so far
 * after each one; the clock is read at the first, after c_first more
 * (i.e., the first node of the worker and its first children), and then
 * every c_period evaluations, and the time \f$ \tau \f$ of an evaluation
 * is that of the last window, averaged with the previous one. A task of
 * \f$ T \f$ milliseconds is then evaluations( lo , hi ) =
 * \f$ \min\{ hi , \max\{ lo , \lfloor T / \tau \rfloor \} \} \f$
 * evaluations (hi while \f$ \tau \f$ is not measured or is 0). Reading
 * the clock once every c_period evaluations costs nothing next to them. */

class BBGrain {

 public:

 /// the first window, after the first evaluation, and the next ones
 static constexpr std::uint64_t c_first = 8;
 static constexpr std::uint64_t c_period = 64;

 /// the bounds of the milliseconds of a task
 static constexpr double c_min_ms = 0.01;
 static constexpr double c_max_ms = 10000;

 /// constructor, taking the milliseconds of a task
 explicit BBGrain( double task_ms ) noexcept
  : f_task( 1e-3 * std::clamp( std::isfinite( task_ms ) ? task_ms : 10.0 ,
                               c_min_ms , c_max_ms ) ) {}

 /// notes that the worker has made n evaluations so far; true if the time
 /// of an evaluation has just been measured again
 bool tick( std::uint64_t n ) {
  if( n < f_next )
   return( false );
  const auto t = std::chrono::steady_clock::now();
  if( ! f_started ) {
   f_started = true;
   f_t0 = t;
   f_n0 = n;
   f_next = n + c_first;
   return( false );
   }
  const double e = std::chrono::duration< double >( t - f_t0 ).count() /
                   double( n - f_n0 );
  f_each = f_measured ? ( f_each + e ) / 2 : e;
  f_measured = true;
  f_t0 = t;
  f_n0 = n;
  f_next = n + c_period;
  return( true );
  }

 /// true once the time of an evaluation has been measured
 [[nodiscard]] bool measured( void ) const noexcept { return( f_measured ); }

 /// the seconds of an evaluation, 0 if not measured
 [[nodiscard]] double each( void ) const noexcept { return( f_each ); }

 /// the seconds of a task
 [[nodiscard]] double task( void ) const noexcept { return( f_task ); }

 /// the evaluations of a task, in [ lo , hi ]
 [[nodiscard]] std::uint64_t evaluations( std::uint64_t lo ,
                                          std::uint64_t hi ) const noexcept {
  if( ! ( f_each > 0 ) )
   return( hi );
  const double k = f_task / f_each;
  if( k >= double( hi ) )
   return( hi );
  return( std::max( lo , std::uint64_t( k ) ) );
  }

 private:

 double f_task;                                 ///< the seconds of a task
 double f_each = 0;                             ///< of an evaluation
 bool f_started = false;                        ///< the clock is read
 bool f_measured = false;                       ///< f_each is measured
 std::chrono::steady_clock::time_point f_t0;    ///< the last reading
 std::uint64_t f_n0 = 0;                        ///< the evaluations then
 std::uint64_t f_next = 1;                      ///< those of the next one

 };  // end( class( BBGrain ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS BBIncumbent ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the incumbent shared by the workers of a parallel B&B
/** A SharedIncumbent whose Payload is the node of the incumbent: the value
 * (in the minimization) is read without a lock when V has a lock-free
 * std::atomic, and an improvement stores the node and calls the callback
 * on_incumbent under the lock. */

template< class Node , class V = double >
class BBIncumbent : public SharedIncumbent< V , std::optional< Node > > {

 using Base = SharedIncumbent< V , std::optional< Node > >;

 public:

 /// constructor, taking the initial value (infinity() of BBValueTraits if
 /// none)

 explicit BBIncumbent( V v ) : Base( v ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// offers the value v of the node n of the problem P; true if it is a new
 /// incumbent; the test without the lock is inline, since a B&B may offer
 /// a feasible value at every evaluation

 template< class P >
 bool improve( V v , const Node & n , const BasicBBOptions< V > & o ) {
  if( Base::c_atomic && !( v < this->value() ) )
   return( false );
  return( Base::improve( v , [ & ]( std::optional< Node > & x ) {
   x = n;
   if( o.on_incumbent )
    o.on_incumbent( detail::bb_signed< P >( v ) );
   } ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// moves out the node of the incumbent, if any

 std::optional< Node > take_node( void ) {
  return( std::move( this->payload() ) );
  }

 };  // end( class( BBIncumbent ) )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace detail {

/// fills the Solution of a parallel B&B from the incumbent and the leaves
/// of all the workers, merged in fr, and from the first failure abort of
/// an evaluation, if any [see BasicEvaluation::error]

template< BranchAndBound P >
void bb_finish( BBSolution< typename P::node_type , bb_value_t< P > > & sol ,
                BBIncumbent< typename P::node_type , bb_value_t< P > > & inc ,
                BBFrontier< typename P::node_type , bb_value_t< P > > & fr ,
                bool limit , bool time ,
                const BasicBBOptions< bb_value_t< P > > & o ,
                std::optional< BBError< typename P::node_type > > abort =
                 std::nullopt )
{
 using V = bb_value_t< P >;
 using Tr = BBValueTraits< V >;
 const V z = inc.value();
 if( limit )
  sol.status = time ? BBStatus::time_limit : BBStatus::node_limit;
 else
  sol.status = bb_status< P >( z , o );
 sol.node = inc.take_node();
 if( Tr::finite( z ) )
  sol.value = bb_signed< P >( z );
 const V lb = std::min( z , fr.low );
 sol.bound = bb_signed< P >( lb );
 sol.gap = Tr::finite( z ) && Tr::finite( lb ) ? V( z - lb )
                                               : Tr::infinity();
 sol.closed_bound = bb_signed< P >( fr.closed );
 fr.template take< P >( sol.frontier );
 bb_set_abort( sol , std::move( abort ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the index of the child that the worker goes on with, or kids.size() if
/// none: with depth-first the last child, which the queue would extract
/// next anyway, and with plunging the child of least bound, if it is close
/// enough to the best bound

template< class Item , class V >
std::size_t bb_dive( const std::vector< Item > & kids , V best , V inc ,
                     const BasicBBOptions< V > & o )
{
 if( ( o.selection == Selection::depth_first ) && ! kids.empty() )
  return( kids.size() - 1 );
 if( ( o.selection != Selection::plunging ) || kids.empty() )
  return( kids.size() );
 std::size_t c = 0;
 for( std::size_t j = 1 ; j < kids.size() ; ++j )
  if( kids[ j ].bound <= kids[ c ].bound )
   c = j;
 using Tr = BBValueTraits< V >;
 const V b0 = std::min( best , kids[ c ].bound );
 if( ! Tr::finite( inc ) ||
     Tr::within( kids[ c ].bound , b0 , inc , o.plunge_gap ) )
  return( c );
 return( kids.size() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if the node or the time limit of o is reached, given the
/// evaluations of all the workers and the clock of the search; then limit
/// is set, and time too if the time limit is reached

template< class V >
bool bb_limit( const BasicBBOptions< V > & o , std::uint64_t evaluated ,
               const Stopwatch & clock , std::atomic< bool > & limit ,
               std::atomic< bool > & time )
{
 const bool nodes = o.node_limit && ( evaluated >= o.node_limit );
 const bool late = ( o.time_limit > 0 ) && ( clock.seconds() >= o.time_limit );
 if( ! ( nodes || late ) )
  return( false );
 if( late )
  time.store( true );
 limit.store( true );
 return( true );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the bounds (in the minimization) that the workers of a parallel B&B
/// publish for on_bound, one slot each
/** The slot of a worker is written by that worker only, and it is at most
 * the bound of every node that the worker covers: its open nodes, the one
 * it evaluates, its leaves pruned, and the nodes that it hands to another
 * worker until that worker covers them; a slot is \f$ -\infty \f$ (all
 * covered) until its worker writes it. A slot is lowered at once and raised
 * only when the nodes it no longer counts are covered elsewhere, so that at
 * every moment each node is covered by some slot. When V has a lock-free
 * std::atomic, a raise is counted by a word that least() reads before and
 * after the slots: if no raise began or ended in between, the slots only
 * decreased while they were read, and their least is at most the least
 * bound at the first reading; otherwise least() gives nothing. For another
 * V the slots are read and written under a lock. */

template< class V >
class BBBoundBoard {

 public:

 /// constructor, taking the number of the workers

 explicit BBBoundBoard( std::size_t n ) : v_slot( n ) {
  for( auto & x : v_slot )
   if constexpr( c_atomic )
    x.v.store( - BBValueTraits< V >::infinity() );
   else
    x.v = - BBValueTraits< V >::infinity();
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the slot of the worker i, for that worker

 [[nodiscard]] V get( std::size_t i ) const {
  if constexpr( c_atomic )
   return( v_slot[ i ].v.load( std::memory_order_relaxed ) );
  else {
   std::lock_guard< std::mutex > guard( f_m );
   return( v_slot[ i ].v );
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the slot of the worker i to v, by that worker

 void set( std::size_t i , V v ) {
  if constexpr( c_atomic ) {
   auto & x = v_slot[ i ].v;
   if( ! ( v > x.load( std::memory_order_relaxed ) ) ) {
    x.store( v );
    return;
    }
   f_raise.fetch_add( 1 );            // a raise begins
   x.store( v );
   f_raise.fetch_add( c_end - 1 );    // ... and ends
   }
  else {
   std::lock_guard< std::mutex > guard( f_m );
   v_slot[ i ].v = v;
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// a bound on all the nodes covered, the least of the slots, or nothing
 /// if a raise ran while they were read

 [[nodiscard]] std::optional< V > least( void ) const {
  V m = BBValueTraits< V >::infinity();
  if constexpr( c_atomic ) {
   const std::uint64_t r = f_raise.load();
   if( r & ( c_end - 1 ) )
    return( std::nullopt );
   for( const auto & x : v_slot )
    m = std::min( m , x.v.load() );
   if( f_raise.load() != r )
    return( std::nullopt );
   }
  else {
   std::lock_guard< std::mutex > guard( f_m );
   for( const auto & x : v_slot )
    m = std::min( m , x.v );
   }
  return( m );
  }

 private:

 /// true if the slots are lock-free std::atomic
 static constexpr bool c_atomic = bb_lock_free< V >::value;

 /// the raises ended, counted from bit 32, and those running, below it
 static constexpr std::uint64_t c_end = std::uint64_t( 1 ) << 32;

 /// a slot, on a line of its own
 struct alignas( cache_line ) Slot {
  std::conditional_t< c_atomic , std::atomic< V > , V > v{};
  };

 std::vector< Slot > v_slot;                    ///< the slots
 alignas( cache_line ) std::atomic< std::uint64_t > f_raise{ 0 };
 mutable std::mutex f_m;                        ///< for a V not atomic

 };  // end( class( BBBoundBoard ) )

}  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS SharedBranchAndBound -----------------------*/
/*--------------------------------------------------------------------------*/
/// the parallel B&B with one queue shared by the workers
/** The workers extract the nodes from one queue under a lock, evaluate and
 * branch them outside of it, and push the children back under it (with
 * depth-first or plunging, the child that dives is kept by the worker). The
 * search ends when the queue is empty and no worker holds a node; the open
 * nodes are dropped at once when none of them can improve the incumbent. The
 * order of extraction is close to the sequential one, and the lock is cheap
 * when the evaluation dominates, which is the usual case of a B&B. With the
 * selection by locality [see BBLocalOptions] and locked_scan above 1, a
 * worker that finds the lock free extracts the node of the window closest
 * to the last one it evaluated among the first locked_scan, and one that
 * finds it held (i.e., when the extractions are frequent enough for the
 * workers to meet at the lock) the next node of the queue; with a BBFeed
 * [see
 * set_feed()] the search also takes the nodes that the caller hands to it
 * while it runs. Observer is called at the events of the search [see
 * SearchObserver.h], those of the queue under its lock, the starting
 * nodes being pushed by the worker 0; the nodes dropped at once from the
 * queue are not reported as pruned. With BasicBBOptions::lazy_children
 * and a lazy evaluator, the queue holds, for each node branched, only its
 * next child that survives, with the node and its cursor, as in the
 * sequential search [see BranchAndBoundSearch], whose nodes the search
 * evaluates with 1 worker; the worker that extracts the child takes the
 * next one from the cursor, outside of the lock, and the dive is not
 * used. The option is ignored with the selection by locality. */

template< BranchAndBound P , ADS::WorkerExecutor Executor = ADS::ThreadPool ,
          class Observer = NullObserver >
class SharedBranchAndBound {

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

 explicit SharedBranchAndBound( const P & problem ,
                                const Options & options = {} )
  : f_p( problem ) , f_options( options ) {
  detail::bb_check_options( f_options , "SharedBranchAndBound" );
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

 SolutionT run( std::optional< std::vector< Leaf > > seeds ) const
 {
  const Value inf = BBValueTraits< Value >::infinity();
  const unsigned p = f_options.threads;
  const Selection sel = f_options.selection;
  Stopwatch clock;
  Observer & obs = f_obs.get( "SharedBranchAndBound" );
  obs.on_start( p );
  const Value start = f_options.incumbent ?
                      detail::bb_signed< P >( *f_options.incumbent ) : inf;
  const bool track = f_options.locality.select || f_options.locality.count;
  const bool local = f_options.locality.select &&
                     ( ( sel == Selection::best_first ) ||
                       ( sel == Selection::plunging ) );
  Shared sh( start , sel , f_options.ties_by_depth , p , f_feed ,
             detail::bb_lazy< P , W >( f_options ) && ! local );
  for( auto & l : detail::bb_starts( f_p , std::move( seeds ) ) ) {
   sh.push( f_p , std::move( l.node ) , l.bound , l.depth ,
            track ? bb_trail( nullptr , l.depth ) : nullptr );
   obs.on_open_push( 0 , sh.size() );
   }
  sh.open.store( sh.size() );
  sh.max_open = sh.size();

  std::vector< std::unique_ptr< Worker > > w( p );
  for( unsigned i = 0 ; i < p ; ++i )
   w[ i ] = std::make_unique< Worker >( *this , sh , clock , obs );
  auto abort = detail::bb_catch_abort< Node >( [ & ] {
   run_workers( f_ex , p , [ & ]( unsigned i ) { w[ i ]->run( i ); } ,
                [ & ] { sh.done.store( true , std::memory_order_release ); } );
   } );

  SolutionT sol;
  detail::BBFrontier< Node , Value > fr( f_options );
  fr.add( sh.q , BBLeafKind::open );          // left open by a limit
  detail::bb_lazy_drop< P >( sh.lq , BBLeafKind::open ,
                             [ & ] { return( sh.inc.value() ); } ,
                             []( Value , const Node & ) { return( false ); } ,
                             f_options , sol.stats , fr , obs , 0 );
  for( auto & x : w ) {
   sol.stats.add( x->f_st );
   fr.merge( std::move( x->f_fr ) );
   }
  if( f_feed ) {                     // pruned with the rest if not a limit
   const BBLeafKind kind = sh.limit.load() ? BBLeafKind::open
                                           : BBLeafKind::pruned;
   const auto r = f_feed->take( [ & ]( auto && x ) {
    fr.add( std::move( x.node ) , detail::bb_signed< P >( x.bound ) ,
            x.depth , kind );
    } );
   if( ! r.first )
    fr.note( r.second ? detail::bb_signed< P >( *r.second ) : - inf ,
             kind );
   }
  sol.stats.max_open = sh.max_open;
  fr.low = std::max( fr.low , sh.sb );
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

 using Lock = typename Executor::lock_type;
 using Item = typename BBQueue< Node , Value >::Item;

 // the evaluator of a worker, the cursor on the children it makes, a node
 // branched with lazy_children and an open node of the queue of the lazy
 // children [see detail::BBLazyParent and detail::BBLazyItem]
 using W = decltype( detail::bb_worker( std::declval< const P & >() ,
                                        0u ) );
 using Cursor = decltype( detail::bb_children< P >(
                           std::declval< W & >() ,
                           std::declval< const Node & >() ) );
 using Parent = detail::BBLazyParent< Node , Value , Cursor >;
 using Lazy = detail::BBLazyItem< Node , Value , Cursor >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the data shared by the workers

 struct Shared {

  Shared( Value z , Selection s , bool deep , unsigned p , Feed * f ,
          bool l )
   : inc( z ) , lazy( l ) , sel( s ) , q( s , deep ) , lq( s , deep ) ,
     held( p , BBValueTraits< Value >::infinity() ) ,
     feed( f ) , open_feed( f != nullptr ) {}

  // under the lock: pushes a starting node, in lq with lazy_children
  void push( const P & p , Node && n , Value b , unsigned d ,
             BBTrailPtr t ) {
   const Value key = detail::bb_key( p , n , b , d , sel );
   if( lazy )
    lq.push( Lazy{ std::move( n ) , b , nullptr } , b , d , key ,
             std::move( t ) );
   else
    q.push( std::move( n ) , b , d , key , std::move( t ) );
   }

  // under the lock: the open nodes, their number and their least bound
  [[nodiscard]] bool empty( void ) const { return( q.empty() &&
                                                   lq.empty() ); }
  [[nodiscard]] std::size_t size( void ) const {
   return( q.size() + lq.size() );
   }
  [[nodiscard]] Value best_bound( void ) const {
   return( std::min( q.best_bound() , lq.best_bound() ) );
   }

  BBIncumbent< Node , Value > inc;             // the incumbent
  const bool lazy;                             // with lazy_children
  const Selection sel;                         // the selection
  alignas( cache_line ) Lock lock;              // protects q to sb
  BBQueue< Node , Value > q;                   // the open nodes
  // with lazy_children, the open nodes instead, pushed with a bound that
  // covers the children after them [see detail::BBLazyItem]
  BBQueue< Lazy , Value > lq;
  std::size_t max_open = 0;                    // the most open nodes
  // for on_bound, by worker, the least bound of the node it holds and of
  // its leaves (+infinity if none)
  std::vector< Value > held;
  Feed * feed;                                 // the feed, if any
  bool open_feed;                              // it may give more nodes
  Value pend = - BBValueTraits< Value >::infinity();   // ... their bound
  Value sb = - BBValueTraits< Value >::infinity();     // the shared bound
  detail::BBBoundReport< Value > rep;          // the bounds of on_bound
  alignas( cache_line ) std::atomic< std::size_t > open{ 0 };  // q.size()
  alignas( cache_line ) std::atomic< unsigned > busy{ 0 };  // holding a node
  alignas( cache_line ) std::atomic< std::uint64_t > evaluated{ 0 };
  alignas( cache_line ) std::atomic< bool > done{ false };
  std::atomic< bool > limit{ false };          // stopped by a limit
  std::atomic< bool > time{ false };           // ... the time limit
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // a worker

 struct alignas( cache_line ) Worker {

  Worker( const SharedBranchAndBound & a , Shared & s , const Stopwatch & c ,
          Observer & obs )
   : f_a( a ) , f_sh( s ) , f_clock( c ) ,
     f_fr( a.f_options ) ,
     f_track( a.f_options.locality.select || a.f_options.locality.count ) ,
     f_obs( obs ) {}

  // the main loop
  void run( unsigned i ) {
   f_id = i;
   auto w = detail::bb_worker( f_a.f_p , i );
   const auto & o = f_a.f_options;
   const Selection sel = o.selection;
   const Value inf = BBValueTraits< Value >::infinity();
   const std::size_t period = std::max( o.bound_period , std::size_t( 1 ) );
   std::uint64_t read = 0;                   // the next reading of on_bound
   std::optional< Item > dive;               // the node of the dive
   BBTrailPtr dive_t;                        // ... its trail
   std::vector< Item > kids;                 // the children of a node
   std::vector< BBTrailPtr > kids_t;         // ... their trails
   const auto inc = [ & ] { return( f_sh.inc.value() ); };
   const auto improve = [ & ]( Value v , const Node & n ) {
    return( f_sh.inc.template improve< P >( v , n , o ) );
    };
   const bool hand = o.threads > 1;          // the pushes are hand-offs
   // with lazy_children, the children to push, each with its parent, the
   // bound it stands with in the queue, its depth, its trail and its place
   // among the ties [see BranchAndBoundSearch]
   struct Next {
    Lazy x;
    Value b;
    unsigned d;
    BBTrailPtr t;
    std::uint64_t seq;
    };
   std::vector< Next > lkids;
   const auto push_next = [ & ]( std::unique_ptr< Parent > & pa ,
                                 Node && c ,
                                 Value cb ) {
    const unsigned d = pa->depth + 1;
    const Value b = detail::bb_lazy_cover( *pa , cb , o.prune_level );
    BBTrailPtr kt = f_track ? bb_trail( pa->trail , d ,
                                        detail::bb_edge_cost( f_a.f_p , c ) )
                            : nullptr;
    const std::uint64_t seq = detail::bb_lazy_seq( *pa );
    detail::bb_share_lazy( w , pa , std::as_const( c ) , hand );
    auto kept = detail::bb_lazy_kept( pa );
    lkids.push_back( Next{ Lazy{ std::move( c ) , cb , std::move( kept ) } ,
                           b , d , std::move( kt ) , seq } );
    };
   const auto reserve = [ & ] {
    std::lock_guard< Lock > guard( f_sh.lock );
    return( f_sh.lq.reserve( detail::bb_lazy_places ) );
    };

   for( ;; ) {
    std::optional< Item > it;
    BBTrailPtr t;                     // the trail of the node
    if( dive ) {
     it.emplace( std::move( *dive ) );
     t = std::move( dive_t );
     dive.reset();
     if( o.shared_bound )
      it->bound = std::max( it->bound ,
                            detail::bb_shared_bound< P >( o ) );
     }
    else
     if( ! ( it = next( t ) ) )
      return;

    if( stop() ) {                     // the node stays open
     if( f_up )
      detail::bb_lazy_drop< P >( std::move( it->node ) , f_own , it->bound ,
                                 it->depth , f_up.get() , BBLeafKind::open ,
                                 inc , improve , o , f_st , f_fr , f_obs ,
                                 f_id );
     else
      f_fr.add( std::move( it->node ) , it->bound , it->depth ,
                BBLeafKind::open );
     f_sh.busy.fetch_sub( 1 );
     return;
     }

    kids.clear();
    lkids.clear();
    const auto before = f_st.evaluated;
    if( f_sh.lazy ) {   // the next child, then the next of its parent
     detail::bb_lazy_process< P >( it->node , std::max( f_own , it->bound ) ,
                                   it->depth , t , std::move( f_up ) , w ,
                                   inc , improve , reserve , push_next , o ,
                                   f_st , f_fr , f_obs , f_id );
     f_up.reset();
     }
    else
     detail::bb_process< P >( it->node , it->bound , it->depth , w , inc ,
                              improve , [ & ]( Node && c , Value b ,
                                               unsigned d ) {
                               kids.push_back( Item{ std::move( c ) , b ,
                                                     d } );
                               } , o , f_st , f_fr , f_obs , f_id );
    if( f_st.evaluated != before ) {   // not a node pruned when extracted
     f_sh.evaluated.fetch_add( 1 );
     if( f_track ) {
      f_st.moved += bb_distance( f_last.get() , t.get() );
      f_last = t;
      }
     }
    kids_t.clear();
    if( f_track )
     for( const Item & k : kids )
      kids_t.push_back( bb_trail( t , k.depth ,
                                  detail::bb_edge_cost( f_a.f_p ,
                                                        k.node ) ) );
    // the children shared out of the lock, but the one the worker dives
    // into for sure (the last with depth_first); with plunging, the dive is
    // decided under the lock, and its candidate is shared too
    if constexpr( detail::bb_shares< W , Node > )
     if( hand && ! kids.empty() ) {
      const std::size_t last = sel == Selection::depth_first ?
                               kids.size() - 1 : kids.size();
      for( std::size_t j = 0 ; j < kids.size() ; ++j )
       if( j != last )
        detail::bb_share( w , std::as_const( kids[ j ].node ) );
      }

    std::optional< Value > bound;     // read for on_bound
    {
     std::lock_guard< Lock > guard( f_sh.lock );
     for( Next & x : lkids ) {
      const Value key = detail::bb_key( f_a.f_p , x.x.node , x.x.bound , x.d ,
                                         sel );
      f_sh.lq.push( std::move( x.x ) , x.b , x.d , key , std::move( x.t ) ,
                    x.seq );
      f_obs.on_open_push( f_id , f_sh.size() );
      }
     const std::size_t k = detail::bb_dive( kids , f_sh.best_bound() ,
                                            inc() , o );
     for( std::size_t j = 0 ; j < kids.size() ; ++j ) {
      BBTrailPtr kt = f_track ? std::move( kids_t[ j ] ) : nullptr;
      if( j == k ) {
       dive.emplace( std::move( kids[ j ] ) );
       dive_t = std::move( kt );
       }
      else {
       const Value key = detail::bb_key( f_a.f_p , kids[ j ].node ,
                                          kids[ j ].bound , kids[ j ].depth ,
                                          sel );
       f_sh.q.push( std::move( kids[ j ].node ) , kids[ j ].bound ,
                    kids[ j ].depth , key , std::move( kt ) );
       f_obs.on_open_push( f_id , f_sh.size() );
       }
      }
     f_sh.open.store( f_sh.size() );
     f_sh.max_open = std::max( f_sh.max_open , f_sh.size() );
     if( ! dive )
      f_sh.busy.fetch_sub( 1 );
     if( o.on_bound ) {
      f_sh.held[ i ] = std::min( f_fr.low , dive ? dive->bound : inf );
      if( f_st.evaluated >= read ) {
       read = f_st.evaluated + period;
       Value b = f_sh.best_bound();
       for( const Value & h : f_sh.held )
        b = std::min( b , h );
       if( f_sh.open_feed )
        b = std::min( b , f_sh.pend );
       bound = std::max( b , f_sh.sb );
       }
      }
     }
    if( bound )                       // the incumbent read after the rest
     f_sh.rep.template offer< P >( std::min( *bound , inc() ) , o.on_bound );
    }
   }

  // under the lock: the nodes of the feed moved to the queue
  void absorb( void ) {
   const auto r = f_sh.feed->take( [ & ]( auto && x ) {
    f_sh.push( f_a.f_p , std::move( x.node ) ,
               detail::bb_signed< P >( x.bound ) , x.depth ,
               f_track ? bb_trail( nullptr , x.depth ) : nullptr );
    f_obs.on_open_push( f_id , f_sh.size() );
    } );
   f_sh.open_feed = f_sh.open_feed && ! r.first;
   f_sh.pend = r.second ? detail::bb_signed< P >( *r.second )
                        : - BBValueTraits< Value >::infinity();
   f_sh.open.store( f_sh.size() );
   f_sh.max_open = std::max( f_sh.max_open , f_sh.size() );
   }

  // the next node of the queue, counting the worker as busy, with its
  // trail in t; none when the search is over
  std::optional< Item > next( BBTrailPtr & t ) {
   const auto & o = f_a.f_options;
   const bool local = o.locality.select &&
                      ( ( o.selection == Selection::best_first ) ||
                        ( o.selection == Selection::plunging ) );
   ADS::Backoff backoff;
   for( ;; ) {
    if( f_sh.done.load( std::memory_order_acquire ) )
     return( std::nullopt );
    if( f_sh.feed && f_sh.feed->ready() ) {
     std::lock_guard< Lock > guard( f_sh.lock );
     absorb();
     }
    if( f_sh.open.load() == 0 ) {      // wait without the lock
     if( f_sh.busy.load() == 0 ) {
      bool feed = false;
      {
       std::lock_guard< Lock > guard( f_sh.lock );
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
    const Value sb = o.shared_bound ? detail::bb_shared_bound< P >( o )
                                    : - BBValueTraits< Value >::infinity();
    // the scan of the selection by locality only with the lock found free
    std::unique_lock< Lock > guard( f_sh.lock , std::try_to_lock );
    const bool free = guard.owns_lock();
    if( ! free )
     guard.lock();
    if( f_sh.empty() )
     continue;
    f_sh.sb = std::max( f_sh.sb , sb );
    Value best = f_sh.best_bound();
    if( f_sh.open_feed )
     best = std::min( best , f_sh.pend );
    if( detail::bb_prunable< P >( std::max( best , f_sh.sb ) ,
                                  f_sh.inc.value() , o ) ) {
     f_st.pruned_extracted += f_fr.add( f_sh.q , BBLeafKind::pruned );
     f_st.pruned_extracted += detail::bb_lazy_drop< P >( f_sh.lq ,
       BBLeafKind::pruned , [ & ] { return( f_sh.inc.value() ); } ,
       []( Value , const Node & ) { return( false ); } , o , f_st , f_fr ,
       f_obs , f_id );
     f_sh.open.store( 0 );                       // nothing can improve,
     f_sh.open_feed = false;                     // ... nor what may come
     if( o.on_bound )
      f_sh.held[ f_id ] = std::min( f_sh.held[ f_id ] , f_fr.low );
     continue;
     }
    f_sh.busy.fetch_add( 1 );
    if( f_sh.lazy ) {   // its own bound and its parent kept apart
     auto x = f_sh.lq.pop( & t );
     f_obs.on_open_pop( f_id , f_sh.size() );
     f_sh.open.store( f_sh.size() );
     f_own = x.node.bound;
     f_up = std::move( x.node.parent );
     const Value b = std::max( x.bound , f_sh.sb );
     if( o.on_bound )
      f_sh.held[ f_id ] = std::min( f_fr.low , b );
     return( Item{ std::move( x.node.node ) , b , x.depth } );
     }
    const Value base = f_sh.q.best_bound();
    Item it = local && free && ( o.locality.locked_scan > 1 ) ?
     f_sh.q.pop_near( [ & ]( const Value & b ) {
                       return( detail::bb_near( b , base , f_sh.inc.value() ,
                                                o.locality ) );
                       } , o.locality.locked_scan , f_last.get() , & t ,
                       & f_st.scanned ) :
     f_sh.q.pop( & t );
    it.bound = std::max( it.bound , f_sh.sb );
    f_obs.on_open_pop( f_id , f_sh.q.size() );
    f_sh.open.store( f_sh.q.size() );
    if( o.on_bound )
     f_sh.held[ f_id ] = std::min( f_fr.low , it.bound );
    return( it );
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

  const SharedBranchAndBound & f_a;             // the search
  Shared & f_sh;                                // the shared data
  const Stopwatch & f_clock;                    // the clock of the search
  unsigned f_id = 0;                            // the index of the worker
  BBStats f_st;                                 // its counters
  detail::BBFrontier< Node , Value > f_fr;      // its leaves
  bool f_track;                                 // with the trails
  BBTrailPtr f_last;                            // its last node
  Value f_own{};                                // the own bound of its node
  std::unique_ptr< Parent > f_up;               // ... its parent, if any
  ADS_NO_UNIQUE_ADDRESS observer_ref< Observer > f_obs;  // the observer
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const P & f_p;                                       ///< the problem
 Options f_options;                           ///< the options
 Executor * f_ex = nullptr;                   ///< given, or nullptr
 Feed * f_feed = nullptr;                     ///< the feed, if any
 ADS_NO_UNIQUE_ADDRESS ObserverSlot< Observer > f_obs;  ///< the observer

 };  // end( class( SharedBranchAndBound ) )

/*--------------------------------------------------------------------------*/
/*-------------------- CLASS DistributedBranchAndBound ---------------------*/
/*--------------------------------------------------------------------------*/
/// the parallel B&B with a queue per worker and the children sent to
/// their owners
/** Each worker extracts the nodes from its own queue, and sends each child,
 * in batches, to the worker that owns it:
 * \f$ \mathrm{hash}( n ) \bmod p \f$ if the problem gives hash( n ), a
 * random worker otherwise (with depth-first or plunging,
 * the child that dives is kept). Since a tree has no duplicates, the owners
 * only balance the load. The incumbent is shared, and the termination is
 * detected as in HDAStar, by the mailbox of ADS. Observer is called at the
 * events of the search [see SearchObserver.h], with a message for each
 * node sent; the nodes dropped at once from a queue are not reported as
 * pruned. */

template< BranchAndBound P , ADS::WorkerExecutor Executor = ADS::ThreadPool ,
          class Observer = NullObserver >
class DistributedBranchAndBound {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using Node = typename P::node_type;            ///< the node type
 using Value = bb_value_t< P >;                 ///< the value type
 using Options = BasicParallelBBOptions< Value >; ///< the options
 using Leaf = BBLeaf< Node , Value >;           ///< the leaf type
 using SolutionT = BBSolution< Node , Value >;  ///< the solution type

 /// a node traveling to its owner
 struct Msg {
  Node node;
  Value bound;
  unsigned depth;
  unsigned tag = 0;    ///< 2 i + e, from the worker i in its epoch e
  };

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the problem (which must outlive the search)

 explicit DistributedBranchAndBound( const P & problem ,
                                     const Options & options = {} )
  : f_p( problem ) , f_options( options ) {
  detail::bb_check_options( f_options , "DistributedBranchAndBound" );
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

/*-------------------------------- SOLVING ---------------------------------*/
 /// searches the tree from the root, returning the Solution

 [[nodiscard]] SolutionT solve( void ) const {
  return( run( std::nullopt ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// searches the subtrees of the given nodes, returning the Solution [see
 /// BranchAndBoundSearch::solve()]; each node goes to its owner, which is
 /// the worker \f$ i \bmod p \f$ for the node \f$ i \f$ if the problem
 /// gives no hash( n )

 [[nodiscard]] SolutionT solve( std::vector< Leaf > seeds ) const {
  return( run( std::move( seeds ) ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 SolutionT run( std::optional< std::vector< Leaf > > seeds ) const
 {
  const Value inf = BBValueTraits< Value >::infinity();
  const unsigned p = f_options.threads;
  Stopwatch clock;
  Observer & obs = f_obs.get( "DistributedBranchAndBound" );
  obs.on_start( p );
  const Value start = f_options.incumbent ?
                      detail::bb_signed< P >( *f_options.incumbent ) : inf;
  Shared sh( p , start , f_options.batch );
  {
   auto & b = sh.seeds;
   std::size_t i = 0;
   for( auto & l : detail::bb_starts( f_p , std::move( seeds ) ) ) {
    unsigned dst;
    if constexpr( HashedBranchAndBound< P > )
     dst = unsigned( std::uint64_t( f_p.hash( l.node ) ) % p );
    else
     dst = unsigned( i % p );
    ++i;
    b[ dst ].push_back( Msg{ std::move( l.node ) , l.bound , l.depth } );
    }
   }

  std::vector< std::unique_ptr< Worker > > w( p );
  for( unsigned i = 0 ; i < p ; ++i )
   w[ i ] = std::make_unique< Worker >( *this , sh , i , clock , obs );
  auto abort = detail::bb_catch_abort< Node >( [ & ] {
   run_workers( f_ex , p , [ & ]( unsigned i ) { w[ i ]->run(); } ,
                [ & ] { sh.mail.stop(); } );
   } );

  // the nodes left open by a limit bound the optimum too
  SolutionT sol;
  detail::BBFrontier< Node , Value > fr( f_options );
  const auto open = [ & ]( Msg && m ) {
   fr.add( std::move( m.node ) , m.bound , m.depth , BBLeafKind::open );
   };
  for( unsigned i = 0 ; i < p ; ++i ) {
   Worker & x = *w[ i ];
   x.f_st.messages = sh.mail.batches( i );
   sol.stats.add( x.f_st );
   fr.merge( std::move( x.f_fr ) );
   fr.add( x.f_q , BBLeafKind::open );
   if( x.f_dive )
    fr.add( std::move( x.f_dive->node ) , x.f_dive->bound ,
            x.f_dive->depth , BBLeafKind::open );
   }
  sh.mail.leftovers( open );
  detail::bb_finish< P >( sol , sh.inc , fr , sh.limit.load() ,
                          sh.time.load() , f_options , std::move( abort ) );
  if( sol.bound_proven() )
   sh.rep.template offer< P >( detail::bb_signed< P >( sol.bound ) ,
                               f_options.on_bound );
  sol.stats.seconds = clock.seconds();
  return( sol );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 using Mailbox = ADS::Mailbox< Msg , ADS::DefaultChannels< Msg , Executor > >;
 using Item = typename BBQueue< Node , Value >::Item;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the data shared by the workers

 struct Shared {

  Shared( unsigned np , Value z , std::size_t batch )
   : p( np ) , mail( np , batch ) , seeds( np ) , inc( z ) , board( np ) ,
     got( np ) {}

  // the nodes of a worker received, by the epoch in which it sent them
  struct alignas( cache_line ) Got {
   std::atomic< std::uint64_t > n[ 2 ] = { 0 , 0 };
   };

  unsigned p;                                   // the number of workers
  Mailbox mail;                                 // the messages
  std::vector< std::vector< Msg > > seeds;      // the first nodes, by owner
  BBIncumbent< Node , Value > inc;              // the incumbent
  detail::BBBoundBoard< Value > board;          // the slots of on_bound
  std::vector< Got > got;                       // ... by sender
  detail::BBBoundReport< Value > rep;           // the bounds of on_bound
  alignas( cache_line ) std::atomic< std::uint64_t > evaluated{ 0 };
  std::atomic< bool > limit{ false };           // stopped by a limit
  std::atomic< bool > time{ false };            // ... the time limit
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // a worker: its queue, its outboxes and its counters

 struct alignas( cache_line ) Worker {

  Worker( const DistributedBranchAndBound & a , Shared & s , unsigned i ,
          const Stopwatch & c , Observer & obs )
   : f_a( a ) , f_sh( s ) , f_id( i ) , f_clock( c ) ,
     f_q( a.f_options.selection , a.f_options.ties_by_depth ) ,
     f_gen( a.f_options.seed + i ) ,
     f_fr( a.f_options ) , f_on( bool( a.f_options.on_bound ) ) ,
     f_obs( obs ) {
   if( f_on )
    v_got.assign( 2 * std::size_t( s.p ) , 0 );
   }

  // the main loop
  void run( void ) {
   auto w = detail::bb_worker( f_a.f_p , f_id );
   const auto & o = f_a.f_options;
   const auto inc = [ & ] { return( f_sh.inc.value() ); };
   const auto improve = [ & ]( Value v , const Node & n ) {
    return( f_sh.inc.template improve< P >( v , n , o ) );
    };
   for( Msg & m : f_sh.seeds[ f_id ] )
    push( Item{ std::move( m.node ) , m.bound , m.depth } );
   unsigned since_flush = 0;
   ADS::Backoff backoff;
   const std::size_t period = std::max( o.bound_period , std::size_t( 1 ) );
   std::uint64_t read = 0;                   // the next reading of on_bound

   while( ! f_sh.mail.stopped() ) {
    Value low = BBValueTraits< Value >::infinity();   // of those received
    f_sh.mail.poll( f_id , [ & ]( Msg && m ) {
     if( f_on ) {
      low = std::min( low , m.bound );
      if( v_got[ m.tag ]++ == 0 )
       v_tags.push_back( m.tag );
      }
     push( Item{ std::move( m.node ) , m.bound , m.depth } );
     } );
    if( ! v_tags.empty() )
     covered( low );

    if( std::optional< Item > it = next() ) {
     backoff.reset();
     if( stop() ) {                   // the node stays open
      f_fr.add( std::move( it->node ) , it->bound , it->depth ,
                BBLeafKind::open );
      return;
      }
     v_kids.clear();
     const auto before = f_st.evaluated;
     detail::bb_process< P >( it->node , it->bound , it->depth , w , inc ,
                              improve , [ & ]( Node && c , Value b ,
                                               unsigned d ) {
                               v_kids.push_back( Item{ std::move( c ) , b ,
                                                       d } );
                               } , o , f_st , f_fr , f_obs , f_id );
     if( f_st.evaluated != before )   // not a node pruned when extracted
      f_sh.evaluated.fetch_add( 1 );
     const std::size_t k = detail::bb_dive( v_kids , f_q.best_bound() ,
                                            inc() , o );
     for( std::size_t j = 0 ; j < v_kids.size() ; ++j )
      if( j == k )
       f_dive.emplace( std::move( v_kids[ j ] ) );
      else
       send( std::move( v_kids[ j ] ) , w );
     if( ++since_flush >= f_a.f_options.flush_period ) {
      since_flush = 0;
      f_sh.mail.flush( f_id );
      }
     if( f_on && ( f_st.evaluated >= read ) ) {
      read = f_st.evaluated + period;
      publish();
      if( const auto b = f_sh.board.least() )   // the incumbent after it
       f_sh.rep.template offer< P >( std::min( *b , inc() ) , o.on_bound );
      }
     continue;
     }

    // nothing to evaluate: send everything, and end if no worker has work
    // and no message is in transit
    if( f_on )
     publish();
    if( f_sh.mail.quiescent( f_id ) )
     return;
    backoff.pause();
    }
   }

  // for on_bound, the slot of the worker lowered to the least bound low of
  // the nodes just received, which are then counted as received, so that
  // their senders no longer cover them
  void covered( Value low ) {
   f_sh.board.set( f_id , std::min( f_sh.board.get( f_id ) , low ) );
   for( const unsigned t : v_tags ) {
    f_sh.got[ t / 2 ].n[ t % 2 ].fetch_add( v_got[ t ] );
    v_got[ t ] = 0;
    }
   v_tags.clear();
   }

  // for on_bound, the slot of the worker set to the least bound of the
  // nodes it covers: those of its queue, its dive, its leaves, and those
  // it sent in an epoch whose nodes are not all received yet; the epoch
  // changes when the other one has all its nodes received
  void publish( void ) {
   const unsigned e = 1 - f_epoch;
   if( f_sent[ e ] == f_sh.got[ f_id ].n[ e ].load() ) {
    f_transit[ e ] = BBValueTraits< Value >::infinity();
    f_epoch = e;
    }
   const Value b = std::min( { f_q.best_bound() ,
                               f_dive ? f_dive->bound
                                      : BBValueTraits< Value >::infinity() ,
                               f_fr.low , f_transit[ 0 ] , f_transit[ 1 ] } );
   if( b != f_sh.board.get( f_id ) )
    f_sh.board.set( f_id , b );
   }

  // pushes a node in the queue
  void push( Item && it ) {
   const Value key = detail::bb_key( f_a.f_p , it.node , it.bound ,
                                      it.depth , f_a.f_options.selection );
   f_q.push( std::move( it.node ) , it.bound , it.depth , key );
   f_obs.on_open_push( f_id , f_q.size() );
   f_st.max_open = std::max( f_st.max_open , f_q.size() );
   }

  // the next node: the dive, or the best of the queue; none if there is
  // none, or if none can improve the incumbent (which empties the queue)
  std::optional< Item > next( void ) {
   if( f_dive ) {
    std::optional< Item > it( std::move( f_dive ) );
    f_dive.reset();
    return( it );
    }
   if( f_q.empty() )
    return( std::nullopt );
   const Value best = f_q.best_bound();
   if( detail::bb_prunable< P >( best , f_sh.inc.value() , f_a.f_options ) ) {
    f_st.pruned_extracted += f_fr.add( f_q , BBLeafKind::pruned );
    return( std::nullopt );
    }
   std::optional< Item > it( f_q.pop() );
   f_obs.on_open_pop( f_id , f_q.size() );
   return( it );
   }

  // sends a child to its owner, shared by the evaluator w first [see
  // BBEvaluator], or keeps it if the worker owns it
  template< class E >
  void send( Item && it , E & w ) {
   const unsigned p = f_sh.p;
   unsigned dst;
   if constexpr( HashedBranchAndBound< P > )
    dst = unsigned( std::uint64_t( f_a.f_p.hash( it.node ) ) % p );
   else
    dst = unsigned( random_below( f_gen , p ) );
   if( dst == f_id ) {
    push( std::move( it ) );
    return;
    }
   detail::bb_share( w , std::as_const( it.node ) );
   unsigned tag = 0;
   if( f_on ) {                       // covered until received
    tag = 2 * f_id + f_epoch;
    f_transit[ f_epoch ] = std::min( f_transit[ f_epoch ] , it.bound );
    ++f_sent[ f_epoch ];
    }
   f_sh.mail.send( f_id , dst , Msg{ std::move( it.node ) , it.bound ,
                                      it.depth , tag } );
   ++f_st.sent;
   f_obs.on_message( f_id , dst , 1 );
   }

  // true if a limit is reached, which ends the search
  bool stop( void ) {
   if( ! detail::bb_limit( f_a.f_options , f_sh.evaluated.load() , f_clock ,
                           f_sh.limit , f_sh.time ) )
    return( false );
   f_sh.mail.stop();
   return( true );
   }

  const DistributedBranchAndBound & f_a;        // the search
  Shared & f_sh;                                // the shared data
  unsigned f_id;                                // the index of the worker
  const Stopwatch & f_clock;                    // the clock of the search
  BBQueue< Node , Value > f_q;                  // its open nodes
  std::optional< Item > f_dive;                 // the node of its dive
  std::mt19937_64 f_gen;                        // the random owners
  std::vector< Item > v_kids;                   // the children of a node
  BBStats f_st;                                 // its counters
  detail::BBFrontier< Node , Value > f_fr;      // its leaves
  bool f_on;                                    // on_bound is given
  unsigned f_epoch = 0;                         // the epoch of its sends
  // by epoch, the least bound of the nodes sent and their number
  Value f_transit[ 2 ] = { BBValueTraits< Value >::infinity() ,
                           BBValueTraits< Value >::infinity() };
  std::uint64_t f_sent[ 2 ] = { 0 , 0 };
  std::vector< std::uint64_t > v_got;           // received, by tag
  std::vector< unsigned > v_tags;               // the tags received
  ADS_NO_UNIQUE_ADDRESS observer_ref< Observer > f_obs;  // the observer
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const P & f_p;                                       ///< the problem
 Options f_options;                           ///< the options
 Executor * f_ex = nullptr;                   ///< given, or nullptr
 ADS_NO_UNIQUE_ADDRESS ObserverSlot< Observer > f_obs;  ///< the observer

 };  // end( class( DistributedBranchAndBound ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_ParallelBranchAndBound */

/*--------------------------------------------------------------------------*/
/*------------------- End File ParallelBranchAndBound.h --------------------*/
/*--------------------------------------------------------------------------*/
