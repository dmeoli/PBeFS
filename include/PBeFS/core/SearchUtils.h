/*--------------------------------------------------------------------------*/
/*--------------------------- File SearchUtils.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the small helpers shared by the searches: a stopwatch,
 * the placement of the workers on the CPUs and their run on an executor
 * (or in turns on the calling thread),
 * the flow control of the workers on bounded channels and the random
 * numbers of the workers, and the zeroing of all the bytes of a record
 * that goes to a file; the mixing of the bits of a word,
 * the backoff of the waiting workers, the placement on the CPUs, the
 * allocator of huge pages and the prefetch are those of ADS.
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

#ifndef __PBeFS_SearchUtils
 #define __PBeFS_SearchUtils
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <chrono>

#include <cstddef>

#include <cstdint>

#include <cstdlib>

#include <cstring>

#include <exception>

#include <mutex>

#include <stdexcept>

#include <type_traits>

#include <utility>

#include <vector>

#include "ADS/concurrent/Backoff.h"

#include "ADS/dictionary/RandomHashing.h"

#include "ADS/memory/HugePageAllocator.h"

#include "ADS/memory/Prefetch.h"

#include "ADS/parallel/Affinity.h"

#include "ADS/parallel/Executor.h"

#include "ADS/parallel/ThreadPool.h"

#include "PBeFS/core/Params.h"

// the executor on oneTBB, declared so that ConcurrentExecutor refuses it
// without the headers of oneTBB
namespace ADS { class TBBExecutor; }

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------ CONSTANTS AND FUNCTIONS -------------------------*/
/*--------------------------------------------------------------------------*/

/// the size of a cache line, used to keep the data of the workers apart
inline constexpr std::size_t cache_line = 64;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// pins the calling thread to the i-th CPU it may run on, if PBEFS_PIN is set
/** If the environment variable PBEFS_PIN is set to a non-empty value other
 * than 0, binds the calling thread to the i-th CPU (modulo their number) of
 * the affinity mask of the process, where the system allows it [see
 * ADS::pinThread()]; otherwise does nothing. The workers of every search
 * call it at their start, so that they are placed the same way on every
 * executor. */

inline void pin_worker( unsigned i ) noexcept
{
 static const bool pin = [] {
  const char * v = std::getenv( "PBEFS_PIN" );
  return( v && *v && ( v[ 0 ] != '0' ) );
  }();
 if( pin )
  static_cast< void >( ADS::pinThread( i ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the parameters shared by the parallel searches
/** The number of workers, and, for the searches that send their nodes to
 * their owners, the messages in a batch, the steps (expansions or
 * evaluations) between two flushes of the outboxes, and the seed of the
 * random draws of the searches that use one (the queues of MQAStar), a
 * distribution taking its own seed in its constructor; a search may set
 * its own defaults of batch and flush_period (HDA* keeps 64 and 64). The
 * searches on the MultiQueue of ADS (MQAStar, MultiQueueBranchAndBound and
 * the pool of AffinityBranchAndBound) take two more: the stickiness, i.e.,
 * the operations for which a worker keeps the two queues it drew, and the
 * decrements of their shared counter of the pending nodes that a worker
 * gathers before it applies them [see PendingShare]. */

struct ParallelParams {

 unsigned threads = 1;          ///< the number of workers
 std::size_t batch = 64;        ///< nodes packed in a message
 unsigned flush_period = 64;    ///< steps between flushes of outboxes
 std::uint64_t seed = 1;        ///< seed of the draws of a search
 unsigned stickiness = 1;       ///< operations on the same two queues
 unsigned pending_batch = 1;    ///< decrements of the counter gathered

 /// sets to 1 any parameter that is 0
 void normalize( void ) noexcept {
  if( threads == 0 )
   threads = 1;
  if( batch == 0 )
   batch = 1;
  if( flush_period == 0 )
   flush_period = 1;
  if( stickiness == 0 )
   stickiness = 1;
  if( pending_batch == 0 )
   pending_batch = 1;
  }

 };  // end( struct( ParallelParams ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the share of a worker in an atomic counter of the pending nodes
/** A search whose workers share a relaxed queue ends when the counter
 * \f$ m \f$ of the nodes that are in the queue or held by a worker falls to
 * 0, which is exact as long as \f$ m \f$ is never below the true count
 * \f$ \bar m \f$. A worker changes \f$ m \f$ by change( a , r ) for the
 * a nodes it adds and the r it removes: an increase is applied at once,
 * before the new nodes are seen by the others, net of the decrements the
 * worker keeps back, while the decrements are kept back until there are
 * batch of them, or until flush(), which the worker calls before it reads
 * \f$ m \f$ to decide the end. Then \f$ m - \bar m \f$ is the sum of the
 * decrements kept back, never negative, and \f$ m = 0 \f$ read after a
 * flush() still means that no node is left; with batch 1 every change is
 * applied at once, as one atomic step. */

class PendingShare {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 /// the share of a worker in m, the decrements gathered by batch
 PendingShare( std::atomic< std::size_t > & m , unsigned batch ) noexcept
  : f_m( m ) , f_batch( std::max( batch , 1u ) ) {}

 /// a nodes added and r removed by the worker; the value of m after the
 /// change if it was applied, 0 if it was kept back
 std::size_t change( std::size_t a , std::size_t r ) noexcept {
  if( a > r + f_debt ) {
   const std::size_t d = a - r - f_debt;
   f_debt = 0;
   return( f_m.fetch_add( d , std::memory_order_acq_rel ) + d );
   }
  f_debt = f_debt + r - a;   // a <= r + f_debt: never negative
  if( f_debt >= f_batch )
   flush();
  return( 0 );
  }

 /// the decrements kept back applied to m
 void flush( void ) noexcept {
  if( f_debt > 0 ) {
   f_m.fetch_sub( f_debt , std::memory_order_acq_rel );
   f_debt = 0;
   }
  }

 /// m read after flush(), 0 meaning that no node is left
 [[nodiscard]] std::size_t settled( void ) noexcept {
  flush();
  return( f_m.load( std::memory_order_acquire ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 std::atomic< std::size_t > & f_m;    // the shared counter
 std::size_t f_batch;                 // the decrements gathered at most
 std::size_t f_debt = 0;              // the decrements kept back

 };  // end( class( PendingShare ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the parameters of ParallelParams [see Params.h]

template<>
struct params< ParallelParams > {
 using O = ParallelParams;
 static constexpr auto table = std::tuple(
  param( "threads" , &O::threads , "the number of workers" ) ,
  param( "batch" , &O::batch , "the nodes packed in a message" ) ,
  param( "flush_period" , &O::flush_period ,
         "the steps between flushes of the outboxes" ) ,
  param( "seed" , &O::seed , "the seed of the draws of a search" ) ,
  param( "stickiness" , &O::stickiness ,
         "the operations on the same two queues" ) ,
  param( "pending_batch" , &O::pending_batch ,
         "the decrements of the pending count gathered" ) );
 using bases = std::tuple<>;
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// an Executor whose run( p , f ) runs the p calls at the same time
/** The workers of a parallel search wait for each other (for the nodes
 * that another worker sends, at a barrier, for the termination), so the
 * p calls of run( p , f ) must all be running at once, or a worker waits
 * for one that never starts. ADS::TBBExecutor does not promise it: its
 * run() is a parallel loop over the p calls in an arena, which may have
 * fewer threads than p (e.g., when built for more workers than the cores,
 * or with other arenas or a limit on the threads of the process), and it
 * is refused. ADS::ThreadPool, ADS::OpenMPExecutor and
 * ADS::FastFlowExecutor start a thread for each call. The check comes
 * first, so that an ADS::TBBExecutor only declared is refused too. */

template< class Executor >
concept ConcurrentExecutor =
 ( ! std::is_same_v< std::remove_cv_t< Executor > , ADS::TBBExecutor > ) &&
 ADS::WorkerExecutor< Executor >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// runs the workers f( 0 ) , ... , f( p - 1 ) at once on an Executor
/** Calls f( i ) for i = 0 , ... , p - 1 by the run() of *ex, or, if ex is
 * nullptr, of an Executor of p threads built for the purpose, each call on
 * a thread of its own after pin_worker( i ) but on the thread of the caller,
 * which stays where it is, and returns when all the calls have returned. */

template< ConcurrentExecutor Executor , class F >
void run_workers( Executor * ex , unsigned p , F && f )
{
 const auto body = [ & f ]( std::size_t i ) {
  if( ! ADS::isRunCaller() )
   pin_worker( unsigned( i ) );
  f( unsigned( i ) );
  };
 if( ex )
  ex->run( p , body );
 else {
  Executor own( p );
  own.run( p , body );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// runs the workers f( 0 ) , ... , f( p - 1 ) as run_workers() does, and
/// throws again the first exception of the calls once all have returned
/** When a call throws, stop() is called, once and under a lock, so that
 * the other workers end (e.g., by setting the flag that ends the search
 * and waking those that wait), and the exception is thrown again after the
 * last call has returned; the exceptions of the other calls are dropped.
 * The searches whose workers wait for each other must give a stop() that
 * wakes them, or a worker that throws leaves the others waiting. */

template< ConcurrentExecutor Executor , class F , class Stop >
void run_workers( Executor * ex , unsigned p , F && f , Stop && stop )
{
 std::exception_ptr error;
 std::mutex m;
 run_workers( ex , p , [ & ]( unsigned i ) {
  try {
   f( i );
   }
  catch( ... ) {
   const std::lock_guard< std::mutex > guard( m );
   if( ! error ) {
    error = std::current_exception();
    stop();
    }
   }
  } );
 if( error )
  std::rethrow_exception( error );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the executor that runs the workers of a search in turns on the calling
/// thread, without starting any thread
/** The workers of a search written as turns [see run_turns()] take the
 * thread in the order of their indices, each for slice turns in a row (or
 * until it returns), so that the run is the same at every execution, on a
 * machine of one core and where no thread can be started (e.g.,
 * WebAssembly without threads). The workers of a search not written as
 * turns cannot share the thread: run() takes one worker only, as
 * ADS::Sequential does, and throws std::logic_error for more. */

class InterleavedExecutor {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 /// marks the executors on which run_turns() interleaves the turns
 static constexpr bool interleaves = true;

 /// the lock of the data shared by the workers, which never contend
 struct lock_type {
  void lock( void ) noexcept {}
  void unlock( void ) noexcept {}
  [[nodiscard]] bool try_lock( void ) noexcept { return( true ); }
  };

 /// constructor, taking the number of the workers (unused) and the turns
 /// of a worker in a row (0 is 1)
 explicit InterleavedExecutor( std::size_t = 1 , unsigned slice = 1 )
  noexcept : f_slice( slice ? slice : 1 ) {}

 /// the number of threads, 1
 [[nodiscard]] static constexpr std::size_t concurrency( void ) {
  return( 1 );
  }

 /// the calls f( 0 ) , ... , f( n - 1 ), in this order
 template< class F >
 static void bulk( std::size_t n , F && f ) {
  for( std::size_t i = 0 ; i < n ; ++i )
   f( i );
  }

 /// the call f( 0 ), if p = 1 (none if p = 0)
 template< class F >
 static void run( std::size_t p , F && f ) {
  if( p > 1 )
   throw( std::logic_error( "InterleavedExecutor::run: the workers of "
                            "this search are not written as turns" ) );
  if( p == 1 )
   f( 0 );
  }

 /// the turns of a worker in a row
 [[nodiscard]] unsigned slice( void ) const noexcept { return( f_slice ); }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 unsigned f_slice;                         ///< the turns of a worker in a row

 };  // end( class( InterleavedExecutor ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// an Executor on which the turns of the workers are interleaved on the
/// calling thread [see InterleavedExecutor]

template< class Executor >
concept InterleavesTurns = Executor::interleaves;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// runs the workers 0 , ... , p - 1 of a search written as turns
/** turn( i ) makes a turn of the loop of the worker i and returns false
 * when the worker has ended. On an InterleavedExecutor the workers that
 * have not ended make their turns in the order of their indices, slice
 * turns each [see InterleavedExecutor]; on any other executor each worker
 * calls turn( i ) until it returns false, on a thread of its own [see
 * run_workers()]. */

template< ConcurrentExecutor Executor , class T >
void run_turns( Executor * ex , unsigned p , T && turn )
{
 if constexpr( InterleavesTurns< Executor > ) {
  const unsigned k = ex ? ex->slice() : 1;
  std::vector< char > live( p , 1 );
  for( unsigned left = p ; left > 0 ; )
   for( unsigned i = 0 ; i < p ; ++i )
    for( unsigned j = 0 ; live[ i ] && ( j < k ) ; ++j )
     if( ! turn( i ) ) {
      live[ i ] = 0;
      --left;
      }
  }
 else
  run_workers( ex , p , [ & turn ]( unsigned i ) {
   while( turn( i ) ) {}
   } );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// runs the workers 0 , ... , p - 1 of a search written as turns, as
/// run_turns() does, and throws again the first exception of a turn once
/// all the workers have returned, calling stop() when a turn throws [see
/// run_workers( ex , p , f , stop )]; on an InterleavedExecutor the
/// exception leaves at once, since no other worker runs

template< ConcurrentExecutor Executor , class T , class Stop >
void run_turns( Executor * ex , unsigned p , T && turn , Stop && stop )
{
 if constexpr( InterleavesTurns< Executor > )
  run_turns( ex , p , std::forward< T >( turn ) );
 else
  run_workers( ex , p , [ & turn ]( unsigned i ) {
   while( turn( i ) ) {}
   } , std::forward< Stop >( stop ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// hints the processor to bring the cache line of p in, to be read once
/// more soon: ADS::prefetch with a low locality

inline void prefetch( const void * p ) noexcept
{
 ADS::prefetch( p , ADS::Locality::Low );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a real number in [ 0 , 1 ) from the next word of a 64-bit generator
/** The distributions of \<random\> are not the same on every standard
 * library, while the words of std::mt19937_64 are; this and random_below()
 * draw from those words directly, so that a seed gives the same instance on
 * every platform. */

template< class Gen >
[[nodiscard]] double random_unit( Gen & gen )
{
 return( double( std::uint64_t( gen() ) >> 11 ) * 0x1.0p-53 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// an integer in [ 0 , n ) from the next word of a 64-bit generator, n > 0

template< class Gen >
[[nodiscard]] std::uint64_t random_below( Gen & gen , std::uint64_t n )
{
 return( std::uint64_t( gen() ) % n );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

namespace detail {

 /// all the bytes of x 0, padding included, which a value-initialization
 /// need not set: a record of a search on the disk is made so before its
 /// fields are set, in the storage from which it is written, so that its
 /// padding goes to the file as 0
 template< class T > requires std::is_trivially_copyable_v< T >
 void zero_bytes( T & x ) noexcept {
  std::memset( static_cast< void * >( &x ) , 0 , sizeof( T ) );
  }

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS Stopwatch -----------------------------*/
/*--------------------------------------------------------------------------*/
/// a wall-clock stopwatch, started at construction

class Stopwatch {

 public:

 Stopwatch( void ) : f_start( std::chrono::steady_clock::now() ) {}

 /// the seconds elapsed since the construction
 [[nodiscard]] double seconds( void ) const {
  return( std::chrono::duration< double >(
                       std::chrono::steady_clock::now() - f_start ).count() );
  }

 private:

 std::chrono::steady_clock::time_point f_start;     ///< the start time

 };  // end( class( Stopwatch ) )

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS OutboxHold ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the flow control of a worker on a mailbox of ADS with bounded channels
/** A bounded family of channels [see ADS::MeshChannels] may take only part
 * of a push, the rest staying in the outbox of the sender, which the
 * mailbox tries again at the next batch [see ADS::Mailbox]. A worker that
 * goes on expanding while its receiver does not run (more workers than
 * cores, or a core taken by another process) piles up in that outbox,
 * behind the messages refused, all those it generates for the receiver:
 * the receiver drains its channel only while the sender is descheduled,
 * and the sender refills it only while the receiver is, so that each turn
 * of the scheduler moves at most the capacity of a channel, the messages
 * of least f wait behind the others, and both workers expand ever farther
 * above the optimum, the outbox growing without bound. The workers send
 * through send(), which counts the messages, and call held() at each turn
 * of their loop, after their poll and before an expansion: while no push
 * has been refused each of the p outboxes of a worker holds fewer than
 * batch messages, so that more than p ( batch - 1 ) messages sent and not
 * yet pushed mean a push refused, and held() then flushes the outboxes and
 * is true if something is still left in them; the worker expands nothing
 * while held() is true, and keeps polling its inbox, which empties the
 * channels that the others are waiting to push into. With channels that
 * are not bounded held() is false and costs nothing.
 *
 * A worker that holds still polls, so that no cycle of workers waits for
 * each other, and one that waits on another one gives it the processor by
 * the backoff of the loop; holding changes only the order of the
 * expansions, never the nodes sent, the pruning or the detection of the
 * end, and a search correct whatever the order in which its workers expand
 * stays correct, with as many expansions as one in which the held worker
 * is slower. restart() starts a new computation of the mailbox, whose
 * outboxes are then empty [see ADS::Mailbox::rearm()]. */

template< class Mailbox >
class OutboxHold {

 public:

 /// the flow control of the worker me on mail, whose outboxes are empty,
 /// which pushes batches of batch messages
 OutboxHold( Mailbox & mail , unsigned me , std::size_t batch )
  : f_mail( & mail ) , f_me( me ) ,
    f_hold( mail.size() * ( batch > 0 ? batch - 1 : 0 ) ) ,
    f_base( mail.sent( me ) ) {}

 /// x sent to the worker to
 void send( unsigned to , typename Mailbox::Message x ) {
  f_mail->send( f_me , to , std::move( x ) );
  ++f_handed;
  }

 /// x sent to the worker to with the merge of the coalescing of the
 /// mailbox, counted only if it is not merged into a message pending, which
 /// is then never pushed by itself
 template< class F >
 void send( unsigned to , typename Mailbox::Message x , F && merge ) {
  const auto merged = f_mail->merged( f_me );
  f_mail->send( f_me , to , std::move( x ) , std::forward< F >( merge ) );
  if( f_mail->merged( f_me ) == merged )
   ++f_handed;
  }

 /// true if a push has been refused and a flush leaves messages in the
 /// outboxes: the worker then expands nothing, and polls again; false once
 /// the mailbox has stopped
 [[nodiscard]] bool held( void ) {
  if constexpr( Mailbox::Channels::bounded ) {
   if( ( f_handed - ( f_mail->sent( f_me ) - f_base ) <= f_hold ) ||
       f_mail->stopped() )
    return( false );
   return( ! f_mail->flush( f_me ) );
   }
  else
   return( false );
  }

 /// the start of a new computation of the mailbox, with empty outboxes
 void restart( void ) {
  f_handed = 0;
  f_base = f_mail->sent( f_me );
  }

 private:

 Mailbox * f_mail;                     ///< the mailbox
 unsigned f_me;                        ///< the worker
 std::uint64_t f_hold;                 ///< the most held below a batch
 std::uint64_t f_base;                 ///< pushed before the computation
 std::uint64_t f_handed = 0;           ///< sent in the computation

 };  // end( class( OutboxHold ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_SearchUtils */

/*--------------------------------------------------------------------------*/
/*------------------------- End File SearchUtils.h -------------------------*/
/*--------------------------------------------------------------------------*/
