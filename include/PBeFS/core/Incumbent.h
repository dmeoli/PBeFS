/*--------------------------------------------------------------------------*/
/*---------------------------- File Incumbent.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the incumbent shared by the workers of a parallel search
 * of either family: the class SharedIncumbent, whose value (the best known
 * in the minimization) the workers read without a lock when they prune, and
 * whose improvement takes a lock, checks the value again and updates what
 * goes with it (the node of a B&B, the goal and the improvements of an
 * anytime search of a Domain) under it, and the struct GoalRecord, which is
 * what goes with it in the searches of a Domain. BBIncumbent of the B&B
 * derives from SharedIncumbent.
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

#ifndef __PBeFS_Incumbent
 #define __PBeFS_Incumbent
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <atomic>

#include <functional>

#include <mutex>

#include <type_traits>

#include <utility>

#include <variant>

#include <vector>

#include "ADS/Portable.h"

#include "PBeFS/core/SearchUtils.h"

#ifdef ADS_SANITIZE_THREAD
 #include <sanitizer/tsan_interface.h>
#endif

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// true if std::atomic< V > exists and is always lock-free

template< class V , bool = std::is_trivially_copyable_v< V > >
struct lock_free_value : std::false_type {};

template< class V >
struct lock_free_value< V , true >
 : std::bool_constant< std::atomic< V >::is_always_lock_free > {};

/*--------------------------------------------------------------------------*/
/// what goes with the incumbent of a parallel search of a Domain: the goal
/// of the best path found and, for an anytime search, the incumbents in the
/// order they were found

template< class Goal , class Improvement >
struct GoalRecord {
 Goal goal{};                                  ///< the best goal found
 std::vector< Improvement > improvements;      ///< those of an anytime one
 };

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS SharedIncumbent --------------------------*/
/*--------------------------------------------------------------------------*/
/// the incumbent shared by the workers of a parallel search
/** The value v (the best known, in the minimization) and a Payload that
 * goes with it (the node of a B&B, a GoalRecord of a search of a Domain,
 * std::monostate if nothing). When V has a lock-free std::atomic, value()
 * is one relaxed load, so that a worker reads it without a lock at every
 * pruning test; a value read late is only larger than the true one, which
 * prunes less and never wrongly, since the value only decreases. An
 * improvement first compares with that load and returns at once if it is
 * not one, then takes the lock, compares again and stores the value and
 * updates the Payload under it; improvements are rare (one per incumbent),
 * so the lock costs nothing on the path of an expansion. For another V
 * (e.g., the rationals of an exact arithmetic) value() takes the lock too.
 * The Payload is read by payload() once the workers have been joined, which
 * orders it after every write. The value has a line of cache to itself, and
 * the mutex and the Payload start the next one, so that an improvement does
 * not write the line that every worker reads. Less orders the values (the
 * smaller is the better), std::less by default.
 *
 * Under the sanitizer of threads (ADS_SANITIZE_THREAD defined) the
 * destructor tells it that the mutex is gone: std::mutex has nothing to
 * destroy, so that the sanitizer would keep the mutex of an incumbent on
 * the stack, taken under the mutex of the run of an Executor, and take the
 * mutex of a later Executor at the same address for the same mutex, and
 * then report a cycle of the order of the locks that no run has.
 *
 * It is not the incumbent of a sequential search, which needs no lock
 * [see GraphIncumbent and TreeIncumbent], nor that of a scheme that holds
 * every shared datum under one lock of its own (PA*SE, the master of a
 * farm), which reads and writes a plain value under it. */

template< class V , class Payload = std::monostate ,
          class Less = std::less< V > >
class SharedIncumbent {

 public:

 /// constructor, taking the initial value (the infinity of V if none)

 explicit SharedIncumbent( V v ) : f_line{ v } {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// destructor: the end of the mutex, told to the sanitizer of threads

 ~SharedIncumbent() {
  #ifdef ADS_SANITIZE_THREAD
   __tsan_mutex_destroy( & f_m , 0 );
  #endif
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the current value: one relaxed load, or a read under the lock if V
 /// has no lock-free std::atomic

 [[nodiscard , gnu::always_inline]] V value( void ) const {
  if constexpr( c_atomic )
   return( f_line.v.load( std::memory_order_relaxed ) );
  else {
   std::lock_guard< std::mutex > guard( f_m );
   return( f_line.v );
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// offers the value v: if it is smaller than the current one, stores it
 /// and calls f( payload ) under the lock, and returns true; out of line,
 /// since it is called once per goal or feasible leaf, so that the
 /// expansion that calls it stays as small as it would be without it

 template< class F >
 [[gnu::cold , gnu::noinline]] bool improve( V v , F && f ) {
  if( c_atomic && ! f_less( v , value() ) )
   return( false );
  std::lock_guard< std::mutex > guard( f_m );
  if( ! f_less( v , stored() ) )
   return( false );
  if constexpr( c_atomic )
   f_line.v.store( v , std::memory_order_relaxed );
  else
   f_line.v = v;
  std::forward< F >( f )( f_payload );
  return( true );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// lowers the value to v if better( v , z ) holds of the current value z,
 /// by a compare and swap that never raises it, with no lock and the
 /// Payload untouched (under the lock if V has no lock-free std::atomic),
 /// and returns true if it did: for a bound that comes with nothing to
 /// record, e.g., a goal generated by an exhaustive search, whose goal is
 /// recorded apart under locked(), where it may be called only if V has a
 /// lock-free std::atomic; better is the order of the values of the caller
 /// (e.g., cheaper with a tolerance), Less if omitted

 template< class Better >
 bool lower( V v , Better && better ) {
  if constexpr( c_atomic ) {
   V z = f_line.v.load( std::memory_order_relaxed );
   while( better( v , z ) )
    if( f_line.v.compare_exchange_weak( z , v ,
                                        std::memory_order_relaxed ) )
     return( true );
   return( false );
   }
  else {
   std::lock_guard< std::mutex > guard( f_m );
   if( ! better( v , f_line.v ) )
    return( false );
   f_line.v = v;
   return( true );
   }
  }

 bool lower( V v ) { return( lower( v , f_less ) ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( payload ) under the lock, and returns what it returns: for
 /// what is recorded without an improvement (the incumbent of an iteration
 /// of an anytime search, the first goal of a search that stops at it)

 template< class F >
 [[gnu::cold , gnu::noinline]] decltype( auto ) locked( F && f ) {
  std::lock_guard< std::mutex > guard( f_m );
  return( std::forward< F >( f )( f_payload ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the value to v, keeping the Payload; only while no worker runs
 /// (between the iterations of a search)

 void reset( V v ) {
  if constexpr( c_atomic )
   f_line.v.store( v , std::memory_order_relaxed );
  else
   f_line.v = v;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the Payload; only once the workers have been joined, or under locked()

 [[nodiscard]] Payload & payload( void ) noexcept { return( f_payload ); }

 [[nodiscard]] const Payload & payload( void ) const noexcept {
  return( f_payload );
  }

 protected:

 /// true if the value is a lock-free std::atomic
 static constexpr bool c_atomic = lock_free_value< V >::value;

 private:

 // the value, read under the lock
 [[nodiscard]] V stored( void ) const {
  if constexpr( c_atomic )
   return( f_line.v.load( std::memory_order_relaxed ) );
  else
   return( f_line.v );
  }

 // the value, alone on its lines of cache
 struct alignas( cache_line ) Line {
  std::conditional_t< c_atomic , std::atomic< V > , V > v;
  };

 static_assert( ( alignof( Line ) == cache_line ) &&
                ( sizeof( Line ) % cache_line == 0 ) ,
                "SharedIncumbent: the value must fill its lines of cache" );

 Line f_line;                                   ///< the value
 alignas( cache_line ) mutable std::mutex f_m;  ///< protects the rest
 Payload f_payload{};                           ///< what goes with it
 ADS_NO_UNIQUE_ADDRESS Less f_less;             ///< the order

 };  // end( class( SharedIncumbent ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Incumbent */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File Incumbent.h --------------------------*/
/*--------------------------------------------------------------------------*/
