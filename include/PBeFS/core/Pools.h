/*--------------------------------------------------------------------------*/
/*------------------------------ File Pools.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the pools of open nodes shared by the workers of a
 * parallel search of either family: the concept WorkPool, which states what
 * a scheme asks of a pool (push, pop and drain by the index of the worker,
 * the least bound held, the size, the nodes left at the end), the
 * capability ChoosingPool (a pop that lets the caller choose among the best
 * entries), the bound NoBound of a pool that keeps none, the counter
 * PendingCount of the nodes in a pool or held by a worker, which a
 * scheme keeps for its termination, and two pools: MultiQueuePool on the
 * MultiQueue of ADS and StealPool on its frontier of work stealing. A
 * scheme written on the concept takes either, and a pool of ADS that
 * models it replaces them where they are named.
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

#ifndef __PBeFS_Pools
 #define __PBeFS_Pools
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <atomic>

#include <concepts>

#include <cstddef>

#include <cstdint>

#include <functional>

#include <iterator>

#include <memory>

#include <optional>

#include <utility>

#include <vector>

#include "PBeFS/core/SearchUtils.h"

#include "ADS/concurrent/MultiQueue.h"

#include "ADS/concurrent/StealablePriorityQueue.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// the bound of a pool that keeps none, either because the key is already
/// the bound (the f of A*) or because the queue does not order by it (the
/// MultiQueue): the entries then have a key and an item only

struct NoBound {};

/*--------------------------------------------------------------------------*/
/// a pool of open nodes shared by the workers of a parallel search, each
/// worker by its index w (the index workers() being that of the caller
/// outside the workers, e.g., to put the first nodes in):
/// - push( w , k , b , x ): puts the item x of key k and bound b in;
/// - pop( w ): an entry (that of the queue of ADS beneath: the key, the
///   item and, unless the bound is NoBound, the bound), nothing if the
///   worker found none (which does not mean that the pool is empty: the
///   end is told by the scheme, see PendingCount, or by the pool if it
///   keeps one);
/// - min_bound( w ): the least bound of the entries that w sees, nothing if
///   unknown or none (possibly stale: a bound read late is not larger than
///   that of the nodes open from then on);
/// - size(), empty(): approximate while the workers run;
/// - drain( w , f ): f( entry ) on every entry of w, which leave the pool
///   (pruned by the incumbent), and their number;
/// - leftovers( f ): f( entry ) on every entry left once the workers have
///   returned (a search stopped by a limit keeps them as open leaves), and
///   their number.
/// The cost of each operation is that of the pool modeling it; none
/// allocates outside of the storage of the entries.

template< class P >
concept WorkPool = requires( P & p , const P & cp , std::size_t w ,
                             typename P::key_type k ,
                             typename P::bound_type b ,
                             typename P::item_type x ,
                             void ( *f )( typename P::entry_type && ) ) {
 typename P::key_type;
 typename P::bound_type;
 typename P::item_type;
 typename P::entry_type;
 { cp.workers() } -> std::convertible_to< std::size_t >;
 p.push( w , k , b , std::move( x ) );
 { p.pop( w ) } -> std::same_as< std::optional< typename P::entry_type > >;
 { cp.min_bound( w ) } ->
  std::same_as< std::optional< typename P::bound_type > >;
 { cp.size() } -> std::convertible_to< std::size_t >;
 { cp.empty() } -> std::convertible_to< bool >;
 { p.drain( w , f ) } -> std::convertible_to< std::size_t >;
 { p.leftovers( f ) } -> std::convertible_to< std::size_t >;
 };

/*--------------------------------------------------------------------------*/
/// a WorkPool whose pop( w , c ) takes a choice c of the caller: of the
/// entry among the best ones of w (the selection by locality of a B&B), or
/// of the workers from which w steals when it has none (StealPool, with c(
/// w ) the victim); a capability read with if constexpr, not a part of
/// WorkPool

template< class P , class C >
concept ChoosingPool = WorkPool< P > &&
 requires( P & p , std::size_t w , C c ) {
  { p.pop( w , c ) } ->
   std::same_as< std::optional< typename P::entry_type > >;
  };

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS PendingCount ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the number of the open nodes in a pool or held by a worker, by which a
/// scheme whose pool does not tell its end decides it
/** A worker that processes a node of the pool and makes k nodes of it
 * replaces it by them in one step, before pushing them, by replace( k ), so
 * that the count never misses a node that is still to be processed; a node
 * dropped (pruned at its extraction) is drop(); the search is over when a
 * worker finds the pool empty and none() is true. Each operation is one
 * atomic instruction on a line of cache of its own (acquire and release),
 * and replace( 1 ) is none. A worker that keeps back its decrements does
 * so through its share() [see PendingShare]. */

class PendingCount {

 public:

 /// constructor, taking the number of the first nodes

 explicit PendingCount( std::size_t n = 0 ) : f_n( n ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the number of the first nodes, before the workers start

 void set( std::size_t n ) { f_n.store( n ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// k nodes more, e.g., spawned as tasks or given to another worker

 void add( std::size_t k ) {
  f_n.fetch_add( k , std::memory_order_acq_rel );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// a node processed replaced by the k nodes made of it; the number after
 /// the replacement, or 0 if k = 1 (nothing changes, nothing is read)

 std::size_t replace( std::size_t k ) {
  if( k == 1 )
   return( 0 );
  return( f_n.fetch_add( k - 1 , std::memory_order_acq_rel ) + k - 1 );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// a node dropped without being processed

 void drop( void ) { f_n.fetch_sub( 1 , std::memory_order_acq_rel ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// true if no node is open

 [[nodiscard]] bool none( void ) const {
  return( f_n.load( std::memory_order_acquire ) == 0 );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the share of a worker in the count, which keeps back up to batch of
 /// its decrements [see PendingShare]: change( k , 1 ) is replace( k ),
 /// change( 0 , 1 ) is drop() and settled() == 0 is none(), each
 /// decrement being applied at once with batch 1

 [[nodiscard]] PendingShare share( unsigned batch ) {
  return( PendingShare( f_n , batch ) );
  }

 private:

 alignas( cache_line ) std::atomic< std::size_t > f_n;  ///< the count

 };  // end( class( PendingCount ) )

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS MultiQueuePool --------------------------*/
/*--------------------------------------------------------------------------*/
/// the WorkPool on the MultiQueue of ADS: 2 p queues under locks, a pop
/// from the better of two drawn at random
/** The handles of the workers are kept inside, each on lines of its own,
 * that of the caller outside the workers made first (the draws of each
 * handle follow from the order in which they are made, which makes the run
 * with one worker repeatable). A pop is relaxed (it may not give the least
 * key), the pool does not know its least bound (min_bound() is nothing),
 * and the end is told by a PendingCount of the scheme. The entries are
 * those of the MultiQueue, a key and an item, so that a pop moves the item
 * once: a scheme that prunes by a bound other than the key keeps it in the
 * item. */

template< class K , class T , class Less = std::less< K > >
class MultiQueuePool {

 using Mq = ADS::MultiQueue< K , T , Less >;
 using Handle = typename Mq::Handle;

 public:

 using key_type = K;                           ///< the type of the keys
 using bound_type = NoBound;                   ///< no bound
 using item_type = T;                          ///< the type of the items
 using entry_type = typename Mq::Entry;        ///< key and item

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// constructor, taking the number of the workers p (the MultiQueue has
 /// 2 p queues), the seed of the draws and the stickiness, the operations
 /// for which a handle keeps the two queues it drew [see
 /// ParallelParams::stickiness]

 explicit MultiQueuePool( std::size_t p , std::uint64_t seed = 1 ,
                          unsigned stickiness = 1 )
  : f_q( 2 * p , stickiness , seed ) , f_p( p ) {
  Handle out = f_q.handle();     // that of the caller, drawn first
  f_h.reserve( p + 1 );
  for( std::size_t i = 0 ; i < p ; ++i )
   f_h.push_back( Slot{ f_q.handle() } );
  f_h.push_back( Slot{ std::move( out ) } );
  }

 MultiQueuePool( const MultiQueuePool & ) = delete;
 MultiQueuePool & operator=( const MultiQueuePool & ) = delete;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the number of the workers

 [[nodiscard]] std::size_t workers( void ) const { return( f_p ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// puts the item x of key k in, by the worker w

 void push( std::size_t w , K k , NoBound , T x ) {
  handle( w ).push( k , std::move( x ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// moves the entries of [ first , last ) in, by the worker w, under one
 /// lock (the children of a node)

 template< class It >
 void push_all( std::size_t w , It first , It last ) {
  handle( w ).pushAll( std::make_move_iterator( first ) ,
                       std::make_move_iterator( last ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// an entry, by the worker w; nothing if a scan of all the queues found
 /// them empty

 std::optional< entry_type > pop( std::size_t w ) {
  return( handle( w ).tryPop() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// nothing: the pool does not know its least bound

 [[nodiscard]] std::optional< NoBound > min_bound( std::size_t ) const {
  return( std::nullopt );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the number of the entries, approximate while the workers run

 [[nodiscard]] std::size_t size( void ) const { return( f_q.size() ); }

 [[nodiscard]] bool empty( void ) const { return( f_q.empty() ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// f( entry ) on the entries that the worker w pops until it finds none,
 /// and their number

 template< class F >
 std::size_t drain( std::size_t w , F && f ) {
  std::size_t n = 0;
  for( auto e = pop( w ) ; e ; e = pop( w ) , ++n )
   f( std::move( *e ) );
  return( n );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// f( entry ) on the entries left, once the workers have returned, and
 /// their number

 template< class F >
 std::size_t leftovers( F && f ) {
  std::size_t n = 0;
  Handle h = f_q.handle();
  for( auto e = h.tryPop() ; e ; e = h.tryPop() , ++n )
   f( std::move( *e ) );
  return( n );
  }

 private:

 // the handle of the worker w, or of the caller outside if w = p
 Handle & handle( std::size_t w ) {
  return( f_h[ w ].h );
  }

 // a handle on lines of its own
 struct alignas( cache_line ) Slot {
  Handle h;
  };

 Mq f_q;                                        ///< the queues
 std::size_t f_p;                               ///< the workers
 std::vector< Slot > f_h;                       ///< the handles

 };  // end( class( MultiQueuePool ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS StealPool ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the WorkPool on the frontier of work stealing of ADS: a queue per
/// worker, from which the others steal when theirs is empty
/** The frontier with its own members (stop(), stopped(), run( ex , f ),
 * steals(), queue( w )) and those of the concept; the frontier tells the
 * end itself (a pop that finds nothing means that no worker holds a node),
 * and min_bound( w ) is the least bound of the queue of w, kept by the
 * queue. pop( w , choose ) is the choice among the best entries of the
 * queue. */

template< class K , class B , class T , class Less = std::less< K > >
class StealPool : public ADS::StealingFrontier< K , T , Less , B > {

 using Base = ADS::StealingFrontier< K , T , Less , B >;

 public:

 using key_type = K;                           ///< the type of the keys
 using bound_type = B;                         ///< the type of the bounds
 using item_type = T;                          ///< the type of the items
 using entry_type = typename Base::Entry;      ///< the type of the entries

 using Base::Base;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the least bound of the queue of w, nothing if it is empty

 [[nodiscard]] std::optional< B > min_bound( std::size_t w ) const {
  return( Base::minBound( w ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the number of the entries of all the queues, approximate while the
 /// workers run

 [[nodiscard]] std::size_t size( void ) const {
  std::size_t n = 0;
  for( std::size_t i = 0 ; i < Base::workers() ; ++i )
   n += const_cast< StealPool * >( this )->queue( i ).size();
  return( n );
  }

 [[nodiscard]] bool empty( void ) const { return( size() == 0 ); }

 };  // end( class( StealPool ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Pools */

/*--------------------------------------------------------------------------*/
/*---------------------------- End File Pools.h ----------------------------*/
/*--------------------------------------------------------------------------*/
