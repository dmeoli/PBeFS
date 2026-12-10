/*--------------------------------------------------------------------------*/
/*---------------------------- File OpenList.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the priority queues of the OPEN list of the set of data
 * structures of ADS [see Structures.h], HeapOpenList, BucketOpenList and
 * IndexBucketOpenList, on the DaryHeap and the BucketQueue of ADS;
 * OpenList.h includes it in place of its own, with the same order of the
 * entries but for the ties of f and g.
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

#ifndef __PBeFS_ads_OpenList
 #define __PBeFS_ads_OpenList
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cstddef>

#include <cstdint>

#include <stdexcept>

#include <type_traits>

#include "ADS/priority/BucketQueue.h"

#include "ADS/priority/DaryHeap.h"

#include "PBeFS/astar/OpenList.h"

#include "PBeFS/astar/structures/ads/NodePool.h"

#include "PBeFS/core/SearchUtils.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS HeapOpenList ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the OPEN list on the DaryHeap of ADS
template< class NodeT , unsigned Arity = 4 >
class HeapOpenList {

 using Cost = node_cost_t< NodeT >;

 public:

 /// pushes a node with its current f and g

 void push( NodeT * node ) { push( node , node->g ); }

 /// pushes a node with the given g (and f = g + h), not reading node->g

 void push( NodeT * node , Cost g ) {
  f_heap.push( Item{ g + node->h , g , node } );
  }

 /// pushes a node with the given g and the given key in place of f [see
 /// Weight]

 void push( NodeT * node , Cost g , Cost key ) {
  f_heap.push( Item{ key , g , node } );
  }

 /// the entry with the smallest f (and the largest g among those)

 [[nodiscard]] OpenEntry< NodeT > top( void ) const {
  return( OpenEntry< NodeT >{ f_heap.top().node , f_heap.top().g } );
  }

 /// the f of top(), or its key if it was pushed with one

 [[nodiscard]] Cost top_f( void ) const { return( f_heap.top().f ); }

 /// removes and returns top()

 OpenEntry< NodeT > pop( void ) {
  const Item x = f_heap.pop();
  return( OpenEntry< NodeT >{ x.node , x.g } );
  }

 /// true if there is no entry

 [[nodiscard]] bool empty( void ) const noexcept {
  return( f_heap.empty() );
  }

 /// the number of entries, the stale ones included

 [[nodiscard]] std::size_t size( void ) const noexcept {
  return( f_heap.size() );
  }

 /// the bytes that an entry takes in the structure

 [[nodiscard]] static constexpr std::size_t entry_bytes( void ) noexcept {
  return( sizeof( Item ) );
  }

 /// no entry, the memory of the heap kept

 void clear( void ) noexcept { f_heap.clear(); }

 private:

 /// an item of the heap
 struct Item {
  Cost f;
  Cost g;
  NodeT * node;
  };

 /// the order of the heap: smaller f first, then larger g
 struct Better {
  bool operator()( const Item & a , const Item & b ) const noexcept {
   return( ( a.f < b.f ) || ( ( a.f == b.f ) && ( a.g > b.g ) ) );
   }
  };

 ADS::DaryHeap< Item , Better , Arity > f_heap;         ///< the heap

 };  // end( class( HeapOpenList ) )

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS BucketOpenList --------------------------*/
/*--------------------------------------------------------------------------*/
/// the OPEN list on the BucketQueue of ADS, for integer costs
template< class NodeT >
class BucketOpenList {

 using Cost = node_cost_t< NodeT >;

 static_assert( std::is_integral_v< Cost > ,
                "BucketOpenList requires an integer cost type" );

 public:

 /// pushes a node with its current f and g

 void push( NodeT * node ) { push( node , node->g ); }

 /// pushes a node with the given g (and f = g + h), not reading node->g

 void push( NodeT * node , Cost g ) { f_queue.push( node , g + node->h , g ); }

 /// pushes a node with the given g and the given key in place of f [see
 /// Weight]

 void push( NodeT * node , Cost g , Cost key ) {
  f_queue.push( node , key , g );
  }

 /// the entry with the smallest f (and the largest g among those)

 [[nodiscard]] OpenEntry< NodeT > top( void ) {
  const auto e = f_queue.topEntry();
  return( OpenEntry< NodeT >{ e.item , e.g } );
  }

 /// the f of top(), or its key if it was pushed with one

 [[nodiscard]] Cost top_f( void ) { return( f_queue.topF() ); }

 /// removes and returns top(), and prefetches the node of the next top(),
 /// which the test of a stale entry reads at the next pop: an expansion
 /// later, at the least, which covers the latency of the memory

 OpenEntry< NodeT > pop( void ) {
  const auto e = f_queue.popEntry();
  if( ! f_queue.empty() )
   prefetch( f_queue.topEntry().item );
  return( OpenEntry< NodeT >{ e.item , e.g } );
  }

 /// true if there is no entry

 [[nodiscard]] bool empty( void ) const noexcept {
  return( f_queue.empty() );
  }

 /// the number of entries, the stale ones included

 [[nodiscard]] std::size_t size( void ) const noexcept {
  return( f_queue.size() );
  }

 /// the bytes that an entry takes in the structure: a cell of the queue,
 /// the node and the index of the next cell

 [[nodiscard]] static constexpr std::size_t entry_bytes( void ) noexcept {
  return( ( sizeof( NodeT * ) + sizeof( std::uint32_t ) +
            alignof( NodeT * ) - 1 ) / alignof( NodeT * ) *
          alignof( NodeT * ) );
  }

 /// no entry, the layers and the cells of the queue kept: the entries
 /// left are popped, in time linear in them

 void clear( void ) {
  while( ! f_queue.empty() )
   static_cast< void >( f_queue.pop() );
  }

 private:

 ADS::BucketQueue< NodeT * , Cost > f_queue;               ///< the queue

 };  // end( class( BucketOpenList ) )

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS IndexBucketOpenList ------------------------*/
/*--------------------------------------------------------------------------*/
/// the OPEN list on the BucketQueue of ADS, for integer costs, whose cells
/// hold the index of the node in its NodePool instead of the pointer
/** The same queue as BucketOpenList, with the same order of the entries,
 * on the cells of 8 bytes of a BucketQueue of 32-bit indices instead of
 * 16: the node of an entry is read through the pool (a shift and a mask),
 * which must outlive the list, and the index of a node pushed is that of
 * the last node allocated, \f$ O( 1 ) \f$, or else found among the
 * chunks of the pool [see NodePool::index_of()], when the node is pushed
 * again on a cheaper path. At most \f$ 2^{32} - 1 \f$ nodes, past which a
 * push throws std::length_error. */
template< class NodeT >
class IndexBucketOpenList {

 using Cost = node_cost_t< NodeT >;

 static_assert( std::is_integral_v< Cost > ,
                "IndexBucketOpenList requires an integer cost type" );

 public:

 /// constructor, taking the pool of the nodes

 explicit IndexBucketOpenList( const NodePool< NodeT > & pool )
  : f_pool( &pool ) {}

 /// pushes a node with its current f and g

 void push( NodeT * node ) { push( node , node->g ); }

 /// pushes a node with the given g (and f = g + h), not reading node->g

 void push( NodeT * node , Cost g ) {
  f_queue.push( index_of( node ) , g + node->h , g );
  }

 /// pushes a node with the given g and the given key in place of f [see
 /// Weight]

 void push( NodeT * node , Cost g , Cost key ) {
  f_queue.push( index_of( node ) , key , g );
  }

 /// the entry with the smallest f (and the largest g among those)

 [[nodiscard]] OpenEntry< NodeT > top( void ) {
  const auto e = f_queue.topEntry();
  return( OpenEntry< NodeT >{ f_pool->at( e.item ) , e.g } );
  }

 /// the f of top(), or its key if it was pushed with one

 [[nodiscard]] Cost top_f( void ) { return( f_queue.topF() ); }

 /// removes and returns top(), and prefetches the node of the next top()
 /// [see BucketOpenList::pop()]

 OpenEntry< NodeT > pop( void ) {
  const auto e = f_queue.popEntry();
  if( ! f_queue.empty() )
   prefetch( f_pool->at( f_queue.topEntry().item ) );
  return( OpenEntry< NodeT >{ f_pool->at( e.item ) , e.g } );
  }

 /// true if there is no entry

 [[nodiscard]] bool empty( void ) const noexcept {
  return( f_queue.empty() );
  }

 /// the number of entries, the stale ones included

 [[nodiscard]] std::size_t size( void ) const noexcept {
  return( f_queue.size() );
  }

 /// the bytes that an entry takes in the structure: a cell of the queue,
 /// the index of the node and the index of the next cell

 [[nodiscard]] static constexpr std::size_t entry_bytes( void ) noexcept {
  return( Queue::cellBytes() );
  }

 /// no entry, the layers and the cells of the queue kept [see
 /// BucketOpenList::clear()]; the pool is not read

 void clear( void ) {
  while( ! f_queue.empty() )
   static_cast< void >( f_queue.pop() );
  }

 private:

 /// the queue of the indices
 using Queue = ADS::BucketQueue< std::uint32_t , Cost >;

 /// the index of node in the pool; throws std::length_error past
 /// \f$ 2^{32} - 1 \f$ nodes
 std::uint32_t index_of( const NodeT * node ) const {
  const std::size_t i = f_pool->index_of( node );
  if( i >= 0xFFFFFFFFu )
   throw( std::length_error( "IndexBucketOpenList: more than 2^32 - 1 "
                             "nodes" ) );
  return( std::uint32_t( i ) );
  }

 const NodePool< NodeT > * f_pool;                         ///< the pool
 Queue f_queue;                                            ///< the queue

 };  // end( class( IndexBucketOpenList ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_ads_OpenList */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File OpenList.h ---------------------------*/
/*--------------------------------------------------------------------------*/
