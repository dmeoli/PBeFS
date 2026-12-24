/*--------------------------------------------------------------------------*/
/*---------------------------- File NodePool.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template NodePool of the set of data structures
 * of ADS [see Structures.h], the arena the nodes of A* are allocated from,
 * on the Arena of ADS, its chunks aligned to huge pages; Node.h includes it
 * in place of its own. The arena grows by chunks that never move, so that
 * a growth copies no node. A chunk of at least a huge page (2 MB) is
 * aligned to 2 MB and rounded up to whole huge pages by the
 * HugePageAllocator of ADS, which does not ask the system for huge pages:
 * they back the chunk under the policy always of the transparent huge
 * pages of Linux, or under madvise when the C library asks for them
 * (GLIBC_TUNABLES=glibc.malloc.hugetlb=1) [see the manual, section 3.7].
 * The alignment may add up to 2 MB more of address space, untouched but
 * counted by a limit on it (ulimit -v), and a smaller chunk is taken from
 * the C library as it is. A chunk thus has \f$ 2^{16} \f$ nodes by
 * default if they take less than a huge page, with no such waste, and
 * otherwise as many as take 16 MB at least, so that the waste is at most a
 * quarter of the chunk (an eighth if it is a whole number of huge pages)
 * instead of as much as the chunk itself.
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

#ifndef __PBeFS_ads_NodePool
 #define __PBeFS_ads_NodePool
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <bit>

#include <cstddef>

#include <utility>

#include <vector>

#include "ADS/Contract.h"

#include "ADS/memory/Arena.h"

#include "PBeFS/core/SearchUtils.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS NodePool -----------------------------*/
/*--------------------------------------------------------------------------*/
/// the arena of the nodes, on the Arena of ADS, aligned to huge pages
/** The interface is the one described in Node.h. */
template< class NodeT >
class NodePool : public ADS::Arena< NodeT , ADS::HugePageAllocator< NodeT > > {

 public:

 /// the nodes of a chunk by default: \f$ 2^{16} \f$ if they take less than
 /// a huge page, otherwise the least power of 2 whose chunk takes 16 MB at
 /// least [see the file]

 [[nodiscard]] static constexpr std::size_t default_chunk( void ) noexcept {
  constexpr std::size_t b = std::size_t( 1 ) << 16;
  if( b * sizeof( NodeT ) < ( std::size_t( 1 ) << 21 ) )
   return( b );
  return( std::bit_ceil( ( ( std::size_t( 1 ) << 24 ) + sizeof( NodeT ) -
                           1 ) / sizeof( NodeT ) ) );
  }

 /// constructor, taking the number of nodes of a chunk, a power of 2 (the
 /// node of an index is then found by a shift and a mask)

 explicit NodePool( std::size_t chunk = default_chunk() )
  : ADS::Arena< NodeT , ADS::HugePageAllocator< NodeT > >( chunk ) ,
    f_chunk( chunk ) {}

 /// returns a new (value-initialized) node, whose address never changes;
 /// the first node of a chunk records the chunk for index_of()

 [[nodiscard]] NodeT * allocate( void ) {
  NodeT * p = this->make();
  const std::size_t i = this->size() - 1;
  if( ( std::has_single_bit( f_chunk ) ? ( i & ( f_chunk - 1 ) )
                                       : ( i % f_chunk ) ) == 0 )
   add_chunk( p , i / f_chunk );
  return( p );
  }

 /// all the nodes dropped, the chunks kept: the next node is the first of
 /// the first chunk, a new epoch of the arena, and index_of() finds the
 /// chunks recorded before [see ADS::Arena::clear()]

 void clear( void ) noexcept {
  ADS::Arena< NodeT , ADS::HugePageAllocator< NodeT > >::clear();
  }

 /// the memory of the nodes allocated so far, in bytes (the chunks apart,
 /// as with the other sets)

 [[nodiscard]] std::size_t bytes( void ) const { return( this->usedBytes() ); }

 /// the node allocated i-th, from 0: the store of the places of 8 bytes of
 /// IndexNodeTable [see NodeTable.h]

 [[nodiscard]] NodeT * at( std::size_t i ) const {
  return( const_cast< NodeT * >(
           ADS::Arena< NodeT , ADS::HugePageAllocator< NodeT > >::at( i ) ) );
  }

 /// the index of the node p, which is the last one allocated: the table
 /// asks for it right after its make() has allocated p

 [[nodiscard]] std::size_t index( const NodeT * p ) const {
  ADS_PRE( p == at( this->size() - 1 ) );
  static_cast< void >( p );
  return( this->size() - 1 );
  }

 /// the index of any node p of the pool: \f$ O( 1 ) \f$ for the last one
 /// allocated, otherwise \f$ O( \log c ) \f$ for c chunks, by a binary
 /// search among the chunks sorted by address (ADS::Arena::index() scans
 /// them) (the store of the OPEN list
 /// of 8 bytes, IndexBucketOpenList [see OpenList.h], whose node pushed
 /// again on a cheaper path is not the last one)

 [[nodiscard]] std::size_t index_of( const NodeT * p ) const {
  const std::size_t n = this->size();
  if( p == at( n - 1 ) )
   return( n - 1 );
  const auto c = std::upper_bound( v_chunks.begin() , v_chunks.end() , p ,
                                   []( const NodeT * x , const Chunk & y ) {
                                    return( x < y.first );
                                    } ) - 1;
  ADS_PRE( ( c >= v_chunks.begin() ) && ( p < c->first + f_chunk ) );
  return( c->second * f_chunk + std::size_t( p - c->first ) );
  }

 private:

 /// a chunk: the address of its first node and its number
 using Chunk = std::pair< const NodeT * , std::size_t >;

 /// records the chunk of number k, whose first node is p, unless a former
 /// epoch of the arena did [see ADS::Arena::clear()]
 void add_chunk( const NodeT * p , std::size_t k ) {
  const auto c = std::lower_bound( v_chunks.begin() , v_chunks.end() ,
                                   Chunk( p , 0 ) ,
                                   []( const Chunk & x , const Chunk & y ) {
                                    return( x.first < y.first );
                                    } );
  if( ( c == v_chunks.end() ) || ( c->first != p ) )
   v_chunks.insert( c , Chunk( p , k ) );
  }

 std::size_t f_chunk;                 ///< the nodes of a chunk
 std::vector< Chunk > v_chunks;       ///< the chunks, sorted by address

 };  // end( class( NodePool ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_ads_NodePool */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File NodePool.h ---------------------------*/
/*--------------------------------------------------------------------------*/
