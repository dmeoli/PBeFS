/*--------------------------------------------------------------------------*/
/*---------------------------- File NodePool.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template NodePool of the set of data structures
 * of ADS [see Structures.h], the arena the nodes of A* are allocated from,
 * on the Arena of ADS, on huge pages; Node.h includes it in place of its
 * own. The arena grows by chunks that never move, so that a growth copies
 * no node; a chunk takes 16 MB at least by default, since the allocator of
 * huge pages may add up to a huge page of 2 MB to align it and round it up
 * to whole ones, address space that a limit on it (ulimit -v) counts
 * although no page of it is touched, which is thus at most a quarter of
 * the chunk (an eighth if the chunk is a whole number of huge pages)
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
/// the arena of the nodes, on the Arena of ADS, on huge pages
/** The interface is the one described in Node.h. */
template< class NodeT >
class NodePool : public ADS::Arena< NodeT , ADS::HugePageAllocator< NodeT > > {

 public:

 /// the nodes of a chunk by default: the least power of 2, at least
 /// \f$ 2^{16} \f$, whose chunk takes 16 MB at least [see the file]

 [[nodiscard]] static constexpr std::size_t default_chunk( void ) noexcept {
  return( std::bit_ceil( std::max( std::size_t( 1 ) << 16 ,
                                   ( ( std::size_t( 1 ) << 24 ) +
                                     sizeof( NodeT ) - 1 ) /
                                   sizeof( NodeT ) ) ) );
  }

 /// constructor, taking the number of nodes of a chunk, a power of 2 (the
 /// node of an index is then found by a shift and a mask)

 explicit NodePool( std::size_t chunk = default_chunk() )
  : ADS::Arena< NodeT , ADS::HugePageAllocator< NodeT > >( chunk ) {}

 /// returns a new (value-initialized) node, whose address never changes

 [[nodiscard]] NodeT * allocate( void ) { return( this->make() ); }

 /// the memory of the nodes allocated so far, in bytes (the chunks apart,
 /// as with the other sets)

 [[nodiscard]] std::size_t bytes( void ) const { return( this->usedBytes() ); }

 /// the node allocated i-th, from 0: the store of the places of 8 bytes of
 /// IndexNodeTable [see NodeTable.h]

 [[nodiscard]] NodeT * at( std::size_t i ) const {
  return( const_cast< NodeT * >( &this->begin()[ std::ptrdiff_t( i ) ] ) );
  }

 /// the index of the node p, which is the last one allocated: the table
 /// asks for it right after its make() has allocated p

 [[nodiscard]] std::size_t index( const NodeT * p ) const {
  ADS_PRE( p == at( this->size() - 1 ) );
  static_cast< void >( p );
  return( this->size() - 1 );
  }

 };  // end( class( NodePool ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_ads_NodePool */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File NodePool.h ---------------------------*/
/*--------------------------------------------------------------------------*/
