/*--------------------------------------------------------------------------*/
/*---------------------------- File NodeTable.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class templates NodeTable and IndexNodeTable of the
 * set of data structures of ADS [see Structures.h], the closed list of A*
 * on the PointerTable of ADS, with places of 16 bytes aligned to huge pages
 * (2 MB, which the system is not asked for [see NodePool.h]) and of 8
 * bytes on pages of 0s (ExactSize of ADS): slots_for( n ) is
 * \f$ \max\{ 16 , \lceil 10 n / 7 \rceil \} \f$, so that a table built
 * with it holds the n nodes at the load \f$ 7 / 10 \f$, and a table grows
 * to the least power of 2 at least \f$ 3 / 2 \f$ of its places, i.e.,
 * doubles from a power of 2, as a table built with 1024 places does.
 * After a reset() the table records the hashes of the nodes it inserts, as
 * long as they are at most a sixteenth of its places, and the next reset()
 * empties only their places [see ADS::PointerTable::clear()], or all of
 * them if more nodes were inserted; a table that has grown is built again
 * with its first places. NodeTable.h includes it in place of its own.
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

#ifndef __PBeFS_ads_NodeTable
 #define __PBeFS_ads_NodeTable
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cstddef>

#include <cstdint>

#include <span>

#include <utility>

#include <vector>

#include "ADS/dictionary/PointerTable.h"

#include "ADS/memory/HugePageAllocator.h"

#include "PBeFS/astar/Node.h"

#include "PBeFS/core/SearchUtils.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS NodeTable -----------------------------*/
/*--------------------------------------------------------------------------*/
/// the closed list, on the PointerTable of ADS, aligned to huge pages
/** The interface is the one described in NodeTable.h. */
template< class NodeT >
class NodeTable
 : public ADS::PointerTable< NodeT , ADS::StateEqual ,
                            ADS::HugePageAllocator< std::byte > ,
                            ADS::WithPlaces< ADS::WidePlaces ,
                                             ADS::NoObservers ,
                                             ADS::ExactSize > > {

 using Table = ADS::PointerTable< NodeT , ADS::StateEqual ,
                                  ADS::HugePageAllocator< std::byte > ,
                                  ADS::WithPlaces< ADS::WidePlaces ,
                                                   ADS::NoObservers ,
                                                   ADS::ExactSize > >;

 public:

 /// the number of slots that holds n nodes without growing

 [[nodiscard]] static std::size_t slots_for( std::size_t n ) noexcept {
  return( Table::slotsFor( n ) );
  }

 /// constructor, taking the initial number of slots

 explicit NodeTable( std::size_t capacity = 1024 )
  : Table( capacity ) , f_first( this->capacity() ) {}

 /// constructor, taking the initial number of slots and the pool of the
 /// nodes, which the places of 16 bytes do not need

 NodeTable( std::size_t capacity , const NodePool< NodeT > & )
  : NodeTable( capacity ) {}

 /// looks up a state, inserting the node returned by make() if it is
 /// absent [see NodeTable.h], whose hash is recorded for reset() if there
 /// is room for it

 template< class K , class Make >
 std::pair< NodeT * , bool > find_or_insert( const K & key ,
                                             std::uint64_t hash ,
                                             Make && make ) {
  const std::pair< NodeT * , bool > r =
   Table::find_or_insert( key , hash , std::forward< Make >( make ) );
  if( r.second && ( v_hashes.size() < f_record ) )
   v_hashes.push_back( hash );
  return( r );
  }

 /// no node, for a new search [see NodeTable.h]: the places of the nodes
 /// emptied if their hashes are all recorded, all the places otherwise,
 /// and a table that has grown built again with its first places; from
 /// now on the hashes of the first capacity() / 16 nodes are recorded

 void reset( void ) {
  if( this->capacity() != f_first )
   static_cast< Table & >( *this ) = Table( f_first );
  else
   Table::clear( std::span< const std::uint64_t >( v_hashes ) );
  v_hashes.clear();
  f_record = f_first / 16;
  }

 private:

 std::size_t f_first;                    ///< the places when built
 std::size_t f_record = 0;               ///< the hashes to record, at most
 std::vector< std::uint64_t > v_hashes;  ///< the hashes recorded

 };  // end( class( NodeTable ) )

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS IndexNodeTable --------------------------*/
/*--------------------------------------------------------------------------*/
/// the closed list in places of 8 bytes, on the PointerTable of ADS
/** A place keeps the high 32 bits of the hash of the state and the index of
 * the node in its NodePool, which must outlive the table, instead of the
 * whole hash and the pointer: the places take half the memory of those of
 * NodeTable, at the price of reading the node through the blocks of the
 * pool when the 32 bits match, and of at most \f$ 2^{32} - 1 \f$ nodes.
 * The places come from the ZeroPageAllocator of ADS, so that the table and
 * its growths write no 0 over them and fault in only the pages they
 * touch. The interface is the one described in NodeTable.h; make() must
 * return the node it has just allocated from the pool. */
template< class NodeT >
class IndexNodeTable
 : public ADS::PointerTable< NodeT , ADS::StateEqual ,
                            ADS::ZeroPageAllocator< std::byte > ,
                            ADS::WithPlaces< ADS::IndexPlaces<
                                              NodePool< NodeT > > ,
                                             ADS::NoObservers ,
                                             ADS::ExactSize > > {

 using Table = ADS::PointerTable< NodeT , ADS::StateEqual ,
                                  ADS::ZeroPageAllocator< std::byte > ,
                                  ADS::WithPlaces< ADS::IndexPlaces<
                                                    NodePool< NodeT > > ,
                                                   ADS::NoObservers ,
                                                   ADS::ExactSize > >;

 public:

 /// the number of slots that holds n nodes without growing

 [[nodiscard]] static std::size_t slots_for( std::size_t n ) noexcept {
  return( Table::slotsFor( n ) );
  }

 /// constructor, taking the initial number of slots and the pool of the
 /// nodes

 IndexNodeTable( std::size_t capacity , const NodePool< NodeT > & pool )
  : Table( capacity , ADS::StateEqual() ,
           ADS::ZeroPageAllocator< std::byte >() ,
           ADS::IndexPlaces< NodePool< NodeT > >{ &pool } ) ,
    f_pool( &pool ) , f_first( this->capacity() ) {}

 /// looks up a state, inserting the node returned by make() if it is
 /// absent [see NodeTable.h], whose hash is recorded for reset() if there
 /// is room for it

 template< class K , class Make >
 std::pair< NodeT * , bool > find_or_insert( const K & key ,
                                             std::uint64_t hash ,
                                             Make && make ) {
  const std::pair< NodeT * , bool > r =
   Table::find_or_insert( key , hash , std::forward< Make >( make ) );
  if( r.second && ( v_hashes.size() < f_record ) )
   v_hashes.push_back( hash );
  return( r );
  }

 /// no node, for a new search [see NodeTable.h]: the places of the nodes
 /// emptied if their hashes are all recorded, all the places otherwise,
 /// and a table that has grown built again with its first places; from
 /// now on the hashes of the first capacity() / 16 nodes are recorded

 void reset( void ) {
  if( this->capacity() != f_first )
   static_cast< Table & >( *this ) = Table( f_first , ADS::StateEqual() ,
                                       ADS::ZeroPageAllocator< std::byte >() ,
                                       ADS::IndexPlaces< NodePool< NodeT > >{
                                        f_pool } );
  else
   Table::clear( std::span< const std::uint64_t >( v_hashes ) );
  v_hashes.clear();
  f_record = f_first / 16;
  }

 private:

 const NodePool< NodeT > * f_pool;       ///< the pool of the nodes
 std::size_t f_first;                    ///< the places when built
 std::size_t f_record = 0;               ///< the hashes to record, at most
 std::vector< std::uint64_t > v_hashes;  ///< the hashes recorded

 };  // end( class( IndexNodeTable ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_ads_NodeTable */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File NodeTable.h --------------------------*/
/*--------------------------------------------------------------------------*/
