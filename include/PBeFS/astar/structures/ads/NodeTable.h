/*--------------------------------------------------------------------------*/
/*---------------------------- File NodeTable.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class templates NodeTable and IndexNodeTable of the
 * set of data structures of ADS [see Structures.h], the closed list of A*
 * on the PointerTable of ADS, with places of 16 bytes on huge pages and of
 * 8 bytes on pages of 0s, as many as the nodes need (ExactSize of ADS):
 * slots_for( n ) is \f$ \max\{ 16 , \lceil 10 n / 7 \rceil \} \f$, the
 * load of a table built with it, and the largest one, is \f$ 7 / 10 \f$,
 * and a table grows by half its places, so that a growth holds
 * \f$ 5 / 2 \f$ times the places before it instead of 3 times with a
 * doubling. NodeTable.h includes it in place of its own.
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
/// the closed list, on the PointerTable of ADS, on huge pages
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

 explicit NodeTable( std::size_t capacity = 1024 ) : Table( capacity ) {}

 /// constructor, taking the initial number of slots and the pool of the
 /// nodes, which the places of 16 bytes do not need

 NodeTable( std::size_t capacity , const NodePool< NodeT > & )
  : Table( capacity ) {}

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
           ADS::IndexPlaces< NodePool< NodeT > >{ &pool } ) {}

 };  // end( class( IndexNodeTable ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_ads_NodeTable */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File NodeTable.h --------------------------*/
/*--------------------------------------------------------------------------*/
