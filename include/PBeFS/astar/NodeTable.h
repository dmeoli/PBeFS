/*--------------------------------------------------------------------------*/
/*---------------------------- File NodeTable.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template NodeTable, the closed list of the
 * searches: a map from the generated states to their canonical Node, taken
 * from the set of data structures chosen [see Structures.h]. A
 * NodeTable< NodeT > has a constructor taking the initial number of slots,
 * the static slots_for( n ), the number of slots that holds n nodes without
 * growing, find_or_insert( state , hash , make ), which looks up state,
 * whose hash is hash, and inserts the node returned by make() if it is
 * absent, returning the node of state and true if it has just been
 * inserted, find( state , hash ), which returns nullptr if state has never
 * been generated, prefetch( hash ), which brings in the cache the first
 * slot probed for hash, so that a search can overlap the cache misses of
 * the lookups of all the successors of a node, size(), bytes() and
 * reset(), which empties the table for a new search on the same pool
 * [see AStar::reset()]: back to the initial number of slots, the slots
 * kept if the table has not grown, so that bytes() is that of a new table;
 * a second constructor takes the initial number of slots and the NodePool
 * of the nodes. IndexNodeTable< NodeT > has the same interface, with only the
 * second constructor: with the structures of ADS its places take 8 bytes
 * instead of 16, the index of the node in the pool in place of its
 * pointer, while with the other sets it is NodeTable. ClosedSlots chooses
 * one of the two in the searches that take it [see closed_table_t].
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

#ifndef __PBeFS_NodeTable
 #define __PBeFS_NodeTable
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <type_traits>

#include "PBeFS/astar/Structures.h"

/*--------------------------------------------------------------------------*/

// the structures of the chosen set [see Structures.h]
#if defined( PBEFS_STRUCTURES_STD )
 #include "PBeFS/astar/structures/std/NodeTable.h"
#elif defined( PBEFS_STRUCTURES_BOOST )
 #include "PBeFS/astar/structures/boost/NodeTable.h"
#elif defined( PBEFS_STRUCTURES_ADS )
 #include "PBeFS/astar/structures/ads/NodeTable.h"
#endif

/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/// the places of the closed list of a search

enum class ClosedSlots {
 wide ,   ///< NodeTable: the whole hash and the pointer, 16 bytes
 index    ///< IndexNodeTable: half the hash and the index, 8 bytes
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the layout of the nodes and of CLOSED of a search chosen at run time
/// [see astar()]

enum class NodeLayout {
 compact ,       ///< search_node_t, ClosedSlots::index
 wide ,          ///< Node, with the pointer to the parent, ClosedSlots::wide
 compact_full    ///< as compact, the costs in cost_t and the key in the
                 ///< node [see NodeKey], ClosedSlots::index
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the closed list of the nodes NodeT with the places S

template< class NodeT , ClosedSlots S >
using closed_table_t = std::conditional_t< S == ClosedSlots::index ,
                                           IndexNodeTable< NodeT > ,
                                           NodeTable< NodeT > >;

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_NodeTable */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File NodeTable.h --------------------------*/
/*--------------------------------------------------------------------------*/
