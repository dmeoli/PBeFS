/*--------------------------------------------------------------------------*/
/*--------------------------- File DomainModel.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for DomainModel, the view of a Domain as a GraphModel [see
 * SearchModel.h]: the node is a pointer into the closed list of the
 * search, the child a state, the value the cost, the evaluator of every
 * worker the Domain itself, and the seed its initial state. It holds a
 * reference to the Domain and nothing else, so that a search reads the
 * Domain through it without copies; when the Domain tells its changes [see
 * Modifications.h], the view forwards its list of events and its subject,
 * so that an incremental search attaches to the Domain. A Domain given as a
 * const type is read only, and its view is not an ObservableModel.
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

#ifndef __PBeFS_DomainModel
 #define __PBeFS_DomainModel
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cstdint>

#include <type_traits>

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/Node.h"

#include "PBeFS/core/SearchModel.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS DomainModel ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the Domain D (possibly a const type) seen as a GraphModel

template< class D > requires Domain< std::remove_const_t< D > >
struct DomainModel : ModelEventsOf< D > {

 using domain_type = std::remove_const_t< D >;           ///< the Domain
 using state_type = state_t< domain_type >;              ///< the state
 using value_type = cost_t< domain_type >;               ///< the cost
 using node_type = search_node_t< domain_type > *;       ///< in CLOSED
 using child_type = state_type;                          ///< a successor

 static constexpr Sense sense = Sense::minimize;          ///< the sense

 /// whether the loop of the search inlines the code of D
 static constexpr bool flatten = flattens_search_v< domain_type >;

 D & d;                                                   ///< the Domain

 /// the evaluator of every worker: the Domain itself
 [[nodiscard]] const domain_type & worker( unsigned ) const noexcept {
  return( d );
  }

 /// the seed of the first solve: the initial state
 [[nodiscard]] state_type seeds( void ) const { return( d.initial_state() ); }

 /// the hash of a successor
 [[nodiscard]] std::uint64_t hash( const child_type & c ) const {
  return( d.hash( c ) );
  }

 /// the subject of the Domain, when it tells its changes and is not const
 [[nodiscard]] decltype( auto ) subject( void )
  requires( ! std::is_const_v< D > ) && requires( D & x ) { x.subject(); } {
  return( d.subject() );
  }

 };  // end( struct( DomainModel ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_DomainModel */

/*--------------------------------------------------------------------------*/
/*------------------------- End File DomainModel.h -------------------------*/
/*--------------------------------------------------------------------------*/
