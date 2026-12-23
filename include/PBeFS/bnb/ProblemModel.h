/*--------------------------------------------------------------------------*/
/*-------------------------- File ProblemModel.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for ProblemModel, the view of a BranchAndBound problem as a
 * TreeModel [see SearchModel.h]: the node and the child are the node_type
 * of the problem, the value its bb_value_t, the sense its own, the
 * evaluator of the worker i that of make_worker( i ) (or the problem
 * itself), and the seed its root. It holds a reference to the problem and
 * nothing else; when the problem tells its changes [see BBModifications.h],
 * the view forwards its list of events and its subject, so that an
 * incremental search attaches to the problem. A problem given as a const
 * type is read only, and its view is not an ObservableModel.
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

// first, since BranchAndBound.h includes this file where its
// BranchAndBoundSearch needs the view of the problem
#include "PBeFS/bnb/BranchAndBound.h"

#ifndef __PBeFS_ProblemModel
 #define __PBeFS_ProblemModel
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <type_traits>

#include "PBeFS/core/SearchModel.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS ProblemModel ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the BranchAndBound problem P (possibly a const type) seen as a
/// TreeModel

template< class P > requires BranchAndBound< std::remove_const_t< P > >
struct ProblemModel : ModelEventsOf< P > {

 using problem_type = std::remove_const_t< P >;          ///< the problem
 using node_type = typename problem_type::node_type;     ///< the node
 using child_type = node_type;                           ///< a child
 using value_type = bb_value_t< problem_type >;          ///< the value

 static constexpr Sense sense = problem_type::sense;      ///< the sense

 /// whether the loop of the search inlines the code of P
 static constexpr bool flatten = flattens_search_v< problem_type >;

 P & p;                                                   ///< the problem

 /// the evaluator of the worker i [see make_worker()]
 [[nodiscard]] auto worker( unsigned i ) const {
  return( detail::bb_worker( std::as_const( p ) , i ) );
  }

 /// the seed of the first solve: the root
 [[nodiscard]] node_type seeds( void ) const { return( p.root() ); }

 /// the subject of the problem, when it tells its changes and is not const
 [[nodiscard]] decltype( auto ) subject( void )
  requires( ! std::is_const_v< P > ) && requires( P & x ) { x.subject(); } {
  return( p.subject() );
  }

 };  // end( struct( ProblemModel ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_ProblemModel */

/*--------------------------------------------------------------------------*/
/*------------------------- End File ProblemModel.h ------------------------*/
/*--------------------------------------------------------------------------*/
