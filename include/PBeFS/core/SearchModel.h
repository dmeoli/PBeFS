/*--------------------------------------------------------------------------*/
/*--------------------------- File SearchModel.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the concepts of a model, the problem as a best-first
 * search of either family sees it: SearchModel, the nodes, the children
 * and the values, the evaluator of each worker and the nodes of the first
 * solve; TreeModel, a model without duplicates, whose children are nodes
 * (a branch-and-bound); GraphModel, a model whose states may be reached by
 * several paths and are told apart by their hash (an implicit graph); and
 * ObservableModel, a model that tells its changes through a subject of
 * ADS. A model states the problem and nothing else: the state of a search
 * (its open nodes, its closed ones, its incumbent, its counters) lives in
 * the search, and a model is a view of the user type holding a reference to
 * it [see DomainModel and ProblemModel]. The cost of each member is said
 * with it, and flattens_search_v tells whether the loop of a search inlines
 * every call of its step.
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

#ifndef __PBeFS_SearchModel
 #define __PBeFS_SearchModel
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <concepts>

#include <cstdint>

#include <type_traits>

#include "PBeFS/core/Value.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONCEPTS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the problem as a best-first search sees it
/** node_type is what OPEN holds (a pointer into CLOSED for a graph, a value
 * for a tree), child_type what an expansion produces, value_type the type
 * of the costs or bounds, ordered in the sense M::sense; worker( i ) is the
 * evaluator of the worker i, which owns its scratch state (called once per
 * solve and worker), and seeds() the nodes of the first solve (once per
 * solve). */

template< class M >
concept SearchModel = requires( const M & m , unsigned i ) {
 typename M::node_type;
 typename M::child_type;
 typename M::value_type;
 requires SearchValue< typename M::value_type >;
 { M::sense } -> std::convertible_to< Sense >;
 m.worker( i );
 m.seeds();
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a model without duplicates: a child is a node, and the node is the
/// solution (a branch-and-bound)

template< class M >
concept TreeModel = SearchModel< M > &&
 std::convertible_to< typename M::child_type , typename M::node_type >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a model whose states may be reached by several paths, told apart by
/// their hash (called once per child); the path of a solution is rebuilt
/// once, at the end, by the closed list of the search

template< class M >
concept GraphModel = SearchModel< M > &&
 requires( const M & m , const typename M::child_type & c ) {
  typename M::state_type;
  { m.hash( c ) } -> std::convertible_to< std::uint64_t >;
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a model that tells its changes through a subject of ADS, whose events
/// are those of the list modifications; kept apart from SearchModel, so
/// that a model that never changes pays nothing

template< class M >
concept ObservableModel = SearchModel< M > && requires( M & m ) {
 typename M::modifications;
 m.subject();
 };

/*--------------------------------------------------------------------------*/
/*------------------------------- TRAITS -----------------------------------*/
/*--------------------------------------------------------------------------*/
/// false unless the user type T (a Domain or a BranchAndBound problem)
/// declares static constexpr bool flatten_search = true: the loop of a
/// search on T is then compiled with every call of its step inlined, the
/// code of T included [see BestFirstEngine::run()], and otherwise with the
/// choices of the compiler. A type whose code is small (a puzzle, a
/// knapsack) runs faster inlined, since the step then executes fewer
/// instructions, but each instantiation of the loop then costs the
/// compiler much more memory and time, the more so the larger the code of
/// T (an LP solved at each node, a heuristic of many abstractions): hence
/// the choice is the type's, and the default is false. A type that wraps a
/// Domain D has the value of D. Defining PBEFS_FLATTEN_SEARCH (as the
/// benchmarks of tools/ do with the option PBEFS_FLATTEN_SEARCH of CMake,
/// or with make FLATTEN=1) makes true the default of a whole program

#ifdef PBEFS_FLATTEN_SEARCH
template< class T >
inline constexpr bool flattens_search_v = true;
#else
template< class T >
inline constexpr bool flattens_search_v = false;
#endif

/// \cond
template< class T >
 requires requires { { T::flatten_search } -> std::convertible_to< bool >; }
inline constexpr bool flattens_search_v< T > = bool( T::flatten_search );
/// \endcond

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS ModelEventsOf -------------------------*/
/*--------------------------------------------------------------------------*/
/// the base of the view of a user type T (possibly const): empty, unless T
/// tells its changes, in which case it gives their list modifications, so
/// that the view is an ObservableModel exactly when T is one and T is not
/// const

template< class T >
struct ModelEventsOf {};

/// \cond
// the specialization out of the reference of the API, whose C++ domain of
// Sphinx cannot resolve T::modifications in it
template< class T >
 requires( ! std::is_const_v< T > ) && requires { typename T::modifications; }
struct ModelEventsOf< T > {
 using modifications = typename T::modifications;    ///< the events of T
 };
/// \endcond

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_SearchModel */

/*--------------------------------------------------------------------------*/
/*------------------------- End File SearchModel.h -------------------------*/
/*--------------------------------------------------------------------------*/
