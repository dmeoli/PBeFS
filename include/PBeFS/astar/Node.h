/*--------------------------------------------------------------------------*/
/*------------------------------ File Node.h -------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class templates Node, a node of the search graph,
 * and CompactNode, the same without the pointer to the parent, for the
 * class template NodePool, the arena the nodes are allocated from,
 * taken from the set of data structures chosen [see Structures.h], and for
 * the infinite cost, the tolerance of the comparisons of real costs, the
 * test of a cheaper path and the path to a goal. A NodePool< NodeT > has a
 * constructor taking the number of nodes of a chunk, allocate(), which
 * returns a new value-initialized node, size() and bytes(); the nodes are
 * never freed one by one, and their addresses never change, which the
 * parent pointers rely on.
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

#ifndef __PBeFS_Node
 #define __PBeFS_Node
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cstddef>

#include <cstdint>

#include <limits>

#include <memory>

#include <stdexcept>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/Structures.h"

#include "PBeFS/core/SearchUtils.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------------- CLASS Node -------------------------------*/
/*--------------------------------------------------------------------------*/
/// a node of the search graph
/** There is one canonical Node per generated state. The field closed tells
 * whether the Node is in CLOSED, i.e., it has been expanded with its current
 * g; a Node reached again through a cheaper path is moved back to OPEN by
 * clearing it [see line 11 of Algorithm 1 of Fukunaga et al., 2017], while
 * expanded stays set, so that the re-expansions can be counted. The field
 * op is used by the OperatorDomain only, and key by a distribution whose
 * owners follow the moves [see IncrementalDistribution] only, and cheap by
 * the lazy A* only [see SearchOptions::lazy_heuristic]; with a state of
 * one or two words all three fit in the padding. */

template< class State , class Cost >
struct Node {

 State state;     ///< the state
 Cost g;          ///< the cost of the best path found from the root
 Cost h;          ///< the heuristic estimate of the cost to a goal
 Node * parent;   ///< the predecessor on that path (nullptr at the root)
 bool closed;     ///< true if expanded with the current g
 bool expanded;   ///< true if ever expanded
 std::uint8_t op = no_op;  ///< the operator that generated the state
 bool cheap = false;       ///< h is the lower bound of the lazy A*
 std::uint32_t key = 0;    ///< the key of the state for its owner

 /// the estimate \f$ f = g + h \f$ of the cost of a solution through the
 /// Node
 [[nodiscard]] Cost f( void ) const noexcept { return( g + h ); }

 };  // end( struct( Node ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS CompactNode ----------------------------*/
/*--------------------------------------------------------------------------*/
/// a node of the search graph of a ReversibleDomain
/** The same as Node but without the pointer to the parent, which is the
 * state that the Domain gives as the predecessor of the state by op [see
 * ReversibleDomain], found again in CLOSED when the path is rebuilt [see
 * trace_back()]: with a state of 8 bytes and costs of 4, as on the
 * 15-puzzle, the node takes 24 bytes instead of 32. */

template< class State , class Cost >
struct CompactNode {

 State state;     ///< the state
 Cost g;          ///< the cost of the best path found from the root
 Cost h;          ///< the heuristic estimate of the cost to a goal
 bool closed;     ///< true if expanded with the current g
 bool expanded;   ///< true if ever expanded
 std::uint8_t op = no_op;  ///< the operator that generated the state
 bool cheap = false;       ///< h is the lower bound of the lazy A*
 std::uint32_t key = 0;    ///< the key of the state for its owner

 /// the estimate \f$ f = g + h \f$ of the cost of a solution through the
 /// node
 [[nodiscard]] Cost f( void ) const noexcept { return( g + h ); }

 };  // end( struct( CompactNode ) )

/*--------------------------------------------------------------------------*/
/// the node of the searches of the Domain D that rebuild the path from
/// their nodes: CompactNode for a ReversibleDomain, Node otherwise

template< class D >
using search_node_t = std::conditional_t<
 ReversibleDomain< D > , CompactNode< state_t< D > , cost_t< D > > ,
                         Node< state_t< D > , cost_t< D > > >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a node type NodeT that points to its parent

template< class NodeT >
concept ParentNode = requires( const NodeT & n ) {
 n.parent;
 };

/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the largest value of a cost type, used as "no incumbent yet"

template< class Cost >
[[nodiscard]] constexpr Cost infinite_cost( void ) noexcept
{
 if constexpr( std::numeric_limits< Cost >::has_infinity )
  return( std::numeric_limits< Cost >::infinity() );
 else
  return( std::numeric_limits< Cost >::max() );
 }

/*--------------------------------------------------------------------------*/
/// the relative tolerance of the comparisons of real costs

inline constexpr double real_cost_tolerance = 1e-9;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the slack within which a cost compares equal to x: 0 with integer
/// costs, \f$ \tau \max\{ 1 , | x | \} \f$ with real ones, \f$ \tau \f$
/// being tol, so that two sums of the same edge costs in another order are
/// not taken for different values

template< class Cost >
[[nodiscard]] constexpr double cost_slack(
 Cost x , double tol = real_cost_tolerance ) noexcept
{
 if constexpr( std::is_floating_point_v< Cost > )
  return( tol * std::max( 1.0 , x < 0 ? -double( x ) : double( x ) ) );
 else {
  static_cast< void >( x );
  static_cast< void >( tol );
  return( 0 );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if the path of cost g is cheaper than the one of cost old by more
/// than cost_slack( old ), so that a sum of the same edge costs in another
/// order does not reopen a node; any finite g is cheaper than an infinite
/// old, whose slack would be infinite too

template< class Cost >
[[nodiscard]] constexpr bool cheaper( Cost g , Cost old ) noexcept
{
 if constexpr( std::is_floating_point_v< Cost > )
  return( ( g < old ) &&
          ( ( old == infinite_cost< Cost >() ) ||
            ( double( g ) + cost_slack( old ) < double( old ) ) ) );
 else
  return( g < old );
 }

/*--------------------------------------------------------------------------*/
/// with integer costs, f = g + h in the high half of a word and the
/// complement of g in the low one, so that the smaller word has the smaller
/// f and, on the ties of f, the larger g, as the OPEN of AStar
/** \pre \f$ 0 \leq g \f$ and \f$ 0 \leq g + h < 2^{32} \f$ */

template< class Cost >
 requires std::is_integral_v< Cost >
[[nodiscard]] constexpr std::uint64_t packed_fg( Cost g , Cost h ) noexcept
{
 return( ( std::uint64_t( g + h ) << 32 ) |
         ( ~std::uint64_t( g ) & 0xFFFFFFFFu ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the states from the root to goal, following the parent pointers

template< class NodeT >
[[nodiscard]] auto trace_path( const NodeT * goal )
{
 std::vector< decltype( goal->state ) > path;
 for( const NodeT * n = goal ; n ; n = n->parent )
  path.push_back( n->state );
 std::reverse( path.begin() , path.end() );
 return( path );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the states from the root to goal of the ReversibleDomain d, from goal
/// backward: the parent of a state is its predecessor by the op of its
/// node, whose node find( state ) gives, down to the root, whose op is
/// no_op. The node of a state is the one of least g among its copies, if
/// it has several (one per worker of HDAStar with a RandomDistribution),
/// since the op of another copy may lead back to a state of the path.
/// Throws std::logic_error if a node is missing or the walk comes back to
/// a state, compared with a mark moved at the powers of 2 of the steps

template< ReversibleDomain D , class NodeT , class Find >
[[nodiscard]] std::vector< state_t< D > > trace_back( const D & d ,
                                                      const NodeT * goal ,
                                                      Find && find )
{
 std::vector< state_t< D > > path{ goal->state };
 state_t< D > mark = goal->state;     // moved at the steps 2^k
 std::size_t power = 1 , lambda = 0;
 for( const NodeT * n = goal ; n->op != no_op ; ) {
  path.push_back( d.predecessor( n->state , n->op ) );
  if( path.back() == mark )
   throw( std::logic_error( "trace_back: the path comes back to a "
                            "state" ) );
  if( ++lambda == power ) {
   mark = path.back();
   power *= 2;
   lambda = 0;
   }
  n = find( path.back() );
  if( ! n )
   throw( std::logic_error( "trace_back: a state of the path has no "
                            "node" ) );
  }
 std::reverse( path.begin() , path.end() );
 return( path );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the states from the root to goal: by the parent pointers if NodeT has
/// them [see trace_path()], else backward by the predecessors of d, find(
/// state ) giving the node of a state [see trace_back()]

template< Domain D , class NodeT , class Find >
[[nodiscard]] std::vector< state_t< D > > path_to( const D & d ,
                                                   const NodeT * goal ,
                                                   Find && find )
{
 if constexpr( ParentNode< NodeT > ) {
  static_cast< void >( d );
  static_cast< void >( find );
  return( trace_path( goal ) );
  }
 else
  return( trace_back( d , goal , std::forward< Find >( find ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a node of type NodeT neither closed nor expanded, its parent ignored if
/// NodeT has no pointer to it

template< class NodeT , class State , class Cost >
[[nodiscard]] NodeT make_node( const State & s , Cost g , Cost h ,
                               NodeT * parent , std::uint8_t op = no_op ,
                               std::uint32_t key = 0 )
{
 if constexpr( ParentNode< NodeT > )
  return( NodeT{ s , g , h , parent , false , false , op , false , key } );
 else {
  static_cast< void >( parent );
  return( NodeT{ s , g , h , false , false , op , false , key } );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// n reached from parent by the operator op: both kept, or op alone if
/// NodeT has no pointer to the parent

template< class NodeT >
void set_parent( NodeT & n , NodeT * parent , std::uint8_t op ) noexcept
{
 if constexpr( ParentNode< NodeT > )
  n.parent = parent;
 else
  static_cast< void >( parent );
 n.op = op;
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// calls f( p ) with p the address of the state of the parent of n along
/// the path of its g, nullptr for the root: the state of the parent node,
/// or for a node without the pointer the predecessor of its state by its
/// operator, which is the one of the parent [see trace_back()]

template< class D , class NodeT , class F >
void with_parent_state( const D & d , const NodeT & n , F && f )
{
 if constexpr( ParentNode< NodeT > )
  f( n.parent ? & n.parent->state : nullptr );
 else
  if( n.op == no_op )
   f( static_cast< const state_t< D > * >( nullptr ) );
  else {
   const state_t< D > p = d.predecessor( n.state , n.op );
   f( & p );
   }
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

// the structures of the chosen set [see Structures.h]
#if defined( PBEFS_STRUCTURES_STD )
 #include "PBeFS/astar/structures/std/NodePool.h"
#elif defined( PBEFS_STRUCTURES_BOOST )
 #include "PBeFS/astar/structures/boost/NodePool.h"
#elif defined( PBEFS_STRUCTURES_ADS )
 #include "PBeFS/astar/structures/ads/NodePool.h"
#endif

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Node */

/*--------------------------------------------------------------------------*/
/*---------------------------- End File Node.h -----------------------------*/
/*--------------------------------------------------------------------------*/
