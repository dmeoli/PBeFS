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
 * returns a new value-initialized node, size(), bytes() and clear(), which
 * drops all the nodes at once and keeps the memory for the next ones,
 * those of a new search on the same pool [see AStar::reset()]; the nodes
 * are never freed one by one, and their addresses never change, which the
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

#include "ADS/Contract.h"

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/Solution.h"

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
 * op is used by the OperatorDomain only, key by a distribution whose
 * owners follow the moves [see IncrementalDistribution] and by PA*SE,
 * which numbers there the nodes in the order of creation to break the ties
 * of OPEN [see PASE], and cheap by the lazy A* only [see
 * SearchOptions::lazy_heuristic]; with a state of one or two words all
 * three fit in the padding. The costs g and h are
 * stored in SCost, by default the cost type Cost, and read as Cost [see
 * stored_cost_t]; with Keyed false the node has no key, which the
 * searches that need it compute again from the state [see NodeKey]. */

template< class State , class Cost , class SCost = Cost , bool Keyed = true >
struct Node {

 using cost_type = Cost;  ///< the type of the costs read from the node

 State state;     ///< the state
 SCost g;         ///< the cost of the best path found from the root
 SCost h;         ///< the heuristic estimate of the cost to a goal
 Node * parent;   ///< the predecessor on that path (nullptr at the root)
 bool closed;     ///< true if expanded with the current g
 bool expanded;   ///< true if ever expanded
 std::uint8_t op = no_op;  ///< the operator that generated the state
 bool cheap = false;       ///< h is the lower bound of the lazy A*
 std::uint32_t key = 0;    ///< the key of the state for its owner

 /// the estimate \f$ f = g + h \f$ of the cost of a solution through the
 /// Node
 [[nodiscard]] Cost f( void ) const noexcept {
  return( Cost( g ) + Cost( h ) );
  }

 };  // end( struct( Node ) )

/// the Node without the key

template< class State , class Cost , class SCost >
struct Node< State , Cost , SCost , false > {

 using cost_type = Cost;  ///< the type of the costs read from the node

 State state;     ///< the state
 SCost g;         ///< the cost of the best path found from the root
 SCost h;         ///< the heuristic estimate of the cost to a goal
 Node * parent;   ///< the predecessor on that path (nullptr at the root)
 bool closed;     ///< true if expanded with the current g
 bool expanded;   ///< true if ever expanded
 std::uint8_t op = no_op;  ///< the operator that generated the state
 bool cheap = false;       ///< h is the lower bound of the lazy A*

 /// the estimate \f$ f = g + h \f$ of the cost of a solution through the
 /// Node
 [[nodiscard]] Cost f( void ) const noexcept {
  return( Cost( g ) + Cost( h ) );
  }

 };  // end( struct( Node< State , Cost , SCost , false > ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS CompactNode ----------------------------*/
/*--------------------------------------------------------------------------*/
/// a node of the search graph of a ReversibleDomain
/** The same as Node but without the pointer to the parent, which is the
 * state that the Domain gives as the predecessor of the state by op [see
 * ReversibleDomain], found again in CLOSED when the path is rebuilt [see
 * trace_back()]: with a state of 8 bytes and costs of 4, as on the
 * 15-puzzle, the node takes 24 bytes instead of 32, and with the costs
 * stored in 2 bytes and no key [see search_node_t] 16. */

template< class State , class Cost , class SCost = Cost , bool Keyed = true >
struct CompactNode {

 using cost_type = Cost;  ///< the type of the costs read from the node

 State state;     ///< the state
 SCost g;         ///< the cost of the best path found from the root
 SCost h;         ///< the heuristic estimate of the cost to a goal
 bool closed;     ///< true if expanded with the current g
 bool expanded;   ///< true if ever expanded
 std::uint8_t op = no_op;  ///< the operator that generated the state
 bool cheap = false;       ///< h is the lower bound of the lazy A*
 std::uint32_t key = 0;    ///< the key of the state for its owner

 /// the estimate \f$ f = g + h \f$ of the cost of a solution through the
 /// node
 [[nodiscard]] Cost f( void ) const noexcept {
  return( Cost( g ) + Cost( h ) );
  }

 };  // end( struct( CompactNode ) )

/// the CompactNode without the key

template< class State , class Cost , class SCost >
struct CompactNode< State , Cost , SCost , false > {

 using cost_type = Cost;  ///< the type of the costs read from the node

 State state;     ///< the state
 SCost g;         ///< the cost of the best path found from the root
 SCost h;         ///< the heuristic estimate of the cost to a goal
 bool closed;     ///< true if expanded with the current g
 bool expanded;   ///< true if ever expanded
 std::uint8_t op = no_op;  ///< the operator that generated the state
 bool cheap = false;       ///< h is the lower bound of the lazy A*

 /// the estimate \f$ f = g + h \f$ of the cost of a solution through the
 /// node
 [[nodiscard]] Cost f( void ) const noexcept {
  return( Cost( g ) + Cost( h ) );
  }

 };  // end( struct( CompactNode< State , Cost , SCost , false > ) )

/*--------------------------------------------------------------------------*/
/// where a search whose distribution needs the key of a state [see
/// IncrementalDistribution] takes it from: computed again from the state
/// when the node is expanded, or stored in the node, 4 bytes more (8 on
/// the 15-puzzle, by the padding)

enum class NodeKey {
 recomputed ,  ///< from the state, at the expansion
 stored        ///< in the node, and in the messages of HDAStar
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the key of a state kept in a message [see NodeKey]: an empty type, whose
/// key() is always 0, if Keyed is false, so that a message with
/// [[no_unique_address]] on it does not grow

template< bool Keyed >
struct KeyOf {
 std::uint32_t k = 0;                             ///< the key
 constexpr KeyOf( void ) = default;
 constexpr KeyOf( std::uint32_t x ) : k( x ) {}
 /// the key
 [[nodiscard]] constexpr std::uint32_t key( void ) const noexcept {
  return( k );
  }
 };

template<>
struct KeyOf< false > {
 constexpr KeyOf( void ) = default;
 constexpr KeyOf( std::uint32_t ) {}
 /// no key: 0
 [[nodiscard]] constexpr std::uint32_t key( void ) const noexcept {
  return( 0 );
  }
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the node of the Domain D with the costs stored in SCost and the key if
/// Keyed: CompactNode for a ReversibleDomain, Node otherwise

template< class D , class SCost , bool Keyed >
using layout_node_t = std::conditional_t<
 ReversibleDomain< D > ,
 CompactNode< state_t< D > , cost_t< D > , SCost , Keyed > ,
 Node< state_t< D > , cost_t< D > , SCost , Keyed > >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the node of the searches of the Domain D that rebuild the path from
/// their nodes: CompactNode for a ReversibleDomain, Node otherwise, with
/// the costs in stored_cost_t< D > and the key only if K is
/// NodeKey::stored; on the 15-puzzle, 16 bytes

template< class D , NodeKey K = NodeKey::recomputed >
using search_node_t = layout_node_t< D , stored_cost_t< D > ,
                                     K == NodeKey::stored >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a node type NodeT that points to its parent

template< class NodeT >
concept ParentNode = requires( const NodeT & n ) {
 n.parent;
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a node type NodeT that stores the key of its state [see NodeKey]

template< class NodeT >
concept KeyedNode = requires( const NodeT & n ) {
 n.key;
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
/// than cost_slack( old , tol ), so that a sum of the same edge costs in
/// another order does not reopen a node; any finite g is cheaper than an
/// infinite old, whose slack would be infinite too; tol is the
/// SearchOptions::cost_tolerance of the search

template< class Cost >
[[nodiscard]] constexpr bool cheaper( Cost g , Cost old ,
                                      double tol = real_cost_tolerance )
 noexcept
{
 if constexpr( std::is_floating_point_v< Cost > )
  return( ( g < old ) &&
          ( ( old == infinite_cost< Cost >() ) ||
            ( double( g ) + cost_slack( old , tol ) < double( old ) ) ) );
 else {
  static_cast< void >( tol );
  return( g < old );
  }
 }

/*--------------------------------------------------------------------------*/
/// with integer costs, f = g + h in the high half of a word and the
/// complement of g in the low one, so that the smaller word has the smaller
/// f and, on the ties of f, the larger g, as the OPEN of AStar
/** \pre \f$ 0 \leq g \f$, \f$ 0 \leq h \f$ and \f$ g + h < 2^{32}
 * \f$, checked with the contracts of ADS */

template< class Cost >
 requires std::is_integral_v< Cost >
[[nodiscard]] constexpr std::uint64_t packed_fg( Cost g , Cost h )
 noexcept( ADS_CONTRACTS == 0 )
{
 ADS_PRE( std::cmp_greater_equal( g , 0 ) &&
          std::cmp_greater_equal( h , 0 ) &&
          std::cmp_less( std::uint64_t( g ) + std::uint64_t( h ) ,
                         std::uint64_t( 1 ) << 32 ) );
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
/// the cost c in the type SCost in which a node stores its costs [see
/// stored_cost_t]: c itself if SCost is the type of c; throws
/// std::overflow_error if c is out of the range of SCost, an infinite
/// cost included, since a value wrapped around would break the
/// optimality of the search

template< class SCost , class Cost >
[[nodiscard]] constexpr SCost store_cost( Cost c )
{
 if constexpr( std::is_same_v< SCost , Cost > )
  return( c );
 else {
  bool fits;
  if constexpr( std::is_integral_v< SCost > && std::is_integral_v< Cost > )
   fits = std::in_range< SCost >( c );
  else
   fits = ( double( c ) >= double( std::numeric_limits< SCost >::lowest() ) )
          && ( double( c ) <= double( std::numeric_limits< SCost >::max() ) );
  if( ! fits )
   throw( std::overflow_error( "store_cost: the cost does not fit in the "
                               "stored cost type of the Domain" ) );
  return( SCost( c ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// whether the node type NodeT stores its costs in a type other than the
/// one in which it reads them [see stored_cost_t]

template< class NodeT >
inline constexpr bool narrow_node = ! std::is_same_v< decltype( NodeT::h ) ,
                                                      typename
                                                      NodeT::cost_type >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the heuristic c of a node in SCost: store_cost( c ), or 0 if c is
/// infinite_cost() and SCost is narrower than Cost, the node being then a
/// dead end that its search keeps closed and never expands [see
/// dead_end_node()]

template< class SCost , class Cost >
[[nodiscard]] constexpr SCost store_h_cost( Cost c )
{
 if constexpr( ! std::is_same_v< SCost , Cost > )
  if( c == infinite_cost< Cost >() )
   return( SCost( 0 ) );
 return( store_cost< SCost >( c ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// whether the node n is a dead end kept closed by its search: its h is
/// infinite_cost() if NodeT stores its costs in their own type, and it is
/// closed and never expanded otherwise, the only nodes of the searches so
/// marked [see store_h_cost()]

template< class NodeT >
[[nodiscard]] constexpr bool dead_end_node( const NodeT & n ) noexcept
{
 if constexpr( narrow_node< NodeT > )
  return( n.closed && ! n.expanded );
 else
  return( n.h == infinite_cost< typename NodeT::cost_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a node of type NodeT neither closed nor expanded, its parent ignored if
/// NodeT has no pointer to it, and its key if NodeT has none; its g stored
/// by store_cost(), its h by store_h_cost()

template< class NodeT , class State >
[[nodiscard]] NodeT make_node( const State & s ,
                               typename NodeT::cost_type g ,
                               typename NodeT::cost_type h ,
                               NodeT * parent , std::uint8_t op = no_op ,
                               std::uint32_t key = 0 )
{
 using SCost = decltype( NodeT::g );
 NodeT n{};
 n.state = s;
 n.g = store_cost< SCost >( g );
 n.h = store_h_cost< SCost >( h );
 if constexpr( ParentNode< NodeT > )
  n.parent = parent;
 else
  static_cast< void >( parent );
 n.op = op;
 if constexpr( KeyedNode< NodeT > )
  n.key = key;
 else
  static_cast< void >( key );
 return( n );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the g of the node n set to g, stored by store_cost()

template< class NodeT , class Cost >
void store_g( NodeT & n , Cost g )
{
 n.g = store_cost< decltype( NodeT::g ) >( g );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the h of the node n set to h, stored by store_cost()

template< class NodeT , class Cost >
void store_h( NodeT & n , Cost h )
{
 n.h = store_cost< decltype( NodeT::h ) >( h );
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
