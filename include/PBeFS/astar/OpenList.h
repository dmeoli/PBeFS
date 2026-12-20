/*--------------------------------------------------------------------------*/
/*---------------------------- File OpenList.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the priority queues of the OPEN list, taken from the set
 * of data structures chosen [see Structures.h]: the class templates
 * HeapOpenList, a heap for any cost type, and BucketOpenList, a two-level
 * bucket queue for integer costs, and their entries.
 *
 * Both queues order the entries by increasing f and break the ties in
 * favor of the larger g, which reaches the goal earlier inside the last f
 * layer [see Burns et al., SoCS 2012], LIFO among the entries with the same
 * f and g in BucketOpenList, in no fixed order in the heaps. Neither
 * supports decrease-key: a node reached through a cheaper path is pushed
 * again, and an entry is stale when the node is closed or its g no longer
 * matches the g of the entry. The caller discards the stale
 * entries as they surface. A queue over NodeT has push( node ), which pushes
 * node with its current f and g, push( node , g ), which pushes it with the
 * given g (and \f$ f = g + h \f$) without reading node->g, push( node ,
 * g , key ), which pushes it with the given g and a key of the same type
 * that takes the place of f, such as the \f$ g + w h \f$ of the weighted
 * searches [see Weight], top(), the OpenEntry with the least f (or key) and
 * the largest g among those, top_f(), its f (or key), pop(), which removes
 * and returns it, empty() and size(), the number of entries, the stale
 * ones included, and the static entry_bytes(), the bytes that an entry
 * takes in the structure, and clear(), which removes all the entries and
 * keeps the memory of the queue for the next search on the same list [see
 * AStar::reset()]. The BucketOpenList of ADS also prefetches at a
 * pop the node of the next top(), whose test of a stale entry would
 * otherwise miss the cache. IndexBucketOpenList, built on the pool of the
 * nodes [see make_open()], is with the structures of ADS the same queue
 * with the index of the node in a cell of 8 bytes instead of the pointer
 * in 16, and BucketOpenList with the other sets.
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

#ifndef __PBeFS_OpenList
 #define __PBeFS_OpenList
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cmath>

#include <cstddef>

#include <cstdint>

#include <limits>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/astar/Structures.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/

//! [data-structures-sig-openkind]
/// the kind of OPEN list a search uses
enum class OpenKind {
 automatic ,  ///< buckets for integer costs, heap otherwise (heap_qkey
              ///< in astar())
 heap ,       ///< HeapOpenList
 buckets ,    ///< BucketOpenList (integer costs only)
 heap_low_g , ///< HeapOpenList with the ties to the smaller g [see
              ///< LowGOpenList]
 heap_qkey    ///< HeapOpenList with the real keys rounded [see
              ///< QuantizedOpenList], automatic where it is not offered
 };
//! [data-structures-sig-openkind]

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
namespace detail {

 template< class NodeT >
 struct NodeCost {
  using type = decltype( NodeT::g );
  };

 template< class NodeT > requires requires { typename NodeT::cost_type; }
 struct NodeCost< NodeT > {
  using type = typename NodeT::cost_type;
  };

 }  // end( namespace detail )

/// the type of the costs read from a node of type NodeT: its cost_type if
/// it declares one, which its g and h may store in a narrower type [see
/// stored_cost_t], the type of its g otherwise; the OPEN lists keep their
/// keys and the g of their entries in it

template< class NodeT >
using node_cost_t = typename detail::NodeCost< NodeT >::type;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// an entry of the OPEN list: the node and the g it had when pushed

template< class NodeT >
struct OpenEntry {

 NodeT * node;               ///< the node
 node_cost_t< NodeT > g;     ///< the g of the node when it was pushed

 /// true if the node has been closed or improved since it was pushed
 [[nodiscard]] bool stale( void ) const noexcept {
  return( node->closed || ( node->g != g ) );
  }

 };  // end( struct( OpenEntry ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the OPEN list Open of a search whose nodes come from pool: built on
/// pool if Open is built on the pool of its nodes, as IndexBucketOpenList
/// with the structures of ADS, with no argument otherwise

template< class Open , class Pool >
[[nodiscard]] Open make_open( const Pool & pool )
{
 if constexpr( std::is_constructible_v< Open , const Pool & > )
  return( Open( pool ) );
 else {
  static_cast< void >( pool );
  return( Open() );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the bytes that an entry takes in the OPEN list Open: its entry_bytes()
/// if it gives it, the size of an OpenEntry otherwise

template< class Open >
[[nodiscard]] constexpr std::size_t open_entry_bytes( void ) noexcept
{
 if constexpr( requires { Open::entry_bytes(); } )
  return( Open::entry_bytes() );
 else
  return( sizeof( OpenEntry< std::remove_pointer_t< decltype(
                   std::declval< Open & >().top().node ) > > ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS LowGOpenList ---------------------------*/
/*--------------------------------------------------------------------------*/
/// an OPEN list Base whose ties of f (or of the key) go to the smaller g
/** Base is a HeapOpenList, which breaks the ties in favor of the larger g;
 * LowGOpenList pushes each entry with the g mirrored, \f$ M - g \f$ with
 * integer costs (\f$ M \f$ half the largest cost) and \f$ - g \f$
 * otherwise, both exact, and mirrors it back in the entries it returns, so
 * that the ties go to the smaller g and the stale test is unchanged. With a
 * weight \f$ w > 1 \f$, the entries of equal key \f$ g + w h \f$ and smaller
 * g are those of smaller f: on grids this order usually expands fewer nodes
 * and finds cheaper paths than the larger g, which is better on the
 * sliding-tile puzzles. A BucketOpenList cannot be the Base, since it keeps
 * its layers dense in g. */

template< class Base >
class LowGOpenList {

 using NodeT = std::remove_pointer_t< decltype( std::declval< Base & >()
                                                .top().node ) >;
 using Cost = node_cost_t< NodeT >;

 public:

 /// pushes a node with its current f and g
 void push( NodeT * node ) { push( node , node->g ); }

 /// pushes a node with the given g (and f = g + h)
 void push( NodeT * node , Cost g ) { push( node , g , Cost( g + node->h ) ); }

 /// pushes a node with the given g and key
 void push( NodeT * node , Cost g , Cost key ) {
  f_base.push( node , mirror( g ) , key );
  }

 /// the entry with the least f (or key) and the smallest g among those
 [[nodiscard]] OpenEntry< NodeT > top( void ) {
  const OpenEntry< NodeT > e = f_base.top();
  return( OpenEntry< NodeT >{ e.node , mirror( e.g ) } );
  }

 /// the f (or key) of top()
 [[nodiscard]] Cost top_f( void ) { return( f_base.top_f() ); }

 /// removes and returns top()
 OpenEntry< NodeT > pop( void ) {
  const OpenEntry< NodeT > e = f_base.pop();
  return( OpenEntry< NodeT >{ e.node , mirror( e.g ) } );
  }

 /// true if there is no entry
 [[nodiscard]] bool empty( void ) const { return( f_base.empty() ); }

 /// the number of entries, the stale ones included
 [[nodiscard]] std::size_t size( void ) const { return( f_base.size() ); }

 /// the bytes that an entry takes in Base
 [[nodiscard]] static constexpr std::size_t entry_bytes( void ) noexcept {
  return( open_entry_bytes< Base >() );
  }

 /// no entry, the memory of Base kept [see HeapOpenList::clear()]
 void clear( void ) { f_base.clear(); }

 private:

 /// g mirrored, an involution
 static Cost mirror( Cost g ) noexcept {
  if constexpr( std::is_integral_v< Cost > )
   return( Cost( std::numeric_limits< Cost >::max() / 2 - g ) );
  else
   return( - g );
  }

 Base f_base;                                          ///< the OPEN list

 };  // end( class( LowGOpenList ) )

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS QuantizedOpenList -------------------------*/
/*--------------------------------------------------------------------------*/
/// an OPEN list Base whose real keys are rounded to the multiples of
/// \f$ 2^{-B} \f$, so that the ties of f up to the rounding go to the
/// larger g
/** With real costs, two values of f that are sums of the same edge costs
 * in another order may differ in their last bits, and a heap that compares
 * them exactly takes them in the order of those bits instead of breaking
 * the tie by g. QuantizedOpenList pushes each entry with its key k (f, or
 * the key of the weighted searches) replaced by
 * \f$ q( k ) = 2^{-B} \, \mathrm{round}( 2^B k ) \f$, \f$ B \f$ being
 * Bits, and keeps g exact, so that the order is that of the pairs
 * \f$ ( q( k ) , -g ) \f$: lexicographic on a function of the entry, hence
 * transitive and safe for a heap, while the values of f within the
 * rounding of each other almost always have the same \f$ q \f$ (they
 * have different ones only when they straddle a midpoint of the grid
 * \f$ 2^{-B} \mathbb{Z} \f$). The scaling by a power of 2 and the
 * rounding to an integer are exact in floating point, so that \f$ q( k )
 * \f$ is a cost of the same type, compared exactly by Base; above
 * \f$ 2^{52 - B} \f$ the key is already a multiple of \f$ 2^{-B} \f$
 * and stays as it is. Since \f$ | q( k ) - k | \leq 2^{-B-1} \f$, a goal
 * selected first costs at most \f$ C^* + 2^{-B} \f$ with an admissible
 * heuristic; with costs whose distinct values of f differ by less than
 * \f$ 2^{-B} \f$ these are taken as ties, and B should be raised. With
 * integer costs the keys are left as they are. top_f() gives the rounded
 * key, and key( z ) the rounding of a cost z, to be compared with it. */

template< class Base , int Bits = 24 >
class QuantizedOpenList {

 using NodeT = std::remove_pointer_t< decltype( std::declval< Base & >()
                                                .top().node ) >;
 using Cost = node_cost_t< NodeT >;

 static_assert( ( Bits >= 0 ) && ( Bits < 52 ) ,
                "QuantizedOpenList: Bits in [ 0 , 52 )" );

 public:

 /// pushes a node with its current f and g
 void push( NodeT * node ) { push( node , node->g ); }

 /// pushes a node with the given g (and f = g + h)
 void push( NodeT * node , Cost g ) { push( node , g , Cost( g + node->h ) ); }

 /// pushes a node with the given g and key, the key rounded
 void push( NodeT * node , Cost g , Cost key ) {
  f_base.push( node , g , QuantizedOpenList::key( key ) );
  }

 /// pushes a node with the given g, key, rounded, and key o of an order
 /// of the states, if Base takes it [see OrderedOpenList]
 template< class Order >
  requires requires( Base & b , NodeT * n , Cost g , const Order & o ) {
   b.push( n , g , g , o );
   }
 void push( NodeT * node , Cost g , Cost key , const Order & o ) {
  f_base.push( node , g , QuantizedOpenList::key( key ) , o );
  }

 /// the entry with the least rounded key and the largest g among those
 [[nodiscard]] OpenEntry< NodeT > top( void ) { return( f_base.top() ); }

 /// the rounded key of top()
 [[nodiscard]] Cost top_f( void ) { return( f_base.top_f() ); }

 /// removes and returns top()
 OpenEntry< NodeT > pop( void ) { return( f_base.pop() ); }

 /// true if there is no entry
 [[nodiscard]] bool empty( void ) const { return( f_base.empty() ); }

 /// the number of entries, the stale ones included
 [[nodiscard]] std::size_t size( void ) const { return( f_base.size() ); }

 /// the bytes that an entry takes in Base
 [[nodiscard]] static constexpr std::size_t entry_bytes( void ) noexcept {
  return( open_entry_bytes< Base >() );
  }

 /// no entry, the memory of Base kept [see HeapOpenList::clear()]
 void clear( void ) { f_base.clear(); }

 /// \f$ q( z ) \f$, the cost z rounded as the keys, z itself with
 /// integer costs or if z is infinite
 [[nodiscard]] static Cost key( Cost z ) noexcept {
  if constexpr( std::is_floating_point_v< Cost > ) {
   constexpr Cost scale = Cost( std::uint64_t( 1 ) << Bits );
   return( Cost( std::round( z * scale ) / scale ) );
   }
  else
   return( z );
  }

 private:

 Base f_base;                                          ///< the OPEN list

 };  // end( class( QuantizedOpenList ) )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the cost z on the scale of the keys of the OPEN list Open: its key( z )
/// if it has one [see QuantizedOpenList], z otherwise

template< class Open , class Cost >
[[nodiscard]] Cost open_key( Cost z ) noexcept
{
 if constexpr( requires { Open::key( z ); } )
  return( Open::key( z ) );
 else
  return( z );
 }
/*--------------------------------------------------------------------------*/
/*------------------------- CLASS OrderedOpenList --------------------------*/
/*--------------------------------------------------------------------------*/
/// an OPEN list whose ties of f (or of the key) and g go to the smaller key
/// of an order of the states
/** A binary heap of the entries \f$ ( f , g , o , n ) \f$, ordered by
 * increasing f, then decreasing g, then increasing o, o being a key of a
 * totally ordered type Order that the search gives at each push, the
 * order() of an OrderedDomain [see AStar and BatchAStar]: the order of the
 * expansions then depends on the states and not on the order in which they
 * were generated, which the bucket queues follow (LIFO) and the heaps do
 * not fix. It has only push( node , g , key , o ), since the key o comes
 * from the Domain, and the interface of the other lists otherwise. */

template< class NodeT , class Order >
class OrderedOpenList {

 using Cost = node_cost_t< NodeT >;

 public:

 /// pushes a node with the given g, key in place of f, and key o of order
 void push( NodeT * node , Cost g , Cost key , const Order & o ) {
  v_heap.push_back( Item{ key , g , o , node } );
  std::push_heap( v_heap.begin() , v_heap.end() , After() );
  }

 /// the entry with the least f (or key), the largest g among those and the
 /// smallest key of order among these
 [[nodiscard]] OpenEntry< NodeT > top( void ) const {
  return( OpenEntry< NodeT >{ v_heap.front().node , v_heap.front().g } );
  }

 /// the f (or key) of top()
 [[nodiscard]] Cost top_f( void ) const { return( v_heap.front().f ); }

 /// removes and returns top()
 OpenEntry< NodeT > pop( void ) {
  std::pop_heap( v_heap.begin() , v_heap.end() , After() );
  const Item x = std::move( v_heap.back() );
  v_heap.pop_back();
  return( OpenEntry< NodeT >{ x.node , x.g } );
  }

 /// true if there is no entry
 [[nodiscard]] bool empty( void ) const noexcept { return( v_heap.empty() ); }

 /// the number of entries, the stale ones included
 [[nodiscard]] std::size_t size( void ) const noexcept {
  return( v_heap.size() );
  }

 /// the bytes that an entry takes in the structure
 [[nodiscard]] static constexpr std::size_t entry_bytes( void ) noexcept {
  return( sizeof( Item ) );
  }

 /// no entry, the memory of the heap kept
 void clear( void ) noexcept { v_heap.clear(); }

 private:

 /// an entry of the heap
 struct Item {
  Cost f;
  Cost g;
  Order o;
  NodeT * node;
  };

 /// true if a comes after b: larger f, or smaller g, or larger o
 struct After {
  bool operator()( const Item & a , const Item & b ) const {
   if( a.f != b.f )
    return( b.f < a.f );
   if( a.g != b.g )
    return( a.g < b.g );
   return( b.o < a.o );
   }
  };

 std::vector< Item > v_heap;                           ///< the heap

 };  // end( class( OrderedOpenList ) )

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS OffsetOpenList --------------------------*/
/*--------------------------------------------------------------------------*/
/// an OPEN list Base of integer keys, which it stores less an offset
/** The BucketOpenList of ADS keeps a layer for each f from 0 to the largest
 * f pushed, i.e., \f$ \Theta( F ) \f$ memory for the largest f \f$ F \f$
 * however few its entries: nothing for the single OPEN list of A*, but
 * \f$ \Theta( B F ) \f$ for the \f$ B \f$ lists of the nblocks of SafePBNF,
 * whose entries span a narrow band of f each. OffsetOpenList pushes the key
 * \f$ k \f$ into Base as \f$ k - o \f$, \f$ o \f$ being the key of the first
 * push into the empty list, and adds \f$ o \f$ back to top_f(); a key
 * \f$ k < o \f$ moves the offset to \f$ \max( 0 , k - ( o - k ) ) \f$
 * and pushes the entries again, in the reverse order of their extraction,
 * so that the order of the pops of a Base that is LIFO among the entries
 * of equal f and g (the bucket queue of ADS) is unchanged, the ties
 * included; the offset moves down at most \f$ \log_2 \f$ of the range of
 * the keys times between two emptyings of the list. Base then holds as
 * many layers as the band of the keys of one filling of the list, and
 * keeps its capacity when it empties. */

template< class Base >
class OffsetOpenList {

 using NodeT = std::remove_pointer_t< decltype( std::declval< Base & >()
                                                .top().node ) >;
 using Cost = node_cost_t< NodeT >;

 static_assert( std::is_integral_v< Cost > ,
                "OffsetOpenList requires an integer cost type" );

 public:

 /// pushes a node with its current f and g
 void push( NodeT * node ) { push( node , node->g ); }

 /// pushes a node with the given g (and f = g + h)
 void push( NodeT * node , Cost g ) { push( node , g , Cost( g + node->h ) ); }

 /// pushes a node with the given g and key
 void push( NodeT * node , Cost g , Cost key ) {
  if( f_base.empty() )
   f_off = key;
  else
   if( key < f_off ) {
    const Cost d = Cost( f_off - key );
    rebase( key > d ? Cost( key - d ) : Cost( 0 ) );
    }
  f_base.push( node , g , Cost( key - f_off ) );
  }

 /// the entry with the least f (or key) and the largest g among those
 [[nodiscard]] OpenEntry< NodeT > top( void ) { return( f_base.top() ); }

 /// the f (or key) of top()
 [[nodiscard]] Cost top_f( void ) { return( Cost( f_base.top_f() + f_off ) ); }

 /// removes and returns top()
 OpenEntry< NodeT > pop( void ) { return( f_base.pop() ); }

 /// true if there is no entry
 [[nodiscard]] bool empty( void ) const { return( f_base.empty() ); }

 /// the number of entries, the stale ones included
 [[nodiscard]] std::size_t size( void ) const { return( f_base.size() ); }

 /// the bytes that an entry takes in Base
 [[nodiscard]] static constexpr std::size_t entry_bytes( void ) noexcept {
  return( open_entry_bytes< Base >() );
  }

 /// no entry, the memory of Base kept [see BucketOpenList::clear()]; the
 /// offset is that of the next push, as in a new list
 void clear( void ) {
  f_base.clear();
  f_off = Cost{};
  }

 private:

 /// an entry taken out by rebase(), with its key less the old offset
 struct Moved {
  NodeT * node;
  Cost g;
  Cost key;
  };

 /// the entries pushed again with the offset off < f_off, the order of the
 /// pops unchanged
 void rebase( Cost off ) {
  v_moved.clear();
  while( ! f_base.empty() ) {
   const Cost k = f_base.top_f();
   const OpenEntry< NodeT > e = f_base.pop();
   v_moved.push_back( Moved{ e.node , e.g , k } );
   }
  const Cost d = Cost( f_off - off );
  for( auto it = v_moved.rbegin() ; it != v_moved.rend() ; ++it )
   f_base.push( it->node , it->g , Cost( it->key + d ) );
  f_off = off;
  }

 Base f_base;                                          ///< the OPEN list
 Cost f_off{};                                         ///< the offset
 std::vector< Moved > v_moved;                         ///< for rebase()

 };  // end( class( OffsetOpenList ) )


/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

// the structures of the chosen set [see Structures.h]
#if defined( PBEFS_STRUCTURES_STD )
 #include "PBeFS/astar/structures/std/OpenList.h"
#elif defined( PBEFS_STRUCTURES_BOOST )
 #include "PBeFS/astar/structures/boost/OpenList.h"
#elif defined( PBEFS_STRUCTURES_ADS )
 #include "PBeFS/astar/structures/ads/OpenList.h"
#endif

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_OpenList */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File OpenList.h ---------------------------*/
/*--------------------------------------------------------------------------*/
