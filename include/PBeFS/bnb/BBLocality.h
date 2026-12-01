/*--------------------------------------------------------------------------*/
/*--------------------------- File BBLocality.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for what the Branch-and-Bound (B&B) knows of the position of
 * its nodes in the tree and of the nodes it receives while it runs: the
 * trail BBTrail of a node, i.e., the chain of its ancestors that the search
 * itself generated, the move cost bb_distance() between two nodes, which is
 * the length of the path between them in the tree when the problem gives
 * no cost of its own, and the feed BBFeed, by which a caller hands nodes to
 * a search that is already running (e.g., the children of a root whose
 * processing goes on). The searches that use them are in BranchAndBound.h,
 * ParallelBranchAndBound.h and AffinityBranchAndBound.h, and the design is
 * discussed in docs/branch-and-bound.md.
 *
 * The move cost models an evaluator that keeps the state of the last node
 * it evaluated, e.g., a model with the changes along the path from the
 * root: moving it from the node \f$ a \f$ to the node \f$ b \f$ undoes the
 * changes from \f$ a \f$ up to their lowest common ancestor
 * \f$ \ell( a , b ) \f$ and applies those from there down to \f$ b \f$, so
 * that its cost is
 * \f[
 *  d( a , b ) = h( a ) + h( b ) - 2 \, h( \ell( a , b ) ) ,
 * \f]
 * \f$ h( n ) \f$ being the sum of the costs of the edges from the start of
 * the search to \f$ n \f$, each 1 (and then \f$ d \f$ is the path distance
 * \f$ \delta( a ) + \delta( b ) - 2 \, \delta( \ell( a , b ) ) \f$ of the
 * depths) unless the problem gives move_cost( n ), the cost of the edge
 * from the parent of \f$ n \f$ to \f$ n \f$.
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

#ifndef __PBeFS_BBLocality
 #define __PBeFS_BBLocality
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <atomic>

#include <chrono>

#include <condition_variable>

#include <cstddef>

#include <memory>

#include <mutex>

#include <optional>

#include <utility>

#include <vector>

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS BBTrail ------------------------------*/
/*--------------------------------------------------------------------------*/
/// the position of a node in the tree explored by a search
/** The trail of a node points to that of its parent, so that the trails of
 * the open nodes and of the last node of each worker form the part of the
 * tree that they span, which lives as long as one of them points into it;
 * a node the search starts from, or receives from a BBFeed, has a trail of
 * its own with no parent, of height its depth. */

struct BBTrail {
 std::shared_ptr< const BBTrail > parent;     ///< that of the parent
 unsigned depth = 0;                          ///< the depth of the node
 double height = 0;                           ///< the cost from the start
 };

/// a trail, shared by the children of a node
using BBTrailPtr = std::shared_ptr< const BBTrail >;

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the trail of a child of the node of trail p, through an edge of the
/// given cost, or of a start of the given depth if p is null

inline BBTrailPtr bb_trail( const BBTrailPtr & p , unsigned depth ,
                            double cost = 1 )
{
 auto t = std::make_shared< BBTrail >();
 t->depth = depth;
 if( p ) {
  t->parent = p;
  t->height = p->height + cost;
  }
 else
  t->height = double( depth );
 return( t );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the move cost \f$ h( a ) + h( b ) - 2 \, h( \ell( a , b ) ) \f$ between
/// the nodes of trails a and b, 0 if either is null; two nodes with no
/// common ancestor known to the search are taken to meet at the height 0

inline double bb_distance( const BBTrail * a , const BBTrail * b )
{
 if( ( ! a ) || ( ! b ) )
  return( 0 );
 const double h = a->height + b->height;
 while( a != b )
  if( a && ( ( ! b ) || ( a->depth >= b->depth ) ) )
   a = a->parent.get();
  else
   b = b->parent.get();
 return( h - 2 * ( a ? a->height : 0 ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------ CLASS BBFeed ------------------------------*/
/*--------------------------------------------------------------------------*/
/// the nodes a caller hands to a search while it runs
/** A caller that is still working on the nodes the search would start from
 * (e.g., on the root, whose bound it keeps tightening) pushes them here as
 * soon as it has them, with their bounds and depths, and closes the feed
 * when no more will come; a search given the feed starts from its nodes
 * (and from the nodes it is given, if any, but not from the root), and it
 * does not end while the feed is open, waiting for nodes when it has none.
 * pending( b ) states a bound \f$ b \f$ (in the sense of the problem) on
 * the nodes still to come, which the search counts among the open ones for
 * its termination and the bounds it reports; until it is called, nothing is
 * known of them. The bounds are those of BBLeaf: a node is evaluated when
 * the search extracts it. A node pushed after close() is ignored, and so
 * is one pushed after the search ended. All the members are safe to call
 * concurrently. */

template< class Node , class V = double >
class BBFeed {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

 /// a node handed to the search
 struct Item {
  Node node;          ///< the node
  V bound;            ///< its bound, in the sense of the problem
  unsigned depth;     ///< its depth in the tree
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// hands the node n, of the given bound (in the sense of the problem) and
 /// depth, to the search

 void push( Node n , V bound , unsigned depth = 1 ) {
  {
   std::lock_guard< std::mutex > guard( f_m );
   if( f_closed )
    return;
   v_new.push_back( Item{ std::move( n ) , bound , depth } );
   f_ready.store( true , std::memory_order_release );
   }
  f_cv.notify_all();
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// states the bound b (in the sense of the problem) of the nodes still to
 /// come

 void pending( V b ) {
  std::lock_guard< std::mutex > guard( f_m );
  f_pending = b;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// no more nodes will come

 void close( void ) {
  {
   std::lock_guard< std::mutex > guard( f_m );
   f_closed = true;
   f_ready.store( true , std::memory_order_release );
   }
  f_cv.notify_all();
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// true if no more nodes will come and all were taken

 [[nodiscard]] bool over( void ) const {
  std::lock_guard< std::mutex > guard( f_m );
  return( f_closed && v_new.empty() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// true if nodes were pushed or the feed was closed since the last take(),
 /// read without the lock

 [[nodiscard]] bool ready( void ) const noexcept {
  return( f_ready.load( std::memory_order_acquire ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// gives the nodes pushed since the last call to f( item ), returning
 /// whether the feed is over and the bound of the nodes still to come
 /// (none if unknown or if the feed is over)

 template< class F >
 std::pair< bool , std::optional< V > > take( F && f ) {
  std::vector< Item > v;
  bool over;
  std::optional< V > b;
  {
   std::lock_guard< std::mutex > guard( f_m );
   v.swap( v_new );
   f_ready.store( false , std::memory_order_relaxed );
   over = f_closed;
   if( ! f_closed )
    b = f_pending;
   }
  for( auto & x : v )
   f( std::move( x ) );
  return( std::pair< bool , std::optional< V > >( over , b ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// waits at most the given time for a push or the close

 void wait( std::chrono::microseconds t ) const {
  std::unique_lock< std::mutex > lock( f_m );
  f_cv.wait_for( lock , t , [ & ] {
   return( f_ready.load( std::memory_order_relaxed ) );
   } );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 mutable std::mutex f_m;                        ///< protects the rest
 mutable std::condition_variable f_cv;          ///< signals a push
 std::vector< Item > v_new;                     ///< pushed, not yet taken
 std::optional< V > f_pending;                  ///< of the nodes to come
 bool f_closed = false;                         ///< no more will come
 std::atomic< bool > f_ready{ false };          ///< something to take

 };  // end( class( BBFeed ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_BBLocality */

/*--------------------------------------------------------------------------*/
/*------------------------- End File BBLocality.h --------------------------*/
/*--------------------------------------------------------------------------*/
