/*--------------------------------------------------------------------------*/
/*----------------------------- File Layers.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the driver of the layered searches with delayed duplicate
 * detection (DDDAStar and SortedDDDAStar): the class template LayerBuckets
 * of the open buckets (each a LayerBucket, of nodes of the same g and h), by
 * least \f$ f = g + h \f$ and then by least \f$ g \f$ (or by largest, to
 * dive towards a goal of the last layer), and the function layers(), which
 * expands them in this order until the search ends. Each search keeps its
 * own expansion of a bucket (the files of the partitions, or the sorted
 * runs).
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

#ifndef __PBeFS_Layers
 #define __PBeFS_Layers
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <limits>

#include <optional>

#include <set>

#include <utility>

#include "PBeFS/astar/Solution.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS LayerBucket ----------------------------*/
/*--------------------------------------------------------------------------*/
/// a bucket of a layered search: its f, its g and its h = f - g

template< class Cost >
struct LayerBucket {
 Cost f;                                        ///< g + h, as inserted
 Cost g;                                        ///< the g of its nodes
 Cost h;                                        ///< the h of its nodes
 };

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS LayerBuckets ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the open buckets \f$ ( g , h ) \f$ of a layered search, by least
/// \f$ f = g + h \f$, then by least \f$ g \f$, or by largest if deepest

template< class Cost >
class LayerBuckets {

 public:

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the bucket ( g , h ) is open (once, whatever the times)

 void insert( Cost g , Cost h ) { f_open.insert( { g + h , g } ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// true if no bucket is open

 [[nodiscard]] bool empty( void ) const { return( f_open.empty() ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// takes out the first bucket of the least f, that of least g or, if
 /// deepest, of largest g
 /// \pre ! empty()

 LayerBucket< Cost > pop( bool deepest ) {
  auto it = f_open.begin();
  if( deepest ) {
   it = f_open.lower_bound( { it->first ,
                              std::numeric_limits< Cost >::max() } );
   --it;
   }
  const auto [ f , g ] = *it;
  f_open.erase( it );
  return( LayerBucket< Cost >{ f , g , f - g } );
  }

 private:

 std::set< std::pair< Cost , Cost > > f_open;   ///< ( f , g ) of the open

 };  // end( class( LayerBuckets ) )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the driver of the layered searches: expand( x ) on the buckets x of b
/// in their order [see LayerBuckets::pop()], until it returns the Status
/// that ends the search (a goal, a limit); Status::unsolvable if the buckets
/// run out first

template< class Cost , class F >
Status layers( LayerBuckets< Cost > & b , bool deepest , F && expand )
{
 while( ! b.empty() ) {
  if( const std::optional< Status > s = expand( b.pop( deepest ) ) )
   return( *s );
  }
 return( Status::unsolvable );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Layers */

/*--------------------------------------------------------------------------*/
/*--------------------------- End File Layers.h ----------------------------*/
/*--------------------------------------------------------------------------*/
