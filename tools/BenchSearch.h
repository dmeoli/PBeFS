/*--------------------------------------------------------------------------*/
/*--------------------------- File BenchSearch.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * What the benchmarks of A* share in choosing a search from the command
 * line, so that AStarBench and PDBBench choose them in one way: the layout
 * of the nodes and of CLOSED from its name (layout_of()), HDA* in the wide
 * layout (hda_wide()) and in the full one (hda_full()), and the
 * distribution of HDA* built on a sample of the Domain from its name
 * (with_sampled_distribution()), one of those of make_distribution() or
 * AUTO, the one of largest estimated efficiency of auto_distribution().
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

#ifndef __PBeFS_BenchSearch
 #define __PBeFS_BenchSearch
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cstddef>
#include <stdexcept>
#include <string>
#include <type_traits>

#include "PBeFS/astar/AStar.h"
#include "PBeFS/astar/AutoDistribution.h"
#include "PBeFS/astar/Distribution.h"
#include "PBeFS/astar/HDAStar.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace PBeFS_di_unipi_it::bench {

/// the layout of its name, compact, wide or full [see NodeLayout]

inline NodeLayout layout_of( const std::string & l )
{
 if( ( l != "compact" ) && ( l != "wide" ) && ( l != "full" ) )
  throw( std::invalid_argument( "--layout wants compact, wide or full" ) );
 return( l == "wide" ? NodeLayout::wide : l == "full" ?
         NodeLayout::compact_full : NodeLayout::compact );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// HDA* of d with the distribution dist in the wide layout, the nodes with
/// the pointer to the parent and CLOSED in places of 16 bytes, on the C++
/// threads

template< class D , class Dist >
inline auto hda_wide( const D & d , const Dist & dist , const HDAOptions & o )
{
 using W = Node< state_t< D > , cost_t< D > >;
 using E = ADS::ThreadPool;
 return( HDAStar< D , Dist , E , std::conditional_t<
          std::is_integral_v< cost_t< D > > , BucketOpenList< W > ,
          HeapOpenList< W > > , ADS::ChannelsOf< E > ,
          ClosedSlots::wide >( d , dist , o ).solve() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// HDA* of d with the distribution dist in the layout
/// NodeLayout::compact_full, the nodes and the messages with their costs
/// in cost_t< D > and the key, on the C++ threads

template< class D , class Dist >
inline auto hda_full( const D & d , const Dist & dist , const HDAOptions & o )
{
 using F = layout_node_t< D , cost_t< D > , true >;
 return( HDAStar< D , Dist , ADS::ThreadPool , std::conditional_t<
          std::is_integral_v< cost_t< D > > , BucketOpenList< F > ,
          HeapOpenList< F > > >( d , dist , o ).solve() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// true if name is a distribution built on a sample [see
/// with_sampled_distribution()], i.e., one of those of make_distribution()
/// other than Z, or AUTO

inline bool sampled_distribution( const std::string & name )
{
 const std::string base = name.substr( 0 , name.find( ':' ) );
 for( const char * b : { "GAZ" , "GRAZ" , "GRAZS" , "GRAZE" , "FAZ" , "OZ" ,
                         "OZP" , "DAHDA" , "AHDA" , "KZ" , "CZ" , "CZG" ,
                         "CZO" , "CZT" , "AUTO" } )
  if( base == b )
   return( true );
 return( false );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// calls run( m , x , chosen ) with m the FeatureModel of d on a sample of
/// at most expansions expansions and x the distribution of name for p
/// workers built on it, c being the cost of a message over a generation:
/// AUTO is the one of largest estimated efficiency [see
/// auto_distribution()], chosen its name, and the others are those of
/// make_distribution() (chosen empty); returns what run returns

template< FeatureDomain D , class F >
inline decltype( auto ) with_sampled_distribution(
 const D & d , const std::string & name , unsigned p ,
 std::size_t expansions , double c , F && run )
{
 const FeatureModel< D > m( d , expansions );
 if( name.substr( 0 , name.find( ':' ) ) == "AUTO" ) {
  const auto x = auto_distribution( m , p , c );
  return( run( m , x , x.name() ) );
  }
 return( run( m , make_distribution( m , name , c , 1 , p ) ,
              std::string() ) );
 }

}  // end( namespace PBeFS_di_unipi_it::bench )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_BenchSearch */

/*--------------------------------------------------------------------------*/
/*------------------------- End File BenchSearch.h -------------------------*/
/*--------------------------------------------------------------------------*/
