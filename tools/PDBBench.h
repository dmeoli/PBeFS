/*--------------------------------------------------------------------------*/
/*---------------------------- File PDBBench.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The parts of PDBBench that its translation units share: the options of
 * the command line, the tables and the options of the searches that they
 * give, and the lines of a run. solve(), the search of --algo on a
 * Domain, is defined in PDBBenchPart.cpp and instantiated there once for
 * each Domain of PDBBenchDomains.h [see PDBBench.cpp for the options].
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

#ifndef __PBeFS_PDBBench
 #define __PBeFS_PDBBench
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <atomic>

#include <chrono>

#include <cstdint>

#include <fstream>

#include <iostream>

#include <map>

#include <mutex>

#include <random>

#include <span>

#include <sstream>

#include <stdexcept>

#include <string>

#include <thread>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/Factory.h"

#include "PBeFS/astar/AStar.h"

#include "PBeFS/astar/CostPartitioning.h"

#include "PBeFS/astar/DDDAStar.h"

#include "PBeFS/astar/Distribution.h"

#include "PBeFS/astar/HDAStar.h"

#include "PBeFS/astar/IDAStar.h"

#include "PBeFS/astar/PEMSearch.h"

#include "PBeFS/astar/ParallelIDAStar.h"

#include "PBeFS/astar/PatternDatabase.h"

#include "PBeFS/astar/PermutationPDB.h"

#include "PBeFS/astar/RubiksCube.h"

#include "PBeFS/astar/SlidingTile.h"

#include "PBeFS/astar/SortedDDDAStar.h"

#include "BenchSearch.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------- TYPES AND GLOBAL VARIABLES -----------------------*/
/*--------------------------------------------------------------------------*/

// the options of the command line, by name
inline std::map< std::string , std::string > opt = {
 { "mode" , "search" } , { "puzzle" , "15" } , { "file" , "" } ,
 { "walk" , "" } , { "count" , "50" } , { "ids" , "" } ,
 { "heur" , "78" } , { "enc" , "nibble" } , { "compress" , "1" } ,
 { "blank" , "ignored" } , { "reflect" , "1" } , { "cache" , "" } ,
 { "build" , "0" } , { "algo" , "astar" } , { "threads" , "1" } ,
 { "samples" , "1000000" } , { "repeat" , "1" } , { "limit" , "0" } ,
 { "edges" , "6" } , { "twin" , "0" } , { "bound" , "0" } , { "jobs" , "1" } ,
 { "dive" , "1" } , { "dir" , "" } , { "dist" , "Z" } ,
 { "sample" , "32768" } , { "cost" , "1" } , { "layout" , "compact" } ,
 { "lookups" , "2" } , { "lazy" , "0" } , { "cp" , "none" } ,
 { "order" , "greedy" } , { "orders" , "1" } , { "frontier" , "0" } ,
 { "rule" , "depth" } , { "schedule" , "steal" } , { "unit-order" , "auto" } ,
 { "unit-bounds" , "1" } , { "det" , "0" } , { "exact" , "0" } ,
 { "bpmx" , "0" } };

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
// the indices in a list "a-b,c,..." (1-based), or all of [ 1 , n ]

inline std::vector< int > parse_ids( const std::string & s , int n )
{
 std::vector< int > v;
 if( s.empty() ) {
  for( int i = 1 ; i <= n ; ++i )
   v.push_back( i );
  return( v );
  }
 std::istringstream in( s );
 std::string part;
 while( std::getline( in , part , ',' ) ) {
  const auto dash = part.find( '-' );
  const int a = std::stoi( part.substr( 0 , dash ) );
  const int b = dash == std::string::npos
                ? a : std::stoi( part.substr( dash + 1 ) );
  for( int i = a ; i <= b ; ++i )
   v.push_back( i );
  }
 return( v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the seconds elapsed since t

inline double since( std::chrono::steady_clock::time_point t )
{
 return( std::chrono::duration< double >( std::chrono::steady_clock::now() -
                                          t ).count() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the partition of --heur

inline Partition partition( void )
{
 const std::string & h = opt[ "heur" ];
 if( h == "555" )
  return( partition_15_5_5_5() );
 if( h == "663" )
  return( partition_15_6_6_3() );
 if( h == "78" )
  return( partition_15_7_8() );
 if( h == "6666" )
  return( partition_24_6_6_6_6() );
 throw( std::invalid_argument( "unknown partition " + h ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the options of the construction from the command line

inline PDBOptions pdb_options( void )
{
 PDBOptions o;
 if( opt[ "blank" ] == "minimized" )
  o.blank = BlankRule::minimized;
 else
  if( opt[ "blank" ] != "ignored" )
   throw( std::invalid_argument( "unknown rule " + opt[ "blank" ] ) );
 o.reflect = opt[ "reflect" ] != "0";
 o.compress = unsigned( std::stoul( opt[ "compress" ] ) );
 o.threads = unsigned( std::stoul( opt[ "build" ] ) );
 o.cache = opt[ "cache" ];
 return( o );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the options of --algo pida; --exact 1 sets the rule depth, deterministic
// and no unit bounds

inline PIDAOptions pida_options( void )
{
 PIDAOptions o;
 o.node_limit = std::stoul( opt[ "limit" ] );
 o.threads = unsigned( std::stoul( opt[ "threads" ] ) );
 o.frontier = std::stoul( opt[ "frontier" ] );
 const std::string & r = opt[ "rule" ];
 if( r == "astar" )
  o.rule = FrontierRule::astar;
 else
  if( r == "breadth" )
   o.rule = FrontierRule::breadth;
  else
   if( r == "depth" )
    o.rule = FrontierRule::depth;
   else
    throw( std::invalid_argument( "unknown rule " + r ) );
 if( opt[ "schedule" ] == "shared" )
  o.schedule = UnitSchedule::shared;
 else
  if( opt[ "schedule" ] != "steal" )
   throw( std::invalid_argument( "unknown schedule " + opt[ "schedule" ] ) );
 const std::string & u = opt[ "unit-order" ];
 if( u == "lpt" )
  o.order = UnitOrder::lpt;
 else
  if( u == "index" )
   o.order = UnitOrder::index;
  else
   if( u != "auto" )
    throw( std::invalid_argument( "unknown unit order " + u ) );
 o.unit_bounds = opt[ "unit-bounds" ] != "0";
 o.deterministic = opt[ "det" ] == "1";
 o.bpmx = opt[ "bpmx" ] == "1";
 if( opt[ "exact" ] == "1" ) {
  o.exact_counts = true;
  o.rule = FrontierRule::depth;
  o.deterministic = true;
  o.unit_bounds = false;
  }
 return( o );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the columns of an iteration of SearchStats::by_bound after the bound:
// the expansions, the generations, the units searched in all, the least
// and the largest of them by worker, and the load balance on the
// expansions of the workers (1 with one worker or none)

inline void print_iteration( std::ostream & os , const BoundStats & b )
{
 std::uint64_t units = 0 , lo = 0 , hi = 0 , top = 0;
 for( std::size_t i = 0 ; i < b.units_by.size() ; ++i ) {
  units += b.units_by[ i ];
  lo = i == 0 ? b.units_by[ i ] : std::min( lo , b.units_by[ i ] );
  hi = std::max( hi , b.units_by[ i ] );
  }
 std::uint64_t sum = 0;
 for( std::uint64_t e : b.expanded_by ) {
  sum += e;
  top = std::max( top , e );
  }
 const double lb = sum == 0 ? 1.0 : double( top ) * double(
                    b.expanded_by.size() ) / double( sum );
 os << b.expanded << ',' << b.generated << ',' << units << ',' << lo << ','
    << hi << ',' << lb;
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// prints the line of a run

template< class S >
inline void print( int id , const S & s )
{
 const auto & st = s.stats;
 std::cout.precision( 12 );
 std::cout << id << ',' << opt[ "heur" ] << ',' << opt[ "enc" ] << ','
           << opt[ "compress" ] << ',' << opt[ "blank" ] << ','
           << opt[ "reflect" ] << ',' << opt[ "algo" ] << ','
           << opt[ "threads" ] << ',' << status_name( s.status ) << ','
           << s.cost << ',' << st.expanded << ',' << st.reexpanded << ','
           << st.generated << ',' << st.seconds << ',' << opt[ "dist" ]
           << ',' << opt[ "layout" ] << ',' << st.sent << ','
           << st.load_balance() << ',' << st.communication_overhead()
           << std::endl;
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// solves d by --algo, --repeat times: defined in PDBBenchPart.cpp, and
// instantiated for each Domain of PDBBenchDomains.h, so that no
// translation unit compiles every search for every Domain

template< class D >
void solve( int id , const D & d );

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_PDBBench */

/*--------------------------------------------------------------------------*/
/*-------------------------- End File PDBBench.h ---------------------------*/
/*--------------------------------------------------------------------------*/
