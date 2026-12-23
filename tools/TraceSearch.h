/*--------------------------------------------------------------------------*/
/*--------------------------- File TraceSearch.h ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The parts of TraceSearch that its translation units share: the options
 * of the command line, the 8-puzzle with h1, the ids of the states and of
 * the nodes in a trace, and the writing of a trace and of a path. run(),
 * the search of --algo on a Domain, is defined in TraceSearchPart.cpp and
 * instantiated there once for each Domain of TraceSearchDomains.h [see
 * TraceSearch.cpp for the options].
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

#ifndef __PBeFS_TraceSearch
 #define __PBeFS_TraceSearch
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cstdint>

#include <fstream>

#include <iostream>

#include <map>

#include <memory>

#include <mutex>

#include <random>

#include <sstream>

#include <stdexcept>

#include <string>

#include <type_traits>

#include <unordered_map>

#include <vector>

#include "PBeFS/Factory.h"

#include "PBeFS/astar/AStar.h"

#include "PBeFS/astar/FarmAStar.h"

#include "PBeFS/astar/Grid.h"

#include "PBeFS/astar/HDAStar.h"

#include "PBeFS/astar/IDAStar.h"

#include "PBeFS/astar/NQueens.h"

#include "PBeFS/astar/Pancake.h"

#include "PBeFS/astar/PASE.h"

#include "PBeFS/astar/PatternDatabase.h"

#include "PBeFS/astar/PermutationPDB.h"

#include "PBeFS/astar/RubiksCube.h"

#include "PBeFS/astar/SafePBNF.h"

#include "PBeFS/astar/SlidingTile.h"

#include "PBeFS/astar/SPAStar.h"

#include "PBeFS/astar/TopSpin.h"

#include "PBeFS/astar/TowersOfHanoi.h"

#include "PBeFS/bnb/BranchAndBound.h"

#include "PBeFS/bnb/Knapsack.h"

#include "PBeFS/bnb/ParallelBranchAndBound.h"

#include "PBeFS/core/TraceRecorder.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------- TYPES AND GLOBAL VARIABLES -----------------------*/
/*--------------------------------------------------------------------------*/

// the options of the command line, by name
// the instance of the run, as JSON, for the result line

inline std::string instance_json = "null";

inline std::map< std::string , std::string > opt = {
 { "domain" , "8puzzle" } , { "heur" , "" } , { "algo" , "" } ,
 { "threads" , "1" } , { "board" , "" } , { "instance" , "" } ,
 { "walk" , "" } , { "size" , "" } , { "seed" , "1" } ,
 { "data" , "data" } , { "cache" , "" } , { "cap" , "1000000" } ,
 { "every" , "1" } , { "events" , "all" } , { "limit" , "0" } ,
 { "out" , "-" } };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the 8-puzzle with h1, the number of the tiles out of their goal cell

class MisplacedTiles {

 public:

 using state_type = EightPuzzle::state_type;
 using cost_type = int;

 explicit MisplacedTiles( const EightPuzzle::board_type & start )
  : f_base( start ) ,
    f_goal( EightPuzzle::pack( EightPuzzle::korf_goal() ) ) {}

 state_type initial_state( void ) const { return( f_base.initial_state() ); }

 bool is_goal( state_type s ) const { return( f_base.is_goal( s ) ); }

 std::uint64_t hash( state_type s ) const { return( f_base.hash( s ) ); }

 int heuristic( state_type s ) const {
  int h = 0;
  for( int c = 0 ; c < 9 ; ++c )
   if( const int t = EightPuzzle::tile( s , c ) ;
       t && ( t != EightPuzzle::tile( f_goal , c ) ) )
    ++h;
  return( h );
  }

 template< class F >
 void for_each_successor( state_type s , int , F && f ) const {
  f_base.for_each_successor( s , 0 , [ & ]( state_type t , int c , int ) {
   f( t , c , heuristic( t ) );
   } );
  }

 private:

 EightPuzzle f_base;                             // the puzzle
 state_type f_goal;                              // the goal, packed

 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the id of a state in a trace: the state if it is a word; the state
// packed 4 bits per position, position 0 in the lowest bits, if it is an
// array of at most 16 numbers under 16 (the pancakes, TopSpin), so that a
// reader draws every state expanded; else its hash in the Domain, and the
// state is kept in the table states by its hash (the cube), which run()
// writes next to the trace so that a reader finds the state of every id

template< class D >
struct HashId {
 struct Table {
  std::mutex m;
  std::unordered_map< std::uint64_t , state_t< D > > by_id;
  };
 const D * d;
 std::shared_ptr< Table > states = std::make_shared< Table >();
 std::uint64_t keep( std::uint64_t h , const state_t< D > & s ) const {
  const std::lock_guard< std::mutex > lock( states->m );
  states->by_id.emplace( h , s );
  return( h );
  }
 std::uint64_t operator()( const state_t< D > & s ) const {
  if constexpr( std::is_integral_v< state_t< D > > )
   return( std::uint64_t( s ) );
  else
   if constexpr( requires { std::tuple_size< state_t< D > >::value; } ) {
    if constexpr( std::tuple_size< state_t< D > >::value <= 16 ) {
     std::uint64_t w = 0;
     bool small = true;
     for( std::size_t i = 0 ; i < s.size() ; ++i ) {
      small = small && s[ i ] < 16;
      w |= std::uint64_t( s[ i ] & 15 ) << ( 4 * i );
      }
     if( small )
      return( w );
     }
    return( keep( d->hash( s ) , s ) );
    }
   else
    return( d->hash( s ) );
  }
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the id of a node of the knapsack: the number k of the items fixed in
// the top byte and the items taken among them in the bits 0 to k - 1, so
// that a reader finds the depth, the items and the parent of a node (the
// same id with the bit k - 1 cleared and k - 1 fixed); 56 items at most

struct KnapsackId {
 std::uint64_t operator()( const Knapsack::node_type & n ) const {
  std::uint64_t id = std::uint64_t( n.k ) << 56;
  for( auto c = n.taken.get() ; c ; c = c->prev.get() )
   id |= std::uint64_t( 1 ) << c->item;
  return( id );
  }
 };

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
// the value of the option name as an unsigned number

inline std::uint64_t number( const std::string & name )
{
 return( std::stoull( opt[ name ] ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the recorder of the options, ids by id

template< class Id >
inline TraceRecorder< Id > recorder( Id id )
{
 std::uint32_t mask = 0;
 if( opt[ "events" ] == "all" )
  mask = trace_all;
 else {
  std::istringstream in( opt[ "events" ] );
  for( std::string k ; std::getline( in , k , ',' ) ; ) {
   bool known = false;
   for( unsigned e = 0 ; e <= unsigned( TraceEvent::update ) ; ++e )
    if( k == trace_name( TraceEvent( e ) ) ) {
     mask |= trace_bit( TraceEvent( e ) );
     known = true;
     }
   if( ! known )
    throw( std::invalid_argument( "unknown kind of event " + k ) );
   }
  }
 return( TraceRecorder< Id >( id , number( "cap" ) , mask ,
                              number( "every" ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// writes the trace of r to --out and the summary to the standard error

template< class R >
inline void write( const R & r , const std::string & summary ,
                   const std::string & result = "" )
{
 const auto put = [ & ]( std::ostream & out ) {
  r.write( out );
  if( ! result.empty() )
   out << result << "\n";
  };
 if( opt[ "out" ] == "-" )
  put( std::cout );
 else {
  std::ofstream out( opt[ "out" ] );
  if( ! out )
   throw( std::runtime_error( "cannot write " + opt[ "out" ] ) );
  put( out );
  }
 std::cerr << summary << ", " << r.size() << " events recorded, "
           << r.dropped() << " dropped" << std::endl;
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the cubies of a cube as a JSON list, 3 c + o at the corner positions and
// 2 e + o at the edge positions [see RubiksCube.h]

inline std::string cube_json( const RubiksCube::state_type & s )
{
 std::ostringstream os;
 os << "[";
 for( std::size_t i = 0 ; i < s.size() ; ++i )
  os << ( i ? "," : "" ) << int( s[ i ] );
 os << "]";
 return( os.str() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the path of the cube, whose ids are hashes, as its states ("states") and
// as the moves between them in the notation of Singmaster ("moves")

inline void cube_path( std::ostream & res ,
                       const std::vector< RubiksCube::state_type > & path )
{
 static const char * const turn[ 3 ] = { "" , "2" , "'" };
 res << ",\"states\":[";
 for( std::size_t i = 0 ; i < path.size() ; ++i )
  res << ( i ? "," : "" ) << cube_json( path[ i ] );
 res << "],\"moves\":[";
 for( std::size_t i = 1 ; i < path.size() ; ++i )
  for( int m = 0 ; m < RubiksCube::moves ; ++m )
   if( RubiksCube::apply( path[ i - 1 ] , m ) == path[ i ] ) {
    res << ( i > 1 ? ",\"" : "\"" ) << "URFDLB"[ m / 3 ] << turn[ m % 3 ]
        << "\"";
    break;
    }
 res << "]";
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the path of a Domain whose states are arrays of small numbers (the
// pancakes, TopSpin), as its states ("states")

template< class S >
inline void array_path( std::ostream & res , const std::vector< S > & path )
{
 res << ",\"states\":[";
 for( std::size_t i = 0 ; i < path.size() ; ++i ) {
  res << ( i ? ",[" : "[" );
  for( std::size_t j = 0 ; j < path[ i ].size() ; ++j )
   res << ( j ? "," : "" ) << int( path[ i ][ j ] );
  res << "]";
  }
 res << "]";
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// runs --algo on the Domain d with --threads workers and writes its trace
// and its result: defined in TraceSearchPart.cpp, and instantiated for
// each Domain of TraceSearchDomains.h, so that no translation unit compiles
// every search for every Domain

template< class D >
void run( const D & d );

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_TraceSearch */

/*--------------------------------------------------------------------------*/
/*------------------------- End File TraceSearch.h -------------------------*/
/*--------------------------------------------------------------------------*/
