/*--------------------------------------------------------------------------*/
/*----------------------------- File hog2.cpp ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Driver of the searches of hog2: A*, IDA* and the parallel IDA* of hog2
 * (TemplateAStar, IDAStar, ParallelIDAStar) on one instance of the
 * 15-puzzle with the Manhattan distance, or A* on one problem of a Moving
 * AI map with 8 moves (diagonal cost the square root of 2, no corner
 * cut). It prints the cost, the expansions, the generations (the nodes
 * touched, for the IDA*) and the seconds of the search alone.
 *
 *     hog2 tiles <boards> <line> astar | ida | pida [<threads>]
 *     hog2 map <map> <sx> <sy> <gx> <gy> astar
 *
 * The boards are one per line, cell by cell, the blank 0 (lines starting
 * with # skipped); the coordinates are those of the scenario files of
 * Moving AI (x the column, y the row from the top).
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "IDAStar.h"
#include "MNPuzzle.h"
#include "Map2DEnvironment.h"
#include "ParallelIDAStar.h"
#include "TemplateAStar.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
// the seconds since an arbitrary point

static double now( void )
{
 return( std::chrono::duration< double >(
          std::chrono::steady_clock::now().time_since_epoch() ).count() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// prints the counts of a run

static void report( bool solved , double cost , unsigned long long expanded ,
                    unsigned long long generated , double seconds )
{
 if( solved )
  std::printf( "sota-status: solved\nsota-cost: %.6f\n" , cost );
 else
  std::printf( "sota-status: unsolvable\n" );
 std::printf( "sota-expanded: %llu\nsota-generated: %llu\n"
              "sota-seconds: %.6f\n" , expanded , generated , seconds );
 std::fflush( stdout );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the 15-puzzle

static int tiles( const char * file , int line , const std::string & algo ,
                  int threads )
{
 std::ifstream in( file );
 std::string s;
 int id = 0;
 while( std::getline( in , s ) ) {
  if( s.empty() || ( s[ 0 ] == '#' ) )
   continue;
  if( ++id == line )
   break;
  }
 if( id != line ) {
  std::fprintf( stderr , "hog2: no board %d in %s\n" , line , file );
  return( 2 );
  }
 std::istringstream is( s );
 MNPuzzleState< 4 , 4 > start , goal;
 for( int c = 0 ; c < 16 ; ++c ) {
  int x;
  is >> x;
  start.puzzle[ c ] = x;
  if( x == 0 )
   start.blank = c;
  }
 MNPuzzle< 4 , 4 > env;
 const double t0 = now();
 if( algo == "astar" ) {
  TemplateAStar< MNPuzzleState< 4 , 4 > , slideDir , MNPuzzle< 4 , 4 > > a;
  std::vector< MNPuzzleState< 4 , 4 > > path;
  a.GetPath( & env , start , goal , path );
  const double t1 = now();
  report( ! path.empty() , double( path.size() ) - 1 ,
          a.GetNodesExpanded() , a.GetNodesTouched() , t1 - t0 );
  return( 0 );
  }
 std::vector< slideDir > path;
 if( algo == "ida" ) {
  IDAStar< MNPuzzleState< 4 , 4 > , slideDir , false > a;
  a.GetPath( & env , start , goal , path );
  const double t1 = now();
  report( true , double( path.size() ) , a.GetNodesExpanded() ,
          a.GetNodesTouched() , t1 - t0 );
  return( 0 );
  }
 if( algo == "pida" ) {
  ParallelIDAStar< MNPuzzle< 4 , 4 > , MNPuzzleState< 4 , 4 > ,
                   slideDir > a( threads );
  a.GetPath( & env , start , goal , path );
  const double t1 = now();
  report( true , double( path.size() ) , a.GetNodesExpanded() ,
          a.GetNodesTouched() , t1 - t0 );
  return( 0 );
  }
 std::fprintf( stderr , "hog2: unknown algo %s\n" , algo.c_str() );
 return( 2 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// a problem of a Moving AI map

static int map( const char * file , int sx , int sy , int gx , int gy )
{
 Map m( file );
 MapEnvironment env( & m );
 env.SetEightConnected();
 xyLoc s( sx , sy ) , g( gx , gy );
 std::vector< xyLoc > path;
 TemplateAStar< xyLoc , tDirection , MapEnvironment > a;
 const double t0 = now();
 a.GetPath( & env , s , g , path );
 const double t1 = now();
 double c = 0;
 for( std::size_t i = 1 ; i < path.size() ; ++i )
  c += ( path[ i ].x != path[ i - 1 ].x ) && ( path[ i ].y != path[ i - 1 ].y )
       ? std::sqrt( 2.0 ) : 1.0;
 report( ! path.empty() , c , a.GetNodesExpanded() , a.GetNodesTouched() ,
         t1 - t0 );
 return( 0 );
 }

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 const std::string what = argc > 1 ? argv[ 1 ] : "";
 if( ( what == "tiles" ) && ( argc >= 5 ) )
  return( tiles( argv[ 2 ] , std::atoi( argv[ 3 ] ) , argv[ 4 ] ,
                 argc > 5 ? std::atoi( argv[ 5 ] ) : 1 ) );
 if( ( what == "map" ) && ( argc >= 8 ) )
  return( map( argv[ 2 ] , std::atoi( argv[ 3 ] ) , std::atoi( argv[ 4 ] ) ,
               std::atoi( argv[ 5 ] ) , std::atoi( argv[ 6 ] ) ) );
 std::fprintf( stderr , "usage: hog2 tiles <boards> <line> astar | ida | "
               "pida [<threads>]\n       hog2 map <map> <sx> <sy> <gx> <gy> "
               "astar\n" );
 return( 2 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- End File hog2.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
