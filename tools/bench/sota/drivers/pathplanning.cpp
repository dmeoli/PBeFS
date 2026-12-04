/*--------------------------------------------------------------------------*/
/*-------------------------- File pathplanning.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Replays, with the LPA* or the D* Lite of the library path_planning of
 * vss2sn, a world of the domain lpaworld of AStarBench and its episodes, as
 * AStarBench --dump writes them (the side, the start, the goal and the
 * blocked cells, then for each episode the start and the cells blocked and
 * freed; the last world of the file): the first search, then after each
 * episode the vertices of the changed cells and of their neighbours updated
 * (UpdateVertex) and the search repaired (ComputeShortestPath); with D*
 * Lite, the robot moved to the start of the episode, k_m increased by the
 * heuristic between the last start and the new one. The procedures of the
 * paper are called on the planner, not its Plan(), which prints the grid at
 * every step, adds obstacles only and moves the robot by its own path;
 * fetch.sh makes them public, gives the heuristic the Manhattan distance of
 * the 4 moves (the library has the Euclidean one) and counts the extractions
 * from the queue U (pbefs_pops). The grid must be square, as the library
 * wants.
 *
 * It prints the lines sota-status, sota-cost (the sum of the costs of the
 * episodes that have a path, the first one included, which every code must
 * find the same), sota-expanded (the extractions of the episodes after the
 * first) and sota-seconds (the seconds of their repairs).
 *
 *     pathplanning lpa | dstarlite <file of --dump>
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
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "path_planning/d_star_lite.hpp"
#include "path_planning/lpa_star.hpp"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

// an episode of the file: the start and the cells blocked and freed
struct Episode {
 int start = 0;
 std::vector< int > on , off;
 };

// the last world of the file (a world written again is appended to it):
// side, start, goal, blocked cells, episodes
struct World {
 int side = 0 , start = 0 , goal = 0;
 std::vector< int > blocked;
 std::vector< Episode > episodes;
 };

World read( const char * path )
{
 std::ifstream in( path );
 if( ! in ) {
  std::cerr << "pathplanning: cannot read " << path << std::endl;
  std::exit( 2 );
  }
 World w;
 std::string line , word;
 bool seen = false;
 while( std::getline( in , line ) ) {
  std::istringstream s( line );
  s >> word;
  if( word == "world" ) {
   w = World();
   std::string name;
   int h = 0;
   s >> name >> w.side >> h >> w.start >> w.goal;
   if( h != w.side ) {
    std::cerr << "pathplanning: the grid is not square" << std::endl;
    std::exit( 2 );
    }
   for( int v ; s >> v ; )
    w.blocked.push_back( v );
   seen = true;
   }
  else
   if( ( word == "episode" ) && seen ) {
    Episode e;
    int k;
    s >> k >> e.start >> word;
    std::vector< int > * to = & e.on;
    while( s >> word )
     if( word == "freed" )
      to = & e.off;
     else
      to->push_back( std::stoi( word ) );
    w.episodes.push_back( std::move( e ) );
    }
  }
 if( ! seen ) {
  std::cerr << "pathplanning: no world in " << path << std::endl;
  std::exit( 2 );
  }
 return( w );
 }

// the cell v of a grid of the given side, the node ( v % side , v / side )
Node node( int v , int side )
{
 return( Node( v % side , v / side ) );
 }

// the cells and their neighbours of the changes of an episode, updated on
// the grid of the planner p, and the vertices updated
template< class P >
void apply( P & p , const Episode & e , int side )
{
 for( int v : e.on )
  p.grid_[ v % side ][ v / side ] = 1;
 for( int v : e.off )
  p.grid_[ v % side ][ v / side ] = 0;
 for( const auto * l : { & e.on , & e.off } )
  for( int v : *l ) {
   const Node u = node( v , side );
   p.UpdateVertex( u );
   for( const auto & n : p.GetNeighbours( u ) )
    p.UpdateVertex( n );
   }
 }

// the seconds of f()
template< class F >
double timed( F && f )
{
 const auto t0 = std::chrono::steady_clock::now();
 f();
 return( std::chrono::duration< double >(
          std::chrono::steady_clock::now() - t0 ).count() );
 }

constexpr double inf = std::numeric_limits< double >::max();

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*---------------------------------- MAIN ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 if( ( argc != 3 ) || ( std::string( argv[ 1 ] ) != "lpa" &&
                        std::string( argv[ 1 ] ) != "dstarlite" ) ) {
  std::cerr << "usage: pathplanning lpa | dstarlite <file of --dump>"
            << std::endl;
  return( 2 );
  }
 const World w = read( argv[ 2 ] );
 const int n = w.side;
 std::vector< std::vector< int > > grid( n , std::vector< int >( n , 0 ) );
 for( int v : w.blocked )
  grid[ v % n ][ v / n ] = 1;
 double cost = 0 , secs = 0;
 long long pops = 0;
 const auto add = [ & ]( double c ) {
  if( c < inf )
   cost += c;
  };
 if( std::string( argv[ 1 ] ) == "lpa" ) {
  LPAStar p( grid );
  p.grid_ = p.original_grid_;
  p.start_ = node( w.start , n );
  p.goal_ = node( w.goal , n );
  p.Initialize();
  p.ComputeShortestPath();
  add( p.g_[ p.goal_.x_ ][ p.goal_.y_ ] );
  for( const auto & e : w.episodes ) {
   if( e.start != w.start ) {
    std::cerr << "pathplanning: LPA* keeps the start fixed" << std::endl;
    return( 2 );
    }
   pbefs_pops = 0;
   secs += timed( [ & ] { apply( p , e , n ); p.ComputeShortestPath(); } );
   pops += pbefs_pops;
   add( p.g_[ p.goal_.x_ ][ p.goal_.y_ ] );
   }
  }
 else {
  DStarLite p( grid );
  p.grid_ = p.original_grid_;
  p.start_ = node( w.start , n );
  p.goal_ = node( w.goal , n );
  p.last_ = p.start_;
  p.Initialize();
  p.ComputeShortestPath();
  add( p.g_[ p.start_.x_ ][ p.start_.y_ ] );
  for( const auto & e : w.episodes ) {
   pbefs_pops = 0;
   secs += timed( [ & ] {
    const Node s = node( e.start , n );
    if( ! CompareCoordinates( s , p.start_ ) ) {
     p.k_m_ += DStarLite::H( p.last_ , s );
     p.last_ = s;
     p.start_ = s;
     }
    apply( p , e , n );
    p.ComputeShortestPath();
    } );
   pops += pbefs_pops;
   add( p.g_[ p.start_.x_ ][ p.start_.y_ ] );
   }
  }
 std::printf( "sota-status: solved\nsota-cost: %.0f\nsota-expanded: %lld\n"
              "sota-seconds: %.6f\n" , cost , pops , secs );
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ End File pathplanning.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
