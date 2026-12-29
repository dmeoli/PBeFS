// reach <WxH:prob:seed>...: for each random grid of gf2sim (GridMap::random,
// start the bottom-left cell, goal the bottom-right one, 4 moves), a BFS
// from the start; prints the instance, the free cells, the cells reachable
// from the start, whether the goal is among them and the moves of the
// shortest path (-1 if unreachable)
#include <cstdio>
#include <deque>
#include <iostream>
#include <string>
#include <vector>
#include "PBeFS/astar/Grid.h"
using namespace PBeFS_di_unipi_it;

int main( int argc , char ** argv ) {
 std::cout << "instance,free,reached,goal,moves" << std::endl;
 for( int a = 1 ; a < argc ; ++a ) {
  int w , h; double pr; unsigned long long seed;
  if( std::sscanf( argv[ a ] , "%dx%d:%lf:%llu" , &w , &h , &pr ,
                   &seed ) != 4 )
   return 1;
  const GridMap gm = GridMap::random( w , h , pr , seed );
  const int sx = 0 , sy = h - 1 , gx = w - 1 , gy = h - 1;
  auto at = [ w ]( int x , int y ) { return std::size_t( y ) * w + x; };
  long free = 0;
  for( int y = 0 ; y < h ; ++y )
   for( int x = 0 ; x < w ; ++x )
    free += gm.cost( x , y ) > 0;
  std::vector< int > dist( std::size_t( w ) * h , -1 );
  std::deque< int > q;
  dist[ at( sx , sy ) ] = 0;
  q.push_back( sy * w + sx );
  long reached = 0;
  while( ! q.empty() ) {
   const int c = q.front(); q.pop_front(); ++reached;
   const int x = c % w , y = c / w;
   const int nx[ 4 ] = { x - 1 , x + 1 , x , x };
   const int ny[ 4 ] = { y , y , y - 1 , y + 1 };
   for( int k = 0 ; k < 4 ; ++k )
    if( nx[ k ] >= 0 && nx[ k ] < w && ny[ k ] >= 0 && ny[ k ] < h &&
        gm.cost( nx[ k ] , ny[ k ] ) > 0 &&
        dist[ at( nx[ k ] , ny[ k ] ) ] < 0 ) {
     dist[ at( nx[ k ] , ny[ k ] ) ] = dist[ std::size_t( c ) ] + 1;
     q.push_back( ny[ k ] * w + nx[ k ] );
     }
   }
  const int g = dist[ at( gx , gy ) ];
  std::cout << argv[ a ] << ',' << free << ',' << reached << ','
            << ( g >= 0 ) << ',' << g << std::endl;
  }
 return 0;
 }
