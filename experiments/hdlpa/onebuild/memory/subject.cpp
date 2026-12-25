// HDA* with one worker on a random grid, on the Grid without a subject
// (ADS::NoObservers) or on the Grid with a subject of ADS::Dynamic<> and an
// EventLog attached to it; usage: subject <plain|subject> WxH:p:seed
#include <cstdio>
#include <string>

#include "PBeFS/astar/Distribution.h"
#include "PBeFS/astar/Grid.h"
#include "PBeFS/astar/HDAStar.h"
#include "PBeFS/astar/Modifications.h"

using namespace PBeFS_di_unipi_it;

template< class G >
static int run( const G & g , const char * what )
{
 const StateHashDistribution< G > dist( g );
 HDAOptions o;
 o.threads = 1;
 ADS::ThreadPool ex( 1 );
 HDAStar< G , StateHashDistribution< G > , ADS::ThreadPool > s( g , dist ,
                                                                o );
 s.set_executor( ex );
 const auto r = s.solve();
 std::printf( "%s,%g,%llu,%llu\n" , what , double( r.cost ) ,
              (unsigned long long) r.stats.expanded ,
              (unsigned long long) r.stats.generated );
 return( 0 );
}

int main( int argc , char ** argv )
{
 if( argc < 3 ) return( 2 );
 int w , h; double p; unsigned long long seed;
 if( std::sscanf( argv[ 2 ] , "%dx%d:%lf:%llu" , & w , & h , & p , & seed )
     != 4 ) return( 2 );
 const GridMap m = GridMap::random( w , h , p , seed );
 const std::string mode = argv[ 1 ];
 if( mode == "plain" ) {
  const Grid< 4 > g( m , 0 , h - 1 , w - 1 , h - 1 );
  return( run( g , "plain" ) );
  }
 Grid< 4 , ADS::Dynamic<> > g( m , 0 , h - 1 , w - 1 , h - 1 );
 EventLog< Grid< 4 , ADS::Dynamic<> > > log( g );
 return( run( g , "subject" ) );
}
