// hcheck <task.sas> <dump>: LM-cut of PBeFS with the supporters sorted and
// with those of Fast Downward on the states that Fast Downward evaluated,
// each line of the dump the values of the variables and its LM-cut (-1 on
// a dead end); prints the states, how many values are equal and the
// largest difference, for each rule
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "PBeFS/astar/SASHeuristics.h"

using namespace PBeFS_di_unipi_it;

int main( int argc , char ** argv )
{
 if( argc != 3 ) {
  std::cerr << "usage: hcheck <task.sas> <dump>\n";
  return( 2 );
  }
 const SASTask t = SASTask::read_file( argv[ 1 ] );
 const StripsTask st( t );
 const LMCut a( st ) , b( st , t , LMCut::Supporters::fast_downward );
 std::ifstream in( argv[ 2 ] );
 std::vector< int > s( t.num_vars() );
 std::size_t n = 0 , ea = 0 , eb = 0;
 long da = 0 , db = 0;
 std::string line;
 while( std::getline( in , line ) ) {
  std::istringstream is( line );
  for( auto & x : s )
   is >> x;
  int h;
  if( ! ( is >> h ) )
   break;
  if( h < 0 )
   h = dead_end;
  const int x = a( s ) , y = b( s );
  ++n;
  ea += x == h;
  eb += y == h;
  if( ( x != dead_end ) && ( h != dead_end ) )
   da = std::max( da , std::labs( long( x ) - h ) );
  if( ( y != dead_end ) && ( h != dead_end ) )
   db = std::max( db , std::labs( long( y ) - h ) );
  }
 std::cout << "states," << n << "\nequal_sorted," << ea
           << "\nequal_fd," << eb << "\nmaxdiff_sorted," << da
           << "\nmaxdiff_fd," << db << '\n';
 return( 0 );
 }
