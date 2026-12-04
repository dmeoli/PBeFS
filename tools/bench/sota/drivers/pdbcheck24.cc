/*--------------------------------------------------------------------------*/
/*-------------------------- File pdbcheck24.cc ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks the pattern databases of the 24-puzzle that korf24pdb writes for
 * the solver of Hash-Distributed-Astar, through the heuristic of that
 * solver (Tiles24, the maximum of the four tables and of their reflections
 * about the main diagonal): the heuristic of the goal is 0, and along
 * random walks from the goal every move changes it by at most 1, i.e., the
 * heuristic is consistent, as the A* of that solver needs (it does not
 * reopen the closed states). A table built with another rule of the blank,
 * or read in another order, breaks the second condition on the first
 * hundred moves.
 *
 *     pdbcheck24 <directory of the tables> [<walks> [<moves>]]
 *
 * It writes the goal as the instance of Tiles24 in the directory, prints
 * the moves checked and the largest change, and exits with 1 at the first
 * change above 1.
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

#include <cstdio>
#include <cstdlib>
#include <random>
#include <unistd.h>

#include "tiles24.hpp"

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 if( argc < 2 ) {
  std::fprintf( stderr , "usage: pdbcheck24 <directory> [<walks> [<moves>]]"
                "\n" );
  return( 2 );
  }
 const int walks = argc > 2 ? std::atoi( argv[ 2 ] ) : 1000;
 const int moves = argc > 3 ? std::atoi( argv[ 3 ] ) : 200;
 // the tables are read from the working directory, as hda reads them
 if( chdir( argv[ 1 ] ) != 0 ) {
  std::perror( argv[ 1 ] );
  return( 2 );
  }
 FILE * f = std::fopen( "goal.txt" , "w+" );
 if( ! f ) {
  std::perror( "goal.txt" );
  return( 2 );
  }
 for( int c = 0 ; c < Tiles24::Ntiles ; ++c )
  std::fprintf( f , "%d " , c );
 std::fprintf( f , "\n" );
 std::rewind( f );
 static Tiles24 t( f , 1 );
 std::fclose( f );

 const Tiles24::State goal = t.initial();
 if( goal.h != 0 ) {
  std::fprintf( stderr , "pdbcheck24: the heuristic of the goal is %d\n" ,
                int( goal.h ) );
  return( 1 );
  }
 std::mt19937 rng( 1 );
 long checked = 0;
 int largest = 0;
 for( int w = 0 ; w < walks ; ++w ) {
  Tiles24::State s = goal;
  for( int m = 0 ; m < moves ; ++m ) {
   const int n = t.nops( s );
   const int b = t.nthop( s , int( rng() % unsigned( n ) ) );
   const int h = s.h;
   t.apply( s , b );
   const int d = std::abs( int( s.h ) - h );
   ++checked;
   if( d > largest )
    largest = d;
   if( d > 1 ) {
    std::fprintf( stderr , "pdbcheck24: walk %d, move %d: the heuristic "
                  "goes from %d to %d\n" , w , m , h , int( s.h ) );
    return( 1 );
    }
   }
  }
 std::printf( "pdbcheck24: %ld moves, largest change %d\n" , checked ,
              largest );
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File pdbcheck24.cc -------------------------*/
/*--------------------------------------------------------------------------*/
