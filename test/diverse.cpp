/*--------------------------------------------------------------------------*/
/*---------------------------- File diverse.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the sample states of
 * the cost partitionings [see CostPartitioning.h]: random-walk, the random
 * walks of random_walk_state() on a chain, whose last state is the length,
 * and on the 8-puzzle.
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

#include "test.h"

#include "PBeFS/astar/CostPartitioning.h"

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/
// the random walks: walk_length(); on the chain 0 -> 1 -> 2 -> ..., whose
// last state is the length of the walk, the lengths within 2 d and their
// mean near d over 1000 walks, the same walks for a seed; the return to the
// start at a state with no successor and at a dead end; on the 8-puzzle,
// the overload on a Domain against the successors given by a callable,
// and the distance of the last state at most the length

void test_random_walk( const std::string & )
{
 check( ( walk_length( 12 , 1 ) == 12 ) && ( walk_length( 12 , 2.5 ) == 5 ) &&
        ( walk_length( 12 , 0 ) == 12 ) && ( walk_length( 0 , 1 ) == 0 ) &&
        ( walk_length( std::numeric_limits< double >::infinity() , 1 ) ==
          0 ) , "walk_length: ceil( h0 / mean cost ), 0 if h0 is not > 0" );

 // the chain, without an end or ending at 5
 const auto chain = []( const std::uint64_t & s , auto && f ) {
  f( s + 1 , 1 );
  };
 const auto chain5 = []( const std::uint64_t & s , auto && f ) {
  if( s < 5 )
   f( s + 1 , 1 );
  };
 {
  constexpr std::size_t d = 20 , n = 1000;
  std::mt19937_64 g1( 7 ) , g2( 7 ) , g3( 8 );
  std::uint64_t sum = 0 , top = 0;
  bool same = true , other = false;
  for( std::size_t i = 0 ; i < n ; ++i ) {
   const std::uint64_t a = random_walk_state( std::uint64_t( 0 ) , chain ,
                                              d , g1 );
   const std::uint64_t b = random_walk_state( std::uint64_t( 0 ) , chain ,
                                              d , g2 );
   const std::uint64_t c = random_walk_state( std::uint64_t( 0 ) , chain ,
                                              d , g3 );
   same = same && ( a == b );
   other = other || ( a != c );
   sum += a;
   top = std::max( top , a );
   }
  const double mean = double( sum ) / double( n );
  check( top <= 2 * d , "random walks: the lengths at most 2 d" );
  check( std::abs( mean - double( d ) ) < 1 ,
         "random walks: the mean length within 1 of d over 1000 walks" );
  check( same && other , "random walks: the same walks for a seed, others "
                         "for another" );
  std::cout << "  random walks on the chain, d = " << d << ": mean length "
            << mean << ", longest " << top << std::endl;
  check( random_walk_state( std::uint64_t( 0 ) , chain , 0 , g1 ) == 0 ,
         "random walks: d = 0 stays at the start" );
  }
 {
  const auto at3 = []( const std::uint64_t & t ) { return( t == 3 ); };
  std::mt19937_64 gen( 3 );
  bool below = true , dead = true;
  std::size_t back = 0;
  for( int i = 0 ; i < 1000 ; ++i ) {
   const std::uint64_t a = random_walk_state( std::uint64_t( 0 ) , chain5 ,
                                              8 , gen );
   below = below && ( a <= 5 );
   const std::uint64_t b = random_walk_state( std::uint64_t( 0 ) , chain ,
                                              8 , gen , at3 );
   dead = dead && ( b < 3 );
   back += ( b == 0 ) ? 1 : 0;
   }
  check( below , "random walks: back to the start at a state with no "
                 "successor" );
  check( dead && ( back > 0 ) , "random walks: back to the start at a dead "
                                "end, never past it" );
  }

 // the 8-puzzle
 {
  const EightPuzzle p( EightPuzzle::korf_goal() );
  const auto dist = eight_distances( p );
  const auto succ = [ & ]( const std::uint64_t & s , auto && f ) {
   p.for_each_successor( s , 0 , [ & ]( std::uint64_t t , int c , int ) {
    f( t , c );
    } );
   };
  std::mt19937_64 g1( 11 ) , g2( 11 );
  constexpr std::size_t d = 15;
  bool same = true , within = true;
  std::set< std::uint64_t > ends;
  for( int i = 0 ; i < 1000 ; ++i ) {
   const std::uint64_t a = random_walk_state( p , d , g1 );
   const std::uint64_t b = random_walk_state( p.initial_state() , succ , d ,
                                              g2 );
   same = same && ( a == b );
   within = within && ( std::size_t( dist.at( a ) ) <= 2 * d );
   ends.insert( a );
   }
  check( same , "random walks on a Domain: those of its successors" );
  check( within && ( ends.size() > 100 ) ,
         "random walks on the 8-puzzle: within 2 d of the goal, spread" );
  std::cout << "  random walks on the 8-puzzle, d = " << d << ": "
            << ends.size() << " distinct states of 1000" << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File diverse.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
