/*--------------------------------------------------------------------------*/
/*---------------------------- File flatten.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The case flatten of the tester of PBeFS [see test.cpp]: A* on the
 * 15-puzzle and the B&B on the knapsack, with the loop of the search
 * inlined [see flattens_search_v], against the same searches without it.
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

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
// a type whose code the loop of the search inlines, by its choice [see
// flattens_search_v]: the same searches, with the same counts

namespace {

struct FlatPuzzle : FifteenPuzzle {
 using FifteenPuzzle::FifteenPuzzle;
 static constexpr bool flatten_search = true;
 };

struct FlatKnapsack : Knapsack {
 explicit FlatKnapsack( const Knapsack & k ) : Knapsack( k ) {}
 static constexpr bool flatten_search = true;
 };

}  // end( namespace )

void test_flatten( const std::string & data )
{
 static_assert( ! flattens_search_v< FifteenPuzzle > );
 static_assert( ! DomainModel< const FifteenPuzzle >::flatten );
 static_assert( flattens_search_v< FlatPuzzle > );
 static_assert( DomainModel< const FlatPuzzle >::flatten );
 static_assert( flattens_search_v< SlowDomain< FlatPuzzle > > );
 static_assert( ! flattens_search_v< SlowDomain< FifteenPuzzle > > );
 static_assert( ! ProblemModel< const Knapsack >::flatten );
 static_assert( ProblemModel< const FlatKnapsack >::flatten );

 const auto inst = korf( data );
 for( int id : easy_korf ) {
  const auto & ki = inst[ id - 1 ];
  const FifteenPuzzle d( ki.board );
  const FlatPuzzle fd( ki.board );
  for( OpenKind k : { OpenKind::buckets , OpenKind::heap } ) {
   const auto a = astar( d , k );
   const auto b = astar( fd , k );
   check( a.solved() && b.solved() && ( a.cost == b.cost ) &&
          ( a.stats.expanded == b.stats.expanded ) &&
          ( a.stats.generated == b.stats.generated ) ,
          "A* " + std::string( k == OpenKind::heap ? "heap" : "buckets" ) +
          " inlined, Korf #" + std::to_string( id ) );
   }
  }

 for( std::uint64_t seed : { 1 , 2 , 3 } ) {
  const Knapsack kp = Knapsack::random( 2 , 40 , 1000 , seed );
  const FlatKnapsack fkp( kp );
  const auto a = BranchAndBoundSearch< Knapsack >( kp ).solve();
  const auto b = BranchAndBoundSearch< FlatKnapsack >( fkp ).solve();
  check( ( a.status == b.status ) && ( a.value == b.value ) &&
         ( a.stats.evaluated == b.stats.evaluated ) ,
         "B&B inlined, knapsack " + std::to_string( seed ) );
  }
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- End File flatten.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
