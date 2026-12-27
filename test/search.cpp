/*--------------------------------------------------------------------------*/
/*---------------------------- File search.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for sequential A* on the
 * 8-puzzle and the 15-puzzle: the example domains and problems as models,
 * the searches by name of a list and both OPEN lists; the other sequential
 * searches are in flatten.cpp, layout.cpp, memory.cpp, idastar.cpp and
 * ddd.cpp.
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

#include "PBeFS/Factory.h"

#include "PBeFS/astar/DomainModel.h"

#include "PBeFS/astar/MissionariesCannibals.h"

#include "PBeFS/astar/Romania.h"

#include "PBeFS/astar/SlowDomain.h"

#include "PBeFS/astar/TowersOfHanoi.h"

#include "PBeFS/astar/TravelingSalesman.h"

#include "PBeFS/astar/VacuumWorld.h"

#include "PBeFS/astar/WaterJugs.h"

#include "PBeFS/bnb/Flowshop.h"

#include "PBeFS/bnb/MaxClique.h"

#include "PBeFS/bnb/MaxCommonSubgraph.h"

#include "PBeFS/bnb/ProblemModel.h"

#include "PBeFS/bnb/QAP.h"

#include "PBeFS/bnb/SubgraphIsomorphism.h"

#include "PBeFS/bnb/UTS.h"

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
// the example domains and problems are models of the searches, observable
// when they tell their changes [see SearchModel.h]; checked at compile time

void test_models( const std::string & )
{
 static_assert( GraphModel< DomainModel< const EightPuzzle > > );
 static_assert( GraphModel< DomainModel< const FifteenPuzzle > > );
 static_assert( GraphModel< DomainModel< const Grid< 4 > > > );
 static_assert( GraphModel< DomainModel< const Grid< 8 > > > );
 static_assert( GraphModel< DomainModel< const PancakePuzzle< 12 > > > );
 static_assert( GraphModel< DomainModel< const Romania > > );
 static_assert( GraphModel< DomainModel< const TowersOfHanoi< 8 > > > );
 static_assert( GraphModel< DomainModel< const TopSpin< 12 > > > );
 static_assert( GraphModel< DomainModel< const RubiksCube > > );
 static_assert( GraphModel< DomainModel< const VacuumWorld > > );
 static_assert( GraphModel< DomainModel< const WaterJugs > > );
 static_assert( GraphModel< DomainModel< const MissionariesCannibals > > );
 static_assert( GraphModel< DomainModel< const TravelingSalesman > > );
 static_assert( ! ObservableModel< DomainModel< const EightPuzzle > > );
 static_assert( ObservableModel< DomainModel< DynamicGraph<> > > );
 static_assert( ! ObservableModel< DomainModel< const DynamicGraph<> > > );
 static_assert( TreeModel< ProblemModel< const Knapsack > > );
 static_assert( TreeModel< ProblemModel< const MaxClique > > );
 static_assert( TreeModel< ProblemModel< const Flowshop > > );
 static_assert( TreeModel< ProblemModel< const QAP > > );
 static_assert( TreeModel< ProblemModel< const MaxCommonSubgraph > > );
 static_assert( TreeModel< ProblemModel< const SubgraphIsomorphism > > );
 static_assert( TreeModel< ProblemModel< const UTS > > );
 static_assert( ObservableModel< ProblemModel< Knapsack > > );
 static_assert( ObservableModel< ProblemModel< MaxClique > > );
 static_assert( ObservableModel< ProblemModel< Flowshop > > );
 static_assert( ! ObservableModel< ProblemModel< const Knapsack > > );
 check( true , "the example domains and problems are models" );
 }

/*--------------------------------------------------------------------------*/
// the searches by name of a list given by the caller [see searches]: only
// its names, with the counters of the class

void test_factory_list( const std::string & )
{
 using L = searches< IDAStarEntry , SPAStarEntry >;
 const auto names = search_names< EightPuzzle , L >();
 check( ( names.size() == 2 ) && ( names[ 0 ] == "ida" ) &&
        ( names[ 1 ] == "spa" ) , "search_names of a list" );
 check( search_names< EightPuzzle >().size() ==
        std::tuple_size_v< domain_searches > ,
        "search_names of all the searches by default" );

 const EightPuzzle e( EightPuzzle::parse( "7 2 4 5 0 6 8 3 1" ) );
 const auto a = run_by_name< EightPuzzle , ADS::ThreadPool , L >( e , "IDA" );
 const auto b = IDAStar< EightPuzzle >( e ).solve();
 check( a.solved() && ( a.cost == b.cost ) &&
        ( a.stats.expanded == b.stats.expanded ) ,
        "run_by_name of a list gives the counters of the class" );
 const auto c = run_by_name< EightPuzzle , ADS::ThreadPool , L >( e , "spa" ,
                 ParamSource::pairs{ { "threads" , "2" } } );
 check( c.solved() && ( c.cost == b.cost ) , "run_by_name of a list, SPA*" );

 std::string what;
 try { ( void ) run_by_name< EightPuzzle , ADS::ThreadPool , L >( e ,
                                                                 "astar" ); }
 catch( const std::invalid_argument & x ) { what = x.what(); }
 check( what.find( "not among ida, spa" ) != std::string::npos ,
        "a name out of the list is unknown, and the list is given" );
 }

/*--------------------------------------------------------------------------*/
// sequential A*, both OPEN lists, on the 8-puzzle and the 15-puzzle

void test_astar( const std::string & data )
{
 const EightPuzzle any( EightPuzzle::korf_goal() );
 const auto dist = eight_distances( any );
 check( dist.size() == 181440 , "the 8-puzzle has 9! / 2 states" );
 std::size_t k = 0;
 for( const auto & [ s , dst ] : dist ) {
  if( ( k++ % 907 ) != 0 )                     // 200 states, spread out
   continue;
  const EightPuzzle d( EightPuzzle::unpack( s ) );
  const auto sb = astar( d , OpenKind::buckets );
  const auto sh = astar( d , OpenKind::heap );
  if( ! ( sb.solved() && ( sb.cost == dst ) && sh.solved() &&
          ( sh.cost == dst ) ) ) {
   check_solution( d , sb , dst , "8-puzzle, buckets" );
   check_solution( d , sh , dst , "8-puzzle, heap" );
   }
  }
 check( failures == 0 , "A* on 200 states of the 8-puzzle" );

 const auto inst = korf( data );
 for( int id : easy_korf ) {
  const auto & ki = inst[ id - 1 ];
  const FifteenPuzzle d( ki.board );
  check_solution( d , astar( d , OpenKind::buckets ) , ki.cost ,
                  "A* buckets, Korf #" + std::to_string( id ) );
  check_solution( d , astar( d , OpenKind::heap ) , ki.cost ,
                  "A* heap, Korf #" + std::to_string( id ) );
  }

 for( OpenKind k : { OpenKind::buckets , OpenKind::heap } )
  check_astar_edges( SearchOptions() , [ k ]( const EightPuzzle & d ,
                                              const SearchOptions & o ) {
   return( astar( d , k , o ) );
   } , std::string( "A* " ) + ( k == OpenKind::heap ? "heap" : "buckets" ) );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- End File search.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
