/*--------------------------------------------------------------------------*/
/*--------------------------- File timelimit.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The case time-limit of the tester of PBeFS [see test.cpp]: the time
 * limit of the searches [see SearchOptions::time_limit] on a grid whose
 * only path winds through all its cells, for every scheme of AStarScheme
 * and for the greedy, IDA* and bidirectional searches, the iterated and
 * the portfolio searches; the stop flag set by another thread [see
 * AStar::set_stop()]; and the counters of the searches with no limit
 * reached, the same as with no limit given.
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

#include <atomic>

#include <chrono>

#include <thread>

#include "test.h"

#include "PBeFS/astar/AStarScheme.h"
#include "PBeFS/astar/BiBestFirst.h"
#include "PBeFS/astar/DVCBS.h"
#include "PBeFS/astar/GBFHS.h"
#include "PBeFS/astar/Grid.h"
#include "PBeFS/astar/IDAStar.h"
#include "PBeFS/astar/NBS.h"
#include "PBeFS/astar/PortfolioSearch.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// the time limit of the checks, and the margin allowed past it for the
/// end of the search (the threads joined, a loaded or sanitized build)
constexpr double c_limit = 0.05;
constexpr double c_margin = 2.0;

/// a Grid with 4 moves whose edges are evaluated one at a time [see
/// EdgeDomain], so that the scheme epase runs on it

class EdgeGrid : public Grid< 4 > {

 public:

 using Grid< 4 >::Grid;

 template< class F >
 void for_each_action( state_type s , F && f ) const {
  std::size_t k = 0;
  for_each_successor( s , 0 , [ & ]( state_type , cost_type , cost_type ) {
   f( k++ );
   } );
  }

 template< class F >
 void evaluate_edge( state_type s , cost_type h , std::size_t a ,
                     F && f ) const {
  std::size_t k = 0;
  for_each_successor( s , h , [ & ]( state_type t , cost_type c ,
                                     cost_type ht ) {
   if( k++ == a )
    f( t , c , ht );
   } );
  }

 };  // end( class( EdgeGrid ) )

/// the map of w x h cells (h odd) whose odd rows are walls, each with one
/// gap at the end opposite to that of the wall before it: the only path
/// from ( 0 , 0 ) to the goal [see goal_x()] goes through every free cell
GridMap zigzag( int w , int h )
{
 GridMap m( w , h );
 for( int y = 1 ; y < h ; y += 2 ) {
  const int gap = ( ( y - 1 ) / 2 ) % 2 ? 0 : w - 1;
  for( int x = 0 ; x < w ; ++x )
   if( x != gap )
    m.set_cost( x , y , 0 );
  }
 return( m );
 }

/// the column of the goal on the last row of zigzag( w , h ), the end of
/// the row opposite to the gap through which the path enters it
int goal_x( int w , int h )
{
 return( ( ( h - 2 ) / 2 ) % 2 ? w - 1 : 0 );
 }

/// the seconds taken by f()
template< class F >
double seconds_of( F && f )
{
 const auto t0 = std::chrono::steady_clock::now();
 f();
 return( std::chrono::duration< double >( std::chrono::steady_clock::now()
                                           - t0 ).count() );
 }

/// checks that the Solution r of a search of s seconds ended at the time
/// limit, within the margin
template< class S >
void timed_out( const S & r , double s , const std::string & who )
{
 check( ( r.status == Status::time_limit ) && ( s < c_limit + c_margin ) ,
        "time-limit, " + who + " stopped in " + std::to_string( s ) +
        " s" );
 }

/// the counters of a and b, the same
template< class S >
bool same_counters( const S & a , const S & b )
{
 return( ( a.status == b.status ) && ( a.cost == b.cost ) &&
         ( a.stats.expanded == b.stats.expanded ) &&
         ( a.stats.generated == b.stats.generated ) &&
         ( a.stats.stored == b.stats.stored ) );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
// the time limit of every search on a grid that none can finish in time,
// the stop flag, the counters unchanged with no limit reached

void test_time_limit( const std::string & data )
{
 const int w = 4001 , h = 4001;
 const GridMap big = zigzag( w , h );
 const Grid< 4 > g( big , 0 , 0 , goal_x( w , h ) , h - 1 );
 const EdgeGrid ge( big , 0 , 0 , goal_x( w , h ) , h - 1 );
 // IDA* on the instance 1 of Korf, 57 moves deep, since its recursion
 // follows the corridors of the grid deeper than a stack of 1 MB
 const FifteenPuzzle p( korf( data )[ 0 ].board );

 // every scheme of AStarScheme, the parallel ones on 4 threads
 for( std::size_t i = 0 ; i < astar_scheme_names.size() ; ++i ) {
  const AStarScheme s = AStarScheme( i );
  ParallelOptions o;
  o.threads = s == AStarScheme::astar ? 1 : 4;
  o.time_limit = c_limit;
  Solution< std::uint32_t , int > r;
  const double t = seconds_of( [ & ] {
   r = s == AStarScheme::epase ? run_astar_scheme( s , ge , o )
                               : run_astar_scheme( s , g , o );
   } );
  timed_out( r , t , "the scheme " + std::string( astar_scheme_name( s ) ) );
  }

 // the greedy search, eager and lazy, IDA* and the bidirectional searches
 for( GreedyEvaluation e : { GreedyEvaluation::eager ,
                             GreedyEvaluation::lazy } ) {
  GreedyOptions o;
  o.evaluation = e;
  o.time_limit = c_limit;
  Solution< std::uint32_t , int > r;
  const double t = seconds_of( [ & ] {
   r = GreedySearch< Grid< 4 > >( g , o ).solve(); } );
  timed_out( r , t , e == GreedyEvaluation::eager ? "eager GBFS"
                                                  : "lazy GBFS" );
  }
 {
  IDAOptions o;
  o.time_limit = c_limit;
  decltype( IDAStar< FifteenPuzzle >( p , o ).solve() ) r;
  const double t = seconds_of( [ & ] {
   r = IDAStar< FifteenPuzzle >( p , o ).solve(); } );
  timed_out( r , t , "IDA*" );
  }
 {
  BidirectionalOptions o;
  o.time_limit = c_limit;
  Solution< std::uint32_t , int > r;
  double t = seconds_of( [ & ] { r = NBS< Grid< 4 > >( g , o ).solve(); } );
  timed_out( r , t , "NBS" );
  t = seconds_of( [ & ] { r = GBFHS< Grid< 4 > >( g , o ).solve(); } );
  timed_out( r , t , "GBFHS" );
  t = seconds_of( [ & ] { r = DVCBS< Grid< 4 > >( g , o ).solve(); } );
  timed_out( r , t , "DVCBS" );
  t = seconds_of( [ & ] {
   r = BiBestFirst< Grid< 4 > , BiPriority::mm >( g , o ).solve(); } );
  timed_out( r , t , "MM" );
  }

 // the iterated search: the time of all the phases together
 {
  IteratedOptions o;
  o.phases.resize( 3 );
  o.time_limit = c_limit;
  IteratedSearch< Grid< 4 > > it( g , o );
  Solution< std::uint32_t , int > r;
  const double t = seconds_of( [ & ] { r = it.solve(); } );
  timed_out( r , t , "the iterated search" );
  }

 // the portfolio: a step at its seconds goes on to the next one, the
 // total time stops all of them
 {
  using Steps = std::vector< PortfolioStep< std::uint32_t , int > >;
  Steps st{ greedy_step( g , GreedyOptions() ) ,
            scheme_step( AStarScheme::astar , g ) };
  st[ 0 ].seconds = c_limit;
  st[ 1 ].seconds = c_limit;
  PortfolioSearch< std::uint32_t , int > p( st );
  Solution< std::uint32_t , int > r;
  double t = seconds_of( [ & ] { r = p.solve(); } );
  timed_out( r , t , "the portfolio, each step at its seconds" );
  check( ( p.outcomes().size() == 2 ) &&
         ( p.outcomes()[ 0 ].status == Status::time_limit ) &&
         ( p.outcomes()[ 1 ].status == Status::time_limit ) ,
         "time-limit, the portfolio goes on after a step at its seconds" );
  PortfolioSearch< std::uint32_t , int > q(
   Steps{ greedy_step( g , GreedyOptions() ) ,
          scheme_step( AStarScheme::astar , g ) } ,
   std::numeric_limits< double >::infinity() , c_limit );
  t = seconds_of( [ & ] { r = q.solve(); } );
  timed_out( r , t , "the portfolio, its total time" );
  }

 // the stop flag, set by another thread, with no time limit
 {
  const auto stopped = [ & ]( auto && search , const std::string & who ) {
   std::atomic< bool > stop{ false };
   search.set_stop( & stop );
   std::thread t( [ & ] {
    std::this_thread::sleep_for( std::chrono::duration< double >(
                                  c_limit ) );
    stop = true;
    } );
   decltype( search.solve() ) r;
   const double s = seconds_of( [ & ] { r = search.solve(); } );
   t.join();
   timed_out( r , s , "the stop flag of " + who );
   };
  stopped( AStar< Grid< 4 > >( g ) , "A*" );
  stopped( GreedySearch< Grid< 4 > >( g ) , "GBFS" );
  stopped( IDAStar< FifteenPuzzle >( p ) , "IDA*" );
  stopped( NBS< Grid< 4 > >( g ) , "NBS" );
  ParallelOptions po;
  po.threads = 4;
  stopped( HDAStar< Grid< 4 > >( g , StateHashDistribution< Grid< 4 > >( g ) ,
                                 HDAOptions( po ) ) , "HDA*" );
  for( AStarScheme s : { AStarScheme::astar , AStarScheme::batch ,
                         AStarScheme::farm , AStarScheme::spastar } ) {
   ParallelOptions o;
   o.threads = s == AStarScheme::astar ? 1 : 4;
   AStarSchemeSearch< Grid< 4 > > a( s , g , o );
   std::atomic< bool > stop{ false };
   a.set_stop( & stop );
   std::thread t( [ & ] {
    std::this_thread::sleep_for( std::chrono::duration< double >(
                                  c_limit ) );
    stop = true;
    } );
   Solution< std::uint32_t , int > r;
   const double sec = seconds_of( [ & ] { r = a.search(); } );
   t.join();
   timed_out( r , sec , "the stop flag of the scheme " +
                        std::string( astar_scheme_name( s ) ) );
   }
  }

 // with a time limit and a flag never reached, the counters of the
 // sequential searches are those with no limit
 {
  const GridMap m = zigzag( 41 , 41 );
  const Grid< 4 > d( m , 0 , 0 , goal_x( 41 , 41 ) , 40 );
  std::atomic< bool > never{ false };
  const auto same = [ & ]( auto make , const std::string & who ) {
   auto a = make( 0.0 );
   auto b = make( 1e6 );
   b.set_stop( & never );
   const auto ra = a.solve();
   const auto rb = b.solve();
   check( ra.solved() && same_counters( ra , rb ) ,
          "time-limit, the counters of " + who + " unchanged" );
   };
  same( [ & ]( double t ) {
   SearchOptions o;
   o.time_limit = t;
   return( AStar< Grid< 4 > >( d , o ) ); } , "A*" );
  same( [ & ]( double t ) {
   GreedyOptions o;
   o.time_limit = t;
   return( GreedySearch< Grid< 4 > >( d , o ) ); } , "GBFS" );
  same( [ & ]( double t ) {
   IDAOptions o;
   o.time_limit = t;
   return( IDAStar< Grid< 4 > >( d , o ) ); } , "IDA*" );
  same( [ & ]( double t ) {
   BidirectionalOptions o;
   o.time_limit = t;
   return( NBS< Grid< 4 > >( d , o ) ); } , "NBS" );
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File timelimit.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
