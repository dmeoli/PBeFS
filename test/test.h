/*--------------------------------------------------------------------------*/
/*------------------------------ File test.h -------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The parts of the tester of PBeFS that its translation units share
 * [see test.cpp]: the includes, the checks, the instances and their
 * references, and the declarations of the cases, each defined in the
 * file of its family.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ DEFINITIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __PBeFS_test
 #define __PBeFS_test
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <atomic>

#include <bit>

#include <cmath>

#include <cctype>

#include <chrono>

#include <compare>

#include <condition_variable>

#include <cstring>

#include <deque>

#include <filesystem>

#include <fstream>

#include <functional>

#include <initializer_list>

#include <iterator>

#include <iostream>

#include <limits>

#include <map>

#include <mutex>

#include <numeric>

#include <optional>

#include <queue>

#include <random>

#include <set>

#include <sstream>

#include <span>

#include <stdexcept>

#include <cstdlib>

#include <string>

#include <string_view>

#include <thread>

#include <tuple>

#include <type_traits>

#include <unordered_map>

#include <utility>

#include <vector>

#include "PBeFSConfig.h"

#include "PBeFS/Factory.h"

#include "PBeFS/astar/AStar.h"

#include "PBeFS/astar/AutoDistribution.h"

#include "PBeFS/astar/BatchAStar.h"

#include "PBeFS/astar/BreadthFirst.h"

#include "PBeFS/astar/AnytimeAStar.h"

#include "PBeFS/astar/FocalSearch.h"

#include "PBeFS/astar/ImprovedOptimisticSearch.h"

#include "PBeFS/astar/LPAStar.h"

#include "PBeFS/astar/DynamicGraph.h"

#include "PBeFS/astar/GAAStar.h"

#include "PBeFS/astar/HDLPAStar.h"

#include "PBeFS/astar/OptimisticSearch.h"

#include "PBeFS/astar/PotentialSearch.h"

#include "PBeFS/bnb/BranchAndBound.h"

#include "PBeFS/bnb/ParallelBranchAndBound.h"

#include "PBeFS/bnb/DeterministicBranchAndBound.h"

#include "PBeFS/bnb/SelfSplitBranchAndBound.h"

#include "PBeFS/bnb/FarmBranchAndBound.h"

#include "PBeFS/bnb/BranchAndBoundScheme.h"

#include "PBeFS/bnb/Knapsack.h"

#include "PBeFS/astar/AbstractionPDB.h"

#include "PBeFS/astar/DimacsGraph.h"

#include "PBeFS/astar/Distribution.h"

#include "PBeFS/astar/ExplicitGraph.h"

#include "PBeFS/astar/Grid.h"

#include "PBeFS/astar/HDAStar.h"

#include "PBeFS/astar/IDAStar.h"

#include "PBeFS/astar/DDDAStar.h"

#include "PBeFS/astar/IDDAStar.h"

#include "PBeFS/astar/BiBestFirst.h"

#include "PBeFS/astar/NBS.h"

#include "PBeFS/astar/DVCBS.h"

#include "PBeFS/astar/GBFHS.h"

#include "PBeFS/astar/ParallelBidirectional.h"

#include "PBeFS/astar/PEMSearch.h"

#include "PBeFS/astar/SortedDDDAStar.h"

#include "PBeFS/astar/SPAStar.h"
#include "PBeFS/astar/MQAStar.h"

#include "PBeFS/astar/MultiAStar.h"

#include "PBeFS/astar/Pancake.h"

#include "PBeFS/astar/ParallelIDAStar.h"

#include "PBeFS/astar/PASE.h"

#include "PBeFS/astar/EPASE.h"

#include "PBeFS/astar/MPLP.h"

#include "PBeFS/astar/PWAStar.h"

#include "PBeFS/astar/PSDD.h"

#include "PBeFS/astar/RobotNav2D.h"

#include "PBeFS/astar/FarmAStar.h"

#include "PBeFS/astar/PatternDatabase.h"

#include "PBeFS/astar/Permutation.h"

#include "PBeFS/astar/PermutationPDB.h"

#include "PBeFS/astar/Planning.h"

#include "PBeFS/astar/RubiksCube.h"

#include "PBeFS/astar/SafePBNF.h"

#include "PBeFS/astar/SequenceScore.h"

#include "PBeFS/astar/SequenceAlignment.h"

#include "PBeFS/astar/SlowDomain.h"

#include "PBeFS/astar/SlidingTile.h"

#include "PBeFS/astar/TDS.h"

#include "PBeFS/astar/TopSpin.h"

#include "PBeFS/astar/TowersOfHanoi.h"

#include "PBeFS/astar/TravelingSalesman.h"

#include "PBeFS/astar/MissionariesCannibals.h"

#include "PBeFS/astar/NQueens.h"

#include "PBeFS/astar/Romania.h"

#include "PBeFS/astar/VacuumWorld.h"

#include "PBeFS/astar/WaterJugs.h"

#include "PBeFS/astar/GreedySearch.h"

#include "PBeFS/astar/EnforcedHillClimbing.h"

#include "PBeFS/astar/IteratedSearch.h"

#include "PBeFS/astar/WidthSearch.h"

#include "PBeFS/astar/ParallelGreedy.h"

#include "PBeFS/astar/PartialExpansion.h"

#include "PBeFS/astar/FringeSearch.h"

#include "PBeFS/astar/RBFS.h"

#include "PBeFS/astar/BeamSearch.h"

#include "PBeFS/astar/RealTimeSearch.h"

#include "PBeFS/astar/HPAStar.h"

#ifdef PBEFS_HAS_OPENMP
 #include "ADS/parallel/OpenMPExecutor.h"
#endif

#ifdef PBEFS_HAS_FASTFLOW
 #include "ADS/parallel/FastFlowExecutor.h"
#endif

#ifdef PBEFS_HAS_MPI
 #include "PBeFS/astar/HDAStarMPI.h"
 #include "PBeFS/astar/ParallelIDAStarMPI.h"
 #include "PBeFS/bnb/MPIBranchAndBound.h"
#endif

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*---------------------------- GLOBAL VARIABLES ----------------------------*/
/*--------------------------------------------------------------------------*/

extern int failures;                  // the checks failed so far
extern bool quiet;                    // print only the failures

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
// records the outcome of a check

void check( bool ok , const std::string & what );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the name of the executor in the names of the checks

template< class Executor >
inline std::string executor_name( void )
{
 if constexpr( std::is_same_v< Executor , ADS::ThreadPool > )
  return( "thread" );
#ifdef PBEFS_HAS_OPENMP
 else
  if constexpr( std::is_same_v< Executor , ADS::OpenMPExecutor > )
   return( "openmp" );
#endif
 return( "fastflow" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// true if the costs are equal, up to a relative 1e-9 for real costs

template< class Cost >
inline bool same_cost( Cost a , Cost b )
{
 if constexpr( std::is_floating_point_v< Cost > )
  return( std::abs( a - b ) <= 1e-9 * std::max( Cost( 1 ) , std::abs( b ) ) );
 else
  return( a == b );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs f, ending the tester with a failure if f has not returned after the
// given seconds, so that a search that hangs fails its case
template< class F >
inline void within( int seconds , const std::string & what , F && f )
{
 std::mutex m;
 std::condition_variable cv;
 bool done = false;
 std::thread dog( [ & ] {
  std::unique_lock< std::mutex > lock( m );
  if( ! cv.wait_for( lock , std::chrono::seconds( seconds ) ,
                     [ & ] { return( done ); } ) ) {
   std::cout << "FAILED: " << what << ", not ended after " << seconds
             << " s" << std::endl;
   std::_Exit( EXIT_FAILURE );
   }
  } );
 struct End {
  std::mutex & m;
  std::condition_variable & cv;
  bool & done;
  std::thread & dog;
  ~End() {
   {
    std::lock_guard< std::mutex > guard( m );
    done = true;
    }
   cv.notify_one();
   dog.join();
   }
  } end{ m , cv , done , dog };
 f();
 }

// true if solve() throws std::domain_error, within the watchdog
template< class Solve >
inline bool throws_domain_error( Solve && solve , const std::string & what )
{
 bool ok = false;
 within( 120 , what , [ & ] {
  try {
   ( void ) solve();
   }
  catch( const std::domain_error & ) {
   ok = true;
   }
  } );
 return( ok );
 }

// checks that sol is solved with cost expected and a valid path

template< class D , class S >
inline void check_solution( const D & d , const S & sol ,
                            cost_t< D > expected , const std::string & what )
{
 bool ok = sol.solved() && same_cost( sol.cost , expected ) &&
           ! sol.path.empty() && ( sol.path.front() == d.initial_state() ) &&
           d.is_goal( sol.path.back() );
 cost_t< D > sum = 0;
 for( std::size_t i = 1 ; ok && ( i < sol.path.size() ) ; ++i ) {
  bool edge = false;
  cost_t< D > best = infinite_cost< cost_t< D > >();
  d.for_each_successor( sol.path[ i - 1 ] ,
                        d.heuristic( sol.path[ i - 1 ] ) ,
                        [ & ]( const state_t< D > & t , cost_t< D > c ,
                               cost_t< D > ) {
   if( ( t == sol.path[ i ] ) && ( c < best ) ) {
    edge = true;
    best = c;
    }
   } );
  ok = edge;
  sum += best;
  }
 ok = ok && same_cost( sum , sol.cost );
 std::ostringstream os;
 os << what << " (cost " << sol.cost << ", expected " << expected
    << ", expanded " << sol.stats.expanded << ")";
 check( ok , os.str() );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS FailingPool ----------------------------*/
/*--------------------------------------------------------------------------*/
// the ThreadPool of ADS with an allocation that fails on demand: the pool
// made as the fail_new-th throws std::bad_alloc once its threads run, and
// the fail_run-th call of run() throws it from its last worker, after the
// work of that worker (counts from 1, 0 for never); reset() clears them

struct FailingPool : ADS::ThreadPool {

 static inline int made = 0 , runs = 0 , fail_new = 0 , fail_run = 0;

 static void reset( int n = 0 , int r = 0 ) {
  made = runs = 0;
  fail_new = n;
  fail_run = r;
  }

 explicit FailingPool( std::size_t p ) : ADS::ThreadPool( p ) {
  if( ++made == fail_new )
   throw( std::bad_alloc() );
  }

 template< class F >
 void run( std::size_t p , F && f ) {
  const bool fail = ( ++runs == fail_run );
  ADS::ThreadPool::run( p , [ & ]( std::size_t i ) {
   f( i );
   if( fail && ( i + 1 == p ) )
    throw( std::bad_alloc() );
   } );
  }

 };

/*--------------------------------------------------------------------------*/
/*------------------------------ CLASS Blind -------------------------------*/
/*--------------------------------------------------------------------------*/
// a Domain with the heuristic of D replaced by 0: A* becomes Dijkstra

template< class D >
struct Blind {

 using state_type = state_t< D >;
 using cost_type = cost_t< D >;

 const D & d;

 state_type initial_state( void ) const { return( d.initial_state() ); }
 bool is_goal( const state_type & s ) const { return( d.is_goal( s ) ); }
 std::uint64_t hash( const state_type & s ) const { return( d.hash( s ) ); }
 cost_type heuristic( const state_type & ) const { return( 0 ); }

 template< class F >
 void for_each_successor( const state_type & s , cost_type , F && f ) const {
  d.for_each_successor( s , d.heuristic( s ) ,
                        [ & ]( const state_type & t , cost_type c ,
                               cost_type ) { f( t , c , cost_type( 0 ) ); } );
  }

 };

/*--------------------------------------------------------------------------*/
/*------------------------------- INSTANCES --------------------------------*/
/*--------------------------------------------------------------------------*/
// the instances of Korf (1985) with their optimal costs

struct KorfInstance {
 int id;
 FifteenPuzzle::board_type board;
 int cost;
 };

inline std::vector< KorfInstance > korf( const std::string & dir )
{
 std::ifstream in( dir + "/15-puzzle/korf100.txt" );
 std::vector< KorfInstance > v;
 std::string line;
 while( std::getline( in , line ) ) {
  if( line.empty() || ( line[ 0 ] == '#' ) )
   continue;
  std::istringstream is( line );
  KorfInstance k;
  k.id = int( v.size() ) + 1;
  for( auto & t : k.board ) {
   int x;
   is >> x;
   t = std::uint8_t( x );
   }
  is >> k.cost;
  v.push_back( k );
  }
 if( v.size() != 100 )
  throw( std::runtime_error( "cannot read korf100.txt from " + dir ) );
 return( v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the easiest instances of Korf, by number (cost 41 to 45)

inline const std::vector< int > easy_korf = { 55 , 16 , 42 , 79 , 71 , 12 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// true for a light run of the heavy cases (hda-*, pase-*, pem-*, pida-*,
// pbnf-*, bounded-*, bb-shared-*, pdb, bb-domains, distributions, the
// Cartesian abstractions of planning), on fewer instances and workers: in
// a build without NDEBUG (without optimization, as for the coverage), or
// with PBEFS_TEST_LIGHT set to anything but 0 in the environment (the jobs
// of the sanitizers)

inline bool light_run( void )
{
 static const bool light = [] {
  bool debug = true;
  #ifdef NDEBUG
   debug = false;
  #endif
  const char * e = std::getenv( "PBEFS_TEST_LIGHT" );
  return( debug || ( ( e != nullptr ) && ( std::string( e ) != "" ) &&
                     ( std::string( e ) != "0" ) ) );
  }();
 return( light );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the workers of a heavy case: full, or light in a light run

inline std::vector< unsigned > case_workers(
 std::initializer_list< unsigned > full ,
 std::initializer_list< unsigned > light )
{
 return( light_run() ? std::vector< unsigned >( light )
                     : std::vector< unsigned >( full ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the map of Romania of Russell and Norvig, from a city to Bucharest

enum City { Arad , Bucharest , Craiova , Drobeta , Eforie , Fagaras ,
            Giurgiu , Hirsova , Iasi , Lugoj , Mehadia , Neamt , Oradea ,
            Pitesti , RimnicuVilcea , Sibiu , Timisoara , Urziceni , Vaslui ,
            Zerind , n_cities };

inline ExplicitGraph< int > romania( City from )
{
 ExplicitGraph< int > g( n_cities , from , Bucharest );
 const int e[][ 3 ] = {
  { Arad , Sibiu , 140 } , { Arad , Zerind , 75 } ,
  { Arad , Timisoara , 118 } ,
  { Bucharest , Giurgiu , 90 } , { Bucharest , Urziceni , 85 } ,
  { Bucharest , Fagaras , 211 } , { Bucharest , Pitesti , 101 } ,
  { Craiova , Drobeta , 120 } , { Craiova , RimnicuVilcea , 146 } ,
  { Craiova , Pitesti , 138 } , { Drobeta , Mehadia , 75 } ,
  { Eforie , Hirsova , 86 } , { Fagaras , Sibiu , 99 } ,
  { Hirsova , Urziceni , 98 } , { Iasi , Vaslui , 92 } ,
  { Iasi , Neamt , 87 } ,
  { Lugoj , Timisoara , 111 } , { Lugoj , Mehadia , 70 } ,
  { Oradea , Zerind , 71 } , { Oradea , Sibiu , 151 } ,
  { Pitesti , RimnicuVilcea , 97 } , { RimnicuVilcea , Sibiu , 80 } ,
  { Urziceni , Vaslui , 142 } };
 for( const auto & x : e )
  g.add_edge( std::uint32_t( x[ 0 ] ) , std::uint32_t( x[ 1 ] ) , x[ 2 ] );
 // the straight-line distances to Bucharest
 const int sld[ n_cities ] = { 366 , 0 , 160 , 242 , 161 , 176 , 77 , 151 ,
                               226 , 244 , 241 , 234 , 380 , 100 , 193 , 253 ,
                               329 , 80 , 199 , 374 };
 for( int c = 0 ; c < n_cities ; ++c )
  g.set_heuristic( std::uint32_t( c ) , sld[ c ] );
 return( g );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the distances to Bucharest, by Dijkstra on the map

inline int romania_distance( City from )
{
 auto g = romania( from );
 return( astar( Blind< ExplicitGraph< int > >{ g } ).cost );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the 8-puzzle with the blank moved from the goal through the given cells,
// each next to the one before

inline EightPuzzle::board_type walk8( std::initializer_list< int > cells )
{
 auto b = EightPuzzle::korf_goal();
 int z = 0;
 for( int c : cells ) {
  std::swap( b[ z ] , b[ c ] );
  z = c;
  }
 return( b );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the limit cases of a search of the 8-puzzle, run by solve( d , o ) for
// the domain d and the options o: the initial state that is the goal (cost
// 0, a path of one state), a state one move away, and a node limit of 5 on
// a state farther than that

template< class O , class Solve >
inline void check_astar_edges( const O & base , Solve && solve ,
                               const std::string & name )
{
 const EightPuzzle g( EightPuzzle::korf_goal() );
 const auto s0 = solve( g , base );
 check( s0.solved() && ( s0.cost == 0 ) && ( s0.path.size() == 1 ) ,
        name + " initial state that is the goal" );

 const EightPuzzle one( walk8( { 1 } ) );
 const auto s1 = solve( one , base );
 check( s1.solved() && ( s1.cost == 1 ) && ( s1.path.size() == 2 ) ,
        name + " one move" );

 const EightPuzzle far( walk8( { 1 , 2 , 5 , 4 , 3 , 6 , 7 , 8 , 5 , 2 , 1 ,
                                 0 , 3 , 4 , 7 , 6 } ) );
 O o = base;
 o.node_limit = 5;
 const auto sl = solve( far , o );
 check( ( astar( far ).cost >= 6 ) && ( sl.status == Status::node_limit ) &&
        sl.path.empty() , name + " node limit of 5" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the distance from the goal of every state of the 8-puzzle, by a
// breadth-first search from the goal (the moves are reversible)

inline std::unordered_map< std::uint64_t , int > eight_distances(
 const EightPuzzle & d )
{
 std::unordered_map< std::uint64_t , int > dist;
 std::uint64_t goal = EightPuzzle::pack( EightPuzzle::korf_goal() );
 std::queue< std::uint64_t > q;
 dist[ goal ] = 0;
 q.push( goal );
 while( ! q.empty() ) {
  const auto s = q.front();
  q.pop();
  d.for_each_successor( s , 0 , [ & ]( std::uint64_t t , int , int ) {
   if( dist.emplace( t , dist[ s ] + 1 ).second )
    q.push( t );
   } );
  }
 return( dist );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// 16 states of the 8-puzzle spread out, with their distances, in the order
// of their packed boards, so that every platform takes the same ones

inline std::vector< std::pair< std::uint64_t , int > > eight_sample(
 const std::unordered_map< std::uint64_t , int > & dist )
{
 std::vector< std::pair< std::uint64_t , int > > all( dist.begin() ,
                                                      dist.end() );
 std::sort( all.begin() , all.end() );
 std::vector< std::pair< std::uint64_t , int > > v;
 for( std::size_t i = 0 ; i < all.size() ; i += 12007 )
  v.push_back( all[ i ] );
 return( v );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- SHARED BY THE CASES ---------------------------*/
/*--------------------------------------------------------------------------*/
// the cost of a cheapest path on the map m from ( sx , sy ) to ( gx , gy )
// with 4 or 8 moves, -1 if there is none: Dijkstra on the map itself, with
// the rules of Grid written again (leaving a cell costs its cost, times
// sqrt( 2 ) to a corner, whose two cut cells must be free), so that it does
// not depend on the adjacency of the set of data structures

inline double grid_dijkstra( const GridMap & m , int moves , int sx , int sy ,
                             int gx , int gy )
{
 static constexpr int dx[ 8 ] = { 0 , -1 , 1 , 0 , -1 , 1 , -1 , 1 };
 static constexpr int dy[ 8 ] = { -1 , 0 , 0 , 1 , -1 , -1 , 1 , 1 };
 const int w = m.width();
 using Entry = std::pair< double , int >;
 std::vector< double > d( std::size_t( w ) * m.height() ,
                          std::numeric_limits< double >::infinity() );
 std::priority_queue< Entry , std::vector< Entry > ,
                      std::greater< Entry > > q;
 d[ sy * w + sx ] = 0;
 q.emplace( 0.0 , sy * w + sx );
 while( ! q.empty() ) {
  const auto [ du , u ] = q.top();
  q.pop();
  if( du > d[ u ] )
   continue;
  const int x = u % w , y = u / w;
  if( ( x == gx ) && ( y == gy ) )
   return( du );
  const double c = m.cost( x , y );
  for( int k = 0 ; k < moves ; ++k ) {
   const int nx = x + dx[ k ] , ny = y + dy[ k ];
   if( ! m.cost( nx , ny ) || ( ( k >= 4 ) && ( ! m.cost( nx , y ) ||
                                                ! m.cost( x , ny ) ) ) )
    continue;
   const double nd = du + ( k >= 4 ? c * std::sqrt( 2.0 ) : c );
   if( nd < d[ ny * w + nx ] ) {
    d[ ny * w + nx ] = nd;
    q.emplace( nd , ny * w + nx );
    }
   }
  }
 return( -1 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the board of D reached from the goal of Korf by n random moves of the
// blank, none of which undoes the one before

template< class D >
inline typename D::board_type random_walk( int n , std::uint64_t seed )
{
 auto b = D::korf_goal();
 std::mt19937_64 gen( seed );
 int blank = 0 , last = -1;
 for( int i = 0 ; i < n ; ++i ) {
  int next[ 4 ] , k = 0;
  const int r = blank / D::width , c = blank % D::width;
  if( r > 0 )
   next[ k++ ] = blank - D::width;
  if( c > 0 )
   next[ k++ ] = blank - 1;
  if( c < D::width - 1 )
   next[ k++ ] = blank + 1;
  if( r < D::height - 1 )
   next[ k++ ] = blank + D::width;
  int to;
  do
   to = next[ gen() % unsigned( k ) ];
  while( to == last );
  std::swap( b[ blank ] , b[ to ] );
  last = blank;
  blank = to;
  }
 return( b );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// one core shared by the workers of a parallel search, whatever the cores of
// the machine, handed over by events and not by the clock: the expansion of
// a worker waits for the core, which the worker that has it keeps for slice
// expansions in a row, until a turn of its loop in which it has neither
// expanded nor pushed a message (it holds, or has no work) [see
// OneCoreChannels], or until it returns
// [see OneCoreExecutor], as the scheduler of a core gives it to the threads
// in turn when there are more workers than cores; the workers waiting take
// it in the order in which they came. A worker that makes no call for
// stall (a barrier outside its loop, or its thread descheduled by the
// machine) loses the core to the first one waiting, which only prevents a
// deadlock: the work of a worker between its expansions (its inbox, OPEN,
// CLOSED) is never taken for idleness, however slow the structures or the
// machine

class OneCore {

 public:

 OneCore( unsigned slice ,
          std::chrono::milliseconds stall = std::chrono::milliseconds( 50 ) )
  : f_slice( slice ) , f_stall( stall ) { s_current = this; }

 ~OneCore() { s_current = nullptr; }

 /// the core of the running search
 static OneCore & current( void ) { return( *s_current ); }

 // the core taken by the calling thread for an expansion, waiting for it
 void enter( void ) {
  const auto me = std::this_thread::get_id();
  std::unique_lock< std::mutex > lock( f_mutex );
  if( f_owner == me ) {
   if( ( f_count < f_slice ) || f_queue.empty() ) {
    f_count = f_count < f_slice ? f_count + 1 : 1;
    f_busy = true;
    f_last = std::chrono::steady_clock::now();
    return;
    }
   hand_over();                                 // the slice is over
   }
  else
   if( f_owner == std::thread::id() ) {
    f_owner = me;
    f_count = 1;
    f_busy = true;
    f_last = std::chrono::steady_clock::now();
    return;
    }
  f_queue.push_back( me );
  while( f_owner != me )
   if( ( f_cv.wait_for( lock , f_stall ) == std::cv_status::timeout ) &&
       ( f_owner != me ) && ( f_queue.front() == me ) &&
       ( std::chrono::steady_clock::now() - f_last > f_stall ) ) {
    f_queue.pop_front();                        // the owner has stalled
    f_owner = me;
    }
  f_count = 1;
  f_busy = true;
  f_last = std::chrono::steady_clock::now();
  }

 // the calling thread at work, which keeps the core if it has it
 void touch( void ) {
  std::lock_guard< std::mutex > lock( f_mutex );
  if( f_owner == std::this_thread::get_id() )
   f_last = std::chrono::steady_clock::now();
  }

 // the calling thread has pushed messages (e.g., lent a node), which is
 // work as an expansion is
 void pushed( void ) {
  std::lock_guard< std::mutex > lock( f_mutex );
  if( f_owner == std::this_thread::get_id() )
   f_busy = true;
  }

 // a turn of the loop of the calling thread: if it has the core and has
 // neither expanded nor pushed since its previous turn, the core goes to the
 // first worker waiting
 void turn( void ) {
  std::lock_guard< std::mutex > lock( f_mutex );
  if( f_owner != std::this_thread::get_id() )
   return;
  f_last = std::chrono::steady_clock::now();
  if( ! f_busy && ! f_queue.empty() )
   hand_over();
  f_busy = false;
  }

 // the calling thread done: the core, if it has it, to the first waiting
 void leave( void ) {
  std::lock_guard< std::mutex > lock( f_mutex );
  if( f_owner == std::this_thread::get_id() )
   hand_over();
  }

 private:

 // the core to the first worker waiting, or to none (lock held)
 void hand_over( void ) {
  if( f_queue.empty() )
   f_owner = std::thread::id();
  else {
   f_owner = f_queue.front();
   f_queue.pop_front();
   }
  f_count = 0;
  f_busy = false;
  f_last = std::chrono::steady_clock::now();
  f_cv.notify_all();
  }

 inline static OneCore * s_current = nullptr;

 std::mutex f_mutex;
 std::condition_variable f_cv;
 std::thread::id f_owner;                       // the worker on the core
 std::deque< std::thread::id > f_queue;         // the workers waiting
 unsigned f_count = 0;                          // its expansions in a row
 bool f_busy = false;                           // work since its turn
 unsigned f_slice;
 std::chrono::milliseconds f_stall;
 std::chrono::steady_clock::time_point f_last;  // its last call

 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the channels of the executor E, whose drain, called by a worker at each
// turn of its loop [see ADS::Mailbox::poll()], is a turn of the OneCore, and
// whose pushes that move messages are work on it

template< class Msg , class E >
class OneCoreChannels : public ADS::DefaultChannels< Msg , E > {

 using Base = ADS::DefaultChannels< Msg , E >;

 public:

 using Base::Base;

 std::size_t tryPush( std::size_t from , std::size_t to ,
                      std::span< const Msg > m ) {
  const std::size_t n = Base::tryPush( from , to , m );
  if( n > 0 )
   OneCore::current().pushed();
  return( n );
  }

 template< class F >
 std::size_t drain( std::size_t me , F && f ) {
  OneCore::current().turn();
  return( Base::drain( me , std::forward< F >( f ) ) );
  }

 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the executor E, whose workers leave the OneCore when they return, and
// whose channels are those of OneCoreChannels

template< class E >
class OneCoreExecutor : public E {

 public:

 using E::E;

 template< class F >
 void run( std::size_t p , F && f ) {
  E::run( p , [ & f ]( std::size_t i ) {
   f( i );
   OneCore::current().leave();
   } );
  }

 };

namespace ADS {
 template< class E >
 struct ChannelsOf< OneCoreExecutor< E > > {
  template< class Msg >
  using type = OneCoreChannels< Msg , E >;
  };
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the Domain D whose expansions run on a OneCore: the successors of every
// form wait for the core, a hash keeps it, and the rest is that of D

template< class D >
class OneCoreDomain : public D {

 public:

 OneCoreDomain( const D & d , OneCore & core ) : D( d ) , f_core( & core ) {}

 template< class... A >
  requires requires( const D & d , A &&... a ) {
   d.for_each_successor( std::forward< A >( a )... );
   }
 void for_each_successor( A &&... a ) const {
  f_core->enter();
  D::for_each_successor( std::forward< A >( a )... );
  }

 template< class... A >
  requires requires( const D & d , A &&... a ) {
   d.for_each_tree_successor( std::forward< A >( a )... );
   }
 void for_each_tree_successor( A &&... a ) const {
  f_core->enter();
  D::for_each_tree_successor( std::forward< A >( a )... );
  }

 [[nodiscard]] std::uint64_t hash( const typename D::state_type & s ) const {
  f_core->touch();
  return( D::hash( s ) );
  }

 private:

 OneCore * f_core;

 };
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the 15-puzzle of a heavy case: the first n easy instances of Korf, or in
// a light run [see light_run()] one walk of 50 moves, solved by A*

struct FifteenCase {
 FifteenPuzzle::board_type board;
 int cost;
 std::string name;
 };

inline std::vector< FifteenCase > fifteen_cases(
 const std::vector< KorfInstance > & inst , std::size_t n )
{
 std::vector< FifteenCase > v;
 if( light_run() ) {
  const auto w = random_walk< FifteenPuzzle >( 50 , 3 );
  v.push_back( { w , astar( FifteenPuzzle( w ) ).cost , "walk" } );
  }
 else
  for( std::size_t i = 0 ; i < std::min( n , easy_korf.size() ) ; ++i ) {
   const auto & ki = inst[ easy_korf[ i ] - 1 ];
   v.push_back( { ki.board , ki.cost ,
                  "Korf #" + std::to_string( easy_korf[ i ] ) } );
   }
 return( v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the hash of the states of a Domain for the containers of the standard
// library

template< class D >
struct StateHash {
 const D * d;
 std::size_t operator()( const state_t< D > & s ) const {
  return( std::size_t( d->hash( s ) ) );
  }
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the cost g*( s ) of a cheapest path from the initial state to each state
// that it reaches, by Dijkstra's algorithm on the edges of the Domain

template< class D >
inline std::unordered_map< state_t< D > , cost_t< D > , StateHash< D > >
 all_distances( const D & d )
{
 using S = state_t< D >;
 using C = cost_t< D >;
 std::unordered_map< S , C , StateHash< D > > g( 1024 , StateHash< D >{ & d }
                                                 );
 using Entry = std::pair< C , S >;
 const auto later = []( const Entry & a , const Entry & b ) {
  return( a.first > b.first );
  };
 std::priority_queue< Entry , std::vector< Entry > , decltype( later ) >
  q( later );
 g[ d.initial_state() ] = 0;
 q.emplace( C( 0 ) , d.initial_state() );
 while( ! q.empty() ) {
  const C gs = q.top().first;
  const S s = q.top().second;
  q.pop();
  if( gs > g[ s ] )
   continue;
  d.for_each_successor( s , d.heuristic( s ) , [ & ]( const S & t , C c ,
                                                       C ) {
   const auto it = g.find( t );
   if( ( it == g.end() ) || ( gs + c < it->second ) ) {
    g[ t ] = gs + c;
    q.emplace( gs + c , t );
    }
   } );
  }
 return( g );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// checks the heuristic of d on the states of g: h( t ) >= h( s ) - c on
// every edge ( s , t ) of cost c, h = 0 at the goals, and A* (sol) solved
// with the optimal cost, expanding no state twice (but for 10% of them with
// real costs), at least the states of f* = g* + h smaller than the optimal
// cost C* and at most those of f* not larger: the bounds that every
// tie-breaking of A* meets with a consistent heuristic

template< class D , class G , class S >
inline void check_consistent_astar( const D & d , const G & g , const S & sol ,
                                    const std::string & what )
{
 using C = cost_t< D >;
 const auto eps = []( C x ) {
  if constexpr( std::is_floating_point_v< C > )
   return( 1e-9 * std::max( C( 1 ) , std::abs( x ) ) );
  else
   return( C( 0 ) );
  };
 C opt = infinite_cost< C >();
 std::size_t bad = 0;
 for( const auto & [ s , gs ] : g ) {
  const C hs = d.heuristic( s );
  if( d.is_goal( s ) ) {
   opt = std::min( opt , gs );
   if( hs != 0 )
    ++bad;
   }
  d.for_each_successor( s , hs , [ & ]( const state_t< D > & , C c ,
                                        C ht ) {
   if( ht + c < hs - eps( hs ) )
    ++bad;
   } );
  }
 check( bad == 0 , what + ": the heuristic is consistent and 0 at the goal"
        " on the " + std::to_string( g.size() ) + " reachable states" );
 check_solution( d , sol , opt , what + ": A* against Dijkstra" );
 std::size_t lt = 0 , le = 0;
 for( const auto & [ s , gs ] : g ) {
  const C f = gs + d.heuristic( s );
  lt += f < opt - eps( opt );
  le += f <= opt + eps( opt );
  }
 // with real costs, two paths of the same cost summed in another order may
 // differ in the last bit, and the cheaper one found later reopens a state
 const auto r = sol.stats.reexpanded , e = sol.stats.expanded - r;
 check( ( std::is_floating_point_v< C > ? 10 * r <= e : r == 0 ) &&
        ( lt <= e ) && ( e <= le ) ,
        what + ": A* expands " + std::to_string( e ) + " states (and " +
        std::to_string( r ) + " again), between " + std::to_string( lt ) +
        " (f* < C*) and " + std::to_string( le ) + " (f* <= C*)" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the sequences of a FASTA file of the data

inline std::vector< std::string > fasta( const std::string & file )
{
 std::ifstream in( file );
 if( ! in )
  throw( std::runtime_error( "cannot read " + file ) );
 return( SequenceAlignment<>::read_fasta( in ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the cost of a cheapest path of a GridBoard by Dijkstra's algorithm,
// written from the rules of the format: leaving the row y costs 1 (unit)
// or y (life), times sqrt( 2 ) to a corner, and a move to a corner never
// looks at the cells it cuts

inline double board_dijkstra( const GridBoard & b )
{
 const GridMap & m = b.map;
 const int w = m.width();
 using Entry = std::pair< double , int >;
 std::vector< double > d( std::size_t( w ) * m.height() ,
                          std::numeric_limits< double >::infinity() );
 std::priority_queue< Entry , std::vector< Entry > ,
                      std::greater< Entry > > q;
 d[ b.sy * w + b.sx ] = 0;
 q.emplace( 0.0 , b.sy * w + b.sx );
 while( ! q.empty() ) {
  const auto [ du , u ] = q.top();
  q.pop();
  if( du > d[ u ] )
   continue;
  const int x = u % w , y = u / w;
  if( ( x == b.gx ) && ( y == b.gy ) )
   return( du );
  const double c = b.cost == GridCost::life ? y : 1;
  for( int dy = -1 ; dy <= 1 ; ++dy )
   for( int dx = -1 ; dx <= 1 ; ++dx ) {
    if( ( ! dx && ! dy ) || ( ( b.moves == 4 ) && dx && dy ) ||
        ! m.cost( x + dx , y + dy ) )
     continue;
    const double nd = du + ( dx && dy ? c * std::sqrt( 2.0 ) : c );
    const int v = ( y + dy ) * w + x + dx;
    if( nd < d[ v ] ) {
     d[ v ] = nd;
     q.emplace( nd , v );
     }
    }
  }
 return( -1 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// a random GridBoard of the given moves and costs, its start and goal in
// the first and the last third of the board

inline GridBoard random_board( int w , int h , double p , std::uint64_t seed ,
                               int moves , GridCost cost )
{
 GridBoard b;
 b.map = GridMap::random( w , h , p , seed );
 std::mt19937_64 gen( seed );
 b.sx = int( random_below( gen , std::uint64_t( w / 3 ) ) );
 b.sy = int( random_below( gen , std::uint64_t( h / 3 ) ) );
 b.gx = w - 1 - int( random_below( gen , std::uint64_t( w / 3 ) ) );
 b.gy = h - 1 - int( random_below( gen , std::uint64_t( h / 3 ) ) );
 b.map.set_cost( b.sx , b.sy , 1 );
 b.map.set_cost( b.gx , b.gy , 1 );
 b.moves = moves;
 b.cost = cost;
 return( b );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the distances of the placements of the tiles pat of the 8-puzzle to
// goal, by a breadth-first search of the abstraction written apart from
// the library: on the placements alone (the blank ignored), or by a 0-1
// search on the placements with the cell of the blank, from the goal with
// the blank in its cell, keeping the least distance over the cells of the
// blank (the blank minimized)

inline std::map< std::vector< int > , int > abstract_distances(
 const std::vector< int > & pat , const EightPuzzle::board_type & goal ,
 bool minimized )
{
 const auto next = []( int a , int b ) {
  return( std::abs( a / 3 - b / 3 ) + std::abs( a % 3 - b % 3 ) == 1 );
  };
 std::vector< int > g;
 for( int t : pat )
  for( int c = 0 ; c < 9 ; ++c )
   if( goal[ c ] == t )
    g.push_back( c );
 std::map< std::pair< std::vector< int > , int > , int > dist;
 std::deque< std::pair< std::vector< int > , int > > q;
 if( minimized ) {                       // the blank in its goal cell
  const int b = int( std::find( goal.begin() , goal.end() , 0 ) -
                     goal.begin() );
  dist[ { g , b } ] = 0;
  q.push_back( { g , b } );
  }
 else {
  dist[ { g , -1 } ] = 0;
  q.push_back( { g , -1 } );
  }
 while( ! q.empty() ) {
  const auto u = q.front();
  q.pop_front();
  const int d = dist[ u ];
  const auto & [ p , b ] = u;
  for( std::size_t i = 0 ; i < p.size() ; ++i )
   for( int c = 0 ; c < 9 ; ++c ) {
    if( ! next( p[ i ] , c ) ||
        ( std::find( p.begin() , p.end() , c ) != p.end() ) ||
        ( minimized && ( c != b ) ) )
     continue;
    auto v = p;
    v[ i ] = c;
    const std::pair< std::vector< int > , int > w{ v , minimized ? p[ i ]
                                                                 : -1 };
    if( dist.emplace( w , d + 1 ).second )
     q.push_back( w );
    else
     if( dist[ w ] > d + 1 ) {
      dist[ w ] = d + 1;
      q.push_back( w );
      }
    }
  if( minimized )                        // the blank moves for free
   for( int c = 0 ; c < 9 ; ++c ) {
    if( ! next( b , c ) || ( std::find( p.begin() , p.end() , c ) !=
                             p.end() ) )
     continue;
    const std::pair< std::vector< int > , int > w{ p , c };
    const auto it = dist.find( w );
    if( ( it == dist.end() ) || ( it->second > d ) ) {
     dist[ w ] = d;
     q.push_front( w );
     }
    }
  }
 std::map< std::vector< int > , int > h;
 for( const auto & [ u , d ] : dist ) {
  const auto it = h.find( u.first );
  if( ( it == h.end() ) || ( it->second > d ) )
   h[ u.first ] = d;
  }
 return( h );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the cells of the tiles of the state s of the 8-puzzle

inline std::array< std::uint8_t , 9 > cells8( std::uint64_t s )
{
 std::array< std::uint8_t , 9 > q{};
 SlidingTilePDB< 3 , 3 , ByteEntries >::cells_of( s , q.data() );
 return( q );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the heuristic of the additive tables p checked on every state of the
// 8-puzzle (dist, the distances to the goal of Korf): 0 at the goal, at
// most the distance, consistent along every move if so said, and, if not
// null, the values of the exact tables e no smaller; returns the number of
// the moves along which it is not consistent

template< class P , class E = P >
inline std::size_t check_heuristic8(
 const P & p , const std::unordered_map< std::uint64_t , int > & dist ,
 bool consistent , const std::string & what , const E * e = nullptr )
{
 const auto h = [ & ]( std::uint64_t s ) {
  const auto q = cells8( s );
  if constexpr( requires { p.exact( q.data() ); } )
   return( p.exact( q.data() ) );
  else
   return( p.heuristic( q.data() ) );
  };
 const EightPuzzle any( EightPuzzle::korf_goal() );
 bool admissible = true , dominated = true;
 std::size_t bad = 0;
 for( const auto & [ s , d ] : dist ) {
  const int hs = h( s );
  admissible = admissible && ( hs <= d );
  if( e )
   dominated = dominated && ( hs <= e->heuristic( cells8( s ).data() ) );
  any.for_each_successor( s , 0 , [ & ]( std::uint64_t t , int , int ) {
   if( std::abs( hs - h( t ) ) > 1 )
    ++bad;
   } );
  }
 const std::uint64_t goal = EightPuzzle::pack( EightPuzzle::korf_goal() );
 check( h( goal ) == 0 , what + ": h = 0 at the goal" );
 check( admissible , what + ": admissible on all the 9! / 2 states" );
 if( e )
  check( dominated , what + ": at most the exact tables" );
 if( consistent )
  check( bad == 0 , what + ": consistent along every move" );
 return( bad );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// checks that sol is solved with a valid path whose cost is sol.cost, and
// at most bound if given

template< class D , class S >
inline void check_path( const D & d , const S & sol ,
                        const std::string & what ,
                        double bound = infinite_cost< double >() )
{
 bool ok = sol.solved() && ! sol.path.empty() &&
           ( sol.path.front() == d.initial_state() ) &&
           d.is_goal( sol.path.back() );
 cost_t< D > sum = 0;
 for( std::size_t i = 1 ; ok && ( i < sol.path.size() ) ; ++i ) {
  bool edge = false;
  cost_t< D > best = infinite_cost< cost_t< D > >();
  d.for_each_successor( sol.path[ i - 1 ] , d.heuristic( sol.path[ i - 1 ] ) ,
                        [ & ]( const state_t< D > & t , cost_t< D > c ,
                               cost_t< D > ) {
   if( ( t == sol.path[ i ] ) && ( c < best ) ) {
    edge = true;
    best = c;
    }
   } );
  ok = edge;
  sum += best;
  }
 ok = ok && same_cost( sum , sol.cost ) &&
      ( double( sol.cost ) <= bound * ( 1 + 1e-9 ) );
 std::ostringstream os;
 os << what << " (cost " << sol.cost << ", expanded " << sol.stats.expanded
    << ")";
 check( ok , os.str() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the planning tasks of data/planning with their optimal costs

using PlanningD = Planning< 4 >;

static_assert( IncrementalFeatureDomain< PlanningD > &&
               AbstractFeatureDomain< PlanningD > &&
               AbstractStateDomain< PlanningD > &&
               NBlockDomain< PlanningD > && OperatorDomain< PlanningD > &&
               DiskDomain< PlanningD > && ! PairwiseDomain< PlanningD > &&
               ! PerfectHashDomain< PlanningD > &&
               PerfectHashDomain< Planning< 1 > > );

inline std::vector< std::pair< std::string , int > > planning_tasks(
                                                     const std::string & data )
{
 const std::string name = data + "/planning/optimal.txt";
 std::ifstream in( name );
 if( ! in )
  throw( std::runtime_error( "planning_tasks: cannot read " + name ) );
 std::vector< std::pair< std::string , int > > v;
 for( std::string line ; std::getline( in , line ) ; ) {
  std::istringstream is( line );
  std::string name;
  int cost;
  if( ( line[ 0 ] != '#' ) && ( is >> name >> cost ) )
   v.emplace_back( name , cost );
  }
 return( v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the optimal cost of the task name in the list tasks of planning_tasks()

inline int planning_optimum( const std::vector< std::pair< std::string ,
                                                           int > > & tasks ,
                             const std::string & name )
{
 for( const auto & [ n , opt ] : tasks )
  if( n == name )
   return( opt );
 throw( std::runtime_error( "planning_optimum: " + name +
                            " is not in the list of the planning tasks" ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the task of the file name in data/planning, with the heuristic h

inline PlanningD planning( const std::string & data ,
                           const std::string & name , PlanningHeuristic h ,
                           std::size_t nblocks = 10000 )
{
 PlanningOptions o;
 o.heuristic = h;
 o.max_nblocks = nblocks;
 return( PlanningD( SASTask::read_file( data + "/planning/" + name ) , o ) );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the cost of the plan of names on the task t, simulated on the values of
// its variables, or -1 if the plan is not applicable or misses the goal

inline long simulate( const SASTask & t , const std::vector< std::string > &
                      names )
{
 std::vector< int > s = t.init;
 long cost = 0;
 for( const auto & n : names ) {
  const auto o = std::find_if( t.ops.begin() , t.ops.end() ,
                               [ & ]( const SASTask::Operator & x ) {
                                return( x.name == n );
                                } );
  if( o == t.ops.end() )
   return( -1 );
  for( const auto & p : t.preconditions( std::size_t( o - t.ops.begin() ) ) )
   if( s[ std::size_t( p.var ) ] != p.val )
    return( -1 );
  for( const auto & e : o->effects )
   s[ std::size_t( e.var ) ] = e.post;
  cost += o->cost;
  }
 return( t.satisfies_goal( s ) ? cost : -1 );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// checks sol on the planning domain d: a valid path of the expected cost,
// whose plan, simulated on the task, costs as much

template< class S >
inline void check_plan( const PlanningD & d , const S & sol , int expected ,
                        const std::string & what )
{
 check_solution( d , sol , expected , what );
 if( sol.solved() )
  check( simulate( d.task() , d.plan( sol.path ) ) == sol.cost ,
         what + ": the plan reaches the goal at its cost" );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------- THE CASES --------------------------------*/
/*--------------------------------------------------------------------------*/
// each defined in the file of its family, the templates instantiated
// there for the executors of the table of test.cpp

// [see search.cpp]
void test_astar( const std::string & );
void test_models( const std::string & );
void test_factory_list( const std::string & );

// [see flatten.cpp]
void test_flatten( const std::string & );

// [see layout.cpp]
void test_layout( const std::string & );

// [see memory.cpp]
void test_headroom( const std::string & );
void test_headroom_limit( const std::string & );
void test_node_memory( const std::string & );

// [see idastar.cpp]
void test_open( void );
void test_grid( void );
void test_graph( void );
void test_limits( const std::string & );
void test_idastar( const std::string & );
void test_tiles24( const std::string & );

// [see ddd.cpp]
void test_ddd( const std::string & );
void test_pruning_search( void );

// [see files.cpp]
void test_msa( const std::string & );
void test_board( const std::string & );
void test_files( const std::string & );
void test_reopen( void );

// [see pdb.cpp]
void test_pdb( const std::string & );
void test_pdb_search( const std::string & );
void test_pdb_failure( const std::string & );

// [see costpartition.cpp]
void test_cost_partition( const std::string & );

// [see cartesian.cpp]
void test_cartesian( const std::string & );

// [see diverse.cpp]
void test_random_walk( const std::string & );
void test_interesting_patterns( const std::string & );
void test_cond_projection( const std::string & );
void test_diverse_orders( const std::string & );
void test_cp_store( const std::string & );

// [see exhaustive.cpp]
void test_exhaustive( const std::string & );
void test_search_reuse( const std::string & );
void test_astar_scheme( const std::string & );

// [see prove.cpp]
void test_bound_prove( const std::string & );
void test_exact_cheap( const std::string & );
void test_portfolio( const std::string & );

// [see timelimit.cpp]
void test_time_limit( const std::string & );

// [see batchchildren.cpp]
void test_batch_children( const std::string & );

// [see sizing.cpp]
void test_closed_sizing( const std::string & );

// [see parallel.cpp]
template< class Executor >
void test_hda( const std::string & );
void test_hda_interleaved( const std::string & );
template< class Executor >
void test_spa( const std::string & );
template< class Executor >
void test_mqa( const std::string & );
template< class Executor >
void test_pbnf( const std::string & );
template< class Executor >
void test_pase( const std::string & );
template< class Executor >
void test_astar_throw( const std::string & );

/// the pools of the parallel schemes [see Pools.h]
template< class Executor >
void test_pools( const std::string & );

// [see edge.cpp]
void test_edge( const std::string & );
template< class Executor >
void test_edge_parallel( const std::string & );
template< class Executor >
void test_farm( const std::string & );

// [see bounded.cpp]
void test_weighted( const std::string & );
void test_anytime( const std::string & );
void test_focal( const std::string & );
template< class Executor , bool Shared = true >
void test_bounded( const std::string & );
void test_mpi( const std::string & );

// [see bb.cpp]
void test_bb( const std::string & );
template< int K , class Executor >
void test_bb_parallel( const std::string & );
template< class Executor >
void test_bb_det( const std::string & );
template< class Executor >
void test_bb_split( const std::string & );
void test_bb_scheme( const std::string & );
void test_bb_values( const std::string & );
void test_bb_dominance( const std::string & );
void test_bb_cutoff( const std::string & );
void test_bb_mpi( const std::string & );

// [see permutation.cpp]
void test_permutation( const std::string & );
void test_abstraction( const std::string & );
void test_pancake( const std::string & );
void test_topspin( const std::string & );
void test_rubik( const std::string & );
void test_rubik_pdb( const std::string & );
void test_compressed_pdb( const std::string & );
void test_rubik_symmetry( const std::string & );
void test_hanoi( const std::string & );
void test_dimacs( const std::string & );
template< class Executor >
void test_pida( const std::string & );
void test_pida_mpi( const std::string & );

// [see bidirectional.cpp]
void test_bidirectional( const std::string & );

// [see pbidirectional.cpp]
template< class Executor >
void test_bidirectional_parallel( const std::string & );

// [see pem.cpp]
template< class Executor >
void test_pem( const std::string & );
template< class Executor >
void test_sorted_ddd( const std::string & );
void test_idd( const std::string & );

// [see greedy.cpp]
void test_gbfs( const std::string & );
void test_gbfs_queues( const std::string & );
void test_ehc( const std::string & );
void test_iterated( const std::string & );
void test_width( const std::string & );
void test_classic( const std::string & );
void test_realtime( const std::string & );
void test_hpa( const std::string & );

// [see pgreedy.cpp]
void test_pgbfs_rounds( const std::string & );
template< class Executor >
void test_pgbfs( const std::string & );

// [see schemes.cpp]
void test_bfs( const std::string & );
void test_batch( const std::string & );
template< class Executor >
void test_psdd( const std::string & );
template< class Executor >
void test_tds( const std::string & );
template< class Executor >
void test_multi( const std::string & );
void test_factory( const std::string & );

// [see planning.cpp]
void test_planning( const std::string & );
void test_planning_blocks( const std::string & );
template< class Executor , bool All = true >
void test_planning_parallel( const std::string & );

// [see incremental.cpp]
void test_lpa( const std::string & );
template< class Executor >
void test_hdlpa( const std::string & );

// [see oversubscribed.cpp]
template< class Executor >
void test_oversubscribed( const std::string & );

// [see distributions.cpp]
void test_distributions( const std::string & );
void test_hda_owners( const std::string & );

// [see manual.cpp]
void test_shift( const std::string & );
void test_weighted_wrapper( const std::string & );
void test_domains( void );
template< class Executor >
void test_pbnf_options( const std::string & );
void test_manual( const std::string & );

// [see observer.cpp]
void test_observer( const std::string & );
void test_observer_more( const std::string & );
template< class Executor , bool all = true >
void test_observer_parallel( const std::string & );

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_test */

/*--------------------------------------------------------------------------*/
/*---------------------------- End File test.h -----------------------------*/
/*--------------------------------------------------------------------------*/
