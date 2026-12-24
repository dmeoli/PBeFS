/*--------------------------------------------------------------------------*/
/*--------------------------- File AStarBench.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The parts of AStarBench that its translation units share: the options of
 * the command line, the output of a run and the runs of a Domain. The
 * searches are in AStarBenchSolve.h, compiled only by AStarBenchPart.cpp,
 * which instantiates them for one of the Domains of AStarBenchDomains.h
 * [see AStarBench.cpp for the options].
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

#ifndef __PBeFS_AStarBench
 #define __PBeFS_AStarBench
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <chrono>

#include <cstdint>

#include <cstdio>

#include <cstdlib>

#include <filesystem>

#include <fstream>

#include <iostream>

#include <limits>

#include <map>

#include <memory>

#include <random>

#include <set>

#include <sstream>

#include <stdexcept>

#include <string>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/astar/AStar.h"

#include "PBeFS/astar/AutoDistribution.h"

#include "PBeFS/astar/BatchAStar.h"

#include "PBeFS/astar/BreadthFirst.h"

#include "PBeFS/astar/Distribution.h"

#include "PBeFS/astar/Grid.h"

#include "PBeFS/astar/IDAStar.h"

#include "PBeFS/astar/DDDAStar.h"

#include "PBeFS/astar/SortedDDDAStar.h"

#include "PBeFS/astar/DimacsGraph.h"

#include "PBeFS/astar/Pancake.h"

#include "PBeFS/astar/PermutationPDB.h"

#include "PBeFS/astar/Planning.h"

#include "PBeFS/astar/DeadEndStore.h"

#include "PBeFS/astar/RubiksCube.h"

#include "PBeFS/astar/TopSpin.h"

#include "PBeFS/astar/TowersOfHanoi.h"

#include "PBeFS/astar/MissionariesCannibals.h"

#include "PBeFS/astar/NQueens.h"

#include "PBeFS/astar/Romania.h"

#include "PBeFS/astar/SequenceAlignment.h"

#include "PBeFS/astar/SlidingTile.h"

#include "PBeFS/astar/RobotNav2D.h"

#include "PBeFS/astar/SlowDomain.h"

#include "PBeFS/astar/TravelingSalesman.h"

#include "PBeFS/astar/VacuumWorld.h"

#include "PBeFS/astar/WaterJugs.h"

#include "BenchMeasure.h"

#include "BenchSearch.h"

#ifdef PBEFS_BENCH_MPI
 #include "PBeFS/astar/HDAStarMPI.h"
 #include "PBeFS/astar/ParallelIDAStarMPI.h"
#else
 #include "PBeFS/astar/AnytimeAStar.h"
 #include "PBeFS/astar/FocalSearch.h"
 #include "PBeFS/astar/ParallelIDAStar.h"
 #include "PBeFS/astar/HDAStar.h"
 #include "PBeFS/astar/ImprovedOptimisticSearch.h"
 #include "PBeFS/astar/LPAStar.h"
 #include "PBeFS/astar/GAAStar.h"
 #include "PBeFS/astar/HDLPAStar.h"
 #include "PBeFS/astar/DynamicGraph.h"
 #include "PBeFS/astar/OptimisticSearch.h"
 #include "PBeFS/astar/PotentialSearch.h"
 #include "PBeFS/astar/SPAStar.h"
 #include "PBeFS/astar/MQAStar.h"
 #include "PBeFS/astar/PASE.h"
 #include "PBeFS/astar/EPASE.h"
 #include "PBeFS/astar/MPLP.h"
 #include "PBeFS/astar/PWAStar.h"
 #include "PBeFS/astar/SafePBNF.h"
 #include "PBeFS/astar/PSDD.h"
 #include "PBeFS/astar/MultiAStar.h"
 #include "PBeFS/astar/TDS.h"
 #ifdef PBEFS_HAS_OPENMP
  #include "ADS/parallel/OpenMPExecutor.h"
 #endif
 #include "PBeFS/astar/FarmAStar.h"
 #include "PBeFS/astar/BiBestFirst.h"
 #include "PBeFS/astar/NBS.h"
 #include "PBeFS/astar/DVCBS.h"
 #include "PBeFS/astar/GBFHS.h"
 #include "PBeFS/astar/ParallelBidirectional.h"
 #include "PBeFS/astar/PEMSearch.h"
 #include "PBeFS/astar/IDDAStar.h"
 #include "PBeFS/astar/BeamSearch.h"
 #include "PBeFS/astar/EnforcedHillClimbing.h"
 #include "PBeFS/astar/FringeSearch.h"
 #include "PBeFS/astar/GreedySearch.h"
 #include "PBeFS/astar/HPAStar.h"
 #include "PBeFS/astar/IteratedSearch.h"
 #include "PBeFS/astar/ParallelGreedy.h"
 #include "PBeFS/astar/PartialExpansion.h"
 #include "PBeFS/astar/RBFS.h"
 #include "PBeFS/astar/RealTimeSearch.h"
 #include "PBeFS/astar/WidthSearch.h"
 #ifdef PBEFS_HAS_SYLVAN
  #include "PBeFS/symbolic.h"
 #endif
 #ifdef PBEFS_HAS_FASTFLOW
  #include "ADS/parallel/FastFlowExecutor.h"
 #endif
#endif

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------- TYPES AND GLOBAL VARIABLES -----------------------*/
/*--------------------------------------------------------------------------*/

// the options of the command line, by name
inline std::map< std::string , std::string > opt = {
 { "domain" , "tiles15" } , { "file" , "" } , { "ids" , "" } ,
 { "random" , "" } , { "points" , "" } , { "algo" , "astar" } ,
 { "runtime" , "thread" } , { "dist" , "Z" } , { "threads" , "1" } ,
 { "batch" , "64" } , { "flush" , "64" } , { "open" , "buckets" } ,
 { "layout" , "compact" } ,
 { "block" , "" } , { "limit" , "0" } , { "repeat" , "1" } ,
 { "minexp" , "32" } , { "nblock" , "" } , { "eps" , "1" } ,
 { "slow" , "0" } , { "expect" , "0" } , { "size" , "" } ,
 { "parts" , "64" } , { "dir" , "" } , { "origin" , "bottom" } ,
 { "dive" , "1" } ,
 { "matrix" , "" } , { "metric" , "euclidean" } , { "gap" , "0" } ,
 { "plane" , "auto" } , { "weight" , "" } , { "dd" , "0" } ,
 { "anytime" , "0" } , { "schedule" , "" } , { "optimism" , "0" } ,
 { "focal" , "d" } , { "paths" , "0" } , { "frontier" , "0" } ,
 { "rule" , "" } , { "units" , "steal" } , { "async" , "0" } ,
 { "bounds" , "1" } , { "split" , "0" } , { "table" , "0" } ,
 { "det" , "0" } , { "pdb" , "" } , { "cache" , "" } , { "pdbinfo" , "0" } ,
 { "reverse" , "0" } ,
 { "edge" , "-1" } , { "fraction" , "0.5" } , { "side" , "auto" } ,
 { "allbounds" , "0" } , { "eager" , "0" } , { "disk" , "0" } ,
 { "slots" , "1048576" } ,
 { "eval" , "eager" } ,
 { "queues" , "best:0" } , { "tie" , "fifo" } ,
 { "boost" , "0" } , { "epsilon" , "0.2" } , { "reopen" , "0" } ,
 { "seed" , "1" } , { "pref" , "ignore" } , { "width" , "2" } ,
 { "sge" , "0" } , { "rounds" , "0" } ,
 { "cutoff" , "0" } , { "beam" , "100" } , { "lookahead" , "1" } ,
 { "trials" , "1" } , { "cluster" , "10" } , { "scan" , "64" } ,
 { "gen" , "0" } , { "dispatch" , "1" } , { "step" , "0.5" } ,
 { "time" , "0" } , { "edges" , "" } , { "scale" , "" } ,
 { "factors" , "0" } , { "diag" , "1" } , { "safe" , "1" } ,
 { "mult" , "4" } , { "bound" , "" } , { "sync" , "0" } ,
 { "recv" , "lockfree" } , { "lend" , "0" } , { "growth" , "0" } ,
 { "optimal" , "1" } , { "heur" , "lmcut" } , { "pdbsize" , "65536" } ,
 { "massize" , "1000" } , { "cegarsize" , "1000" } , { "cegartime" , "0" } ,
 { "ignored" , "0.3" } , { "nblocks" , "10000" } ,
 { "nbfacts" , "0" } , { "stubborn" , "off" } , { "sym" , "off" } ,
 { "deadends" , "0" } ,
 { "gengoal" , "" } ,
 { "sample" , "32768" } ,
 { "cost" , "1" } , { "so" , "0" } , { "estimate" , "0" } ,
 { "episodes" , "100" } , { "change" , "0.006" } , { "flips" , "0" } ,
 { "robot" , "0" } , { "policy" , "adaptive" } , { "freeze" , "parent" } ,
 { "window" , "default" } , { "square" , "0" } , { "rho" , "default" } ,
 { "gamma" , "default" } , { "beta" , "default" } , { "kappa" , "default" } ,
 { "ties" , "default" } , { "predictor" , "default" } ,
 { "changes" , "0" } , { "where" , "any" } , { "rgraph" , "" } ,
 { "check" , "1" } , { "coalesce" , "1" } , { "dump" , "" } ,
 { "symdir" , "f" } , { "images" , "seq" } , { "lace" , "1" } ,
 { "bddmem" , "2048" } , { "perimeter" , "0" } , { "list" , "0" } ,
 { "symstats" , "0" } , { "idle" , "yield" } , { "syncstats" , "0" } ,
 { "prefetchstats" , "0" } , { "stickiness" , "1" } , { "pending" , "1" } ,
 { "executor" , "search" } ,
 { "params" , "" } };

// the flags that are aliases of the parameters of ParallelOptions [see
// Params.h], each with the name of its parameter
inline const std::pair< std::string , std::string > c_alias[] = {
 { "threads" , "threads" } , { "batch" , "batch" } ,
 { "flush" , "flush_period" } , { "limit" , "node_limit" } ,
 { "expect" , "expected_nodes" } , { "gengoal" , "goal_at_generation" } ,
 { "weight" , "weight" } , { "dd" , "drop_duplicates" } ,
 { "anytime" , "anytime" } , { "stickiness" , "stickiness" } ,
 { "pending" , "pending_batch" } };

inline int rank = 0;                   // the MPI rank (0 without MPI)

/// the columns of the line of a run beyond the counters of the Solution
struct BenchExtra {
 std::uint64_t sequential = 0;         ///< the expansions of A*, 0 if none
 bool estimated = false;               ///< true if est holds
 DistributionEstimate est;             ///< the estimate of the distribution
 std::string chosen;                   ///< the distribution chosen by AUTO
 };

/// those of the current run
inline BenchExtra extra;

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
// the indices in a list "a-b,c,..." (1-based), or all of [ 1 , n ]

inline std::vector< int > parse_ids( const std::string & s , int n )
{
 std::vector< int > v;
 if( s.empty() ) {
  for( int i = 1 ; i <= n ; ++i )
   v.push_back( i );
  return( v );
  }
 std::istringstream in( s );
 std::string part;
 while( std::getline( in , part , ',' ) ) {
  const auto dash = part.find( '-' );
  const int a = std::stoi( part.substr( 0 , dash ) );
  const int b = dash == std::string::npos
                ? a : std::stoi( part.substr( dash + 1 ) );
  for( int i = a ; i <= b ; ++i )
   v.push_back( i );
  }
 return( v );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the integer option o, or d if it is not given

inline int option( const std::string & o , int d )
{
 return( opt[ o ].empty() ? d : std::stoi( opt[ o ] ) );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the contents of the file of --file

inline std::string read_file( void )
{
 std::ifstream in( opt[ "file" ] );
 if( ! in )
  throw( std::invalid_argument( "cannot read " + opt[ "file" ] ) );
 std::ostringstream os;
 os << in.rdbuf();
 return( os.str() );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the weight of --weight, or that of the search when it is not given:
// infinite (GBFS) for the searches of GreedyOptions, 1 for the others

inline std::string weight_option( void )
{
 if( ! opt[ "weight" ].empty() )
  return( opt[ "weight" ] );
 const std::string & a = opt[ "algo" ];
 if( a == "dynpsdd" )
  return( "1.5" );
 return( ( a == "gbfs" ) || ( a == "ehc" ) || ( a == "pgbfs" ) ||
         ( a == "hdgbfs" ) ? "inf" : "1" );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the parallel options from the command line: the file of --params, then
// the flags that are aliases of the parameters [see c_alias], the weight
// and the goal test at the generation by the search and the domain when
// they are not given

inline ParallelOptions parallel_options( void )
{
 ParallelOptions o;
 ParamSource ps{ std::filesystem::path( opt[ "params" ] ) };
 for( const auto & [ flag , name ] : c_alias )
  if( flag == "weight" )
   ps.values.emplace_back( name , weight_option() );
  else
   if( flag == "gengoal" )
    ps.values.emplace_back( name , opt[ flag ].empty() ?
                            ( opt[ "domain" ] == "planning" ? "1" : "0" ) :
                            opt[ flag ] );
   else
    ps.values.emplace_back( name , opt[ flag ] );
 read_params( o , ps );
 return( o );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the flags of c_alias not given from the values of the file of --params,
// if any, that are not the defaults of ParallelOptions (those leave the
// defaults of the tool, e.g., the weight of the greedy searches), so that
// the columns of a run print them

inline void params_to_flags( const std::set< std::string > & given )
{
 if( opt[ "params" ].empty() )
  return;
 ParallelOptions po;
 read_params( po , std::filesystem::path( opt[ "params" ] ) );
 std::map< std::string_view , std::string > d;
 for_each_param( ParallelOptions() , [ & ]( std::string_view n ,
                                            const std::string & v ,
                                            std::string_view ) {
  d[ n ] = v;
  } );
 for_each_param( po , [ & ]( std::string_view n , const std::string & v ,
                             std::string_view ) {
  for( const auto & [ flag , name ] : c_alias )
   if( ( name == n ) && ( v != d[ n ] ) && ! given.count( flag ) )
    opt[ flag ] = v == "true" ? "1" : v == "false" ? "0" : v;
  } );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// with --executor once, the Executor E of --threads threads lent to the
// searches, built at the first call and its threads started by an empty
// run, the seconds of both printed on stderr as "start,<runtime>,<p>,<s>";
// nullptr with --executor search, each search then building its own

#ifndef PBEFS_BENCH_MPI
template< class E >
inline E * lent_executor( void )
{
 if( opt[ "executor" ] == "search" )
  return( nullptr );
 if( opt[ "executor" ] != "once" )
  throw( std::invalid_argument( "--executor wants search or once" ) );
 static const std::unique_ptr< E > ex = [] {
  const unsigned p = std::max( 1u , unsigned( std::stoul(
                                               opt[ "threads" ] ) ) );
  Stopwatch c;
  auto e = std::make_unique< E >( p );
  e->run( p , []( std::size_t ) {} );
  std::cerr << "start," << opt[ "runtime" ] << ',' << p << ','
            << c.seconds() << std::endl;
  return( e );
  }();
 return( ex.get() );
 }
#endif
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the search s, with the executor of --executor once on E if s takes one

template< class E , class S >
inline S && lend( S && s )
{
 #ifndef PBEFS_BENCH_MPI
  if constexpr( requires( E & e ) { s.set_executor( e ); } )
   if( E * e = lent_executor< E >() )
    s.set_executor( *e );
 #endif
 return( std::forward< S >( s ) );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the OPEN list of astar of --open

inline OpenKind open_option( void )
{
 const std::string & o = opt[ "open" ];
 return( o == "heap" ? OpenKind::heap : o == "lowg" ? OpenKind::heap_low_g
         : o == "qkey" ? OpenKind::heap_qkey : OpenKind::buckets );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the layout of the nodes and of CLOSED of --layout

inline NodeLayout layout_option( void )
{
 return( bench::layout_of( opt[ "layout" ] ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// prints the line of a run

template< class S >
inline void print( const std::string & instance , const S & s )
{
 if( rank != 0 )
  return;
 const auto & st = s.stats;
 std::cout.precision( 12 );
 std::cout << opt[ "domain" ] << ',' << instance << ',' << opt[ "algo" ]
           << ',' << opt[ "runtime" ] << ',' << opt[ "dist" ] << ','
           << opt[ "threads" ] << ',' << opt[ "batch" ] << ','
           << opt[ "flush" ] << ',' << opt[ "open" ] << ','
           << status_name( s.status ) << ',' << s.cost << ','
           << st.expanded << ',' << st.reexpanded << ',' << st.generated
           << ',' << st.duplicates << ',' << st.sent << ',' << st.messages
           << ',' << st.stored << ',' << st.load_balance() << ','
           << st.communication_overhead() << ',' << st.seconds << ','
           << weight_option() << ',' << s.bound << ','
           << s.improvements.size() << ',' << st.evaluated << ','
           << st.iterations << ',' << st.storage_balance() << ',';
 if( extra.sequential )
  std::cout << st.search_overhead( extra.sequential );
 std::cout << ',';
 if( extra.estimated )
  std::cout << extra.est.co << ',' << extra.est.lb << ','
            << extra.est.sparsity << ',' << extra.est.efficiency;
 else
  std::cout << ",,,";
 std::cout << ',' << extra.chosen << ',' << opt[ "layout" ] << ','
           << st.bytes << ',' << st.sent_bytes << ',' << st.bytes_nodes
           << ',' << st.bytes_closed << ',' << st.bytes_open << std::endl;
 if( opt[ "syncstats" ] == "1" )
  std::cerr << "sync," << instance << ',' << st.locks << ',' << st.sleeps
            << std::endl;
 if( opt[ "prefetchstats" ] == "1" )
  std::cerr << "prefetch," << instance << ',' << int( st.prefetch )
            << std::endl;
 if( opt[ "paths" ] == "1" )
  for( const auto & x : s.improvements )
   std::cerr << "path," << instance << ',' << x.cost << ',' << x.bound
             << ',' << x.expanded << ',' << x.seconds << std::endl;
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// solves d, slowed down by --slow iterations per expansion if not 0, or
// with the edges of --edges: defined in AStarBenchSolve.h, and instantiated
// for each Domain of AStarBenchDomains.h by AStarBenchPart.cpp, so that no
// translation unit compiles every search for every Domain

template< class D >
Solution< state_t< D > , cost_t< D > > solve_maybe_slow( const D & d );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// solve_maybe_slow( d ) in the region measured by the counts [see
// bench::measured()]

template< class D >
Solution< state_t< D > , cost_t< D > > measured_solve( const D & d )
{
 return( bench::measured( [ & ] { return( solve_maybe_slow( d ) ); } ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the Domain d --repeat times, the line labeled by instance

template< class D >
void run_domain( const std::string & instance , const D & d )
{
 const int repeat = std::stoi( opt[ "repeat" ] );
 for( int r = 0 ; r < repeat ; ++r )
  print( instance , measured_solve( d ) );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the fields of --size separated by ':', at least one

inline std::vector< std::string > size_fields( void )
{
 std::vector< std::string > v;
 std::istringstream in( opt[ "size" ] );
 std::string part;
 while( std::getline( in , part , ':' ) )
  v.push_back( part );
 if( v.empty() || v[ 0 ].empty() )
  throw( std::invalid_argument( "--size is needed for " + opt[ "domain" ] ) );
 return( v );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the objects of the tables of --pdb, k at a time out of n: the first k,
// the next k, ... (and the last ones, fewer)

inline std::vector< std::vector< std::uint8_t > > pdb_patterns( unsigned n )
{
 std::vector< std::vector< std::uint8_t > > v;
 if( opt[ "pdb" ].empty() )
  return( v );
 const unsigned k = unsigned( std::stoul( opt[ "pdb" ] ) );
 if( ( k == 0 ) || ( k > n ) )
  throw( std::invalid_argument( "--pdb wants 1 to the size of the puzzle" ) );
 for( unsigned a = 0 ; a < n ; a += k ) {
  v.emplace_back();
  for( unsigned x = a ; x < std::min( n , a + k ) ; ++x )
   v.back().push_back( std::uint8_t( x ) );
  }
 return( v );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the permutation puzzle d, with the maximum of the tables of --pdb
// if given

template< class D >
inline void run_permutation( const std::string & instance , const D & d ,
                             unsigned n )
{
 const auto pats = pdb_patterns( n );
 if( pats.empty() ) {
  run_domain( instance , d );
  return;
  }
 using PDB = PermutationPDB< LexRanking , 8 >;
 std::vector< PDB > v;
 for( const auto & p : pats )
  v.emplace_back( d , 0 , p , unsigned( std::stoul( opt[ "threads" ] ) ) ,
                  opt[ "cache" ] );
 const PermutationHeuristic< D > h( d , std::move( v ) );
 run_domain( instance , PDBDomain< D , PermutationHeuristic< D > >( d , h ) );
 }

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_AStarBench */

/*--------------------------------------------------------------------------*/
/*------------------------- End File AStarBench.h --------------------------*/
/*--------------------------------------------------------------------------*/
