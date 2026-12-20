/*--------------------------------------------------------------------------*/
/*--------------------------- File PDBBench.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Benchmark of the pattern databases of the sliding-tile puzzles [see
 * PatternDatabase.h] and of Rubik's cube [see PermutationPDB.h]. In the
 * mode table it builds (or loads from the cache directory) the tables of a
 * partition with an encoding and prints their size, the time to have them,
 * the mean heuristic and the mean Manhattan distance on random states, and
 * the time of a lookup; in the mode search it solves instances of the
 * 15-puzzle or of the 24-puzzle by A*, IDA* or HDA* with the Manhattan
 * distance or with the tables, one line of comma-separated values per
 * run; in the mode layers it solves them with the Manhattan distance by
 * A*, by the A* with delayed duplicate detection on the disk (ddd), by
 * PEM-A* (pema) or by the A* with delayed duplicate detection by sorting
 * (sddd), and prints the expansions below the last layer \f$ f = C^* \f$
 * and in it, with the bytes of CLOSED and of OPEN of sddd: those of A*
 * with astar-layers, by a Domain that records the g of every state
 * generated, which doubles the memory of the search.
 *
 *     PDBBench [options]
 *
 *     --mode     search | table | layers | iter            (search)
 *     --puzzle   15 | 24 | rubik                           (15)
 *     --file     <instances>              korf100.txt, instances50.txt
 *     --walk     <moves of a random walk from the goal>    (none)
 *     --count    <instances of --walk>                     (50)
 *     --ids      <a-b,c,...>              instances to solve (all)
 *     --heur     manhattan | 555 | 663 | 78 | 6666         (78)
 *     --enc      byte | nibble | mod3 | bit | min | sparse (nibble)
 *     --compress <ranks per entry of min>                  (1)
 *     --blank    ignored | minimized; ignored | included with --cp
 *                                                          (ignored)
 *     --reflect  0 | 1                                     (1)
 *     --cache    <directory of the tables>                 (none)
 *     --build    <workers of the construction, 0 all>     (0)
 *     --algo     a search of Factory.h (astar, ida, hda, ...), or pida;
 *                astar | astar-layers | ddd | pema | sddd in the mode
 *                layers                                    (astar)
 *     --threads  <workers of the parallel searches, pida, pema and
 *                sddd>                                     (1)
 *     --dist     Z | <a distribution built on a sample>: that of HDA*, Z or
 *                one of those of AStarBench --dist from GAZ to AUTO (CZ
 *                the code of GF(2)) [see BenchSearch.h]  (Z)
 *     --sample   <expansions of the sample of --dist>      (32768)
 *     --cost     <cost of a message over a generation>     (1)
 *     --layout   compact | wide | full: the nodes and CLOSED of astar and
 *                hda, wide with the pointer to the parent and places of
 *                16 bytes, full with the costs in the cost type and the
 *                key, as before the stored cost type (hda wide and full
 *                with --dist Z only)                       (compact)
 *     --dive     0 | 1  the bucket of largest g first in sddd (1)
 *     --dir      <directory of the files of ddd and pema>  (temporary)
 *     --limit    <nodes, expansions for IDA*, of a run>    (none)
 *     --samples  <random states of the mode table>        (1000000)
 *     --repeat   <runs of each instance>                   (1)
 *     --header   print the header line
 *     --edges    <edges of the two sets of rubik, 1 to 8> (6)
 *     --twin     1 for each table of rubik twice, the second with the
 *                objects in reverse order                  (0)
 *     --bound    <the last bound of the mode iter>         (0)
 *     --jobs     <instances of rubik solved at once>       (1)
 *     --lookups  2 | 6  the lookups of the edges of rubik     (2)
 *     --lazy     0 | 1  count the lookups of a lazy maximum (0)
 *     --cp       none | scp | max: the heuristic of a store of cost
 *                partitionings over the patterns of --heur (none)
 *     --order    greedy | random: the first order of scp   (greedy)
 *     --orders   <orders of scp, the others random>        (1)
 *     --bpmx     0 | 1  the bidirectional pathmax of ida and pida (0)
 *     --frontier <units of pida, 0 for 128 per worker>     (0)
 *     --rule     astar | breadth | depth: the frontier of pida (depth)
 *     --schedule steal | shared: the units of pida         (steal)
 *     --unit-order auto | lpt | index: the order of the units (auto)
 *     --unit-bounds 0 | 1  the unit bounds of pida         (1)
 *     --det      0 | 1  the deterministic path of pida     (0)
 *     --exact    0 | 1  the counts of IDA* at each iteration of pida, with
 *                the rule depth, --det 1 and --unit-bounds 0 (0)
 *
 * With --puzzle rubik the heuristic is the maximum of the tables of the 8
 * corners and of two sets of --edges edges (the second the image of the
 * first by the half turn about the axis of L and R), built with 4 bits
 * per entry and then stored by --enc: nibble, byte, mod3 (with
 * RelativePDBDomain) or min with --compress 2, 4 or 8 (the least value of
 * each group of ranks). With nibble, byte and mod3 the table of the
 * second set is not built: that of the first is looked up at the
 * conjugate of the state by the half turn, which gives the same values
 * [see BasicRubikPDBHeuristic]; with min both are built, since the least
 * values of the groups of ranks of the two sets differ. With --lookups 6
 * the table of the first set is looked up at the conjugates by the six
 * rotations of RubiksCube::symmetries(), in every encoding (with min,
 * the second table is then not built either). The instances are the
 * scrambles of --file, or --count random walks of --walk moves (20). The
 * mode table prints each table (its group, objects, entries, bytes, mean
 * and largest value), the number of the lookups, the heuristic of each
 * instance and its mean on --samples random walks of 100 moves; the mode
 * search runs IDA* on each instance, and the mode iter each iteration of
 * IDA* alone, from the heuristic of the start to --bound, stopping at the
 * first that finds a goal, or with --algo pida the parallel IDA* once, up to
 * the iteration of --bound, one line per iteration of
 * SearchStats::by_bound, in which units, units_min, units_max and LB (the
 * units searched in all, the least and the most by a worker, and the
 * largest expansions of a worker over their mean) follow generated, and
 * --threads ends the line; each line has the instance, --edges, --enc,
 * --compress, --twin, the bytes of the tables, the heuristic of the
 * start, the bound (-1 for IDA*), the status, the cost, the nodes
 * expanded and generated, the lookups per node and, with --lazy 1 (which
 * needs mod3), the lookups that a maximum evaluated lazily would make in
 * all, i.e., at each generated node those up to the first whose value
 * exceeds the bound less g, or all of them (-1 without --lazy 1), and no
 * time.
 *
 * On the tiles, --algo pida runs ParallelIDAStar with the options above,
 * and the mode iter runs ida or pida once and prints, after the columns of
 * the run, the bound, the status, the cost (-1 but at the goal) and the
 * columns of an iteration of pida, one line per iteration.
 *
 * The partition 6666 is that of the 24-puzzle, the others those of the
 * 15-puzzle; on the 24-puzzle the search of Korf and Felner is IDA*, since
 * A* and HDA* store every state they generate; mod3 and bit need
 * --reflect 0. In the mode
 * table the lookup of mod3 and bit is the change of the heuristic along a
 * move (AdditivePDB::delta()), that of the others the whole heuristic.
 * With --walk the instances are not read from --file: the i-th is the end
 * of a random walk of the blank from the goal, seeded by i, that never
 * undoes its last move.
 *
 * With --cp (15-puzzle, mode search) the heuristic is the maximum of the
 * Manhattan distance and of a CostPartitionStore [see
 * CostPartitioning.h] over the TileAbstraction of each pattern of --heur,
 * with the blank ignored or, with --blank included, in every abstract
 * state: max puts in the store one order per pattern, the pattern alone
 * with the whole costs (the maximum of the tables); scp puts the
 * saturated cost partitionings of --orders orders, the first by the
 * greedy order of the start of each instance (--order greedy) or random,
 * the others random (seeds 1, 2, ...). The column enc is then
 * cp-<cp>-<order>-<orders> and blank ignored or included; with the blank
 * ignored, scp is the additive sum of the tables, which
 * --cp none --reflect 0 gives too.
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

#include <cstdint>

#include <fstream>

#include <iostream>

#include <map>

#include <mutex>

#include <random>

#include <span>

#include <sstream>

#include <stdexcept>

#include <string>

#include <thread>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/Factory.h"

#include "PBeFS/astar/AStar.h"

#include "PBeFS/astar/CostPartitioning.h"

#include "PBeFS/astar/DDDAStar.h"

#include "PBeFS/astar/Distribution.h"

#include "PBeFS/astar/HDAStar.h"

#include "PBeFS/astar/IDAStar.h"

#include "PBeFS/astar/PEMSearch.h"

#include "PBeFS/astar/ParallelIDAStar.h"

#include "PBeFS/astar/PatternDatabase.h"

#include "PBeFS/astar/PermutationPDB.h"

#include "PBeFS/astar/RubiksCube.h"

#include "PBeFS/astar/SlidingTile.h"

#include "PBeFS/astar/SortedDDDAStar.h"

#include "BenchSearch.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------- TYPES AND GLOBAL VARIABLES -----------------------*/
/*--------------------------------------------------------------------------*/

// the options of the command line, by name
static std::map< std::string , std::string > opt = {
 { "mode" , "search" } , { "puzzle" , "15" } , { "file" , "" } ,
 { "walk" , "" } , { "count" , "50" } , { "ids" , "" } ,
 { "heur" , "78" } , { "enc" , "nibble" } , { "compress" , "1" } ,
 { "blank" , "ignored" } , { "reflect" , "1" } , { "cache" , "" } ,
 { "build" , "0" } , { "algo" , "astar" } , { "threads" , "1" } ,
 { "samples" , "1000000" } , { "repeat" , "1" } , { "limit" , "0" } ,
 { "edges" , "6" } , { "twin" , "0" } , { "bound" , "0" } , { "jobs" , "1" } ,
 { "dive" , "1" } , { "dir" , "" } , { "dist" , "Z" } ,
 { "sample" , "32768" } , { "cost" , "1" } , { "layout" , "compact" } ,
 { "lookups" , "2" } , { "lazy" , "0" } , { "cp" , "none" } ,
 { "order" , "greedy" } , { "orders" , "1" } , { "frontier" , "0" } ,
 { "rule" , "depth" } , { "schedule" , "steal" } , { "unit-order" , "auto" } ,
 { "unit-bounds" , "1" } , { "det" , "0" } , { "exact" , "0" } ,
 { "bpmx" , "0" } };

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
// the indices in a list "a-b,c,..." (1-based), or all of [ 1 , n ]

static std::vector< int > parse_ids( const std::string & s , int n )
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
// the seconds elapsed since t

static double since( std::chrono::steady_clock::time_point t )
{
 return( std::chrono::duration< double >( std::chrono::steady_clock::now() -
                                          t ).count() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the partition of --heur

static Partition partition( void )
{
 const std::string & h = opt[ "heur" ];
 if( h == "555" )
  return( partition_15_5_5_5() );
 if( h == "663" )
  return( partition_15_6_6_3() );
 if( h == "78" )
  return( partition_15_7_8() );
 if( h == "6666" )
  return( partition_24_6_6_6_6() );
 throw( std::invalid_argument( "unknown partition " + h ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the options of the construction from the command line

static PDBOptions pdb_options( void )
{
 PDBOptions o;
 if( opt[ "blank" ] == "minimized" )
  o.blank = BlankRule::minimized;
 else
  if( opt[ "blank" ] != "ignored" )
   throw( std::invalid_argument( "unknown rule " + opt[ "blank" ] ) );
 o.reflect = opt[ "reflect" ] != "0";
 o.compress = unsigned( std::stoul( opt[ "compress" ] ) );
 o.threads = unsigned( std::stoul( opt[ "build" ] ) );
 o.cache = opt[ "cache" ];
 return( o );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the options of --algo pida; --exact 1 sets the rule depth, deterministic
// and no unit bounds

static PIDAOptions pida_options( void )
{
 PIDAOptions o;
 o.node_limit = std::stoul( opt[ "limit" ] );
 o.threads = unsigned( std::stoul( opt[ "threads" ] ) );
 o.frontier = std::stoul( opt[ "frontier" ] );
 const std::string & r = opt[ "rule" ];
 if( r == "astar" )
  o.rule = FrontierRule::astar;
 else
  if( r == "breadth" )
   o.rule = FrontierRule::breadth;
  else
   if( r == "depth" )
    o.rule = FrontierRule::depth;
   else
    throw( std::invalid_argument( "unknown rule " + r ) );
 if( opt[ "schedule" ] == "shared" )
  o.schedule = UnitSchedule::shared;
 else
  if( opt[ "schedule" ] != "steal" )
   throw( std::invalid_argument( "unknown schedule " + opt[ "schedule" ] ) );
 const std::string & u = opt[ "unit-order" ];
 if( u == "lpt" )
  o.order = UnitOrder::lpt;
 else
  if( u == "index" )
   o.order = UnitOrder::index;
  else
   if( u != "auto" )
    throw( std::invalid_argument( "unknown unit order " + u ) );
 o.unit_bounds = opt[ "unit-bounds" ] != "0";
 o.deterministic = opt[ "det" ] == "1";
 o.bpmx = opt[ "bpmx" ] == "1";
 if( opt[ "exact" ] == "1" ) {
  o.exact_counts = true;
  o.rule = FrontierRule::depth;
  o.deterministic = true;
  o.unit_bounds = false;
  }
 return( o );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the columns of an iteration of SearchStats::by_bound after the bound:
// the expansions, the generations, the units searched in all, the least
// and the largest of them by worker, and the load balance on the
// expansions of the workers (1 with one worker or none)

static void print_iteration( std::ostream & os , const BoundStats & b )
{
 std::uint64_t units = 0 , lo = 0 , hi = 0 , top = 0;
 for( std::size_t i = 0 ; i < b.units_by.size() ; ++i ) {
  units += b.units_by[ i ];
  lo = i == 0 ? b.units_by[ i ] : std::min( lo , b.units_by[ i ] );
  hi = std::max( hi , b.units_by[ i ] );
  }
 std::uint64_t sum = 0;
 for( std::uint64_t e : b.expanded_by ) {
  sum += e;
  top = std::max( top , e );
  }
 const double lb = sum == 0 ? 1.0 : double( top ) * double(
                    b.expanded_by.size() ) / double( sum );
 os << b.expanded << ',' << b.generated << ',' << units << ',' << lo << ','
    << hi << ',' << lb;
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// prints the line of a run

template< class S >
static void print( int id , const S & s )
{
 const auto & st = s.stats;
 std::cout.precision( 12 );
 std::cout << id << ',' << opt[ "heur" ] << ',' << opt[ "enc" ] << ','
           << opt[ "compress" ] << ',' << opt[ "blank" ] << ','
           << opt[ "reflect" ] << ',' << opt[ "algo" ] << ','
           << opt[ "threads" ] << ',' << status_name( s.status ) << ','
           << s.cost << ',' << st.expanded << ',' << st.reexpanded << ','
           << st.generated << ',' << st.seconds << ',' << opt[ "dist" ]
           << ',' << opt[ "layout" ] << ',' << st.sent << ','
           << st.load_balance() << ',' << st.communication_overhead()
           << std::endl;
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// solves d by --algo, --repeat times

template< class D >
static void solve( int id , const D & d )
{
 SearchOptions so;
 so.node_limit = std::stoul( opt[ "limit" ] );
 const ParamSource ps( ParamSource::pairs{ { "node_limit" , opt[ "limit" ] } ,
                                           { "threads" , opt[ "threads" ] } } ,
                       true );
 const NodeLayout layout = bench::layout_of( opt[ "layout" ] );
 const std::string & dist = opt[ "dist" ];
 const auto iterations = [ & ]( const auto & s ) {
  for( std::size_t i = 0 ; i < s.stats.by_bound.size() ; ++i ) {
   const bool last = i + 1 == s.stats.by_bound.size();
   std::cout << id << ',' << opt[ "heur" ] << ',' << opt[ "enc" ] << ','
             << opt[ "compress" ] << ',' << opt[ "blank" ] << ','
             << opt[ "reflect" ] << ',' << opt[ "algo" ] << ','
             << opt[ "threads" ] << ',' << s.stats.by_bound[ i ].bound
             << ',' << status_name( last ? s.status : Status::unsolvable )
             << ','
             << ( last && s.solved() ? s.cost : -1 ) << ',';
   print_iteration( std::cout , s.stats.by_bound[ i ] );
   std::cout << '\n';
   }
  std::cout << std::flush;
  };
 const bool iter = opt[ "mode" ] == "iter";
 if( iter && ( opt[ "algo" ] != "ida" ) && ( opt[ "algo" ] != "pida" ) )
  throw( std::invalid_argument( "--mode iter: --algo ida or pida" ) );
 for( int r = std::stoi( opt[ "repeat" ] ) ; r > 0 ; --r ) {
  if( ( opt[ "algo" ] == "ida" ) || ( opt[ "algo" ] == "pida" ) ) {
   IDAOptions io( so );
   io.bpmx = opt[ "bpmx" ] == "1";
   const auto s = opt[ "algo" ] == "ida"
                  ? IDAStar< D >( d , io ).solve()
                  : ParallelIDAStar< D >( d , pida_options() ).solve();
   if( iter )
    iterations( s );
   else
    print( id , s );
   continue;
   }
  if( opt[ "algo" ] == "astar" )
   print( id , astar( d , OpenKind::automatic , so , layout ) );
  else
   if( opt[ "algo" ] == "hda" ) {
    HDAOptions po;
    static_cast< SearchOptions & >( po ) = so;
    po.threads = unsigned( std::stoul( opt[ "threads" ] ) );
    if( bench::sampled_distribution( dist ) ) {
     if( layout != NodeLayout::compact )
      throw( std::invalid_argument( "--layout " + opt[ "layout" ] +
                                    ": hda with --dist Z only" ) );
     if constexpr( FeatureDomain< D > )
      bench::with_sampled_distribution( d , dist , po.threads ,
       std::stoul( opt[ "sample" ] ) , std::stod( opt[ "cost" ] ) ,
       [ & ]( const auto & , const auto & x , const std::string & ) {
        print( id , HDAStar< D , std::remove_cvref_t< decltype( x ) > ,
                             ADS::ThreadPool >( d , x , po ).solve() );
        } );
     else
      throw( std::invalid_argument( "--dist " + dist + ": no features" ) );
     }
    else {
     if( dist != "Z" )
      throw( std::invalid_argument( "unknown distribution " + dist ) );
     const ZobristDistribution< D > z( d );
     if( layout == NodeLayout::wide )
      print( id , bench::hda_wide( d , z , po ) );
     else
      if( layout == NodeLayout::compact_full )
       print( id , bench::hda_full( d , z , po ) );
      else
       print( id , HDAStar< D , ZobristDistribution< D > ,
                            ADS::ThreadPool >( d , z , po ).solve() );
     }
    }
   else  // the others by name [see Factory.h]
    print( id , run_by_name( d , opt[ "algo" ] , ps ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the end of a random walk of n moves of the blank from the goal of D

template< class D >
static typename D::board_type walk( int n , std::uint64_t seed )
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
// the instances of the puzzle D: those of --file, or those of --walk

template< class D >
static std::vector< typename D::board_type > instances( void )
{
 std::vector< typename D::board_type > boards;
 if( ! opt[ "walk" ].empty() ) {
  const int n = std::stoi( opt[ "walk" ] );
  for( int i = 1 ; i <= std::stoi( opt[ "count" ] ) ; ++i )
   boards.push_back( walk< D >( n , std::uint64_t( i ) ) );
  return( boards );
  }
 std::ifstream in( opt[ "file" ] );
 if( ! in )
  throw( std::invalid_argument( "cannot read " + opt[ "file" ] ) );
 std::string line;
 while( std::getline( in , line ) )
  if( ! line.empty() && ( line[ 0 ] != '#' ) )
   boards.push_back( D::parse( line ) );
 return( boards );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the mode search on the board W x H with the tables encoded by Enc

template< int W , int H , class Enc >
static void search( void )
{
 using D = SlidingTile< W , H >;
 const auto boards = instances< D >();
 if( opt[ "heur" ] == "manhattan" ) {
  for( int id : parse_ids( opt[ "ids" ] , int( boards.size() ) ) )
   solve( id , D( boards.at( std::size_t( id - 1 ) ) ) );
  return;
  }
 const auto pdb = AdditivePDB< W , H , Enc >::template make< ADS::ThreadPool >(
                   partition() , D::korf_goal() , pdb_options() );
 for( int id : parse_ids( opt[ "ids" ] , int( boards.size() ) ) )
  solve( id , SlidingTilePDB< W , H , Enc >( boards.at( std::size_t( id - 1 )
                                                       ) , pdb ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the mode search with --cp on the board W x H [see the file header]

template< int W , int H >
static void search_cp( void )
{
 using D = SlidingTile< W , H >;
 using A = TileAbstraction< W , H >;
 using Tables = std::vector< std::vector< std::int32_t > >;
 const auto boards = instances< D >();
 const std::string & mode = opt[ "cp" ] , & first = opt[ "order" ];
 if( ( opt[ "blank" ] != "ignored" ) && ( opt[ "blank" ] != "included" ) )
  throw( std::invalid_argument( "--cp: --blank ignored or included" ) );
 if( ( first != "greedy" ) && ( first != "random" ) )
  throw( std::invalid_argument( "unknown order " + first ) );
 const bool blank = opt[ "blank" ] == "included";
 const unsigned k = unsigned( std::stoul( opt[ "orders" ] ) );
 std::vector< A > abs;
 for( const auto & p : partition() )
  abs.emplace_back( p , blank , D::korf_goal() );
 const std::span< const A > sa( abs );
 const std::vector< std::int64_t > cost( abs.front().num_labels() , 1 );
 const std::span< const std::int64_t > sc( cost );
 std::vector< Tables > shared;          // the orders of every instance
 if( mode == "max" )
  for( std::size_t i = 0 ; i < abs.size() ; ++i ) {
   Tables t( abs.size() );
   t[ i ] = cp_table( goal_distances( abs[ i ] , sc ) );
   shared.push_back( std::move( t ) );
   }
 else
  if( mode == "scp" ) {
   const unsigned random = first == "greedy" ? k - 1 : k;
   for( unsigned j = 1 ; j <= random ; ++j ) {
    const auto o = random_order( abs.size() , j );
    shared.push_back( saturated_partition(
     sa , std::span< const std::uint32_t >( o ) , sc ) );
    }
   }
  else
   throw( std::invalid_argument( "unknown --cp " + mode ) );
 // the distances and saturated costs under the whole costs, for the
 // greedy orders, and the partitionings of the orders met so far
 const bool greedy = ( mode == "scp" ) && ( first == "greedy" ) && ( k > 0 );
 std::vector< std::vector< std::int64_t > > hf , sf;
 if( greedy )
  for( const A & a : abs ) {
   hf.push_back( goal_distances( a , sc ) );
   sf.push_back( saturated_costs( a , std::span< const std::int64_t >(
                                       hf.back() ) ) );
   }
 std::map< std::vector< std::uint32_t > , Tables > done;
 opt[ "enc" ] = "cp-" + mode + "-" + first + "-" + opt[ "orders" ];
 opt[ "reflect" ] = "0";
 for( int id : parse_ids( opt[ "ids" ] , int( boards.size() ) ) ) {
  const D d( boards.at( std::size_t( id - 1 ) ) );
  CostPartitionStore< typename D::state_type > st( sa );
  for( const Tables & t : shared )
   st.add_order( t );
  if( greedy ) {
   std::vector< std::uint64_t > at;
   for( const A & a : abs )
    at.push_back( a.abstract_state( d.initial_state() ) );
   const auto o = greedy_order(
    std::span< const std::vector< std::int64_t > >( hf ) ,
    std::span< const std::vector< std::int64_t > >( sf ) ,
    std::span< const std::uint64_t >( at ) );
   auto it = done.find( o );
   if( it == done.end() )
    it = done.emplace( o , saturated_partition(
                            sa , std::span< const std::uint32_t >( o ) ,
                            sc ) ).first;
   st.add_order( it->second );
   }
  solve( id , CostPartitionDomain< D >( d , st ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the Domain D, whose expansions it counts by f = g + h, g being the least
// cost of the expansions that generated the state: that of A*, which with a
// consistent heuristic expands each state with its least g

template< class D >
class LayerDomain : public D {

 public:

 using state_type = typename D::state_type;
 using cost_type = typename D::cost_type;

 explicit LayerDomain( const D & d ) : D( d ) , v_g( 0 , Hash{ this } ) {}

 using D::for_each_successor;

 template< class F >
 void for_each_successor( state_type s , cost_type h , std::uint8_t op ,
                          F && f ) const {
  const cost_type g = enter( s , h );
  D::for_each_successor( s , h , op , [ & ]( state_type t , cost_type c ,
                                            cost_type ht , std::uint8_t o ) {
   reach( t , g + c );
   f( t , c , ht , o );
   } );
  }

 [[nodiscard]] const std::vector< std::uint64_t > & layers( void ) const {
  return( v_layers );
  }

 private:

 struct Hash {
  const D * d;
  std::uint64_t operator()( const state_type & s ) const {
   return( d->hash( s ) );
   }
  };

 cost_type enter( state_type s , cost_type h ) const {
  const cost_type * x = v_g.find( s );
  const cost_type g = x ? *x : cost_type( 0 );
  const std::size_t f = std::size_t( g + h );
  if( f >= v_layers.size() )
   v_layers.resize( f + 1 , 0 );
  ++v_layers[ f ];
  return( g );
  }

 void reach( state_type t , cost_type g ) const {
  cost_type * x = v_g.find( t );
  if( ! x )
   v_g.insert( t , g );
  else
   if( g < *x )
    *x = g;
  }

 mutable ADS::FlatHashTable< state_type , cost_type , Hash > v_g;
 mutable std::vector< std::uint64_t > v_layers;

 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the mode layers on the board W x H, with the Manhattan distance

template< int W , int H >
static void layers( void )
{
 using D = SlidingTile< W , H >;
 const auto boards = instances< D >();
 const std::string & a = opt[ "algo" ];
 const unsigned p = unsigned( std::stoul( opt[ "threads" ] ) );
 SearchOptions so;
 so.node_limit = std::stoul( opt[ "limit" ] );
 if( ( a != "astar" ) && ( a != "astar-layers" ) && ( a != "sddd" ) &&
     ( a != "ddd" ) && ( a != "pema" ) )
  throw( std::invalid_argument( "unknown search " + a ) );
 for( int id : parse_ids( opt[ "ids" ] , int( boards.size() ) ) ) {
  const D d( boards.at( std::size_t( id - 1 ) ) );
  std::vector< std::uint64_t > lay;
  SortedDDDReport rep;
  Solution< typename D::state_type , int > s;
  if( a == "astar" )
   s = AStar< D >( d , so ).solve();
  if( a == "astar-layers" ) {
   const LayerDomain< D > ld( d );
   const auto r = AStar< LayerDomain< D > >( ld , so ).solve();
   s.status = r.status;
   s.cost = r.cost;
   s.path = r.path;
   s.stats = r.stats;
   lay = ld.layers();
   }
  if( a == "sddd" ) {
   SortedDDDOptions o;
   o.dive = opt[ "dive" ] != "0";
   s = SortedDDDAStar< D >( d , p , so , o ).solve( rep );
   lay = rep.layers;
   }
  if( a == "ddd" ) {
   DDDOptions o;
   o.directory = opt[ "dir" ];
   s = ddd_astar( d , so , o );
   }
  if( a == "pema" ) {
   PEMOptions o;
   o.directory = opt[ "dir" ];
   s = PEMSearch< D , PEMKind::astar >( d , p , so , o ).solve();
   }
  std::uint64_t below = 0;                      // the rest is the last
  for( std::size_t f = 0 ; f < lay.size() ; ++f )
   if( s.solved() && ( int( f ) < s.cost ) )
    below += lay[ f ];
  const std::uint64_t last = lay.empty() ? 0 : s.stats.expanded - below;
  const bool path = ! s.solved() || ( path_cost( d , s.path ) == s.cost );
  std::cout << id << ',' << a << ',' << p << ',' << opt[ "dive" ] << ','
            << status_name( s.status ) << ',' << s.cost << ','
            << ( path ? "ok" : "bad" ) << ',' << s.stats.expanded << ','
            << below << ',' << last << ',' << s.stats.generated << ','
            << s.stats.duplicates << ',' << s.stats.stored << ','
            << rep.closed_bytes << ',' << rep.peak_open_bytes << ','
            << rep.peak_bytes << ',' << rep.runs << ',' << rep.merges
            << std::endl;
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the mode table on the board W x H with the tables encoded by Enc

template< int W , int H , class Enc >
static void table( void )
{
 constexpr int n = W * H;
 using PDB = AdditivePDB< W , H , Enc >;
 const auto t0 = std::chrono::steady_clock::now();
 const PDB pdb = PDB::template make< ADS::ThreadPool >(
                  partition() , TilePattern< W , H >::korf_goal() ,
                  pdb_options() );
 const double build = since( t0 );
 std::uint64_t entries = 0;
 bool loaded = true;
 for( const auto & t : pdb.tables() ) {
  entries += t.pattern().entries();
  loaded = loaded && t.from_file();
  }

 // random states, the cells of their tiles
 const std::size_t m = std::stoul( opt[ "samples" ] );
 std::vector< std::array< std::uint8_t , n > > q( m );
 std::mt19937_64 rng( 1 );
 std::array< std::uint8_t , n > perm{};
 for( int i = 0 ; i < n ; ++i )
  perm[ i ] = std::uint8_t( i );
 for( auto & x : q ) {
  std::shuffle( perm.begin() , perm.end() , rng );
  x = perm;
  }
 const auto manhattan = [ & ]( const std::array< std::uint8_t , n > & x ) {
  int s = 0;
  for( int t = 1 ; t < n ; ++t )
   s += TilePattern< W , H >::distance( x[ t ] , t );
  return( s );
  };

 double mh = 0 , md = 0;
 long long sink = 0;
 const auto t1 = std::chrono::steady_clock::now();
 if constexpr( Enc::relative ) {
  // the change along the move of a tile next to the blank into it
  for( const auto & x : q ) {
   const int b = x[ 0 ];
   const int c = TilePattern< W , H >::moves( b ).cell[ 0 ];
   int tile = 0;
   for( int t = 1 ; t < n ; ++t )
    if( x[ t ] == c )
     tile = t;
   sink += pdb.delta( x.data() , tile , b );
   }
  }
 else
  for( const auto & x : q )
   sink += pdb.heuristic( x.data() );
 const double look = since( t1 );
 const std::size_t me = Enc::relative ? std::min< std::size_t >( m , 1000 )
                                      : m;
 for( std::size_t i = 0 ; i < me ; ++i ) {
  if constexpr( Enc::relative )
   mh += pdb.exact( q[ i ].data() );
  else
   mh += pdb.heuristic( q[ i ].data() );
  md += manhattan( q[ i ] );
  }
 std::cout.precision( 6 );
 std::cout << opt[ "heur" ] << ',' << opt[ "enc" ] << ','
           << opt[ "compress" ] << ',' << opt[ "blank" ] << ','
           << ( pdb.reflected() ? 1 : 0 ) << ',' << entries << ','
           << pdb.bytes() << ',' << 8.0 * double( pdb.bytes() ) /
                                    double( entries ) << ','
           << ( loaded ? "loaded" : "built" ) << ',' << build << ','
           << mh / double( me ) << ',' << md / double( me ) << ','
           << 1e9 * look / double( m ) << ',' << ( sink & 1 ) << std::endl;
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the mode with the encoding Enc

template< class Enc >
static void run( void )
{
 if( ( opt[ "mode" ] == "search" ) || ( opt[ "mode" ] == "iter" ) ) {
  if( opt[ "puzzle" ] == "24" )
   search< 5 , 5 , Enc >();
  else
   if( opt[ "puzzle" ] == "15" )
    search< 4 , 4 , Enc >();
   else
    throw( std::invalid_argument( "unknown puzzle " + opt[ "puzzle" ] ) );
  }
 else
  if( opt[ "mode" ] != "table" )
   throw( std::invalid_argument( "unknown mode " + opt[ "mode" ] ) );
  else
   if( opt[ "heur" ] == "6666" )
    table< 5 , 5 , Enc >();
   else
    table< 4 , 4 , Enc >();
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// true if the second set of edges of the cube is looked up in the table of
// the first: with nibble, byte and mod3, or with --lookups 6

static bool rubik_conjugate( void )
{
 return( ( opt[ "enc" ] != "min" ) || ( opt[ "lookups" ] == "6" ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the objects of the tables of the cube: the 8 corners and two sets of
// --edges edges, the second the image of the first by the half turn about
// the axis of L and R (unless rubik_conjugate()), each also reversed if
// --twin 1

static std::vector< std::pair< unsigned , std::vector< std::uint8_t > > >
 rubik_patterns( void )
{
 const int k = std::stoi( opt[ "edges" ] );
 if( ( k < 1 ) || ( k > 8 ) )
  throw( std::invalid_argument( "--edges is 1 to 8" ) );
 const auto [ e , f ] = RubiksCube::edge_sets( unsigned( k ) );
 std::vector< std::pair< unsigned , std::vector< std::uint8_t > > > v = {
  { 0 , { 0 , 1 , 2 , 3 , 4 , 5 , 6 , 7 } } , { 1 , e } };
 if( ! rubik_conjugate() )
  v.emplace_back( 1 , f );
 if( opt[ "twin" ] == "1" )
  for( std::size_t i = 0 , n = v.size() ; i < n ; ++i )
   v.emplace_back( v[ i ].first , std::vector< std::uint8_t >(
                    v[ i ].second.rbegin() , v[ i ].second.rend() ) );
 return( v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the lookups of the tables of rubik_patterns(): the corners, the first set
// of edges and either the second or the first at the conjugates by the
// rotations 1 to --lookups - 1 of RubiksCube::symmetries(), twice if
// --twin 1

static std::vector< PermutationLookup > rubik_lookups( void )
{
 const int n = std::stoi( opt[ "lookups" ] );
 if( ( n != 2 ) && ( n != 6 ) )
  throw( std::invalid_argument( "--lookups is 2 or 6" ) );
 const bool conj = rubik_conjugate();
 const std::size_t t = conj ? 2 : 3;
 std::vector< PermutationLookup > v;
 for( std::size_t b = 0 ; b < ( opt[ "twin" ] == "1" ? 2u : 1u ) ; ++b ) {
  v.push_back( PermutationLookup{ b * t , {} } );
  v.push_back( PermutationLookup{ b * t + 1 , {} } );
  if( ! conj )
   v.push_back( PermutationLookup{ b * t + 2 , {} } );
  else
   for( int i = 1 ; i < n ; ++i )
    v.push_back( PermutationLookup{ b * t + 1 ,
                                    RubiksCube::symmetries()[ i ] } );
  }
 return( v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the mean of the values of the table t, over its ranks

template< class T >
static double rubik_mean( const T & t , unsigned * top )
{
 const auto hist = t.histogram();
 double x = 0;
 for( std::size_t v = 0 ; v < hist.size() ; ++v )
  if( hist[ v ] ) {
   x += double( v ) * double( hist[ v ] );
   *top = unsigned( v );
   }
 return( x / double( t.size() ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the mode table on the cube: each table, its entries, bytes, mean and
// largest value (those of the source for the residues, which are the
// same), the bytes in all, the number of the lookups, the heuristic of the
// instances and its mean on --samples random walks of 100 moves

template< class H , class S >
static void rubik_table( const H & h , const S & src ,
                         const std::vector< RubiksCube::state_type > & v )
{
 using T = typename H::PDB::table_type;
 const auto pat = rubik_patterns();
 const auto value = [ & ]( const RubiksCube::state_type & s ) {
  if constexpr( T::relative )
   return( src( s ) );
  else
   return( h( s ) );
  };
 std::cout.precision( 6 );
 for( std::size_t j = 0 ; j < h.pdbs().size() ; ++j ) {
  unsigned top = 0;
  double mean;
  if constexpr( T::relative )
   mean = rubik_mean( src.pdbs()[ j ].table() , & top );
  else
   mean = rubik_mean( h.pdbs()[ j ].table() , & top );
  std::cout << "table," << j << ',' << pat[ j ].first << ','
            << pat[ j ].second.size() << ',' << h.pdbs()[ j ].table().size()
            << ',' << h.pdbs()[ j ].table().bytes() << ',' << mean << ','
            << top << std::endl;
  }
 std::cout << "bytes," << h.bytes() << std::endl;
 std::cout << "lookups," << h.lookups().size() << std::endl;
 int sum = 0;
 for( int id : parse_ids( opt[ "ids" ] , int( v.size() ) ) ) {
  const unsigned x = value( v.at( std::size_t( id - 1 ) ) );
  sum += int( x );
  std::cout << "h0," << id << ',' << x << std::endl;
  }
 std::cout << "h0_sum," << sum << std::endl;
 const std::uint64_t m = std::stoull( opt[ "samples" ] );
 double x = 0;
 for( std::uint64_t i = 1 ; i <= m ; ++i )
  x += double( value( RubiksCube::random_walk( 100 , i ) ) );
 std::cout << "sample_mean," << m << ',' << x / double( m ) << std::endl;
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the observer of --lazy 1: the lookups that a maximum evaluated lazily
// would make at each generated node, i.e., those up to the first whose
// value, kept in the state, exceeds the bound less g, or all of them

struct LazyLookups : NullObserver {
 std::size_t n = 0;                             ///< the lookups per node
 int bound = 0;                                 ///< the bound
 std::uint64_t count = 0;                       ///< the lookups in all

 template< class C >
 void on_threshold( unsigned , C b ) noexcept { bound = int( b ); }

 template< class S , class C >
 void on_generate( unsigned , const S & v , const S * , C g , C ) noexcept {
  for( std::size_t j = 0 ; j < n ; ++j ) {
   ++count;
   if( int( v.h[ j ] ) > bound - int( g ) )
    break;
   }
  }
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the modes search and iter on the cube d with the heuristic of the
// domain e, of n lookups: IDA*, or each iteration from the heuristic of
// the start to --bound alone (a complete one if it finds no goal), one
// line each

template< class E >
static std::string rubik_runs( int id , const E & e , std::size_t bytes ,
                               std::size_t n )
{
 std::ostringstream os;
 const auto h0 = e.heuristic( e.initial_state() );
 const bool lazy = opt[ "lazy" ] == "1";
 LazyLookups obs;
 obs.n = n;
 const auto line = [ & ]( int bound , const auto & s ) {
  os << id << ',' << opt[ "edges" ] << ',' << opt[ "enc" ] << ','
     << opt[ "compress" ] << ',' << opt[ "twin" ] << ',' << bytes << ','
     << h0 << ',' << bound << ',' << status_name( s.status ) << ','
     << ( s.solved() ? s.cost : -1 ) << ',' << s.stats.expanded << ','
     << s.stats.generated << ',' << n << ',';
  if( lazy )
   os << obs.count;
  else
   os << -1;
  os << '\n';
  };
 const auto run = [ & ]( auto && search ) {
  obs.count = 0;
  if constexpr( requires { e.initial_state().h; } )
   if( lazy ) {
    IDAStar< E , LazyLookups > a( e );
    a.set_observer( obs );
    return( search( a ) );
    }
  return( search( IDAStar< E >( e ) ) );
  };
 if( opt[ "algo" ] == "pida" ) {        // one run, a line per iteration
  if( lazy )
   throw( std::invalid_argument( "--lazy 1: not with --algo pida" ) );
  PIDAOptions o = pida_options();
  if( opt[ "mode" ] == "iter" )
   o.max_bound = std::stod( opt[ "bound" ] );
  const auto s = ParallelIDAStar< E >( e , o ).solve();
  const auto & bb = s.stats.by_bound;
  for( std::size_t i = 0 ; i < bb.size() ; ++i ) {
   const bool last = i + 1 == bb.size() , found = last && s.solved();
   const char * st = found ? "solved" : "unsolvable";   // or complete
   if( last && ( s.status == Status::node_limit ) &&
       ( opt[ "limit" ] != "0" ) )
    st = "node_limit";
   os << id << ',' << opt[ "edges" ] << ',' << opt[ "enc" ] << ','
      << opt[ "compress" ] << ',' << opt[ "twin" ] << ',' << bytes << ','
      << h0 << ',' << bb[ i ].bound << ',' << st << ','
      << ( found ? s.cost : -1 ) << ',';
   print_iteration( os , bb[ i ] );
   os << ',' << n << ",-1," << opt[ "threads" ] << '\n';
   }
  return( os.str() );
  }
 if( opt[ "mode" ] == "search" )
  line( -1 , run( []( const auto & a ) { return( a.solve() ); } ) );
 else
  for( int b = h0 ; b <= std::stoi( opt[ "bound" ] ) ; ++b ) {
   const auto s = run( [ b ]( const auto & a ) {
    using A = std::remove_cvref_t< decltype( a ) >;
    return( a.solve( typename A::Cost( b ) ) );
    } );
   line( b , s );
   if( s.solved() )
    break;
   }
 return( os.str() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the cube with the tables of src stored by T

template< class T , class S >
static void rubik_with( const RubiksCube & c , const S & src ,
                        const std::vector< RubiksCube::state_type > & v )
{
 using H = PermutationHeuristic< RubiksCube , LexRanking , 4 , T >;
 std::vector< typename H::PDB > t;
 for( const auto & p : src.pdbs() )
  t.emplace_back( p );
 const H h( c , std::move( t ) , src.lookups() );
 if( ( opt[ "lazy" ] == "1" ) && ! T::relative )
  throw( std::invalid_argument( "--lazy 1 needs --enc mod3" ) );
 if( opt[ "mode" ] == "table" ) {
  rubik_table( h , src , v );
  return;
  }
 if( ( opt[ "mode" ] != "search" ) && ( opt[ "mode" ] != "iter" ) )
  throw( std::invalid_argument( "unknown mode " + opt[ "mode" ] ) );
 const auto ids = parse_ids( opt[ "ids" ] , int( v.size() ) );
 std::atomic< std::size_t > next{ 0 };
 std::mutex out;
 const auto work = [ & ] {
  for( std::size_t i ; ( i = next.fetch_add( 1 ) ) < ids.size() ; ) {
   const RubiksCube d( v.at( std::size_t( ids[ i ] - 1 ) ) );
   std::string s;
   const std::size_t n = h.lookups().size();
   if constexpr( T::relative ) {
    if( n <= 6 )
     s = rubik_runs( ids[ i ] , RelativePDBDomain< RubiksCube , H , 6 >( d ,
                                                                        h ) ,
                     h.bytes() , n );
    else
     s = rubik_runs( ids[ i ] , RelativePDBDomain< RubiksCube , H , 14 >( d ,
                                                                         h ) ,
                     h.bytes() , n );
    }
   else
    s = rubik_runs( ids[ i ] , PDBDomain< RubiksCube , H >( d , h ) ,
                    h.bytes() , n );
   const std::lock_guard< std::mutex > g( out );
   std::cout << s << std::flush;
   }
  };
 std::vector< std::thread > w;
 for( int j = std::max( 1 , std::stoi( opt[ "jobs" ] ) ) ; j > 0 ; --j )
  w.emplace_back( work );
 for( auto & x : w )
  x.join();
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// Rubik's cube: the tables of 4 bits built (or read from --cache), then
// stored by --enc

static void rubik( void )
{
 const RubiksCube c;
 std::vector< RubiksCube::state_type > v;
 if( ! opt[ "file" ].empty() ) {
  std::ifstream in( opt[ "file" ] );
  if( ! in )
   throw( std::invalid_argument( "cannot read " + opt[ "file" ] ) );
  for( std::string line ; std::getline( in , line ) ; )
   if( ! line.empty() && ( line[ 0 ] != '#' ) )
    v.push_back( RubiksCube::scramble( line ) );
  }
 else
  for( int i = 1 ; i <= std::stoi( opt[ "count" ] ) ; ++i )
   v.push_back( RubiksCube::random_walk( std::stoi( opt[ "walk" ].empty()
                                                    ? "20" : opt[ "walk" ] ) ,
                                         std::uint64_t( i ) ) );
 std::vector< PermutationPDB< LexRanking , 4 > > p;
 for( const auto & [ g , o ] : rubik_patterns() )
  p.emplace_back( c , g , o , unsigned( std::stoul( opt[ "build" ] ) ) ,
                  opt[ "cache" ] );
 const PermutationHeuristic< RubiksCube , LexRanking , 4 > src(
  c , std::move( p ) , rubik_lookups() );
 const std::string & e = opt[ "enc" ];
 const unsigned k = unsigned( std::stoul( opt[ "compress" ] ) );
 if( ( e == "nibble" ) && ( k == 1 ) )
  rubik_with< AbstractionTable< 4 > >( c , src , v );
 else
  if( ( e == "byte" ) && ( k == 1 ) )
   rubik_with< AbstractionTable< 8 > >( c , src , v );
  else
   if( ( e == "mod3" ) && ( k == 1 ) )
    rubik_with< Mod3Table >( c , src , v );
   else
    if( ( e == "min" ) && ( k == 2 ) )
     rubik_with< AbstractionTable< 4 , 2 > >( c , src , v );
    else
     if( ( e == "min" ) && ( k == 4 ) )
      rubik_with< AbstractionTable< 4 , 4 > >( c , src , v );
     else
      if( ( e == "min" ) && ( k == 8 ) )
       rubik_with< AbstractionTable< 4 , 8 > >( c , src , v );
      else
       throw( std::invalid_argument( "rubik: --enc nibble, byte or mod3, "
                                     "or min with --compress 2, 4 or 8" ) );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------------- MAIN ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( int argc , char * argv[] )
{
 try {
  bool header = false;
  for( int i = 1 ; i < argc ; ++i ) {
   std::string a = argv[ i ];
   if( a == "--header" ) {
    header = true;
    continue;
    }
   if( ( a.rfind( "--" , 0 ) != 0 ) || ! opt.count( a.substr( 2 ) ) ||
       ( i + 1 >= argc ) )
    throw( std::invalid_argument( "bad option " + a ) );
   opt[ a.substr( 2 ) ] = argv[ ++i ];
   }
  if( opt[ "puzzle" ] == "rubik" ) {
   if( header && ( opt[ "mode" ] != "table" ) )
    std::cout << ( opt[ "algo" ] == "pida"
                   ? "instance,edges,enc,compress,twin,bytes,h0,bound,"
                     "status,cost,expanded,generated,units,units_min,"
                     "units_max,LB,lookups,lazy,threads"
                   : "instance,edges,enc,compress,twin,bytes,h0,bound,"
                     "status,cost,expanded,generated,lookups,lazy" )
              << std::endl;
   rubik();
   return( 0 );
   }
  if( opt[ "mode" ] == "layers" ) {
   if( header )
    std::cout << "instance,algo,threads,dive,status,cost,path,expanded,"
                 "below,last,generated,duplicates,stored,closed_bytes,"
                 "peak_open_bytes,peak_bytes,runs,merges" << std::endl;
   if( opt[ "puzzle" ] == "24" )
    layers< 5 , 5 >();
   else
    layers< 4 , 4 >();
   return( 0 );
   }
  if( header )
   std::cout << ( opt[ "mode" ] == "table"
                  ? "heur,enc,compress,blank,reflect,entries,bytes,bits,"
                    "source,seconds,mean_h,mean_manhattan,ns_lookup,sink"
                  : opt[ "mode" ] == "iter"
                  ? "instance,heur,enc,compress,blank,reflect,algo,threads,"
                    "bound,status,cost,expanded,generated,units,units_min,"
                    "units_max,LB"
                  : "instance,heur,enc,compress,blank,reflect,algo,threads,"
                    "status,cost,expanded,reexpanded,generated,seconds,"
                    "dist,layout,sent,LB,CO" )
             << std::endl;

  if( opt[ "cp" ] != "none" ) {
   if( ( opt[ "mode" ] != "search" ) || ( opt[ "puzzle" ] != "15" ) )
    throw( std::invalid_argument( "--cp: mode search, puzzle 15" ) );
   search_cp< 4 , 4 >();
   return( 0 );
   }
  const std::string & e = opt[ "enc" ];
  if( e == "byte" )
   run< ByteEntries >();
  else
   if( e == "nibble" )
    run< NibbleEntries >();
   else
    if( e == "mod3" )
     run< Mod3Entries >();
    else
     if( e == "bit" )
      run< ParityBitEntries >();
     else
      if( e == "min" )
       run< MinNibbleEntries >();
      else
       if( e == "sparse" )
        run< SparseEntries >();
       else
        throw( std::invalid_argument( "unknown encoding " + e ) );
  }
 catch( std::exception & ex ) {
  std::cerr << "PDBBench: " << ex.what() << std::endl;
  return( 1 );
  }
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File PDBBench.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
