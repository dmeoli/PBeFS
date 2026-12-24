/*--------------------------------------------------------------------------*/
/*------------------------------ File bnb.cpp ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the skeletons of the
 * Branch-and-Bound (B&B), its modes, the racing ramp-up, the checkpoints,
 * the work stealing of intervals, the master-hub-worker search over MPI,
 * an evaluator that throws and the example domains. The references do not
 * come from the library: the dynamic program of the knapsack, a plain
 * recursion over the trees of UTS, the enumeration of all the permutations
 * of the small flowshops and quadratic assignments, the enumeration of all
 * the injections of the small subgraph isomorphisms, the algorithm of Bron
 * and Kerbosch for the small cliques, and the published optima of the
 * instances of QAPLIB, of Taillard and of the DIMACS graph brock200_1.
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

#include <algorithm>

#include <atomic>

#include <chrono>

#include <condition_variable>

#include <cstdio>

#include <cstdlib>

#include <filesystem>

#include <fstream>

#include <functional>

#include <iostream>

#include <mutex>

#include <numeric>

#include <random>

#include <stdexcept>

#include <string>

#include <thread>

#include <vector>

#include "PBeFS/bnb/BBCheckpoint.h"

#include "PBeFS/bnb/BranchAndBoundScheme.h"

#include "PBeFS/bnb/Flowshop.h"

#include "PBeFS/bnb/IntervalBranchAndBound.h"

#include "PBeFS/bnb/Knapsack.h"

#include "PBeFS/bnb/MaxClique.h"

#include "PBeFS/bnb/MaxCommonSubgraph.h"

#include "PBeFS/bnb/QAP.h"

#include "PBeFS/bnb/SkeletonBranchAndBound.h"

#include "PBeFS/bnb/SubgraphIsomorphism.h"

#include "PBeFS/bnb/UTS.h"

#include "test.h"

#ifdef PBEFS_HAS_OPENMP
 #include "ADS/parallel/OpenMPExecutor.h"
#endif

#ifdef PBEFS_HAS_FASTFLOW
 #include "ADS/parallel/FastFlowExecutor.h"
#endif

#ifdef PBEFS_HAS_MPI
 #include "PBeFS/bnb/MPIHubBranchAndBound.h"
#endif

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/*--------------------------------------------------------------------------*/
// the name of an executor

template< class Executor >
std::string ex_name( void )
{
 if constexpr( std::is_same_v< Executor , ADS::ThreadPool > )
  return( "thread" );
#ifdef PBEFS_HAS_OPENMP
 else
  if constexpr( std::is_same_v< Executor , ADS::OpenMPExecutor > )
   return( "openmp" );
#endif
 else
  return( "fastflow" );
 }

/*--------------------------------------------------------------------------*/
// random knapsacks, small enough for every scheme

std::vector< Knapsack > small_knapsacks( std::size_t n = 30 )
{
 std::vector< Knapsack > v;
 for( int cls = 0 ; cls < 3 ; ++cls )
  for( std::uint64_t s = 1 ; s <= 2 ; ++s )
   v.push_back( Knapsack::random( cls , n , 1000 , 100 * cls + s ) );
 return( v );
 }

/*--------------------------------------------------------------------------*/
// the names of the rules of the skeletons

const char * rule_name( BBRule r )
{
 static const char * names[] = { "depthbounded" , "budget" ,
                                 "stackstealing" , "ordered" };
 return( names[ int( r ) ] );
 }

/*--------------------------------------------------------------------------*/
// the number of the feasible nodes of the tree of a knapsack, by a plain
// recursion on its evaluate() and branch()

template< class K >
long count_tree( const K & kp , typename K::node_type n )
{
 const auto e = kp.evaluate( n );
 if( e.infeasible )
  return( 0 );
 long c = e.feasible ? 1 : 0;
 std::vector< typename K::node_type > kids;
 kp.branch( n , [ & ]( auto && x , auto ) { kids.push_back( x ); } );
 for( auto & k : kids )
  c += count_tree( kp , k );
 return( c );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*------------------------------- THE CASES --------------------------------*/
/*--------------------------------------------------------------------------*/
// the four skeletons, with nodes and with paths as tasks, on the knapsack
// (the optimum, the node of the incumbent, a node limit and the restart
// from its open leaves, the leaves of a whole search) and on UTS (the
// count of its nodes), with 1 to 8 workers

template< class Executor >
void test_bb_skeleton( const std::string & )
{
 const std::string ex = ex_name< Executor >();
 const UTS u = UTS::geometric( UTS::Shape::fixed , 4 , 6 , 19 );
 const long nodes = u.count( u.root() );
 for( const BBRule r : { BBRule::depth_bounded , BBRule::budget ,
                         BBRule::stack_stealing , BBRule::ordered } )
  for( const bool ix : { false , true } )
   for( const unsigned p : { 1u , 2u , 3u , 8u } ) {
    const std::string tag = std::string( rule_name( r ) ) +
                            ( ix ? " by paths" : "" ) + " on " + ex +
                            " with " + std::to_string( p ) + " workers";
    {
     BasicParallelBBOptions< long > o;
     o.threads = p;
     o.mode = BBMode::enumerate;
     o.indexed = ix;
     o.budget = 20;
     o.steal_all = ( p == 3 );
     const auto s = SkeletonBranchAndBound< UTS , Executor >( u , r ,
                                                             o ).solve();
     check( ( long( s.stats.solutions ) == nodes ) &&
            ( long( s.stats.evaluated ) == nodes ) ,
            "UTS: " + std::to_string( s.stats.solutions ) + " nodes of " +
            std::to_string( nodes ) + ", " + tag );
     }
    for( const Knapsack & kp : small_knapsacks() ) {
     const long opt = kp.optimum();
     ParallelBBOptions o;
     o.threads = p;
     o.indexed = ix;
     o.budget = 10;
     o.spawn_depth = 3;
     o.discrepancy = ( p != 2 );
     o.steal_all = ( p == 8 );
     const auto s = SkeletonBranchAndBound< Knapsack , Executor >( kp , r ,
                                                                  o ).solve();
     check( ( s.status == BBStatus::optimal ) && ( long( s.value ) == opt ) &&
            s.node && kp.check( *s.node , s.value ) ,
            "knapsack: optimum " + std::to_string( opt ) + ", " + tag );
     ParallelBBOptions l = o;
     l.node_limit = 15;
     l.keep_frontier = true;
     const auto a = SkeletonBranchAndBound< Knapsack , Executor >( kp , r ,
                                                                  l ).solve();
     ParallelBBOptions m = o;
     if( a.feasible() )
      m.incumbent = a.value;
     std::vector< BBLeaf< Knapsack::node_type > > open;
     for( const auto & x : a.frontier )
      if( x.kind == BBLeafKind::open )
       open.push_back( x );
     const auto b = SkeletonBranchAndBound< Knapsack , Executor >( kp , r ,
                                                         m ).solve( open );
     const double v = std::max( a.feasible() ? a.value : 0. ,
                                b.feasible() ? b.value : 0. );
     check( ( a.status != BBStatus::node_limit ) || ( long( v ) == opt ) ,
            "knapsack: the restart from the open leaves, " + tag );
     check( a.bound >= opt - 1e-6 ,
            "knapsack: the bound of a stopped search, " + tag );
     }
    }

 // prune_level on the cliques, whose children come by their colors
 std::mt19937_64 gen( 7 );
 BitGraph g( 60 );
 for( std::size_t i = 0 ; i < 60 ; ++i )
  for( std::size_t j = i + 1 ; j < 60 ; ++j )
   if( random_below( gen , 100 ) < 50 )
    g.add_edge( i , j );
 const MaxClique mc( g );
 int best = -1;
 std::uint64_t gen0 = 0;
 for( const bool pl : { false , true } )
  for( const BBRule r : { BBRule::stack_stealing , BBRule::budget } )
   for( const unsigned p : { 1u , 4u } ) {
    BasicParallelBBOptions< int > o;
    o.threads = p;
    o.prune_level = pl;
    const auto s = SkeletonBranchAndBound< MaxClique , Executor >( mc , r ,
                                                                  o ).solve();
    if( best < 0 ) {
     best = s.value;
     gen0 = s.stats.generated;
     }
    check( ( s.value == best ) && mc.check( *s.node ) &&
           ( int( s.node->clique.size() ) == s.value ) ,
           "clique of a random graph by " + std::string( rule_name( r ) ) +
           ( pl ? " with prune_level" : "" ) + " on " + ex );
    if( pl && ( p == 1 ) && ( r == BBRule::stack_stealing ) )
     check( s.stats.generated < gen0 ,
            "prune_level builds fewer children (" +
            std::to_string( s.stats.generated ) + " < " +
            std::to_string( gen0 ) + ")" );
    if( ( p == 1 ) && ( r == BBRule::stack_stealing ) ) {
     // the sequential depth-first search extracts the first child first
     BasicBBOptions< int > q;
     q.selection = Selection::depth_first;
     q.prune_level = pl;
     const auto t = branch_and_bound( mc , q );
     check( ( t.value == best ) &&
            ( t.stats.evaluated == s.stats.evaluated ) ,
            "the sequential depth-first search evaluates the nodes of the "
            "stack stealing with 1 worker (" +
            std::to_string( t.stats.evaluated ) + " and " +
            std::to_string( s.stats.evaluated ) + ")" +
            ( pl ? " with prune_level" : "" ) + " on " + ex );
     }
    }
 for( const Knapsack & kp : small_knapsacks() ) {
  BasicBBOptions< double > q;
  q.selection = Selection::depth_first;
  ParallelBBOptions o;
  o.threads = 1;
  const auto t = branch_and_bound( kp , q );
  const auto s = SkeletonBranchAndBound< Knapsack , Executor >(
                  kp , BBRule::stack_stealing , o ).solve();
  check( ( t.value == s.value ) &&
         ( t.stats.evaluated == s.stats.evaluated ) ,
         "knapsack: the sequential depth-first search evaluates the nodes "
         "of the stack stealing with 1 worker (" +
         std::to_string( t.stats.evaluated ) + " and " +
         std::to_string( s.stats.evaluated ) + ") on " + ex );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the modes decide and enumerate with every scheme

void test_bb_modes( const std::string & )
{
 for( const Knapsack & kp : small_knapsacks( 14 ) ) {
  const long opt = kp.optimum();
  const long tree = count_tree( kp , kp.root() );
  for( std::size_t s = 0 ; s < detail::bb_scheme_names.size() ; ++s )
   for( const unsigned p : { 1u , 3u } ) {
    const BBScheme sc = BBScheme( s );
    const std::string tag = std::string( bb_scheme_name( sc ) ) + " with " +
                            std::to_string( p ) + " workers";
    ParallelBBOptions o;
    o.threads = p;
    o.mode = BBMode::decide;
    o.target = double( opt - 50 );
    auto d = parallel_branch_and_bound( kp , sc , o );
    check( ( d.status == BBStatus::optimal ) && ( d.value >= opt - 50 ) &&
           d.node && kp.check( *d.node , d.value ) ,
           "decide: a value within the target, " + tag );
    o.target = double( opt + 1 );
    d = parallel_branch_and_bound( kp , sc , o );
    check( d.status == BBStatus::infeasible ,
           "decide: no value beyond the optimum, " + tag );
    o.target.reset();
    d = parallel_branch_and_bound( kp , sc , o );
    check( ( d.status == BBStatus::optimal ) && d.feasible() ,
           "decide: any feasible value, " + tag );
    o.mode = BBMode::enumerate;
    const auto e = parallel_branch_and_bound( kp , sc , o );
    check( ( long( e.stats.solutions ) == tree ) &&
           ( long( e.value ) == opt ) ,
           "enumerate: " + std::to_string( e.stats.solutions ) + " of " +
           std::to_string( tree ) + " feasible nodes, " + tag );
    }
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the counters of BasicBBOptions::optimum with every scheme: none without
// it, none beyond it in the sequential best-first search, and at most the
// nodes evaluated in every scheme, which finds the same optimum

void test_bb_optimum( const std::string & )
{
 for( const Knapsack & kp : small_knapsacks( 14 ) ) {
  const long opt = kp.optimum();
  BBOptions o;
  const auto n = branch_and_bound( kp , o );
  check( ( n.stats.above_optimum == 0 ) && ( n.stats.at_optimum == 0 ) ,
         "optimum: no count without the optimum" );
  o.optimum = double( opt );
  const auto s = branch_and_bound( kp , o );
  check( ( long( s.value ) == opt ) && ( s.stats.above_optimum == 0 ) &&
         ( s.stats.at_optimum <= s.stats.evaluated ) ,
         "optimum: best first evaluates no node beyond the optimum, " +
         std::to_string( s.stats.above_optimum ) );
  for( std::size_t k = 0 ; k < detail::bb_scheme_names.size() ; ++k )
   for( const unsigned p : { 1u , 3u } ) {
    ParallelBBOptions q;
    q.threads = p;
    q.optimum = double( opt );
    const auto d = parallel_branch_and_bound( kp , BBScheme( k ) , q );
    check( ( long( d.value ) == opt ) &&
           ( d.stats.above_optimum + d.stats.at_optimum <=
             d.stats.evaluated ) ,
           "optimum: the counts of " +
           std::string( bb_scheme_name( BBScheme( k ) ) ) + " with " +
           std::to_string( p ) + " workers" );
    }
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the racing ramp-up before every scheme

void test_bb_race( const std::string & )
{
 for( const Knapsack & kp : small_knapsacks() ) {
  const long opt = kp.optimum();
  for( std::size_t s = 0 ; s < detail::bb_scheme_names.size() ; ++s )
   for( const std::size_t budget : { std::size_t( 5 ) , std::size_t( 50 ) ,
                                     std::size_t( 100000 ) } ) {
    const BBScheme sc = BBScheme( s );
    ParallelBBOptions o;
    o.threads = 3;
    o.race.resize( 3 );
    o.race[ 1 ].selection = Selection::depth_first;
    o.race[ 2 ].selection = Selection::plunging;
    o.race_nodes = budget;
    const auto r = parallel_branch_and_bound( kp , sc , o );
    check( ( r.status == BBStatus::optimal ) && ( long( r.value ) == opt ) &&
           r.node && kp.check( *r.node , r.value ) &&
           ( r.bound >= opt - 1e-6 ) && ( r.bound <= opt + 1e-6 ) ,
           "race of " + std::to_string( budget ) + " nodes, then " +
           std::string( bb_scheme_name( sc ) ) );
    }
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the checkpoints: a search in segments gives the optimum; one stopped by
// a limit is resumed from its file; a truncated or corrupted file throws

void test_bb_checkpoint( const std::string & )
{
 // a name of its own, since other runs of the tester may share the folder
 const std::string file = ( std::filesystem::temp_directory_path() /
                            ( "pbefs-checkpoint-" + std::to_string(
                               std::random_device()() ) + ".bin" ) ).string();
 for( const Knapsack & kp : small_knapsacks() ) {
  const long opt = kp.optimum();
  for( const BBScheme sc : { BBScheme::sequential , BBScheme::shared ,
                             BBScheme::stack_stealing ,
                             BBScheme::deterministic } ) {
   const auto search = [ sc ]( const Knapsack & q , const auto & so ,
                               auto && starts ) {
    return( parallel_branch_and_bound( q , sc , so ,
                                       std::move( starts ) ) );
    };
   const std::string tag = bb_scheme_name( sc ).data();
   std::remove( file.c_str() );
   ParallelBBOptions o;
   o.threads = 3;
   const auto s = checkpointed_branch_and_bound( kp , o , search , file ,
                                                 7 );
   check( ( s.status == BBStatus::optimal ) && ( long( s.value ) == opt ) &&
          s.node && kp.check( *s.node , s.value ) &&
          ( s.bound <= opt + 1e-6 ) && ( s.bound >= opt - 1e-6 ) ,
          "segments of 7 evaluations, " + tag );
   const auto c = bb_read_checkpoint( kp , file );
   check( c && c->open.empty() , "the last checkpoint is empty, " + tag );

   // stopped after 20 evaluations, then resumed
   std::remove( file.c_str() );
   o.node_limit = 20;
   const auto a = checkpointed_branch_and_bound( kp , o , search , file ,
                                                 6 );
   const auto mid = bb_read_checkpoint( kp , file );
   check( mid && ( ( a.status != BBStatus::node_limit ) ||
                   ! mid->open.empty() ) &&
          ( a.bound >= opt - 1e-6 ) ,
          "the checkpoint of a run stopped by the limit, " + tag );
   o.node_limit = 0;
   const auto b = checkpointed_branch_and_bound( kp , o , search , file ,
                                                 6 );
   check( ( b.status == BBStatus::optimal ) && ( long( b.value ) == opt ) ,
          "the run resumed from the checkpoint, " + tag );
   check( b.stats.evaluated >= a.stats.evaluated ,
          "the counters go on from the checkpoint, " + tag );
   }
  }

 // truncated and corrupted files: bb_read_checkpoint() throws, and reads
 // nothing past their end (which the sanitizers would see)
 const auto ks = small_knapsacks();
 const Knapsack & kp = ks.front();
 using V = bb_value_t< Knapsack >;
 const auto bytes = [ & ]( void ) {
  std::ifstream in( file , std::ios::binary );
  return( std::string( ( std::istreambuf_iterator< char >( in ) ) ,
                       std::istreambuf_iterator< char >() ) );
  };
 const auto put = [ & ]( const std::string & b ) {
  std::ofstream( file , std::ios::binary | std::ios::trunc ) << b;
  };
 const auto throws = [ & ]( void ) {
  try {
   static_cast< void >( bb_read_checkpoint( kp , file ) );
   }
  catch( const std::runtime_error & ) {
   return( true );
   }
  return( false );
  };
 BBCheckpoint< Knapsack::node_type , V > c;
 for( unsigned d = 0 ; d < 3 ; ++d )
  c.open.push_back( { kp.root() , V( 10 + d ) , d , BBLeafKind::open } );
 bb_write_checkpoint( kp , c , file );
 const std::string whole = bytes();
 const auto back = bb_read_checkpoint( kp , file );
 check( back && ( back->open.size() == 3 ) && ! back->incumbent &&
        ! back->node , "a checkpoint of 3 open nodes read back" );
 c.incumbent = V( 5 );
 c.node = kp.root();
 bb_write_checkpoint( kp , c , file );
 const std::string with_node = bytes();
 int missed = 0;
 for( const std::string * w : { & whole , & with_node } )
  for( std::size_t l = 0 ; l < w->size() ; ++l ) {
   put( w->substr( 0 , l ) );
   missed += ! throws();
   }
 check( missed == 0 , "every truncation of two checkpoints of " +
        std::to_string( whole.size() ) + " and " +
        std::to_string( with_node.size() ) + " bytes throws" );

 // the size of the values, the flag of the incumbent and the number of
 // open nodes (after the magic, the size, the flag, the incumbent, the flag
 // of its node, the closed bound and 12 counters) changed
 const std::size_t at_n = 8 + 4 + 1 + sizeof( V ) + 1 + sizeof( V ) + 96;
 const auto with = [ & ]( std::size_t at , const auto x ) {
  std::string b = whole;
  std::memcpy( b.data() + at , & x , sizeof( x ) );
  put( b );
  return( throws() );
  };
 const bool all = with( 8 , std::uint32_t( sizeof( V ) + 1 ) ) &&
                  with( 12 , std::uint8_t( 7 ) ) &&
                  with( 13 + sizeof( V ) , std::uint8_t( 1 ) ) &&
                  with( at_n , std::uint64_t( 1 ) << 61 ) &&
                  with( at_n , ~ std::uint64_t( 0 ) ) &&
                  with( at_n , std::uint64_t( 4 ) ) &&
                  with( at_n , std::uint64_t( 2 ) );
 check( all , "a corrupted size of the values, flag or number of open nodes "
        "throws" );
 std::remove( file.c_str() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the work stealing of intervals on small flowshops and quadratic
// assignments, against the enumeration of all the permutations

namespace {

int brute_flowshop( const Flowshop & f )
{
 std::vector< std::uint16_t > s( std::size_t( f.n ) );
 std::iota( s.begin() , s.end() , std::uint16_t( 0 ) );
 int best = INT_MAX;
 do
  best = std::min( best , f.makespan( s ) );
 while( std::next_permutation( s.begin() , s.end() ) );
 return( best );
 }

QAP random_qap( std::size_t n , std::uint64_t seed , bool asym )
{
 std::mt19937_64 gen( seed );
 QAP q;
 q.n = n;
 q.f.assign( n * n , 0 );
 q.dist.assign( n * n , 0 );
 for( std::size_t i = 0 ; i < n ; ++i )
  for( std::size_t j = 0 ; j < n ; ++j )
   if( i != j ) {
    q.f[ i * n + j ] = long( random_below( gen , 10 ) );
    q.dist[ i * n + j ] = long( 1 + random_below( gen , 20 ) );
    if( ! asym && ( j < i ) ) {
     q.f[ i * n + j ] = q.f[ j * n + i ];
     q.dist[ i * n + j ] = q.dist[ j * n + i ];
     }
    }
 q.prepare();
 return( q );
 }

long brute_qap( const QAP & q )
{
 std::vector< std::size_t > s( q.n );
 std::iota( s.begin() , s.end() , std::size_t( 0 ) );
 long best = std::numeric_limits< long >::max();
 do {
  long c = 0;
  for( std::size_t i = 0 ; i < q.n ; ++i )
   for( std::size_t j = 0 ; j < q.n ; ++j )
    c += q.flow( i , j ) * q.distance( s[ i ] , s[ j ] );
  best = std::min( best , c );
  } while( std::next_permutation( s.begin() , s.end() ) );
 return( best );
 }

}  // end( namespace )

template< class Executor >
void test_bb_interval( const std::string & )
{
 const std::string ex = ex_name< Executor >();
 for( std::uint64_t seed = 1 ; seed <= 4 ; ++seed ) {
  Flowshop f = Flowshop::random( 7 , 3 + int( seed % 2 ) , seed );
  f.branching = seed % 2 ? Flowshop::Branching::forward
                         : Flowshop::Branching::alternate;
  f.bound = seed < 3 ? Flowshop::Bound::one_machine
                     : Flowshop::Bound::two_machine;
  f.sort_children = ( seed == 4 );
  const int opt = brute_flowshop( f );
  std::uint64_t ev1 = 0;
  for( const unsigned p : { 1u , 2u , 3u , 8u } ) {
   BasicParallelBBOptions< int > o;
   o.threads = p;
   const auto s = IntervalBranchAndBound< Flowshop , Executor >( f ,
                                                                o ).solve();
   check( ( s.status == BBStatus::optimal ) && ( s.value == opt ) &&
          s.node && ( f.makespan( f.sequence( *s.node ) ) == opt ) ,
          "intervals on a flowshop 7x" + std::to_string( f.m ) + ", " + ex +
          " with " + std::to_string( p ) + " workers" );
   // with the optimum given, the nodes evaluated are those of the
   // sequential depth-first search, whatever the steals
   o.incumbent = opt;
   const auto t = IntervalBranchAndBound< Flowshop , Executor >( f ,
                                                                o ).solve();
   if( p == 1 )
    ev1 = t.stats.evaluated;
   check( t.stats.evaluated == ev1 ,
          "intervals: the same nodes evaluated with the optimum given (" +
          std::to_string( t.stats.evaluated ) + " and " +
          std::to_string( ev1 ) + "), " + std::to_string( p ) + " workers" );
   // a node limit: the leaves left cover the rest of the tree
   o.incumbent.reset();
   o.node_limit = 30;
   o.keep_frontier = true;
   o.keep_open_only = true;
   const auto a = IntervalBranchAndBound< Flowshop , Executor >( f ,
                                                                o ).solve();
   if( a.status == BBStatus::node_limit ) {
    BasicParallelBBOptions< int > r;
    r.threads = p;
    if( a.feasible() )
     r.incumbent = a.value;
    const auto b = SkeletonBranchAndBound< Flowshop , Executor >( f ,
                    BBRule::stack_stealing , r ).solve( a.frontier );
    const int v = std::min( a.feasible() ? a.value : INT_MAX ,
                            b.feasible() ? b.value : INT_MAX );
    check( v == opt , "intervals: the restart from the leaves left by a "
                      "limit, " + std::to_string( p ) + " workers" );
    }
   }
  }
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const QAP q = random_qap( 7 , seed , seed == 3 );
  const long opt = brute_qap( q );
  for( const unsigned p : { 1u , 4u } ) {
   BasicParallelBBOptions< long > o;
   o.threads = p;
   const auto s = IntervalBranchAndBound< QAP , Executor >( q , o ).solve();
   check( ( s.value == opt ) && s.node && ( q.cost( *s.node ) == opt ) ,
          "intervals on a quadratic assignment of 7" +
          std::string( seed == 3 ? " (asymmetric)" : "" ) + ", " + ex +
          " with " + std::to_string( p ) + " workers" );
   }
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the example domains against their references

namespace {

// the largest clique of g, by Bron and Kerbosch with a pivot
std::size_t bron_kerbosch( const BitGraph & g )
{
 std::size_t best = 0;
 std::function< void( std::size_t , BitSet , BitSet ) > rec =
  [ & ]( std::size_t r , BitSet p , BitSet x ) {
   if( p.empty() && x.empty() ) {
    best = std::max( best , r );
    return;
    }
   BitSet u = p;
   for( std::size_t j = 0 ; j < u.w.size() ; ++j )
    u.w[ j ] |= x.w[ j ];
   const std::size_t piv = u.first();
   BitSet c = p;
   c.remove( g.adj[ piv ] );
   while( ! c.empty() ) {
    const std::size_t v = c.first();
    c.reset( v );
    BitSet p2 = p , x2 = x;
    p2 &= g.adj[ v ];
    x2 &= g.adj[ v ];
    rec( r + 1 , p2 , x2 );
    p.reset( v );
    x.set( v );
    }
   };
 BitSet all( g.n );
 for( std::size_t v = 0 ; v < g.n ; ++v )
  all.set( v );
 rec( 0 , all , BitSet( g.n ) );
 return( best );
 }

// the number of the injections of the pattern into the target that map
// edges to edges (and non-edges to non-edges if induced)
long count_embeddings( const BitGraph & pa , const BitGraph & ta ,
                       bool induced )
{
 std::vector< std::size_t > f( pa.n );
 std::vector< char > used( ta.n , 0 );
 std::function< long( std::size_t ) > rec = [ & ]( std::size_t k ) -> long {
  if( k == pa.n )
   return( 1 );
  long c = 0;
  for( std::size_t t = 0 ; t < ta.n ; ++t ) {
   if( used[ t ] )
    continue;
   bool ok = true;
   for( std::size_t q = 0 ; ok && ( q < k ) ; ++q ) {
    if( pa.edge( k , q ) && ! ta.edge( t , f[ q ] ) )
     ok = false;
    if( induced && ! pa.edge( k , q ) && ta.edge( t , f[ q ] ) )
     ok = false;
    }
   if( ! ok )
    continue;
   used[ t ] = 1;
   f[ k ] = t;
   c += rec( k + 1 );
   used[ t ] = 0;
   }
  return( c );
  };
 return( rec( 0 ) );
 }

// the clique that counts the evaluations of the nodes with candidates,
// i.e., the calls to expand of the algorithms of Prosser (2012), which
// solve a child with no candidate without calling it

struct ExpandCounted {

 using value_type = int;
 using node_type = MaxClique::node_type;
 static constexpr Sense sense = Sense::maximize;

 struct Worker {
  MaxClique::Worker w;
  std::uint64_t * expands;
  void cutoff( int z ) { w.cutoff( z ); }
  BasicEvaluation< int > evaluate( node_type & n ) const {
   if( ! n.p.empty() )
    ++*expands;
   return( w.evaluate( n ) );
   }
  MaxClique::Cursor children( const node_type & n ) const {
   return( w.children( n ) );
   }
  };

 const MaxClique & mc;
 std::uint64_t * expands;

 node_type root( void ) const { return( mc.root() ); }

 Worker make_worker( unsigned i ) const {
  return( Worker{ mc.make_worker( i ) , expands } );
  }

 };  // end( struct( ExpandCounted ) )

}  // end( namespace )

void test_bb_domains( const std::string & data )
{
 // the cliques: random graphs against Bron and Kerbosch, brock200_1; in a
 // light run [see light_run()] the densest graph and the search of
 // brock200_1 are left out, the file is only read
 for( std::uint64_t s = 1 ; s <= ( light_run() ? 3 : 4 ) ; ++s ) {
  const BitGraph g = BitGraph::random( 40 + 10 * s , 30 + 15 * s , s );
  const MaxClique mc( g );
  const auto r = parallel_branch_and_bound( mc , BBScheme::shared ,
                                            BasicParallelBBOptions< int >() );
  check( ( std::size_t( r.value ) == bron_kerbosch( g ) ) &&
         mc.check( *r.node ) , "max clique of a random graph " +
                               std::to_string( s ) );
  // the three numberings, with and without the Re-NUMBER
  for( const auto ord : { MaxClique::Order::degree ,
                          MaxClique::Order::degree_sum ,
                          MaxClique::Order::min_width } )
   for( const bool rn : { false , true } ) {
    MaxClique m( g , ord );
    m.renumber = rn;
    BasicBBOptions< int > q;
    q.selection = Selection::depth_first;
    q.prune_level = true;
    const auto t = branch_and_bound( m , q );
    check( ( std::size_t( t.value ) == bron_kerbosch( g ) ) &&
           m.check( *t.node ) , "max clique of a random graph " +
           std::to_string( s ) + ", numbering " +
           std::to_string( int( ord ) ) + ( rn ? " with Re-NUMBER" : "" ) );
    }
  // the lazy children of the sequential search: the same value, bound and
  // nodes evaluated, no more children built nor kept; a search stopped by
  // a node limit and resumed from the open leaves it keeps finds the same
  // value
  for( const auto sl : { Selection::depth_first , Selection::best_first } ) {
   BasicBBOptions< int > q;
   q.selection = sl;
   q.prune_level = true;
   const auto e = branch_and_bound( mc , q );
   q.lazy_children = true;
   const auto l = branch_and_bound( mc , q );
   const std::string what = "max clique of a random graph " +
    std::to_string( s ) + " with lazy children" +
    ( sl == Selection::best_first ? ", best first" : ", depth first" );
   check( ( l.value == e.value ) && ( l.bound == e.bound ) &&
          mc.check( *l.node ) &&
          ( l.stats.generated <= e.stats.generated ) &&
          ( l.stats.max_open <= e.stats.max_open ) &&
          ( l.stats.evaluated == e.stats.evaluated ) , what );
   q.node_limit = 20;
   q.keep_frontier = true;
   q.keep_open_only = true;
   const auto a = branch_and_bound( mc , q );
   BasicBBOptions< int > r = q;
   r.node_limit = 0;
   r.keep_frontier = false;
   r.keep_open_only = false;
   if( a.feasible() )
    r.incumbent = a.value;
   const auto b = branch_and_bound( mc , a.frontier , r );
   check( ( a.status == BBStatus::node_limit ) && ( b.value == e.value ) ,
          what + ", resumed" );
   // the shared, stealing and affinity searches with the lazy children:
   // the same value with 1 and 4 workers, and with 1 worker the nodes
   // that the sequential search evaluates (the shared and stealing ones)
   for( const BBScheme sc : { BBScheme::shared , BBScheme::stealing ,
                              BBScheme::affinity } )
    for( const unsigned p : { 1u , 4u } ) {
     BasicParallelBBOptions< int > r;
     r.selection = sl;
     r.prune_level = true;
     r.threads = p;
     const auto pe = parallel_branch_and_bound( mc , sc , r );
     r.lazy_children = true;
     const auto pl = parallel_branch_and_bound( mc , sc , r );
     const std::string pw = what + ", " +
      std::string( bb_scheme_name( sc ) ) + " with " + std::to_string( p ) +
      ( p == 1 ? " worker" : " workers" );
     check( ( pe.value == e.value ) && ( pl.value == e.value ) &&
            ( pl.bound == e.bound ) && mc.check( *pl.node ) , pw );
     if( ( p == 1 ) && ( sc != BBScheme::affinity ) )
      check( pl.stats.evaluated == l.stats.evaluated ,
             pw + ", the nodes of the sequential search" );
     }
   }
  // the bounds of the pruned set, depth first with prune_level and best
  // first, with the numbering by independent sets too; with
  // strict_children the coloring is used, the same nodes evaluated
  for( const auto bd : { MaxClique::Bound::infra_chromatic ,
                         MaxClique::Bound::maxsat ,
                         MaxClique::Bound::clisat } )
   for( const auto ord : { MaxClique::Order::min_width ,
                           MaxClique::Order::color_sort } )
    for( const bool df : { true , false } ) {
     MaxClique m( g , ord );
     m.bound = bd;
     BasicBBOptions< int > q;
     q.selection = df ? Selection::depth_first : Selection::best_first;
     q.prune_level = df;
     const auto t = branch_and_bound( m , q );
     check( ( std::size_t( t.value ) == bron_kerbosch( g ) ) &&
            m.check( *t.node ) , "max clique of a random graph " +
            std::to_string( s ) + ", bound " + std::to_string( int( bd ) ) +
            ", numbering " + std::to_string( int( ord ) ) +
            ( df ? ", depth first" : ", best first" ) );
     // from the initial clique, which the solution may be
     m.start = true;
     const auto w = branch_and_bound( m , q );
     const auto & k = m.solution( *w.node );
     bool clique = true;
     for( std::size_t a = 0 ; a < k.size() ; ++a )
      for( std::size_t b = a + 1 ; b < k.size() ; ++b )
       clique = clique && m.g.edge( k[ a ] , k[ b ] );
     check( ( w.value == t.value ) && clique &&
            ( int( k.size() ) == w.value ) ,
            "max clique of a random graph " + std::to_string( s ) +
            ", bound " + std::to_string( int( bd ) ) +
            " from the initial clique" );
     m.start = false;
     m.strict_children = true;
     MaxClique c( g , ord );
     c.strict_children = true;
     const auto u = branch_and_bound( m , q );
     const auto v = branch_and_bound( c , q );
     check( ( u.value == t.value ) &&
            ( u.stats.evaluated == v.stats.evaluated ) ,
            "max clique of a random graph " + std::to_string( s ) +
            ", bound " + std::to_string( int( bd ) ) +
            " with strict_children colors" );
     }
  // the bound clisat is never above maxsat at the same node and
  // incumbent: the first 20000 nodes of the tree of the coloring, depth
  // first, each with the incumbents 0, 2, 4, ... up to a quarter of the
  // vertices
  for( const auto ord : { MaxClique::Order::degree ,
                          MaxClique::Order::color_sort } ) {
   MaxClique col( g , ord ) , ms( g , ord ) , cs( g , ord );
   ms.bound = MaxClique::Bound::maxsat;
   cs.bound = MaxClique::Bound::clisat;
   std::vector< MaxClique::node_type > st{ col.root() };
   std::uint64_t nodes = 0 , above = 0;
   while( ( ! st.empty() ) && ( nodes < 20000 ) ) {
    auto n = std::move( st.back() );
    st.pop_back();
    ++nodes;
    for( int z = 0 ; 4 * z <= int( g.n ) ; z += 2 ) {
     auto x = n , y = n;
     if( cs.evaluate( x , z ).bound > ms.evaluate( y , z ).bound )
      ++above;
     }
    col.evaluate( n );
    auto cur = col.children( n );
    while( auto c = cur.next() )
     st.push_back( std::move( c->node ) );
    }
   check( above == 0 , "max clique of a random graph " +
          std::to_string( s ) + ", numbering " +
          std::to_string( int( ord ) ) + ": the bound clisat above " +
          "maxsat at " + std::to_string( above ) + " of " +
          std::to_string( nodes ) + " nodes" );
   }
  }
 if( light_run() ) {
  const BitGraph g = BitGraph::dimacs( data + "/dimacs/brock200_1.clq" );
  std::size_t deg = 0;
  for( std::size_t v = 0 ; v < g.n ; ++v )
   deg += g.degree( v );
  check( ( g.n == 200 ) && ( deg == 2 * 14834 ) ,
         "brock200_1 has 200 vertices and 14834 edges" );
  }
 else {
  const MaxClique mc( BitGraph::dimacs( data + "/dimacs/brock200_1.clq" ) );
  BasicParallelBBOptions< int > o;
  o.threads = 4;
  o.prune_level = true;
  const auto r = SkeletonBranchAndBound< MaxClique >( mc ,
                  BBRule::stack_stealing , o ).solve();
  check( ( r.value == 21 ) && mc.check( *r.node ) ,
         "brock200_1 has a clique of 21 vertices (" +
         std::to_string( r.value ) + ")" );
  // the calls to expand of MCSa/BBMC (styles 1, 3, 2) and MCSb of the
  // raw results of Prosser (2012) on brock200_1, by the sequential
  // depth-first search with prune_level from the incumbent 0; in the
  // style 1 one child fewer is evaluated, since a child takes the bound of
  // its parent when it is less than its own estimate
  const BitGraph g = BitGraph::dimacs( data + "/dimacs/brock200_1.clq" );
  const struct { MaxClique::Order o; bool rn; std::uint64_t calls; } pr[] = {
   { MaxClique::Order::degree , false , 524723 - 1 } ,
   { MaxClique::Order::degree_sum , false , 320219 } ,
   { MaxClique::Order::min_width , false , 301726 } ,
   { MaxClique::Order::degree , true , 245146 } ,
   { MaxClique::Order::degree_sum , true , 267102 } ,
   { MaxClique::Order::min_width , true , 257330 } };
  for( const auto & x : pr ) {
   MaxClique m( g , x.o );
   m.renumber = x.rn;
   std::uint64_t calls = 0;
   const ExpandCounted ec{ m , & calls };
   BasicBBOptions< int > q;
   q.selection = Selection::depth_first;
   q.prune_level = true;
   q.incumbent = 0;
   const auto t = branch_and_bound( ec , q );
   check( ( t.value == 21 ) && ( calls == x.calls ) ,
          "brock200_1, numbering " + std::to_string( int( x.o ) ) +
          ( x.rn ? " with Re-NUMBER" : "" ) + ": " +
          std::to_string( calls ) + " calls to expand, expected " +
          std::to_string( x.calls ) );
   }
  // the nodes evaluated with the bounds of the pruned set, numbering by
  // degree, by the same search (those of the coloring are 524730), and
  // from the initial clique, depth first and, with the bound maxsat, best
  // first (the coloring evaluates 391545 nodes best first either way)
  const struct {
   MaxClique::Bound b; bool start; bool df; std::uint64_t nodes;
   } pb[] = {
   { MaxClique::Bound::infra_chromatic , false , true , 115443 } ,
   { MaxClique::Bound::maxsat , false , true , 52398 } ,
   { MaxClique::Bound::clisat , false , true , 50902 } ,
   { MaxClique::Bound::coloring , true , true , 520272 } ,
   { MaxClique::Bound::infra_chromatic , true , true , 113734 } ,
   { MaxClique::Bound::maxsat , true , true , 52028 } ,
   { MaxClique::Bound::clisat , true , true , 50546 } ,
   { MaxClique::Bound::maxsat , true , false , 85392 } };
  for( const auto & x : pb ) {
   MaxClique m( g );
   m.bound = x.b;
   m.start = x.start;
   BasicBBOptions< int > q;
   q.selection = x.df ? Selection::depth_first : Selection::best_first;
   q.prune_level = x.df;
   q.incumbent = 0;
   const auto t = branch_and_bound( m , q );
   check( ( t.value == 21 ) && ( m.solution( *t.node ).size() == 21 ) &&
          ( t.stats.evaluated == x.nodes ) ,
          "brock200_1, bound " + std::to_string( int( x.b ) ) +
          ( x.start ? " from the initial clique" : "" ) +
          ( x.df ? ", depth first: " : ", best first: " ) +
          std::to_string( t.stats.evaluated ) + " nodes evaluated, " +
          "expected " + std::to_string( x.nodes ) );
   }
  }

 // the instances of Pisinger: two random knapsacks written in the format
 // of his files, read back with their items sorted and their optima
 {
  const std::string file = ( std::filesystem::temp_directory_path() /
                             ( "pbefs-knapPI-" + std::to_string(
                                 std::random_device{}() ) + ".csv" ) )
                           .string();
  std::vector< Knapsack > kk;
  {
   std::ofstream out( file );
   for( std::uint64_t h = 1 ; h <= 2 ; ++h ) {
    const Knapsack k = Knapsack::random( int( h ) , 20 , 100 , h );
    kk.push_back( k );
    out << "knapPI_9_20_100_" << h << "\nn 20\nc " << k.cap << "\nz "
        << k.optimum() << "\ntime 0.00\n";
    for( std::size_t i = k.p.size() ; i-- > 0 ; )
     out << ( 20 - i ) << ',' << k.p[ i ] << ',' << k.w[ i ] << ",0\n";
    out << "-----\n\n";
    }
   }
  for( std::size_t h = 1 ; h <= 2 ; ++h ) {
   long z = -1;
   const auto k = BasicKnapsack< long >::pisinger( file , h , & z );
   bool sorted = true;
   for( std::size_t i = 1 ; i < k.p.size() ; ++i )
    sorted = sorted && ( k.p[ i - 1 ] * k.w[ i ] >= k.p[ i ] * k.w[ i - 1 ] );
   const auto r = branch_and_bound( k );
   check( ( k.p.size() == 20 ) && sorted && ( k.cap == kk[ h - 1 ].cap ) &&
          ( z == long( kk[ h - 1 ].optimum() ) ) && ( r.value == z ) ,
          "the instance " + std::to_string( h ) + " of a file of Pisinger" );
   }
  {
   // equal ratios: the larger profit first
   std::ofstream out( file , std::ios::app );
   out << "knapPI_9_4_100_7\nn 4\nc 9\nz 9\ntime 0.00\n1,2,4,0\n"
          "2,5,5,0\n3,3,6,0\n4,1,2,0\n-----\n\n";
   }
  const auto t = BasicKnapsack< long >::pisinger( file , 7 );
  check( ( t.p == std::vector< long >{ 5 , 3 , 2 , 1 } ) &&
         ( t.w == std::vector< long >{ 5 , 6 , 4 , 2 } ) ,
         "the items of Pisinger by ratio, the larger profit first on ties" );
  bool thrown = false;
  try {
   ( void ) BasicKnapsack< long >::pisinger( file , 3 );
   }
  catch( const std::runtime_error & ) {
   thrown = true;
   }
  check( thrown , "no instance 3 in the file of Pisinger" );
  std::filesystem::remove( file );
  }

 // the bound U2 of Martello and Toth: between the optimum and the bound of
 // Dantzig at the root, and the optimum by each selection, in the binary
 // tree and in the tree of the subsets by their next item
 for( std::uint64_t h = 1 ; h <= 6 ; ++h ) {
  BasicKnapsack< long > k = BasicKnapsack< long >::random( int( h % 3 ) ,
                                                          30 , 200 , h );
  const long opt = k.optimum();
  BasicKnapsack< long > d = k;
  k.martello_toth = true;
  auto root = k.root();
  auto rd = d.root();
  const auto ek = k.evaluate( root );
  const auto ed = d.evaluate( rd );
  check( ( ek.bound <= ed.bound ) && ( ek.bound >= opt ) ,
         "knapsack " + std::to_string( h ) + ": U2 " +
         std::to_string( ek.bound ) + " between the optimum " +
         std::to_string( opt ) + " and Dantzig " +
         std::to_string( ed.bound ) );
  for( const bool nary : { false , true } )
   for( const Selection sel : { Selection::best_first ,
                                Selection::depth_first ,
                                Selection::breadth_first } ) {
    k.nary = nary;
    d.nary = nary;
    BasicBBOptions< long > q;
    q.selection = sel;
    const auto r = branch_and_bound( k , q );
    const auto rr = branch_and_bound( d , q );
    check( ( r.value == opt ) && k.check( *r.node , r.value ) &&
           ( rr.value == opt ) && d.check( *rr.node , rr.value ) ,
           "knapsack " + std::to_string( h ) + " with U2" +
           ( nary ? ", the subsets by their next item" : "" ) +
           ", selection " + std::to_string( int( sel ) ) + ": " +
           std::to_string( r.stats.evaluated ) + " evaluations, " +
           std::to_string( rr.stats.evaluated ) + " with Dantzig" );
    }
  }

 // the common subgraphs: against the cliques of the modular product
 for( std::uint64_t s = 1 ; s <= 4 ; ++s ) {
  MaxCommonSubgraph mcs;
  mcs.g = BitGraph::random( 7 + s % 2 , 40 , s );
  mcs.h = BitGraph::random( 8 , 50 , 10 + s );
  const MaxClique mp( mcs.modular_product() );
  const auto c = branch_and_bound( mp );
  for( const BBScheme sc : { BBScheme::sequential ,
                             BBScheme::stack_stealing ,
                             BBScheme::distributed } ) {
   BasicParallelBBOptions< int > o;
   o.threads = 3;
   const auto r = parallel_branch_and_bound( mcs , sc , o );
   check( ( r.value == c.value ) && mcs.check( *r.node ) &&
          ( int( r.node->match.size() ) == r.value ) ,
          "common subgraph " + std::to_string( s ) + " of " +
          std::to_string( r.value ) + " vertices, as the modular product, " +
          std::string( bb_scheme_name( sc ) ) );
   }
  }

 // the subgraph isomorphisms: decide and count against the enumeration
 for( std::uint64_t s = 1 ; s <= 6 ; ++s ) {
  SubgraphIsomorphism si;
  si.target = BitGraph::random( 9 , 45 , 20 + s );
  si.pattern = BitGraph::random( 4 + s % 2 , 50 , 40 + s );
  si.induced = ( s % 3 == 0 );
  const long cnt = count_embeddings( si.pattern , si.target , si.induced );
  for( const BBScheme sc : { BBScheme::sequential , BBScheme::shared ,
                             BBScheme::depth_bounded ,
                             BBScheme::stack_stealing } ) {
   BasicParallelBBOptions< int > o;
   o.threads = 3;
   o.mode = BBMode::enumerate;
   const auto e = parallel_branch_and_bound( si , sc , o );
   check( long( e.stats.solutions ) == cnt ,
          "subgraph isomorphism " + std::to_string( s ) + ": " +
          std::to_string( e.stats.solutions ) + " of " +
          std::to_string( cnt ) + " embeddings, " +
          std::string( bb_scheme_name( sc ) ) );
   o.mode = BBMode::decide;
   const auto d = parallel_branch_and_bound( si , sc , o );
   check( ( d.status == ( cnt ? BBStatus::optimal : BBStatus::infeasible ) ) &&
          ( ! cnt || ( d.node && si.check( *d.node ) ) ) ,
          "subgraph isomorphism " + std::to_string( s ) + " decided, " +
          std::string( bb_scheme_name( sc ) ) );
   }
  }

 // QAPLIB, with their published optima; nug12, of 34116 nodes, not in a
 // light run
 const std::pair< const char * , long > qaps[] = {
  { "chr12a" , 9552 } , { "had12" , 1652 } , { "nug12" , 578 } };
 for( const auto & [ name , opt ] : qaps ) {
  if( light_run() && ( std::string( name ) == "nug12" ) )
   continue;
  const QAP q = QAP::qaplib( data + "/qaplib/" + name + ".dat" );
  BasicParallelBBOptions< long > o;
  o.threads = 4;
  o.incumbent = opt + 1;
  const auto r = SkeletonBranchAndBound< QAP >( q , BBRule::stack_stealing ,
                                                o ).solve();
  check( ( r.value == opt ) && r.node && ( q.cost( *r.node ) == opt ) ,
         std::string( name ) + " has the optimum " + std::to_string( opt ) +
         " (" + std::to_string( r.value ) + ", " +
         std::to_string( r.stats.evaluated ) + " nodes)" );
  }

 // the flowshops: small ones against the enumeration, every bound and
 // branching, and ta001 with the two-machine bound
 for( std::uint64_t s = 1 ; s <= 4 ; ++s ) {
  Flowshop f = Flowshop::random( 7 , 4 , 50 + s );
  const int opt = brute_flowshop( f );
  for( const auto bd : { Flowshop::Bound::one_machine ,
                         Flowshop::Bound::two_machine } )
   for( const auto br : { Flowshop::Branching::forward ,
                          Flowshop::Branching::backward ,
                          Flowshop::Branching::alternate ,
                          Flowshop::Branching::dynamic ,
                          Flowshop::Branching::max_sum ,
                          Flowshop::Branching::min_min } ) {
    f.bound = bd;
    f.branching = br;
    const auto r = parallel_branch_and_bound( f , BBScheme::shared ,
                                        BasicParallelBBOptions< int >() );
    check( ( r.value == opt ) && r.node &&
           ( f.makespan( f.sequence( *r.node ) ) == opt ) ,
           "flowshop " + std::to_string( s ) + ", bound " +
           std::to_string( int( bd ) + 1 ) + ", branching " +
           std::to_string( int( br ) ) );
    }
  }
 {
  Flowshop f = Flowshop::taillard( 1 );
  f.branching = Flowshop::Branching::dynamic;
  BasicParallelBBOptions< int > o;
  o.threads = 4;
  o.incumbent = Flowshop::taillard_optimum( 1 ) + 1;
  const auto r = SkeletonBranchAndBound< Flowshop >( f ,
                  BBRule::stack_stealing , o ).solve();
  check( ( r.value == 1278 ) && r.node &&
         ( f.makespan( f.sequence( *r.node ) ) == 1278 ) ,
         "ta001 has the makespan 1278 (" + std::to_string( r.value ) +
         ", " + std::to_string( r.stats.evaluated ) + " nodes)" );
  }

 // UTS: the sizes of the trees against the plain recursion
 for( const UTS & u : { UTS::geometric( UTS::Shape::linear , 4 , 12 , 34 ) ,
                        UTS::geometric( UTS::Shape::cyclic , 3 , 5 , 50 ) ,
                        UTS::binomial_tree( 200 , 4 , 0.24 , 42 ) } ) {
  const long n = u.count( u.root() );
  for( const BBScheme sc : { BBScheme::sequential , BBScheme::stealing ,
                             BBScheme::budget , BBScheme::ordered } ) {
   BasicParallelBBOptions< long > o;
   o.threads = 4;
   o.mode = BBMode::enumerate;
   o.indexed = true;
   const auto r = parallel_branch_and_bound( u , sc , o );
   check( long( r.stats.solutions ) == n ,
          "UTS of " + std::to_string( n ) + " nodes (" +
          std::to_string( r.stats.solutions ) + "), " +
          std::string( bb_scheme_name( sc ) ) );
   }
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// an evaluator that throws: every scheme, the farm, the race and the
// intervals must stop all their workers and throw the exception of the
// evaluator again, which a watchdog checks they do in bounded time

namespace {

// the problem q whose evaluators throw std::domain_error at the call k of
// evaluate( n ), or of branch( n , sink ) and child( n , k ) with
// in_branch, counted from 1 over all the workers, and with every at each
// later call too

template< class Q >
struct Throwing {

 using node_type = typename Q::node_type;
 using value_type = bb_value_t< Q >;

 static constexpr Sense sense = Q::sense;

 using Inner = decltype( detail::bb_worker( std::declval< const Q & >() ,
                                            0u ) );

 struct Worker {
  Inner w;
  const Throwing * t;

  void cutoff( value_type z )
   requires requires( Inner & x ) { x.cutoff( z ); } {
   w.cutoff( z );
   }

  BasicEvaluation< value_type > evaluate( node_type & n ) {
   t->tick( false );
   return( w.evaluate( n ) );
   }

  template< class F >
  void branch( const node_type & n , F && f ) {
   t->tick( true );
   w.branch( n , std::forward< F >( f ) );
   }

  auto child( const node_type & n , std::size_t k )
   requires requires( Inner & x ) { x.child( n , k ); } {
   t->tick( true );
   return( w.child( n , k ) );
   }
  };

 const Q & q;
 std::atomic< std::uint64_t > & calls;
 std::uint64_t k;
 bool in_branch = false;
 bool every = false;

 node_type root( void ) const { return( q.root() ); }

 Worker make_worker( unsigned i ) const {
  return( Worker{ detail::bb_worker( q , i ) , this } );
  }

 std::size_t arity( unsigned d ) const
  requires requires( const Q & x ) { x.arity( d ); } {
  return( q.arity( d ) );
  }

 std::uint64_t hash( const node_type & n ) const
  requires HashedBranchAndBound< Q > {
  return( q.hash( n ) );
  }

 void serialize( const node_type & n , std::vector< char > & out ) const
  requires requires( const Q & x ) { x.serialize( n , out ); } {
  q.serialize( n , out );
  }

 node_type deserialize( const char * & in ) const
  requires requires( const Q & x ) { x.deserialize( in ); } {
  return( q.deserialize( in ) );
  }

 void tick( bool branching ) const {
  if( branching != in_branch )
   return;
  const std::uint64_t c = ++calls;
  if( ( c == k ) || ( every && ( c > k ) ) )
   throw( std::domain_error( "Throwing::tick: call " +
                             std::to_string( c ) ) );
  }

 };  // end( struct( Throwing ) )

// the ways of throwing: at the call k of evaluate or branch, once or at
// every later call too
struct Throw {
 std::uint64_t k;
 bool in_branch;
 bool every;
 };

const std::vector< Throw > throws = { { 1 , false , false } ,
                                      { 10 , false , false } ,
                                      { 40 , false , false } ,
                                      { 10 , true , false } ,
                                      { 10 , false , true } };

std::string throw_name( const Throw & t )
{
 return( std::string( t.in_branch ? "branch" : "evaluate" ) + " call " +
         std::to_string( t.k ) + ( t.every ? " and later" : "" ) );
 }

}  // end( namespace )

template< class Executor >
void test_bb_throw( const std::string & )
{
 const std::string ex = ex_name< Executor >();
 const Knapsack kp = small_knapsacks().at( 2 );
 const Flowshop f = Flowshop::random( 7 , 4 , 3 );
 for( const Throw & t : throws ) {
  const std::string tag = throw_name( t ) + " on " + ex;
  std::atomic< std::uint64_t > calls{ 0 };
  const Throwing< Knapsack > q{ kp , calls , t.k , t.in_branch , t.every };
  ParallelBBOptions o;
  o.threads = 4;
  for( std::size_t s = 0 ; s < 11 ; ++s ) {
   const BBScheme sc = BBScheme( s );
   const std::string what = std::string( bb_scheme_name( sc ) ) + ", " +
                            tag;
   calls = 0;
   check( throws_domain_error( [ & ] {
           return( parallel_branch_and_bound< Throwing< Knapsack > ,
                                              Executor >( q , sc , o ) );
           } , what ) , "the exception of " + what );
   }

  calls = 0;
  check( throws_domain_error( [ & ] {
          return( FarmBranchAndBound< Throwing< Knapsack > , Executor >(
                   q , o ).solve() );
          } , "farm, " + tag ) , "the exception of the farm, " + tag );

  ParallelBBOptions r = o;
  r.race.resize( 3 );
  r.race[ 1 ].selection = Selection::depth_first;
  r.race[ 2 ].selection = Selection::plunging;
  r.race_nodes = 20;
  calls = 0;
  check( throws_domain_error( [ & ] {
          return( parallel_branch_and_bound< Throwing< Knapsack > ,
                                             Executor >( q ,
                                              BBScheme::shared , r ) );
          } , "race, " + tag ) , "the exception of the race, " + tag );

  std::atomic< std::uint64_t > fcalls{ 0 };
  const Throwing< Flowshop > qf{ f , fcalls , t.k , t.in_branch ,
                                 t.every };
  BasicParallelBBOptions< int > of;
  of.threads = 4;
  check( throws_domain_error( [ & ] {
          return( IntervalBranchAndBound< Throwing< Flowshop > , Executor >(
                   qf , of ).solve() );
          } , "intervals, " + tag ) ,
         "the exception of the intervals, " + tag );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the master-hub-worker search over MPI

#ifdef PBEFS_HAS_MPI
void test_bb_hub_mpi( const std::string & )
{
 int np;
 MPI_Comm_size( MPI_COMM_WORLD , & np );
 // with need_work 6 a hub whose cluster sums more than 6 open nodes may
 // has no worker above 6, and tells the master, which tries the next hub
 for( const std::size_t need : { std::size_t( 2 ) , std::size_t( 6 ) } )
  for( const unsigned cluster : { 1u , 2u , 4u } )
   for( const Knapsack & kp : small_knapsacks() ) {
    const long opt = kp.optimum();
    BBHubParams h;
    h.cluster = cluster;
    h.unit_work = 3;
    h.need_work = need;
    h.elite = cluster;
    ParallelBBOptions o;
    const auto s = MPIHubBranchAndBoundSearch< Knapsack >( kp , o ,
                                                           h ).solve();
    check( ( s.status == BBStatus::optimal ) && ( long( s.value ) == opt ) &&
           s.node && kp.check( *s.node , s.value ) ,
           "hubs of " + std::to_string( cluster ) + ", need_work " +
           std::to_string( need ) + " on " + std::to_string( np ) +
           " processes: optimum " + std::to_string( opt ) );
    o.node_limit = 20;
    const auto l = MPIHubBranchAndBoundSearch< Knapsack >( kp , o ,
                                                           h ).solve();
    check( l.bound >= opt - 1e-6 , "hubs: the bound of a stopped search" );
    }
 const UTS u = UTS::geometric( UTS::Shape::fixed , 4 , 6 , 19 );
 const long n = u.count( u.root() );
 BasicParallelBBOptions< long > o;
 o.mode = BBMode::enumerate;
 BBHubParams h;
 h.cluster = 2;
 const auto s = MPIHubBranchAndBoundSearch< UTS >( u , o , h ).solve();
 check( long( s.stats.solutions ) == n ,
        "hubs: the " + std::to_string( n ) + " nodes of a tree of UTS (" +
        std::to_string( s.stats.solutions ) + ")" );
 }

// an evaluator that throws over MPI, in both searches: the process whose
// evaluator throws throws its exception again, and the others
// std::runtime_error, all within the watchdog

void test_bb_throw_mpi( const std::string & )
{
 int np;
 MPI_Comm_size( MPI_COMM_WORLD , & np );
 const Knapsack kp = small_knapsacks().at( 2 );
 for( const Throw & t : throws ) {
  if( t.k > 10 )                       // the calls of each process
   continue;
  std::atomic< std::uint64_t > calls{ 0 };
  const Throwing< Knapsack > q{ kp , calls , t.k , t.in_branch , t.every };
  for( const bool hub : { false , true } ) {
   const std::string what = std::string( hub ? "hubs" : "MPI B&B" ) +
                            " on " + std::to_string( np ) +
                            " processes, " + throw_name( t );
   calls = 0;
   int mine[ 2 ] = { 0 , 1 };       // the evaluator's, none
   within( 120 , what , [ & ] {
    try {
     ParallelBBOptions o;
     o.batch = 4;
     if( hub ) {
      BBHubParams h;
      h.cluster = 2;
      h.unit_work = 3;
      ( void ) MPIHubBranchAndBoundSearch< Throwing< Knapsack > >( q , o ,
                                                                   h ).solve();
      }
     else
      ( void ) MPIBranchAndBoundSearch< Throwing< Knapsack > >( q ,
                                                                o ).solve();
     }
    catch( const std::domain_error & ) {
     mine[ 0 ] = 1;
     mine[ 1 ] = 0;
     }
    catch( const std::runtime_error & ) {
     mine[ 1 ] = 0;
     }
    } );
   int any[ 2 ];
   MPI_Allreduce( mine , any , 2 , MPI_INT , MPI_MAX , MPI_COMM_WORLD );
   check( ( any[ 0 ] == 1 ) && ( any[ 1 ] == 0 ) ,
          "the exception of " + what );
   }
  }
 }
#endif

/*--------------------------------------------------------------------------*/
/*------------------------- THE CASES OF THE TESTER ------------------------*/
/*--------------------------------------------------------------------------*/

void test_bb_skeleton_thread( const std::string & d ) {
 test_bb_skeleton< ADS::ThreadPool >( d ); }

void test_bb_interval_thread( const std::string & d ) {
 test_bb_interval< ADS::ThreadPool >( d ); }

void test_bb_throw_thread( const std::string & d ) {
 test_bb_throw< ADS::ThreadPool >( d ); }

#ifdef PBEFS_HAS_OPENMP
void test_bb_skeleton_openmp( const std::string & d ) {
 test_bb_skeleton< ADS::OpenMPExecutor >( d ); }

void test_bb_interval_openmp( const std::string & d ) {
 test_bb_interval< ADS::OpenMPExecutor >( d ); }

void test_bb_throw_openmp( const std::string & d ) {
 test_bb_throw< ADS::OpenMPExecutor >( d ); }
#endif

#ifdef PBEFS_HAS_FASTFLOW
void test_bb_skeleton_fastflow( const std::string & d ) {
 test_bb_skeleton< ADS::FastFlowExecutor >( d ); }

void test_bb_interval_fastflow( const std::string & d ) {
 test_bb_interval< ADS::FastFlowExecutor >( d ); }

void test_bb_throw_fastflow( const std::string & d ) {
 test_bb_throw< ADS::FastFlowExecutor >( d ); }
#endif

/*--------------------------------------------------------------------------*/
/*---------------------------- End File bnb.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
