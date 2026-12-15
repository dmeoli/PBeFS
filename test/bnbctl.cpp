/*--------------------------------------------------------------------------*/
/*---------------------------- File bnbctl.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS for the control of a Branch-and-Bound
 * (B&B) while it runs: the stop of every search at a failed evaluation
 * [see BasicEvaluation::error], the Executor lent to the races and to the
 * incremental B&B, on the knapsacks, and the grain of the tasks of the
 * skeletons [see BasicParallelBBOptions::adaptive_granularity].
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

#include <condition_variable>

#include <cstdint>

#include <cstdlib>

#include <filesystem>

#include <iostream>

#include <mutex>

#include <optional>

#include <random>

#include <stdexcept>

#include <string>

#include <thread>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/bnb/BBCheckpoint.h"

#include "PBeFS/bnb/BranchAndBoundScheme.h"

#include "PBeFS/bnb/DeterministicBranchAndBound.h"

#include "PBeFS/bnb/FarmBranchAndBound.h"

#include "PBeFS/bnb/IncrementalBranchAndBound.h"

#include "PBeFS/bnb/Knapsack.h"

#include "PBeFS/bnb/SkeletonBranchAndBound.h"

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
// the nodes whose evaluation failed, in the order of the failures

template< class Node >
struct FailLog {
 std::mutex m;
 std::vector< Node > nodes;
 };

/*--------------------------------------------------------------------------*/
// the problem q whose evaluation fails, with the code 42, at the call k of
// evaluate( n ) (0 for never), counted from 1 over all the workers (only
// over the worker only if it is not -1), and with every at each later call
// too

template< class Q >
struct Failing {

 using node_type = typename Q::node_type;
 using value_type = bb_value_t< Q >;

 static constexpr Sense sense = Q::sense;

 using Inner = decltype( detail::bb_worker( std::declval< const Q & >() ,
                                            0u ) );

 struct Worker {
  Inner w;
  const Failing * f;
  unsigned i;

  void cutoff( value_type z )
   requires requires( Inner & x ) { x.cutoff( z ); } {
   w.cutoff( z );
   }

  BasicEvaluation< value_type > evaluate( node_type & n ) {
   BasicEvaluation< value_type > e = w.evaluate( n );
   f->tick( n , i , e );
   return( e );
   }

  template< class F >
  void branch( const node_type & n , F && g ) {
   w.branch( n , std::forward< F >( g ) );
   }

  auto child( const node_type & n , std::size_t k )
   requires requires( Inner & x ) { x.child( n , k ); } {
   return( w.child( n , k ) );
   }
  };

 const Q & q;
 std::atomic< std::uint64_t > & calls;
 FailLog< node_type > & log;
 std::uint64_t k = 0;
 bool every = false;
 int only = -1;

 node_type root( void ) const { return( q.root() ); }

 Worker make_worker( unsigned i ) const {
  return( Worker{ detail::bb_worker( q , i ) , this , i } );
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

 void tick( const node_type & n , unsigned i ,
            BasicEvaluation< value_type > & e ) const {
  if( ( only >= 0 ) && ( int( i ) != only ) )
   return;
  const std::uint64_t c = ++calls;
  if( ( k == 0 ) || ( ( c != k ) && ! ( every && ( c > k ) ) ) )
   return;
  e.error = true;
  e.error_code = 42;
  std::lock_guard< std::mutex > guard( log.m );
  log.nodes.push_back( n );
  }

 };  // end( struct( Failing ) )

/*--------------------------------------------------------------------------*/
// true if the two nodes of a knapsack are the same

bool same( const Knapsack::node_type & a , const Knapsack::node_type & b )
{
 return( ( a.k == b.k ) && ( a.weight == b.weight ) &&
         ( a.profit == b.profit ) && ( a.items( 64 ) == b.items( 64 ) ) );
 }

/*--------------------------------------------------------------------------*/
// runs f, ending the tester with a failure if f has not returned after the
// given seconds, so that a search that hangs fails its case

template< class F >
void within( int seconds , const std::string & what , F && f )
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

/*--------------------------------------------------------------------------*/
// the ways of failing: at the call k of evaluate, once or at every later
// call too

struct Fail {
 std::uint64_t k;
 bool every;
 };

const std::vector< Fail > fails = { { 1 , false } , { 10 , false } ,
                                    { 40 , false } , { 10 , true } };

std::string fail_name( const Fail & f )
{
 return( "evaluate call " + std::to_string( f.k ) +
         ( f.every ? " and later" : "" ) );
 }

/*--------------------------------------------------------------------------*/
// checks the Solution s of a search whose evaluation failed as f says, the
// evaluations being counted by calls and the failures by log: aborted, the
// bound not proven, the first failure reported (the only one, if once),
// if once no evaluation after it, and so fewer evaluations than the full
// ones of the search without failures, when the search evaluates one node
// at a time (inflight false), and an incumbent that is a feasible solution
// of kp; with more evaluations at a time, the other workers go on until
// the failing one has returned from evaluate( n ) and set the stop, and a
// stall of that worker (e.g., preempted by the system) lets them evaluate
// the rest of the tree, so that no count bounds them

template< class S >
void check_abort( const S & s , const Knapsack & kp , const Fail & f ,
                  std::uint64_t calls ,
                  FailLog< Knapsack::node_type > & log , bool inflight ,
                  std::uint64_t full , const std::string & what )
{
 std::lock_guard< std::mutex > guard( log.m );
 bool first = false;
 if( s.error && ! log.nodes.empty() ) {
  if( f.every ) {
   for( const auto & n : log.nodes )
    first = first || same( s.error->node , n );
   }
  else
   first = ( log.nodes.size() == 1 ) &&
           same( s.error->node , log.nodes.front() );
  }
 const std::uint64_t after = calls > f.k ? calls - f.k : 0;
 check( ( s.status == BBStatus::aborted ) && ( ! s.bound_proven() ) &&
        s.error && ( s.error->code == 42 ) && first &&
        ( f.every || inflight || ( after == 0 ) ) &&
        ( inflight || ( calls < full ) ) &&
        ( ( ! s.node ) || kp.check( *s.node , s.value ) ) ,
        what + ": aborted, the first failure, " +
        std::to_string( after ) + " evaluations after it" );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*------------------------------- THE CASES --------------------------------*/
/*--------------------------------------------------------------------------*/
// an evaluation that fails: every scheme, the farm, the race, the
// checkpoints and the incremental B&B with 1 and 4 workers stop, return
// BBStatus::aborted with the first failure, with 1 worker evaluate no node
// after it and in all fewer nodes than without failures, all within a
// watchdog

template< class Executor >
void test_bb_abort( const std::string & )
{
 const std::string ex = executor_name< Executor >();
 const Knapsack kp = Knapsack::random( 2 , 30 , 1000 , 202 );
 using Q = Failing< Knapsack >;
 std::uint64_t full = 0;               // the evaluations without failures
 {
  std::atomic< std::uint64_t > calls{ 0 };
  FailLog< Knapsack::node_type > log;
  const Q q{ kp , calls , log };
  ( void ) parallel_branch_and_bound< Q , Executor >( q ,
                                                      BBScheme::sequential ,
                                                      ParallelBBOptions() );
  full = calls.load();
  }
 for( const unsigned p : { 1u , 4u } )
  for( const Fail & f : fails ) {
   const std::string tag = fail_name( f ) + ", " + std::to_string( p ) +
                           " workers on " + ex;
   std::atomic< std::uint64_t > calls{ 0 };
   FailLog< Knapsack::node_type > log;
   const Q q{ kp , calls , log , f.k , f.every };
   const auto reset = [ & ] {
    calls = 0;
    std::lock_guard< std::mutex > guard( log.m );
    log.nodes.clear();
    };
   ParallelBBOptions o;
   o.threads = p;
   for( std::size_t sc = 0 ; sc < 12 ; ++sc ) {
    const BBScheme s = BBScheme( sc );
    const std::string what = std::string( bb_scheme_name( s ) ) + ", " +
                             tag;
    reset();
    within( 120 , what , [ & ] {
     const auto r = parallel_branch_and_bound< Q , Executor >( q , s , o );
     check_abort( r , kp , f , calls.load() , log , p > 1 , full , what );
     } );
    }

   reset();
   within( 120 , "farm, " + tag , [ & ] {
    const auto r = FarmBranchAndBound< Q , Executor >( q , o ).solve();
    check_abort( r , kp , f , calls.load() , log , p > 1 , full ,
                 "farm, " + tag );
    } );

   ParallelBBOptions r = o;
   r.race.resize( 3 );
   r.race[ 1 ].selection = Selection::depth_first;
   r.race[ 2 ].selection = Selection::plunging;
   r.race_nodes = 20;
   reset();
   within( 120 , "race, " + tag , [ & ] {
    const auto x = parallel_branch_and_bound< Q , Executor >(
                    q , BBScheme::shared , r );
    check_abort( x , kp , f , calls.load() , log , true , full ,
                 "race, " + tag );
    } );

   // the checkpoints: the file keeps the checkpoint before the segment
   // that failed, from which a run with no failure ends at the optimum
   const std::string file = ( std::filesystem::temp_directory_path() /
                              ( "pbefs-bb-abort-" + ex + "-" +
                                std::to_string( p ) + ".ckpt" ) ).string();
   std::filesystem::remove( file );
   reset();
   within( 120 , "checkpoints, " + tag , [ & ] {
    const auto search = [ & ]( const Q & x , const auto & so , auto && st ) {
     return( parallel_branch_and_bound< Q , Executor >(
              x , BBScheme::shared , so , std::move( st ) ) );
     };
    const auto c = checkpointed_branch_and_bound( q , o , search , file ,
                                                  15 );
    check_abort( c , kp , f , calls.load() , log , p > 1 , full ,
                 "checkpoints, " + tag );
    Q ok{ kp , calls , log };
    const auto d = checkpointed_branch_and_bound( ok , o , search , file ,
                                                  15 );
    check( ( d.status == BBStatus::optimal ) &&
           ( long( d.value ) == kp.optimum() ) ,
           "checkpoints, " + tag + ": resumed to the optimum" );
    } );
   std::filesystem::remove( file );

   // the incremental B&B: the tree is lost, and the next solve() is from
   // the root
   for( const BBScheme s : { BBScheme::sequential , BBScheme::shared } ) {
    const std::string what = std::string( "incremental by " ) +
                             std::string( bb_scheme_name( s ) ) + ", " + tag;
    reset();
    Q x{ kp , calls , log , f.k , f.every };
    IncrementalBranchAndBound< Q , Executor > inc( x , o , s );
    within( 120 , what , [ & ] {
     const auto a = inc.solve();
     check_abort( a , kp , f , calls.load() , log , p > 1 , full , what );
     x.k = 0;
     const auto b = inc.solve();
     check( ( b.status == BBStatus::optimal ) &&
            ( long( b.value ) == kp.optimum() ) && ( inc.size() > 0 ) ,
            what + ": the next solve() from the root" );
     } );
    }
  }
 }

/*--------------------------------------------------------------------------*/
// one Executor of 4 threads lent to 100 searches with and without a race
// and to 100 solves of two incremental B&Bs: each gives the optimum of the
// same search on threads of its own, and with the deterministic scheme and
// no race also its counts, its bound and its node; an Executor with fewer
// threads than the workers or than the racers is refused

template< class Executor >
void test_bb_executor( const std::string & )
{
 const std::string ex = executor_name< Executor >();
 constexpr unsigned p = 4;
 Executor lent( p );
 Knapsack kp = Knapsack::random( 2 , 30 , 1000 , 202 );
 kp.explicit_children = true;
 ParallelBBOptions o;
 o.threads = p;
 ParallelBBOptions r = o;
 r.race.resize( 3 );
 r.race[ 1 ].selection = Selection::depth_first;
 r.race[ 2 ].selection = Selection::plunging;
 r.race_nodes = 20;
 const auto same_run = [ & ]( const auto & a , const auto & b , bool all ) {
  bool ok = ( a.status == BBStatus::optimal ) &&
            ( b.status == BBStatus::optimal ) && ( a.value == b.value ) &&
            ( long( a.value ) == kp.optimum() );
  if( all )
   ok = ok && ( a.bound == b.bound ) &&
        ( a.stats.evaluated == b.stats.evaluated ) &&
        ( a.stats.branched == b.stats.branched ) &&
        ( a.stats.generated == b.stats.generated ) && a.node && b.node &&
        same( *a.node , *b.node );
  return( ok );
  };

 // the searches, a race every other 6
 const BBScheme schemes[] = { BBScheme::deterministic , BBScheme::shared ,
                              BBScheme::selfsplit , BBScheme::stealing ,
                              BBScheme::budget , BBScheme::affinity };
 int bad = 0;
 for( int i = 0 ; i < 100 ; ++i ) {
  const BBScheme s = schemes[ i % 6 ];
  const bool race = ( i / 6 ) % 2 == 1;
  const ParallelBBOptions & so = race ? r : o;
  const auto a = parallel_branch_and_bound< Knapsack , Executor ,
                                            NullObserver >(
                  kp , s , so , std::nullopt , nullptr , nullptr , & lent );
  const auto b = parallel_branch_and_bound< Knapsack , Executor >( kp , s ,
                                                                    so );
  bad += ! same_run( a , b , ( s == BBScheme::deterministic ) && ! race );
  }
 check( bad == 0 , "100 searches and races on one lent Executor of 4 "
                   "threads, as on their own, " + ex );

 // the incremental B&Bs, after random changes of the knapsack
 for( const bool race : { false , true } ) {
  const BBScheme s = race ? BBScheme::shared : BBScheme::deterministic;
  IncrementalBranchAndBound< Knapsack , Executor > h( kp , race ? r : o ,
                                                      s );
  IncrementalBranchAndBound< Knapsack , Executor > g( kp , race ? r : o ,
                                                      s );
  h.set_executor( lent );
  std::mt19937_64 gen( 7 );
  bad = 0;
  for( int i = 0 ; i < 50 ; ++i ) {
   if( i > 0 )
    for( const auto & e : kp.random_changes( gen , 2 ) ) {
     h.on( e );
     g.on( e );
     }
   bad += ! same_run( h.solve() , g.solve() , ! race );
   }
  check( bad == 0 , std::string( "50 incremental solves by " ) +
                    ( race ? "a race and shared" : "deterministic" ) +
                    " on one lent Executor, as on their own, " + ex );
  }

 // the Executors too small
 Executor small( 2 );
 const auto refused = [ & ]( BBScheme s , const ParallelBBOptions & so ) {
  try {
   ( void ) parallel_branch_and_bound< Knapsack , Executor , NullObserver >(
             kp , s , so , std::nullopt , nullptr , nullptr , & small );
   }
  catch( const std::invalid_argument & ) {
   return( true );
   }
  return( false );
  };
 ParallelBBOptions r2 = r;
 r2.threads = 2;
 IncrementalBranchAndBound< Knapsack , Executor > h( kp , o ,
                                                     BBScheme::shared );
 h.set_executor( small );
 bool inc = false;
 try {
  ( void ) h.solve();
  }
 catch( const std::invalid_argument & ) {
  inc = true;
  }
 check( refused( BBScheme::shared , o ) &&
        refused( BBScheme::shared , r2 ) &&
        refused( BBScheme::sequential , r2 ) &&
        ! refused( BBScheme::sequential , o ) &&
        ! refused( BBScheme::deterministic , [ & ] {
          ParallelBBOptions x = o;
          x.threads = 2;
          return( x );
          }() ) && inc ,
        "an Executor of 2 threads refused for 4 workers and for a race of "
        "3, also in the incremental B&B, " + ex );
 }

/*--------------------------------------------------------------------------*/
// a complete binary tree of the given depth, to minimize, whose nodes have
// the bound 1 and whose leaves have the value 2 but the last one, of value
// 1, so that a depth-first search evaluates all of it; an evaluation spins
// for spin microseconds

struct SpinTree {

 using value_type = long;
 static constexpr Sense sense = Sense::minimize;

 struct node_type {
  std::uint64_t path = 0;                       // the choices, 1 the right
  unsigned depth = 0;                           // its depth
  };

 unsigned depth;
 double spin;

 node_type root( void ) const { return( node_type{} ); }

 BasicEvaluation< long > evaluate( node_type & n ) const {
  const auto t0 = std::chrono::steady_clock::now();
  while( std::chrono::duration< double , std::micro >(
          std::chrono::steady_clock::now() - t0 ).count() < spin ) {}
  BasicEvaluation< long > e;
  e.bound = 1;
  if( n.depth == depth )
   e.feasible = ( n.path + 1 == ( std::uint64_t( 1 ) << depth ) ) ? 1 : 2;
  return( e );
  }

 template< class F >
 void branch( const node_type & n , F && f ) const {
  if( n.depth == depth )
   return;
  for( std::uint64_t k = 0 ; k < 2 ; ++k )
   f( node_type{ 2 * n.path + k , n.depth + 1 } , 1L );
  }
 };

/*--------------------------------------------------------------------------*/
// adaptive_granularity: off, the budget and the depth-bounded skeletons
// count as without it, whatever adaptive_task_ms; on, they give the
// optimum, and the budget (the spawn depth) of the workers moves from the
// one given toward a task of adaptive_task_ms, smaller (deeper) on a tree
// whose evaluations spin for 100 microseconds than on one whose
// evaluations do not; the deterministic search ignores it

template< class Executor >
void test_bb_grain( const std::string & )
{
 const std::string ex = executor_name< Executor >();
 const SpinTree slow{ 10 , 100 } , fast{ 10 , 0 };
 using S = SkeletonBranchAndBound< SpinTree , Executor >;
 using O = typename S::Options;
 for( const BBRule r : { BBRule::budget , BBRule::depth_bounded } ) {
  const std::string rule = r == BBRule::budget ? "budget" : "depth-bounded";
  for( const unsigned p : { 1u , 2u } ) {
   const std::string tag = rule + ", " + std::to_string( p ) +
                           " workers on " + ex;
   O o;
   o.threads = p;
   o.budget = 1000;
   o.spawn_depth = 2;
   O x = o;
   x.adaptive_task_ms = 0.5;
   const auto a = S( fast , r , o ).solve();
   const auto b = S( fast , r , x ).solve();
   check( ( a.value == 1 ) && ( a.stats.grain == 0 ) &&
          ( p > 1 || ( ( a.stats.evaluated == b.stats.evaluated ) &&
                       ( a.stats.generated == b.stats.generated ) &&
                       ( a.stats.sent == b.stats.sent ) ) ) ,
          "adaptive_granularity off: the counts as without it, " + tag );

   x.adaptive_granularity = true;
   x.adaptive_task_ms = 1;
   const auto s = S( slow , r , x ).solve();
   const auto f = S( fast , r , x ).solve();
   const bool moved = r == BBRule::budget ?
                      ( s.stats.grain < o.budget ) &&
                      ( f.stats.grain > s.stats.grain ) :
                      ( s.stats.grain > o.spawn_depth ) &&
                      ( f.stats.grain < s.stats.grain );
   check( ( s.status == BBStatus::optimal ) && ( s.value == 1 ) &&
          ( f.status == BBStatus::optimal ) && ( f.value == 1 ) && moved ,
          "adaptive_granularity on: the optimum, and the grain " +
          std::to_string( s.stats.grain ) + " on slow nodes and " +
          std::to_string( f.stats.grain ) + " on fast ones, " + tag );
   }
  }

 // the deterministic search: the same counts with and without it
 O o;
 o.threads = 2;
 O x = o;
 x.adaptive_granularity = true;
 using D = DeterministicBranchAndBound< SpinTree , Executor >;
 const auto a = D( fast , o ).solve();
 const auto b = D( fast , x ).solve();
 check( ( a.value == 1 ) && ( a.stats.evaluated == b.stats.evaluated ) &&
        ( a.stats.generated == b.stats.generated ) && ( b.stats.grain == 0 ) ,
        "adaptive_granularity ignored by the deterministic search, " + ex );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the searches over MPI: the evaluation of the last rank (of the rank 0,
// the only one sure to evaluate, with the hubs) fails at its call k, and
// every process returns BBStatus::aborted with that failure

#ifdef PBEFS_HAS_MPI
void test_bb_abort_mpi( const std::string & )
{
 int np , rank;
 MPI_Comm_size( MPI_COMM_WORLD , & np );
 MPI_Comm_rank( MPI_COMM_WORLD , & rank );
 const Knapsack kp = Knapsack::random( 2 , 30 , 1000 , 202 );
 using Q = Failing< Knapsack >;
 for( const std::uint64_t k : { std::uint64_t( 1 ) , std::uint64_t( 3 ) } )
  for( const bool hub : { false , true } ) {
   const int fr = hub ? 0 : np - 1;      // the rank that fails
   const std::string what = std::string( hub ? "hubs" : "MPI B&B" ) +
                            " on " + std::to_string( np ) +
                            " processes, call " + std::to_string( k ) +
                            " of the rank " + std::to_string( fr );
   std::atomic< std::uint64_t > calls{ 0 };
   FailLog< Knapsack::node_type > log;
   const Q q{ kp , calls , log , k , false , fr };
   within( 120 , what , [ & ] {
    ParallelBBOptions o;
    o.batch = 4;
    typename MPIBranchAndBoundSearch< Q >::SolutionT s;
    if( hub ) {
     BBHubParams h;
     h.cluster = 2;
     h.unit_work = 3;
     s = MPIHubBranchAndBoundSearch< Q >( q , o , h ).solve();
     }
    else
     s = MPIBranchAndBoundSearch< Q >( q , o ).solve();
    // the node that failed, from the last rank
    long rec[ 3 ] = { -1 , -1 , -1 };
    if( ( rank == fr ) && ! log.nodes.empty() ) {
     rec[ 0 ] = long( log.nodes.front().k );
     rec[ 1 ] = log.nodes.front().weight;
     rec[ 2 ] = log.nodes.front().profit;
     }
    MPI_Bcast( rec , 3 , MPI_LONG , fr , MPI_COMM_WORLD );
    const bool ok = ( s.status == BBStatus::aborted ) && s.error &&
                    ( s.error->code == 42 ) &&
                    ( int( s.error->worker ) == fr ) &&
                    ( long( s.error->node.k ) == rec[ 0 ] ) &&
                    ( s.error->node.weight == rec[ 1 ] ) &&
                    ( s.error->node.profit == rec[ 2 ] ) &&
                    ( ( ! s.node ) || kp.check( *s.node , s.value ) );
    int mine = ok ? 1 : 0 , all = 0;
    MPI_Allreduce( & mine , & all , 1 , MPI_INT , MPI_MIN ,
                   MPI_COMM_WORLD );
    check( all == 1 , what + ": aborted on every process, with its "
                             "failure" );
    } );
   }
 }
#endif

/*--------------------------------------------------------------------------*/
/*------------------------- THE CASES OF THE TESTER ------------------------*/
/*--------------------------------------------------------------------------*/

void test_bb_abort_thread( const std::string & d ) {
 test_bb_abort< ADS::ThreadPool >( d ); }

void test_bb_executor_thread( const std::string & d ) {
 test_bb_executor< ADS::ThreadPool >( d ); }

void test_bb_grain_thread( const std::string & d ) {
 test_bb_grain< ADS::ThreadPool >( d ); }

#ifdef PBEFS_HAS_OPENMP
void test_bb_abort_openmp( const std::string & d ) {
 test_bb_abort< ADS::OpenMPExecutor >( d ); }

void test_bb_executor_openmp( const std::string & d ) {
 test_bb_executor< ADS::OpenMPExecutor >( d ); }

void test_bb_grain_openmp( const std::string & d ) {
 test_bb_grain< ADS::OpenMPExecutor >( d ); }
#endif

#ifdef PBEFS_HAS_FASTFLOW
void test_bb_abort_fastflow( const std::string & d ) {
 test_bb_abort< ADS::FastFlowExecutor >( d ); }

void test_bb_executor_fastflow( const std::string & d ) {
 test_bb_executor< ADS::FastFlowExecutor >( d ); }

void test_bb_grain_fastflow( const std::string & d ) {
 test_bb_grain< ADS::FastFlowExecutor >( d ); }
#endif

/*--------------------------------------------------------------------------*/
/*--------------------------- End File bnbctl.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
