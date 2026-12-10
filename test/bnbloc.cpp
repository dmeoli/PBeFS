/*--------------------------------------------------------------------------*/
/*---------------------------- File bnbloc.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS for what the Branch-and-Bound (B&B)
 * knows of the position of its nodes and of the nodes it receives while it
 * runs: the feasible values of the children evaluated at once, the
 * selection by locality and the count of the moves, the shared bound, the
 * feed of nodes, and the affinity of the workers [see BBLocality.h and
 * AffinityBranchAndBound.h], on the random trees with ties [see
 * RandomTree.h], the knapsacks and the maximum cliques.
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

#include <cstdint>

#include <optional>

#include <random>

#include <stdexcept>

#include <string>

#include <thread>

#include <type_traits>

#include <utility>

#include <vector>

#include "PBeFS/bnb/AffinityBranchAndBound.h"

#include "PBeFS/bnb/BranchAndBoundScheme.h"

#include "PBeFS/bnb/Knapsack.h"

#include "PBeFS/bnb/MaxClique.h"

#include "PBeFS/bnb/RandomTree.h"

#include "test.h"

#ifdef PBEFS_HAS_OPENMP
 #include "ADS/parallel/OpenMPExecutor.h"
#endif

#ifdef PBEFS_HAS_FASTFLOW
 #include "ADS/parallel/FastFlowExecutor.h"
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
// the least feasible value of the subtree of n of a random tree

long tree_optimum( const RandomTree & t , RandomTree::node_type n )
{
 long best = n.has ? n.value : BBValueTraits< long >::infinity();
 std::vector< RandomTree::node_type > kids;
 RandomTree u = t;
 u.eager = true;
 u.values = false;
 u.branch( n , [ & ]( auto && x , long , auto && ... ) {
  kids.push_back( x );
  } );
 for( auto & k : kids )
  best = std::min( best , tree_optimum( t , k ) );
 return( best );
 }

/*--------------------------------------------------------------------------*/
// a random tree whose nodes carry their path, with the move cost of an
// edge read from it: a node read after it has been moved from has lost its
// path, and its move cost throws

struct PathTree {
 using value_type = long;
 static constexpr Sense sense = Sense::minimize;

 struct node_type {
  RandomTree::node_type n;                 // the node of the tree
  std::vector< unsigned > path;            // its choices from the root
  };

 RandomTree t;                            // the tree

 node_type root( void ) const { return( node_type{ t.root() , {} } ); }

 BasicEvaluation< long > evaluate( node_type & n ) const {
  return( t.evaluate( n.n ) );
  }

 template< class F >
 void branch( const node_type & n , F && f ) const {
  unsigned k = 0;
  t.branch( n.n , [ & ]( RandomTree::node_type && c , auto && ... r ) {
   node_type m{ std::move( c ) , n.path };
   m.path.push_back( k++ );
   f( std::move( m ) , std::forward< decltype( r ) >( r ) ... );
   } );
  }

 std::uint64_t hash( const node_type & n ) const { return( t.hash( n.n ) ); }

 double move_cost( const node_type & n ) const {
  if( n.path.size() != n.n.depth )
   throw( std::logic_error( "PathTree::move_cost: a moved-from node" ) );
  return( n.path.empty() ? 1 : 1 + double( n.path.back() ) );
  }
 };

/*--------------------------------------------------------------------------*/
// a random tree, with its children given with their bounds, that records
// the bound of each node it evaluates, in the order of the evaluations

struct RecordTree {
 using value_type = long;
 using node_type = RandomTree::node_type;
 static constexpr Sense sense = Sense::minimize;

 RandomTree t;                            // the tree
 std::vector< long > * seen;              // the bounds evaluated

 node_type root( void ) const { return( t.root() ); }

 BasicEvaluation< long > evaluate( node_type & n ) const {
  seen->push_back( n.bound );
  return( t.evaluate( n ) );
  }

 template< class F >
 void branch( const node_type & n , F && f ) const {
  t.branch( n , std::forward< F >( f ) );
  }
 };

/*--------------------------------------------------------------------------*/
// small random trees with ties, of depth 12

std::vector< RandomTree > small_trees( void )
{
 std::vector< RandomTree > v;
 for( std::uint64_t s = 1 ; s <= 4 ; ++s ) {
  RandomTree t;
  t.D = 12;
  t.seed = s;
  t.zero = s % 2 ? 60 : 30;
  v.push_back( t );
  }
 return( v );
 }

/*--------------------------------------------------------------------------*/
// a random tree whose children come one at a time, with their bounds and
// their feasible values in the BBChild, as an evaluator does that
// evaluates them at once

struct CursorTree {

 using value_type = long;
 using node_type = RandomTree::node_type;
 static constexpr Sense sense = Sense::minimize;

 RandomTree t;

 node_type root( void ) const { return( t.root() ); }

 BasicEvaluation< long > evaluate( node_type & n ) const {
  return( t.evaluate( n ) );
  }

 struct Cursor {
  std::vector< BBChild< node_type , long > > kids;
  std::size_t at = 0;
  std::optional< BBChild< node_type , long > > next( void ) {
   if( at == kids.size() )
    return( std::nullopt );
   return( std::move( kids[ at++ ] ) );
   }
  };

 Cursor children( const node_type & n ) const {
  Cursor c;
  RandomTree u = t;
  u.eager = true;
  u.values = true;
  u.branch( n , [ & ]( node_type && x , long e ,
                       std::optional< long > v = std::nullopt ) {
   c.kids.push_back( BBChild< node_type , long >{ std::move( x ) , e , v } );
   } );
  return( c );
  }
 };

/*--------------------------------------------------------------------------*/
// the evaluations of the root and of the children, which an evaluator
// that evaluates them at once does: 1 plus the children generated

template< class S >
std::uint64_t eager_evaluations( const S & s )
{
 return( 1 + s.stats.generated );
 }

/*--------------------------------------------------------------------------*/
// the sequential search, the shared queue, the work stealing or the
// affinity of the problem p, on the executor of its type, with the feed f
// if given

template< class Executor , class P >
BBSolution< typename P::node_type , bb_value_t< P > > solve_by(
              const std::string & scheme , const P & p ,
              const BasicParallelBBOptions< bb_value_t< P > > & o ,
              BBFeed< typename P::node_type , bb_value_t< P > > * f =
               nullptr )
{
 if( scheme == "sequential" ) {
  BranchAndBoundSearch< P > s( p , o );
  s.set_feed( f );
  return( s.solve() );
  }
 if( scheme == "shared" ) {
  SharedBranchAndBound< P , Executor > s( p , o );
  s.set_feed( f );
  return( s.solve() );
  }
 if( scheme == "stealing" )
  return( StealingBranchAndBound< P , Executor >( p , o ).solve() );
 AffinityBranchAndBound< P , Executor > s( p , o );
 s.set_feed( f );
 return( s.solve() );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*------------------------------- THE CASES --------------------------------*/
/*--------------------------------------------------------------------------*/
// the sequential search: the feasible values of the children evaluated at
// once, by the sink and by the cursor, prune as soon as they are found;
// the selection by locality and the count of the moves; the shared bound

void test_bb_local( const std::string & )
{
 // the lowest common ancestor by the jumps of the trails against the walk
 // by the parents, on a deep random tree of trails and a second start
 {
  std::mt19937_64 gen( 7 );
  std::vector< BBTrailPtr > v{ bb_trail( nullptr , 3 ) };
  for( std::size_t i = 0 ; i < 3000 ; ++i ) {
   const std::size_t k = v.size();
   const std::size_t j = gen() % 10 ? k - 1 : gen() % k;
   v.push_back( bb_trail( v[ j ] , v[ j ]->depth + 1 ,
                          1 + double( gen() % 3 ) ) );
   }
  v.push_back( bb_trail( nullptr , 5 ) );
  v.push_back( bb_trail( v.back() , 6 ) );
  const auto walk = []( const BBTrail * a , const BBTrail * b ) {
   const double h = a->height + b->height;
   while( a != b )
    if( a && ( ( ! b ) || ( a->depth >= b->depth ) ) )
     a = a->parent.get();
    else
     b = b->parent.get();
   return( h - 2 * ( a ? a->height : 0 ) );
   };
  bool ok = v.back()->start == v[ v.size() - 2 ].get();
  unsigned deep = 0;
  for( std::size_t i = 0 ; i < 20000 ; ++i ) {
   const BBTrail * a = v[ gen() % v.size() ].get();
   const BBTrail * b = v[ gen() % v.size() ].get();
   const double d = bb_distance( a , b );
   ok = ok && ( d == walk( a , b ) ) && ( bb_near_bound( a , b ) <= d );
   deep = std::max( deep , a->depth );
   }
  check( ok && ( deep > 100 ) , "the move costs by the jumps of the "
         "trails, against the walk by the parents, to the depth " +
         std::to_string( deep ) );
  }

 for( const RandomTree & t0 : small_trees() ) {
  const long opt = tree_optimum( t0 , t0.root() );
  const std::string tag = " on the tree of seed " +
                          std::to_string( t0.seed );
  RandomTree old = t0 , now = t0;
  old.eager = now.eager = true;
  now.values = true;
  const auto a = branch_and_bound( old , BasicBBOptions< long >() );
  const auto b = branch_and_bound( now , BasicBBOptions< long >() );
  const auto c = branch_and_bound( CursorTree{ now } ,
                                   BasicBBOptions< long >() );
  const auto l = branch_and_bound( t0 , BasicBBOptions< long >() );
  check( ( a.value == opt ) && ( b.value == opt ) && ( c.value == opt ) &&
         ( l.value == opt ) && ( a.bound == opt ) && ( b.bound == opt ) &&
         ( a.status == BBStatus::optimal ) && b.node && c.node ,
         "the optimum " + std::to_string( opt ) + " with the children "
         "evaluated at once" + tag );
  check( ( eager_evaluations( b ) <= eager_evaluations( a ) ) &&
         ( b.stats.evaluated <= a.stats.evaluated ) &&
         ( c.stats.evaluated == b.stats.evaluated ) ,
         "the values of the children: " +
         std::to_string( eager_evaluations( b ) ) + " evaluations, " +
         std::to_string( eager_evaluations( a ) ) + " without" + tag );

  // the selection by locality: same optimum and bound, the moves counted
  for( const double gap : { 0.0 , 0.25 , 1.0 } )
   for( const bool eager : { false , true } ) {
    const RandomTree & t = eager ? now : t0;
    BasicBBOptions< long > x;
    x.locality.count = true;
    const auto plain = branch_and_bound( t , x );
    x.locality.select = true;
    x.locality.gap = gap;
    const auto loc = branch_and_bound( t , x );
    // at most scan nodes looked at per extraction
    const std::uint64_t ext = loc.stats.evaluated +
                              loc.stats.pruned_extracted;
    check( ( loc.value == opt ) && ( loc.bound == opt ) &&
           ( plain.stats.moved > 0 ) && ( loc.stats.moved > 0 ) &&
           ( plain.stats.scanned == 0 ) && ( loc.stats.scanned > 0 ) &&
           ( loc.stats.scanned <= x.locality.scan * ext ) ,
           "locality of window " + std::to_string( gap ) + ": moves " +
           std::to_string( loc.stats.moved ) + " against " +
           std::to_string( plain.stats.moved ) + tag );
    // stopped by a limit, the bound still bounds the optimum
    x.node_limit = 20;
    const auto lim = branch_and_bound( t , x );
    check( ( lim.bound <= opt ) &&
           ( ( lim.status == BBStatus::node_limit ) ||
             ( lim.value == opt ) ) ,
           "locality stopped by a limit" + tag );
    }

  // the shared bound: the optimum read as a bound stops the search once
  // it is found, and the bound of the Solution is at least it
  BasicBBOptions< long > s;
  s.shared_bound = [ opt ] { return( opt ); };
  const auto sb = branch_and_bound( now , s );
  check( ( sb.value == opt ) && ( sb.bound == opt ) ,
         "shared bound" + tag );
  s.node_limit = 3;
  s.shared_bound = [ opt ] { return( opt - 1 ); };
  const auto sl = branch_and_bound( now , s );
  check( ( sl.bound >= opt - 1 ) && ( sl.bound <= opt ) ,
         "shared bound at a limit" + tag );
  }

 // a maximization: the knapsack with its feasible values found at the
 // extraction, the locality changing nothing of the answer
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const auto kp = BasicKnapsack< long >::random( 2 , 25 , 1000 , seed );
  const long opt = kp.optimum();
  BasicBBOptions< long > x;
  x.locality.select = true;
  x.locality.gap = 0.5;
  const auto s = branch_and_bound( kp , x );
  check( ( s.value == opt ) && ( s.bound == opt ) && s.node ,
         "locality on the knapsack of seed " + std::to_string( seed ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the feed: the children of the root handed one at a time by another
// thread, with a pending bound, to the sequential search, the shared queue
// and the affinity; an empty feed closed at once; a limit with the feed
// open

template< class Executor >
void test_bb_feed( void )
{
 const std::string ex = " on " + ex_name< Executor >();
 for( const RandomTree & t0 : small_trees() ) {
  RandomTree t = t0;
  t.eager = t.values = true;
  const long opt = tree_optimum( t , t.root() );
  for( const std::string scheme : { "sequential" , "shared" , "affinity" } )
   for( const unsigned p : { 1u , 3u } ) {
    if( ( scheme == "sequential" ) && ( p > 1 ) )
     continue;
    BasicParallelBBOptions< long > o;
    o.threads = p;
    BBFeed< RandomTree::node_type , long > f;
    RandomTree::node_type r = t.root();
    f.pending( r.bound );
    std::thread caller( [ & ] {
     // the root evaluated "slowly", its children handed one at a time
     std::vector< RandomTree::node_type > kids;
     t.branch( r , [ & ]( auto && x , long , auto && ... ) {
      kids.push_back( x );
      } );
     for( auto & k : kids ) {
      std::this_thread::sleep_for( std::chrono::milliseconds( 2 ) );
      const long b = k.bound;
      f.push( k , b , 1 );
      }
     f.close();
     } );
    const auto s = solve_by< Executor >( scheme , t , o , & f );
    caller.join();
    const long rv = r.has ? r.value : BBValueTraits< long >::infinity();
    check( ( s.status == BBStatus::optimal ) &&
           ( std::min( s.value , rv ) == opt ) ,
           "feed of the root's children to " + scheme + " with " +
           std::to_string( p ) + " workers" + ex );
    BBFeed< RandomTree::node_type , long > e;
    e.close();
    const auto z = solve_by< Executor >( scheme , t , o , & e );
    check( ( z.status == BBStatus::infeasible ) &&
           ( z.stats.evaluated == 0 ) , "empty feed to " + scheme + ex );
    // a limit with the feed open: the pending bound bounds what is left
    BBFeed< RandomTree::node_type , long > h;
    h.pending( r.bound );
    h.push( t.root() , r.bound , 0 );
    o.node_limit = 5;
    const auto lim = solve_by< Executor >( scheme , t , o , & h );
    check( ( lim.bound <= opt ) &&
           ( ( lim.status == BBStatus::node_limit ) ||
             ( lim.value == opt ) ) ,
           "limit with the feed open to " + scheme + ex );
    }
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the parallel searches with the selection by locality and the count of
// the moves, and the affinity with its windows, on the trees, the
// knapsacks and the cliques; the bounds passed to on_bound bound the
// optimum, and with one worker the affinity evaluates, its dives included,
// only nodes within the window of the least open bound

template< class Executor >
void test_bb_affinity( const std::string & )
{
 const std::string ex = " on " + ex_name< Executor >();
 for( const RandomTree & t0 : small_trees() ) {
  RandomTree t = t0;
  t.eager = t.values = true;
  const long opt = tree_optimum( t , t.root() );
  for( const std::string scheme : { "shared" , "stealing" , "affinity" } )
   for( const unsigned p : { 1u , 2u , 4u , 8u , 16u } )
    for( const int v : { 0 , 1 , 2 } ) {
     BasicParallelBBOptions< long > o;
     o.threads = p;
     o.locality.count = true;
     o.locality.select = v > 0;
     o.locality.gap = v == 2 ? 0.5 : 0;
     o.batch = v == 2 ? 2 : 16;
     o.locality.locked_scan = v == 2 ? 8 : 1;
     std::atomic< long > worst{ - BBValueTraits< long >::infinity() };
     o.on_bound = [ & ]( long b ) {
      long w = worst.load();
      while( ( b > w ) && ! worst.compare_exchange_weak( w , b ) ) {}
      };
     const auto s = solve_by< Executor >( scheme , t , o );
     const std::string tag = scheme + " with " + std::to_string( p ) +
                             " workers, variant " + std::to_string( v ) +
                             ", tree of seed " + std::to_string( t.seed ) +
                             ex;
     // at most scan nodes of the queue or batch local ones looked at
     // per extraction; some moves as soon as a worker evaluates two
     // nodes, which happens when the nodes evaluated outnumber the workers
     // (with more workers than that on these small trees each may evaluate
     // a single node, and none of them move)
     const std::uint64_t ext = s.stats.evaluated +
                               s.stats.pruned_extracted;
     check( ( s.status == BBStatus::optimal ) && ( s.value == opt ) &&
            ( s.bound == opt ) && s.node && ( worst.load() <= opt ) &&
            ( ( s.stats.evaluated <= p ) || ( s.stats.moved > 0 ) ) &&
            ( s.stats.scanned <= std::max( o.locality.locked_scan ,
                                           o.batch ) * ext ) &&
            ( ( v > 0 ) || ( s.stats.scanned == 0 ) ) &&
            ( ( scheme != "shared" ) || ( v == 2 ) ||
              ( s.stats.scanned == 0 ) ) ,
            "optimum, bound and moves of " + tag );
     o.node_limit = 30;
     const auto lim = solve_by< Executor >( scheme , t , o );
     check( lim.bound <= opt , "bound at a limit of " + tag );
     }
  }
 for( std::uint64_t seed = 1 ; seed <= 2 ; ++seed ) {
  const auto kp = BasicKnapsack< long >::random( 1 , 30 , 1000 , seed );
  const long opt = kp.optimum();
  for( const unsigned p : { 1u , 3u , 6u } ) {
   BasicParallelBBOptions< long > o;
   o.threads = p;
   o.locality.select = true;
   o.shared_bound = [ opt ] { return( opt + 5 ); };
   const auto s = solve_by< Executor >( "affinity" , kp , o );
   check( ( s.value == opt ) && ( s.bound == opt ) && s.node ,
          "affinity on the knapsack of seed " + std::to_string( seed ) +
          " with " + std::to_string( p ) + " workers" + ex );
   o.selection = Selection::plunging;
   const auto d = solve_by< Executor >( "affinity" , kp , o );
   check( d.value == opt , "affinity with plunging on the knapsack" + ex );
   }
  }
 // the pool on the MultiQueue against the pool under one lock: the
 // optimum and the bound with 1 to 16 workers, the stickiness 1, 4 and 16
 // and the decrements of the counter gathered 1 or 8 at a time, with the
 // lazy children of the cursors and without, and at a limit a bound of the
 // optimum
 for( const RandomTree & t0 : small_trees() ) {
  CursorTree ct{ t0 };
  ct.t.eager = ct.t.values = true;
  const long opt = tree_optimum( ct.t , ct.t.root() );
  for( const bool locked : { false , true } )
   for( const unsigned p : { 1u , 2u , 4u , 8u , 16u } )
    for( const unsigned st : { 1u , 4u , 16u } )
     for( const unsigned pb : { 1u , 8u } )
      for( const bool lazy : { false , true } ) {
       BasicParallelBBOptions< long > o;
       o.threads = p;
       o.locked_pool = locked;
       o.stickiness = st;
       o.pending_batch = pb;
       o.lazy_children = lazy;
       const std::string tag = std::string( locked ? "locked" : "MQ" ) +
                               " pool, " + std::to_string( p ) +
                               " workers, stickiness " +
                               std::to_string( st ) + ", pending " +
                               std::to_string( pb ) +
                               ( lazy ? ", lazy" : "" ) + ", tree of seed " +
                               std::to_string( t0.seed ) + ex;
       const auto s = solve_by< Executor >( "affinity" , ct , o );
       check( ( s.status == BBStatus::optimal ) && ( s.value == opt ) &&
              ( s.bound == opt ) && s.node , "affinity with the " + tag );
       o.node_limit = 30;
       const auto lim = solve_by< Executor >( "affinity" , ct , o );
       check( lim.bound <= opt , "affinity at a limit with the " + tag );
       }
  // the work stealing with groups of victims: the optimum and the bound,
  // and with one worker, who never steals, the nodes of the plain one
  for( const unsigned p : { 1u , 2u , 4u , 8u , 16u } )
   for( const unsigned g : { 0u , 2u , 3u , 4u } )
    for( const bool lazy : { false , true } ) {
     BasicParallelBBOptions< long > o;
     o.threads = p;
     o.lazy_children = lazy;
     const auto plain = solve_by< Executor >( "stealing" , ct , o );
     o.steal_group = g;
     const auto s = solve_by< Executor >( "stealing" , ct , o );
     const std::string tag = std::to_string( p ) + " workers in groups of " +
                             std::to_string( g ) + ( lazy ? ", lazy" : "" ) +
                             ", tree of seed " + std::to_string( t0.seed ) +
                             ex;
     check( ( s.status == BBStatus::optimal ) && ( s.value == opt ) &&
            ( s.bound == opt ) && s.node &&
            ( ( p > 1 ) || ( s.stats.evaluated == plain.stats.evaluated ) ) ,
            "stealing with " + tag );
     o.node_limit = 30;
     const auto lim = solve_by< Executor >( "stealing" , ct , o );
     check( lim.bound <= opt , "stealing at a limit with " + tag );
     }
  }
 // the MultiQueue search with the stickiness and the decrements gathered,
 // and the schemes on one executor lent to all their searches
 for( std::uint64_t seed = 1 ; seed <= 2 ; ++seed ) {
  const auto kp = BasicKnapsack< long >::random( 1 , 30 , 1000 , seed );
  const long opt = kp.optimum();
  for( const unsigned p : { 1u , 4u , 16u } ) {
   Executor lent( p );
   for( const unsigned st : { 1u , 4u , 16u } )
    for( const unsigned pb : { 1u , 8u } ) {
     BasicParallelBBOptions< long > o;
     o.threads = p;
     o.stickiness = st;
     o.pending_batch = pb;
     const auto s = parallel_branch_and_bound< BasicKnapsack< long > ,
                                               Executor >(
                     kp , BBScheme::multiqueue , o );
     check( ( s.status == BBStatus::optimal ) && ( s.value == opt ) &&
            ( s.bound == opt ) && s.node ,
            "multiqueue with " + std::to_string( p ) +
            " workers, stickiness " + std::to_string( st ) +
            ", pending " + std::to_string( pb ) + ex );
     }
   for( const BBScheme sc : { BBScheme::shared , BBScheme::stealing ,
                              BBScheme::multiqueue , BBScheme::affinity } )
    for( int run = 0 ; run < 2 ; ++run ) {
     BasicParallelBBOptions< long > o;
     o.threads = p;
     const auto s = parallel_branch_and_bound< BasicKnapsack< long > ,
                                               Executor , NullObserver >(
                     kp , sc , o , std::nullopt , nullptr , nullptr ,
                     & lent );
     check( ( s.status == BBStatus::optimal ) && ( s.value == opt ) ,
            std::string( bb_scheme_name( sc ) ) + " on a lent executor of " +
            std::to_string( p ) + " workers, run " +
            std::to_string( run ) + ex );
     }
   }
  }
 // the counter of the pending nodes: an increase applied at once, net of
 // the decrements kept back, which are applied two at a time or by a flush
 {
  std::atomic< std::size_t > m{ 1 };
  PendingShare a( m , 2 );
  const bool up = a.change( 3 , 1 ) == 3;   // 3 nodes
  a.change( 0 , 1 );                        // 2 nodes, 1 kept back
  const bool kept = m.load() == 3;
  a.change( 0 , 1 );                        // 1 node, 2 applied
  const bool applied = m.load() == 1;
  a.change( 2 , 1 );                        // 2 nodes, applied
  a.change( 0 , 1 );                        // 1 node, 1 kept back
  const bool net = m.load() == 2;
  a.change( 0 , 1 );                        // no node, 2 applied
  check( up && kept && applied && net && ( m.load() == 0 ) &&
         ( a.settled() == 0 ) ,
         "the share of a worker in the counter of the pending nodes" );
  }
 // with one worker every open node is in its sight, and each node it
 // evaluates, the dives included, has a bound of at most w above the least
 // open one, which no later evaluation goes below (the bounds of the
 // children are at least that of their parent)
 for( const RandomTree & t0 : small_trees() )
  for( const Selection sel : { Selection::best_first , Selection::plunging ,
                               Selection::depth_first } )
   for( const long a : { 0L , 2L } ) {
    std::vector< long > seen;
    RecordTree rt{ t0 , & seen };
    rt.t.eager = rt.t.values = true;
    BasicParallelBBOptions< long > o;
    o.threads = 1;
    o.selection = sel;
    o.locality.abs = a;
    const auto s = solve_by< Executor >( "affinity" , rt , o );
    long over = 0;
    for( std::size_t i = seen.size() , j = seen.size() ; i-- > 0 ; ) {
     if( j < seen.size() )
      over = std::max( over , seen[ i ] - seen[ j ] );
     if( ( j == seen.size() ) || ( seen[ i ] < seen[ j ] ) )
      j = i;
     }
    check( ( s.value == tree_optimum( rt.t , rt.t.root() ) ) &&
           ( over <= a ) , "affinity with selection " +
           std::to_string( int( sel ) ) + " and window " +
           std::to_string( a ) + ": bounds up to " + std::to_string( over ) +
           " above a later one, tree of seed " + std::to_string( t0.seed ) +
           ex );
    }
 // the move costs of the problem read before the children are moved
 for( const RandomTree & t0 : small_trees() ) {
  PathTree pt{ t0 };
  pt.t.eager = pt.t.values = true;
  const long opt = tree_optimum( pt.t , pt.t.root() );
  for( const std::string scheme : { "sequential" , "shared" , "stealing" ,
                                    "affinity" } )
   for( const unsigned p : { 1u , 4u } ) {
    BasicParallelBBOptions< long > o;
    o.threads = p;
    o.locality.count = true;
    o.locality.select = true;
    const auto s = solve_by< Executor >( scheme , pt , o );
    check( ( s.value == opt ) && ( s.stats.moved > 0 ) ,
           "move costs of the problem with " + scheme + " and " +
           std::to_string( p ) + " workers" + ex );
    }
  }
 test_bb_feed< Executor >();
 }

/*--------------------------------------------------------------------------*/
/*------------------------- THE CASES OF THE TESTER ------------------------*/
/*--------------------------------------------------------------------------*/

void test_bb_affinity_thread( const std::string & d ) {
 test_bb_affinity< ADS::ThreadPool >( d ); }

#ifdef PBEFS_HAS_OPENMP
void test_bb_affinity_openmp( const std::string & d ) {
 test_bb_affinity< ADS::OpenMPExecutor >( d ); }
#endif

#ifdef PBEFS_HAS_FASTFLOW
void test_bb_affinity_fastflow( const std::string & d ) {
 test_bb_affinity< ADS::FastFlowExecutor >( d ); }
#endif

/*--------------------------------------------------------------------------*/
/*--------------------------- End File bnbloc.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
