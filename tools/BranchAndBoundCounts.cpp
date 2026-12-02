/*--------------------------------------------------------------------------*/
/*---------------------- File BranchAndBoundCounts.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Counts of the Branch-and-Bound (B&B) of PBeFS against a textbook
 * best-first search, with no timing: the evaluations, the nodes processed
 * and the sum of the move costs between the nodes that each worker
 * processes one after the other [see BBLocality.h], on random 0-1
 * knapsacks [see Knapsack.h], maximum cliques of random graphs [see
 * MaxClique.h], flowshops of Taillard [see Flowshop.h] and random trees
 * with ties [see RandomTree.h], each also with the eager evaluation of the
 * children, i.e., wrapped so that a child is evaluated as soon as it is
 * generated, its feasible value given to the search or not.
 *
 * The textbook search keeps the open nodes in a binary heap by the bound,
 * the deeper first on ties and then the first (fifo) or the last (lifo)
 * pushed, the children of a node pushed in the reverse of the order of the
 * problem, as the searches of the library push them, and updates the incumbent as soon as an evaluation gives a
 * feasible value, of the node extracted (lazy) or of a child generated
 * (eager). One line of comma-separated values is printed per run:
 *
 *     domain,instance,variant,scheme,p,seed,evaluations,processed,
 *     generated,sent,incumbents,scanned,above,at_opt,moved,value,status
 *
 * where evaluations counts the evaluations of the problem, processed the
 * nodes evaluated when extracted, sent the nodes moved between the
 * workers (handed to the pool by the affinity), incumbents the
 * improvements of the incumbent, scanned the nodes looked at by the
 * selection by locality, above the evaluations that give a bound above the
 * optimum (the value of the textbook search), at_opt the evaluations made
 * when the incumbent reached the optimum and moved the move costs.
 *
 *     BranchAndBoundCounts [--domains knapsack,clique,flowshop,tree]
 *                          [--size small | large] [--threads 1,2,4]
 *                          [--seeds <k>] [--schemes shared,stealing,...]
 *                          [--trees <grain/feas/slack/zero/inc>,...]
 *                          [--work <steps of a loop in each evaluation>]
 *                          [--items <n>] [--classes 1,2] [--instances <k>]
 *                          [--variants lazy,lazy-local,...]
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

#include <cstdint>

#include <iostream>

#include <map>

#include <optional>

#include <sstream>

#include <string>

#include <tuple>

#include <vector>

#include "PBeFS/bnb/AffinityBranchAndBound.h"

#include "PBeFS/bnb/BranchAndBoundScheme.h"

#include "PBeFS/bnb/Flowshop.h"

#include "PBeFS/bnb/Knapsack.h"

#include "PBeFS/bnb/MaxClique.h"

#include "PBeFS/bnb/RandomTree.h"

/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

namespace {

/*--------------------------------------------------------------------------*/
/*------------------------ THE EAGER EVALUATION ----------------------------*/
/*--------------------------------------------------------------------------*/
// the problem P with each child evaluated when it is generated: its bound
// is its estimate and, with values, its feasible value goes with it; the
// evaluations are counted

template< class P >
struct Eager {

 using value_type = bb_value_t< P >;
 using V = value_type;

 struct node_type {
  typename P::node_type n;                       // the node of P
  std::optional< BasicEvaluation< V > > e;       // its evaluation, if done
  };

 static constexpr Sense sense = P::sense;

 const P & p;
 bool values = true;
 mutable std::atomic< std::uint64_t > count{ 0 };

 Eager( const P & q , bool v ) : p( q ) , values( v ) {}

 node_type root( void ) const { return( node_type{ p.root() , {} } ); }

 // the evaluator of the worker i, on that of P
 struct Worker {

  const Eager & a;
  decltype( detail::bb_worker( std::declval< const P & >() , 0u ) ) w;

  BasicEvaluation< V > evaluate( node_type & n ) {
   if( ! n.e ) {
    n.e = w.evaluate( n.n );
    a.count.fetch_add( 1 , std::memory_order_relaxed );
    }
   return( *n.e );
   }

  template< class F >
  void branch( const node_type & n , F && f ) {
   detail::bb_branch< P >( w , n.n , [ & ]( auto && c , V est ,
                                         std::optional< V > = {} ) {
    node_type m{ typename P::node_type( std::forward< decltype( c ) >( c ) ) ,
                 {} };
    m.e = w.evaluate( m.n );
    a.count.fetch_add( 1 , std::memory_order_relaxed );
    if( m.e->infeasible )
     return;
    const V b = detail::bb_signed< P >(
                 std::max( detail::bb_signed< P >( est ) ,
                           detail::bb_signed< P >( V( m.e->bound ) ) ) );
    const std::optional< V > fv = m.e->feasible;
    if( a.values && fv )
     f( std::move( m ) , b , fv );
    else
     f( std::move( m ) , b );
    } );
   }
  };

 Worker make_worker( unsigned i ) const {
  return( Worker{ *this , detail::bb_worker( p , i ) } );
  }
 };

/*--------------------------------------------------------------------------*/
// the problem P with each evaluation made "expensive" by a loop of g_work
// steps, so that the parallel searches meet the order of the expensive
// nodes; the counts do not depend on it otherwise

std::uint64_t g_work = 0;

// the evaluations made so far, the optimum in the minimization (the value
// of the textbook search), and the evaluations whose bound is above it
std::atomic< std::uint64_t > g_evals{ 0 } , g_above{ 0 };
double g_opt = 0;

template< class P >
struct Spun {

 using value_type = bb_value_t< P >;
 using V = value_type;
 using node_type = typename P::node_type;
 static constexpr Sense sense = P::sense;

 const P & p;

 node_type root( void ) const { return( p.root() ); }

 struct Worker {
  decltype( detail::bb_worker( std::declval< const P & >() , 0u ) ) w;

  BasicEvaluation< V > evaluate( node_type & n ) {
   volatile std::uint64_t x = 0;
   for( std::uint64_t i = 0 ; i < g_work ; ++i )
    x = x + i;
   const BasicEvaluation< V > e = w.evaluate( n );
   g_evals.fetch_add( 1 , std::memory_order_relaxed );
   if( ( ! e.infeasible ) &&
       ( double( detail::bb_signed< P >( V( e.bound ) ) ) > g_opt ) )
    g_above.fetch_add( 1 , std::memory_order_relaxed );
   return( e );
   }

  template< class F >
  void branch( const node_type & n , F && f ) {
   detail::bb_branch< P >( w , n , [ & ]( auto && c , V e ,
                                         std::optional< V > v = {} ) {
    if( v )
     f( node_type( std::forward< decltype( c ) >( c ) ) , e , v );
    else
     f( node_type( std::forward< decltype( c ) >( c ) ) , e );
    } );
   }
  };

 Worker make_worker( unsigned i ) const {
  return( Worker{ detail::bb_worker( p , i ) } );
  }
 };

/*--------------------------------------------------------------------------*/
/*------------------------- THE TEXTBOOK SEARCH ----------------------------*/
/*--------------------------------------------------------------------------*/

struct Row {
 std::uint64_t evaluations = 0 , processed = 0 , generated = 0;
 std::uint64_t sent = 0 , incumbents = 0 , scanned = 0;
 // the evaluations of a bound above the optimum, and those made when the
 // incumbent reached it
 std::uint64_t above = 0 , at_opt = 0;
 double moved = 0;
 double value = 0;
 int status = 0;
 };

// the textbook best-first search of p, eager or lazy, fifo or lifo on the
// ties of the bound and of the depth
template< class P >
Row textbook( const P & p , bool eager , bool fifo ,
              std::optional< bb_value_t< P > > start , bb_value_t< P > tol )
{
 using Node = typename P::node_type;
 using V = bb_value_t< P >;
 using Tr = BBValueTraits< V >;
 struct E {
  V bound;
  unsigned depth;
  std::uint64_t seq;
  Node n;
  bool ev;
  BBTrailPtr t;
  };
 const auto after = [ fifo ]( const E & a , const E & b ) {
  if( a.bound != b.bound )
   return( a.bound > b.bound );
  if( a.depth != b.depth )
   return( a.depth < b.depth );
  return( fifo ? a.seq > b.seq : a.seq < b.seq );
  };
 std::vector< E > h;
 std::uint64_t seq = 0;
 Row r;
 V z = start ? detail::bb_signed< P >( *start ) : Tr::infinity();
 const auto cut = [ & ] { return( Tr::finite( z ) ? V( z - tol ) : z ); };
 auto self = detail::bb_worker( p , 0 );
 const auto eval = [ & ]( Node & n ) {
  const BasicEvaluation< V > e = self.evaluate( n );
  ++r.evaluations;
  if( ( ! e.infeasible ) && e.feasible )
   z = std::min( z , detail::bb_signed< P >( V( *e.feasible ) ) );
  return( e );
  };
 const auto push = [ & ]( E && x ) {
  h.push_back( std::move( x ) );
  std::push_heap( h.begin() , h.end() , after );
  };
 {
  Node root = p.root();
  V b = - Tr::infinity();
  bool ev = false;
  if( eager ) {
   const auto e = eval( root );
   if( e.infeasible )
    return( r );
   b = detail::bb_signed< P >( V( e.bound ) );
   ev = true;
   }
  push( E{ b , 0 , seq++ , std::move( root ) , ev ,
           bb_trail( nullptr , 0 ) } );
  }
 BBTrailPtr last;
 while( ! h.empty() ) {
  std::pop_heap( h.begin() , h.end() , after );
  E x = std::move( h.back() );
  h.pop_back();
  if( x.bound >= cut() )
   break;
  r.moved += bb_distance( last.get() , x.t.get() );
  last = x.t;
  if( ! x.ev ) {
   const auto e = eval( x.n );
   if( e.infeasible )
    continue;
   x.bound = std::max( x.bound , detail::bb_signed< P >( V( e.bound ) ) );
   if( x.bound >= cut() )
    continue;
   }
  ++r.processed;
  std::vector< E > kids;   // pushed in the reverse of the order given
  detail::bb_branch< P >( self , std::as_const( x.n ) ,
                          [ & ]( auto && c , V est ,
                                  std::optional< V > = {} ) {
   Node m( std::forward< decltype( c ) >( c ) );
   ++r.generated;
   V cb = std::max( x.bound , detail::bb_signed< P >( est ) );
   bool ev = false;
   if( eager ) {
    const auto e = eval( m );
    if( e.infeasible )
     return;
    cb = std::max( cb , detail::bb_signed< P >( V( e.bound ) ) );
    ev = true;
    }
   if( cb >= cut() )
    return;
   kids.push_back( E{ cb , x.depth + 1 , 0 , std::move( m ) , ev ,
                      bb_trail( x.t , x.depth + 1 ) } );
   } );
  for( auto k = kids.rbegin() ; k != kids.rend() ; ++k ) {
   k->seq = seq++;
   push( std::move( *k ) );
   }
  }
 r.value = double( detail::bb_signed< P >( z ) );
 return( r );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- THE PBeFS RUNS ------------------------------*/
/*--------------------------------------------------------------------------*/

// the search of the given scheme (sequential, shared, stealing, affinity)
template< class P >
BBSolution< typename P::node_type , bb_value_t< P > > solve( const P & p ,
            const std::string & scheme ,
            const BasicParallelBBOptions< bb_value_t< P > > & o )
{
 if( scheme == "affinity" )
  return( AffinityBranchAndBound< P >( p , o ).solve() );
 return( parallel_branch_and_bound( p , bb_scheme( scheme ) , o ) );
 }

void print( const std::string & dom , const std::string & inst ,
            const std::string & var , const std::string & scheme ,
            unsigned p , std::uint64_t seed , const Row & r )
{
 std::cout << dom << ',' << inst << ',' << var << ',' << scheme << ','
           << p << ',' << seed << ',' << r.evaluations << ','
           << r.processed << ',' << r.generated << ',' << r.sent << ','
           << r.incumbents << ',' << r.scanned << ',' << r.above << ','
           << r.at_opt << ',' << r.moved << ',' << r.value << ','
           << r.status << '\n';
 }

template< class S >
Row row( const S & s , std::uint64_t evaluations )
{
 Row r;
 r.evaluations = evaluations;
 r.processed = s.stats.evaluated;
 r.generated = s.stats.generated;
 r.sent = s.stats.sent;
 r.incumbents = s.stats.incumbents;
 r.scanned = s.stats.scanned;
 r.moved = s.stats.moved;
 r.value = double( s.value );
 r.status = int( s.status );
 return( r );
 }

struct Config {
 std::vector< unsigned > threads{ 1 };
 std::vector< std::string > variants;     // all if empty
 std::uint64_t seeds = 1;
 std::vector< std::string > schemes{ "shared" , "stealing" , "affinity" };
 };

// all the runs on the problem p of the domain dom
template< class P >
void runs( const std::string & dom , const std::string & inst , const P & p ,
           const Config & cf ,
           std::optional< bb_value_t< P > > start = std::nullopt ,
           bb_value_t< P > tol = 0 )
{
 using V = bb_value_t< P >;
 const auto wanted = [ & ]( const std::string & n ) {
  return( cf.variants.empty() ||
          ( std::find( cf.variants.begin() , cf.variants.end() , n ) !=
            cf.variants.end() ) );
  };
 {
  const Row t = textbook( p , false , false , start , tol );
  g_opt = double( detail::bb_signed< P >( V( t.value ) ) );
  }
 for( int eager = 0 ; eager < 2 ; ++eager )
  for( int fifo = 0 ; fifo < 2 ; ++fifo )
   if( wanted( "textbook" ) )
    print( dom , inst , std::string( "textbook-" ) +
          ( eager ? "eager-" : "lazy-" ) + ( fifo ? "fifo" : "lifo" ) ,
          "sequential" , 1 , 0 , textbook( p , eager , fifo , start , tol ) );

 // the variants: lazy, eager with the values at extraction (old), eager
 // with the values at generation, each with and without locality
 struct Var {
  std::string name;
  int eager;          // 0 lazy, 1 eager without values, 2 with
  int local;          // 0 count only, 1 window 0, 2 window gap 0.25
  bool deep = true;   // the ties by the depth
  };
 const std::vector< Var > vars = {
  { "lazy" , 0 , 0 } , { "lazy-local" , 0 , 1 } , { "lazy-local25" , 0 , 2 } ,
  { "eager-old" , 1 , 0 } , { "eager" , 2 , 0 } , { "eager-local" , 2 , 1 } ,
  { "eager-local25" , 2 , 2 } , { "lazy-lifo" , 0 , 0 , false } ,
  { "eager-old-lifo" , 1 , 0 , false } };
 for( const auto & v : vars )
  for( const std::string & scheme : cf.schemes )
   for( unsigned th : cf.threads ) {
    if( ( ! wanted( v.name ) ) ||
        ( ( scheme == "sequential" ) && ( th > 1 ) ) )
     continue;
    const std::uint64_t ns = ( ( scheme == "stealing" ) ||
                               ( scheme == "affinity" ) ) && ( th > 1 ) ?
                             cf.seeds : 1;
    for( std::uint64_t seed = 1 ; seed <= ns ; ++seed ) {
     BasicParallelBBOptions< V > o;
     o.threads = th;
     o.seed = seed;
     o.locality.count = true;
     o.locality.select = v.local > 0;
     o.locality.gap = v.local == 2 ? 0.25 : 0;
     o.incumbent = start;
     o.ties_by_depth = v.deep;
     o.abs_gap = tol;
     std::atomic< std::uint64_t > at{ 0 };
     o.on_incumbent = [ & ]( V x ) {
      if( ( double( detail::bb_signed< P >( x ) ) <= g_opt ) &&
          ( at.load() == 0 ) )
       at.store( g_evals.load() );
      };
     g_evals.store( 0 );
     g_above.store( 0 );
     Row r;
     if( v.eager == 0 ) {
      const Spun< P > sp{ p };
      const auto s = solve( sp , scheme , o );
      r = row( s , s.stats.evaluated );
      }
     else {
      const Spun< P > sp{ p };
      Eager< Spun< P > > e( sp , v.eager == 2 );
      const auto s = solve( e , scheme , o );
      r = row( s , e.count.load() );
      }
     r.above = g_above.load();
     r.at_opt = at.load();
     print( dom , inst , v.name , scheme , th , seed , r );
     }
    }
 }

// the list of the comma-separated items of s
std::vector< std::string > items( const std::string & s )
{
 std::vector< std::string > v;
 std::istringstream in( s );
 for( std::string x ; std::getline( in , x , ',' ) ; )
  if( ! x.empty() )
   v.push_back( x );
 return( v );
 }

// a random graph G( n , q ) of the given seed
BitGraph gnp( std::size_t n , double q , std::uint64_t seed )
{
 std::mt19937_64 gen( seed );
 BitGraph g( n );
 for( std::size_t u = 0 ; u < n ; ++u )
  for( std::size_t v = u + 1 ; v < n ; ++v )
   if( double( random_below( gen , 1000000 ) ) < q * 1e6 )
    g.add_edge( u , v );
 return( g );
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*---------------------------------- MAIN ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 std::map< std::string , std::string > opt = {
  { "domains" , "knapsack,clique,flowshop,tree" } , { "size" , "small" } ,
  { "threads" , "1" } , { "seeds" , "1" } , { "work" , "0" } ,
  { "schemes" , "sequential,shared,stealing,affinity" } ,
  { "trees" , "1/5/4/50/3,8/1/0/80/1,4/10/0/50/2" } , { "items" , "0" } ,
  { "classes" , "1,2" } , { "instances" , "3" } , { "variants" , "" } };
 for( int i = 1 ; i + 1 < argc ; i += 2 )
  opt[ std::string( argv[ i ] ).substr( 2 ) ] = argv[ i + 1 ];
 Config cf;
 cf.threads.clear();
 for( const auto & t : items( opt[ "threads" ] ) )
  cf.threads.push_back( unsigned( std::stoul( t ) ) );
 cf.seeds = std::stoull( opt[ "seeds" ] );
 g_work = std::stoull( opt[ "work" ] );
 cf.schemes = items( opt[ "schemes" ] );
 cf.variants = items( opt[ "variants" ] );
 const std::uint64_t ni = std::stoull( opt[ "instances" ] );
 const std::size_t nk = std::stoull( opt[ "items" ] );
 const bool large = opt[ "size" ] == "large";

 std::cout << "domain,instance,variant,scheme,p,seed,evaluations,processed,"
              "generated,sent,incumbents,scanned,above,at_opt,moved,value,"
              "status\n";
 for( const std::string & d : items( opt[ "domains" ] ) ) {
  if( d == "knapsack" )
   for( std::uint64_t s = 1 ; s <= ni ; ++s )
    for( const auto & c : items( opt[ "classes" ] ) ) {
     const int cls = std::stoi( c );
     const std::size_t n = nk ? nk : ( large ? 60 : 40 );
     const auto k = BasicKnapsack< long >::random( cls , n , 1000 , s );
     runs( d , "n" + std::to_string( n ) + "c" + std::to_string( cls ) +
           "s" + std::to_string( s ) , k , cf );
     }
  if( d == "clique" )
   for( std::uint64_t s = 1 ; s <= 3 ; ++s ) {
    const std::size_t n = large ? 150 : 90;
    runs( d , "g" + std::to_string( n ) + "s" + std::to_string( s ) ,
          MaxClique( gnp( n , 0.5 , s ) ) , cf );
    }
  if( d == "flowshop" )
   for( int id = 1 ; id <= ( large ? 10 : 3 ) ; ++id )
    runs( d , "ta" + std::to_string( id ) , Flowshop::taillard( id ) , cf ,
          Flowshop::taillard_optimum( id ) );
  if( d == "tree" )
   for( const std::string & f : items( opt[ "trees" ] ) )
    for( std::uint64_t s = 1 ; s <= 3 ; ++s ) {
     // grain/feas/slack/zero/inc of the family
     RandomTree t;
     char c;
     std::istringstream in( f );
     in >> t.grain >> c >> t.feas >> c >> t.slack >> c >> t.zero >> c
        >> t.inc;
     t.D = large ? 26 : 18;
     t.seed = s;
     runs( d , "d" + std::to_string( t.D ) + "-" + f + "-s" +
           std::to_string( s ) , t , cf , std::nullopt , t.grain - 1 );
     }
  }
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- End File BranchAndBoundCounts.cpp -------------------*/
/*--------------------------------------------------------------------------*/
