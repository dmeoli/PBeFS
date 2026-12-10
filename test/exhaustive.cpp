/*--------------------------------------------------------------------------*/
/*-------------------------- File exhaustive.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The case of the tester of PBeFS [see test.cpp] for the searches of a
 * graph whose expansions are expensive: the canonical parent of an
 * OrderedDomain, the exhaustive termination with a tolerance and an upper
 * bound [see SearchOptions::tie_gap_abs], the budget of a BudgetDomain,
 * the dominance of a DominatingDomain, the index of the worker of a
 * WorkerDomain and the batches of BatchAStar on an Executor.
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

#include <array>

#include "test.h"

#include "PBeFS/astar/HDAStar.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// a layered DAG whose states are integers in a topological order: the
/// root 0, then L layers of W states, then the goal 1 + L W; every state of
/// a layer leads to every state of the next one. The states 2 k and
/// 2 k + 1 of a layer are twins, with the same edges at the same costs, so
/// that the optimal paths are many and each twin dominates the other. Each
/// successor given counts as the solution of a subproblem; the template
/// flags give order(), dominators(), the budget and the worker.

template< bool Order , bool Dom , bool Budget , bool Worker >
class LayerDag {

 public:

 using state_type = std::uint32_t;
 using cost_type = int;

 LayerDag( unsigned layers , unsigned width , std::uint64_t seed )
  : f_l( layers ) , f_w( width & ~1u ) ,
    f_pen( ( layers + 1 ) * width , 0 ) , f_base( ( layers + 2 ) * width ,
                                                  0 ) {
  std::uint64_t x = seed * 0x9E3779B97F4A7C15ull + 1;
  const auto next = [ & ]( void ) {
   x ^= x << 13;
   x ^= x >> 7;
   x ^= x << 17;
   return( int( ( x >> 11 ) % 3 ) );
   };
  for( auto & p : f_pen )
   p = next();
  for( auto & b : f_base )
   b = next();
  }

 [[nodiscard]] state_type initial_state( void ) const { return( 0 ); }

 [[nodiscard]] state_type goal( void ) const { return( 1 + f_l * f_w ); }

 [[nodiscard]] bool is_goal( state_type s ) const { return( s == goal() ); }

 [[nodiscard]] unsigned layer( state_type s ) const {
  return( s == 0 ? 0 : s == goal() ? f_l + 1 : 1 + ( s - 1 ) / f_w );
  }

 [[nodiscard]] int heuristic( state_type s ) const {
  return( int( f_l + 1 - layer( s ) ) );
  }

 [[nodiscard]] std::uint64_t hash( state_type s ) const {
  return( ( std::uint64_t( s ) + 1 ) * 0x9E3779B97F4A7C15ull );
  }

 [[nodiscard]] std::size_t size( void ) const { return( goal() + 1 ); }

 template< class F >
 void for_each_successor( state_type s , int , F && f ) const {
  expand( s , std::numeric_limits< int >::max() , nullptr , f );
  }

 template< class F > requires( Budget )
 void for_each_successor( state_type s , SuccessorBudget< int > b ,
                          F && f ) const {
  expand( s , b.value , nullptr , f );
  }

 template< class F > requires( Worker )
 void for_each_successor( state_type s , WorkerIndex w , F && f ) const {
  expand( s , std::numeric_limits< int >::max() , & w , f );
  }

 template< class F > requires( Worker && Budget )
 void for_each_successor( state_type s , WorkerIndex w ,
                          SuccessorBudget< int > b , F && f ) const {
  expand( s , b.value , & w , f );
  }

 [[nodiscard]] state_type order( state_type s ) const requires( Order ) {
  return( s );
  }

 void dominators( state_type s , std::vector< state_type > & out ) const
  requires( Dom ) {
  const unsigned l = layer( s );
  if( ( l >= 1 ) && ( l <= f_l ) )
   out.push_back( 1 + ( ( s - 1 ) ^ 1u ) );
  }

 mutable std::atomic< std::uint64_t > produced{ 0 };   ///< subproblems
 mutable std::atomic< std::uint64_t > calls{ 0 };      ///< expansions
 mutable std::atomic< std::uint64_t > overlaps{ 0 };   ///< same worker
 mutable std::atomic< std::size_t > max_worker{ 0 };   ///< largest index
 mutable std::atomic< std::uint64_t > workers{ 0 };    ///< calls with one

 private:

 template< class F >
 void expand( state_type s , int budget , const WorkerIndex * w ,
              F && f ) const {
  ++calls;
  if( w ) {
   ++workers;
   std::size_t m = max_worker.load();
   while( ( w->value > m ) &&
          ! max_worker.compare_exchange_weak( m , w->value ) ) {}
   if( f_busy[ w->value % 64 ].exchange( true ) )
    ++overlaps;
   }
  const unsigned l = layer( s );
  const auto give = [ & ]( state_type t , int c ) {
   const int h = heuristic( t );
   if( c + h > budget )
    return;                            // beyond the budget: not solved
   ++produced;
   f( t , c , h );
   };
  if( l == 0 )
   for( unsigned j = 0 ; j < f_w ; ++j )
    give( 1 + j , 1 + f_base[ f_w + j / 2 ] );
  else
   if( l < f_l ) {
    const unsigned i = ( s - 1 ) % f_w;
    for( unsigned j = 0 ; j < f_w ; ++j )
     give( 1 + l * f_w + j , 1 + f_pen[ l * f_w + i / 2 ] +
                             f_base[ ( l + 1 ) * f_w + j / 2 ] );
    }
   else
    if( l == f_l )
     give( goal() , 1 + f_pen[ l * f_w + ( ( s - 1 ) % f_w ) / 2 ] );
  if( w )
   f_busy[ w->value % 64 ].store( false );
  }

 unsigned f_l;                                  ///< the layers
 unsigned f_w;                                  ///< their width
 std::vector< int > f_pen;                      ///< cost of leaving a pair
 std::vector< int > f_base;                     ///< cost of entering one
 mutable std::array< std::atomic< bool > , 64 > f_busy{};  ///< in use

 };  // end( class( LayerDag ) )

/// the optimal costs g* of the states of d and the canonical path: the
/// parent of each state is its predecessor of least index along which g*
/// is reached
template< class D >
std::pair< std::vector< int > , std::vector< std::uint32_t > >
 canonical( const D & d )
{
 const std::size_t n = d.size();
 std::vector< int > g( n , std::numeric_limits< int >::max() );
 std::vector< std::uint32_t > par( n , 0 );
 g[ 0 ] = 0;
 for( std::uint32_t u = 0 ; u < n ; ++u )
  if( g[ u ] < std::numeric_limits< int >::max() )
   d.for_each_successor( u , 0 , [ & ]( std::uint32_t t , int c , int ) {
    if( g[ u ] + c < g[ t ] ) {
     g[ t ] = g[ u ] + c;
     par[ t ] = u;
     }
    } );
 std::vector< std::uint32_t > path{ d.goal() };
 while( path.back() != 0 )
  path.push_back( par[ path.back() ] );
 std::reverse( path.begin() , path.end() );
 return( std::make_pair( g , path ) );
 }

/// the states of f = g* + h not above lim
template< class D >
std::uint64_t within( const D & d , const std::vector< int > & g ,
                      double lim )
{
 std::uint64_t k = 0;
 for( std::uint32_t s = 0 ; s < g.size() ; ++s )
  if( double( g[ s ] ) + d.heuristic( s ) <= lim )
   ++k;
 return( k );
 }

/// true if a and b have the same status, cost, path and counters
template< class S >
bool same_run( const S & a , const S & b )
{
 return( ( a.status == b.status ) && ( a.cost == b.cost ) &&
         ( a.path == b.path ) && ( a.stats.expanded == b.stats.expanded ) &&
         ( a.stats.generated == b.stats.generated ) &&
         ( a.stats.duplicates == b.stats.duplicates ) &&
         ( a.stats.stored == b.stats.stored ) &&
         ( a.stats.dominated == b.stats.dominated ) &&
         ( a.stats.reexpanded == b.stats.reexpanded ) );
 }

}  // end( namespace )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void test_exhaustive( const std::string & )
{
 using Plain = LayerDag< false , false , false , false >;
 using Ordered = LayerDag< true , false , false , false >;
 using Budgeted = LayerDag< true , false , true , false >;
 using Dominated = LayerDag< false , true , false , false >;
 using ByWorker = LayerDag< false , false , false , true >;
 using All = LayerDag< true , true , true , true >;
 static_assert( OrderedDomain< Ordered > && ! OrderedDomain< Plain > );
 static_assert( BudgetDomain< Budgeted > && ! BudgetDomain< Ordered > );
 static_assert( DominatingDomain< Dominated > &&
                ! DominatingDomain< Plain > );
 static_assert( WorkerDomain< ByWorker > && ! WorkerDomain< Budgeted > );
 static_assert( WorkerBudgetDomain< All > &&
                ! WorkerBudgetDomain< ByWorker > );

 std::uint64_t fewer = 0;           // seeds where the budget saved some
 for( std::uint64_t seed = 1 ; seed <= 4 ; ++seed ) {
  const std::string tag = ", seed " + std::to_string( seed );
  const Ordered d( 6 , 8 , seed );
  const auto [ g , cpath ] = canonical( d );
  const int opt = g[ d.goal() ];

  // (a) and (b): the canonical path, whatever the order of the expansions,
  // and every node of f <= C* + eps expanded
  for( double eps : { 0.5 , 1.0 , 2.0 } ) {
   SearchOptions o;
   o.tie_gap_abs = eps;
   const std::string e = ", eps " + std::to_string( eps ) + tag;
   const auto a = astar( d , OpenKind::automatic , o );
   check_solution( d , a , opt , "exhaustive A*" + e );
   check( a.path == cpath , "exhaustive A*, the canonical path" + e );
   check( a.stats.expanded == within( d , g , opt + eps ) ,
          "exhaustive A* expands every node of f <= C* + eps (" +
          std::to_string( a.stats.expanded ) + ")" + e );
   const auto lo = astar( d , OpenKind::heap_low_g , o ,
                          NodeLayout::wide );
   check( ( lo.path == cpath ) && ( lo.cost == opt ) ,
          "exhaustive A*, ties to the smaller g, the canonical path" + e );
   for( std::size_t k : { std::size_t( 1 ) , std::size_t( 3 ) ,
                          std::size_t( 16 ) } ) {
    BatchOptions bo;
    bo.batch = k;
    bo.tie_gap_abs = eps;
    const auto b = batch_astar( d , bo );
    check( b.solved() && ( b.cost == opt ) && ( b.path == cpath ) &&
           ( b.stats.expanded >= within( d , g , opt + eps ) ) ,
           "exhaustive batch A* K " + std::to_string( k ) +
           ", the canonical path" + e );
    }
   }
  SearchOptions r;
  r.tie_gap_rel = 0.2;
  const auto ar = astar( d , OpenKind::automatic , r );
  check( ( ar.path == cpath ) &&
         ( ar.stats.expanded == within( d , g , opt * 1.2 ) ) ,
         "exhaustive A*, relative gap 0.2" + tag );

  // the upper bound: no path cheaper than U is the bound held
  for( int u : { opt - 1 , opt , opt + 1 } ) {
   SearchOptions o;
   o.upper_bound = u;
   const auto a = astar( d , OpenKind::automatic , o );
   BatchOptions bo;
   bo.batch = 4;
   bo.upper_bound = u;
   const auto b = batch_astar( d , bo );
   const std::string e = ", U = C* " + std::to_string( u - opt ) + tag;
   if( u > opt ) {
    check( ( a.status == Status::solved ) && ( a.path == cpath ) &&
           ( b.status == Status::solved ) && ( b.path == cpath ) ,
           "upper bound above C*, the path" + e );
    }
   else
    check( ( a.status == Status::bound_held ) && a.path.empty() &&
           ( a.bound == opt - ( u < opt ? 1 : 0 ) ) &&
           ( b.status == Status::bound_held ) && b.path.empty() ,
           "upper bound not above C*, the bound held" + e );
   }

  // defaults: the search as it was, an optimal path
  check_solution( d , astar( d ) , opt , "A* of an OrderedDomain" + tag );

  // (c) the budget: fewer subproblems solved, the same path
  {
   const Budgeted db( 6 , 8 , seed );
   const Ordered dn( 6 , 8 , seed );
   SearchOptions o;
   o.upper_bound = opt + 1;
   const auto ab = astar( db , OpenKind::automatic , o );
   const auto an = astar( dn , OpenKind::automatic , o );
   check( ( ab.path == cpath ) && ( an.path == cpath ) &&
          ( db.produced < dn.produced ) &&
          ( ab.stats.expanded == an.stats.expanded ) ,
          "A* with the budget: " + std::to_string( db.produced ) +
          " subproblems instead of " + std::to_string( dn.produced ) + tag );
   BatchOptions bo;
   bo.batch = 8;
   bo.tie_gap_abs = 1;
   bo.upper_bound = opt + 1;
   db.produced = dn.produced = 0;
   const auto bb = batch_astar( db , bo );
   const auto bn = batch_astar( dn , bo );
   fewer += db.produced < dn.produced;
   check( ( bb.path == cpath ) && ( bn.path == cpath ) &&
          ( db.produced <= dn.produced ) ,
          "batch A* with the budget: " + std::to_string( db.produced ) +
          " subproblems instead of " + std::to_string( dn.produced ) + tag );
   }

  // (d) the dominance: the same optimum, fewer expansions
  {
   const Dominated dd( 6 , 8 , seed );
   const Plain dp( 6 , 8 , seed );
   for( bool ex : { false , true } ) {
    SearchOptions o;
    if( ex )
     o.tie_gap_abs = 1;
    const auto a = astar( dd , OpenKind::automatic , o );
    const auto p = astar( dp , OpenKind::automatic , o );
    check_solution( dd , a , opt , "A* with the dominance" + tag );
    check( ( a.stats.dominated > 0 ) &&
           ( a.stats.expanded < p.stats.expanded ) ,
           std::string( ex ? "exhaustive " : "" ) + "A* with the dominance: "
           + std::to_string( a.stats.expanded ) + " expansions instead of "
           + std::to_string( p.stats.expanded ) + tag );
    BatchOptions bo;
    bo.batch = 4;
    bo.tie_gap_abs = ex ? 1 : 0;
    const auto b = batch_astar( dd , bo );
    const auto q = batch_astar( dp , bo );
    check( b.solved() && ( b.cost == opt ) &&
           ( b.stats.expanded < q.stats.expanded ) ,
           std::string( ex ? "exhaustive " : "" ) +
           "batch A* with the dominance" + tag );
    }
   }

  // (e) the worker: 0 in A*, below p in the parallel searches, never two
  // calls of the same index at once; the calls without one are at most
  // those of path_cost() on the edges of the path
  {
   const ByWorker dw( 6 , 8 , seed );
   const auto a = astar( dw );
   const auto edges = [ & ]( const auto & z ) {
    return( z.path.empty() ? 0 : z.path.size() - 1 );
    };
   check( a.solved() && ( a.cost == opt ) &&
          ( dw.calls - dw.workers <= edges( a ) ) &&
          ( dw.max_worker == 0 ) ,
          "A* passes the worker 0" + tag );
   for( unsigned p : { 2u , 4u } ) {
    ByWorker dp( 6 , 8 , seed );
    ADS::ThreadPool tp( p );
    BatchOptions bo;
    bo.batch = 16;
    const auto b = batch_astar( dp , bo , & tp );
    check( b.solved() && ( b.cost == opt ) &&
           ( dp.calls - dp.workers <= edges( b ) ) &&
           ( dp.max_worker < p ) && ( dp.overlaps == 0 ) ,
           "batch A* on " + std::to_string( p ) +
           " threads passes the worker" + tag );
    ByWorker dh( 6 , 8 , seed );
    HDAOptions ho;
    ho.threads = p;
    const StateHashDistribution< ByWorker > z( dh );
    const auto h = HDAStar< ByWorker , decltype( z ) , ADS::ThreadPool >(
                    dh , z , ho ).solve();
    check( h.solved() && ( h.cost == opt ) &&
           ( dh.calls - dh.workers <= edges( h ) ) &&
           ( dh.max_worker < p ) && ( dh.overlaps == 0 ) ,
           "HDA* with " + std::to_string( p ) +
           " workers passes the worker" + tag );
    }
   HDAOptions ho;
   ho.threads = 4;
   const StateHashDistribution< Ordered > z( d );
   check_solution( d , HDAStar< Ordered , decltype( z ) , ADS::ThreadPool >(
                        d , z , ho ).solve() , opt ,
                   "HDA* of an OrderedDomain" + tag );
   }

  // (f) the batches on an Executor: the same path, z and counters for
  // every p, the sequential search included
  {
   BatchOptions bo;
   bo.batch = 16;
   bo.tie_gap_abs = 1;
   const All d0( 6 , 8 , seed );
   const auto ref = batch_astar( d0 , bo );
   check( ref.solved() && ( ref.cost == opt ) ,
          "batch A* of all the variants" + tag );
   std::uint64_t produced = 0;
   for( unsigned p : { 1u , 2u , 4u , 8u } ) {
    const All dp( 6 , 8 , seed );
    ADS::ThreadPool tp( p );
    const auto b = batch_astar( dp , bo , & tp );
    if( p == 1 )
     produced = dp.produced;
    check( same_run( b , ref ) && ( dp.produced == produced ) &&
           ( dp.overlaps == 0 ) ,
           "batch A* on " + std::to_string( p ) + " threads, the same "
           "search as without them" + tag );
    }
   }
  }

 check( fewer > 0 , "batch A* with the budget solves fewer subproblems "
        "on " + std::to_string( fewer ) + " seeds of 4" );

 // (f) one Executor for 1000 short searches
 {
  ADS::ThreadPool tp( 4 );
  BatchOptions bo;
  bo.batch = 8;
  bo.tie_gap_abs = 1;
  std::vector< Solution< std::uint32_t , int > > ref;
  for( std::uint64_t s = 0 ; s < 10 ; ++s )
   ref.push_back( batch_astar( All( 3 , 6 , s + 1 ) , bo ) );
  std::size_t same = 0;
  for( std::size_t i = 0 ; i < 1000 ; ++i ) {
   const All d( 3 , 6 , i % 10 + 1 );
   same += same_run( batch_astar( d , bo , & tp ) , ref[ i % 10 ] );
   }
  check( same == 1000 , "one Executor of 4 threads for 1000 batch A*, "
         "the same searches as without it" );
  }

 // the options checked
 {
  const Plain d( 3 , 4 , 1 );
  SearchOptions o;
  o.tie_gap_abs = -1;
  bool thrown = false;
  try { ( void ) astar( d , OpenKind::automatic , o ); }
  catch( const std::invalid_argument & ) { thrown = true; }
  check( thrown , "a negative tie gap is refused" );
  o.tie_gap_abs = 1;
  o.weight = 2;
  thrown = false;
  try { ( void ) astar( d , OpenKind::automatic , o ); }
  catch( const std::invalid_argument & ) { thrown = true; }
  check( thrown , "the exhaustive search with a weight is refused" );
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------ End File exhaustive.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
