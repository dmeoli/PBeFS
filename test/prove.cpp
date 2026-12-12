/*--------------------------------------------------------------------------*/
/*----------------------------- File prove.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The case of the tester of PBeFS [see test.cpp] for the searches given
 * the cost of a path that the caller holds: bound-prove, the searches in
 * BoundMode::prove [see SearchOptions::bound_mode], against the costs and
 * the sets of states of Dijkstra's algorithm on grids of integer and of
 * real costs; exact-cheap, the lazy A* on a Domain whose cheap heuristic
 * is exact on some states [see ExactCheapHeuristicDomain]; and portfolio,
 * the sequences of a satisficing search and of one in BoundMode::prove
 * [see PortfolioSearch].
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

#include <memory>

#include "test.h"

#include "PBeFS/astar/AStarScheme.h"
#include "PBeFS/astar/DeadEndStore.h"
#include "PBeFS/astar/PortfolioSearch.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// a grid of W x H cells, each with the cost of entering it (1, 2 or 3,
/// or with Real 1.1, 1.7 or 2.3), the moves in the 4 directions, the
/// start in a corner and the goal in the opposite one; h is the Manhattan
/// distance, consistent since no cell costs less than 1. With Deferred the
/// successors come also without their h [see DeferredDomain], and with
/// Cheap the cheap heuristic is half of h [see CheapHeuristicDomain]; with
/// Exact it is h itself, marked exact, on the last row and column [see
/// ExactCheapHeuristicDomain]. The evaluations of h and the expansions of
/// each state are counted.

template< bool Real , bool Deferred , bool Cheap = false ,
          bool Exact = false >
class CostGrid {

 public:

 using state_type = std::uint32_t;
 using cost_type = std::conditional_t< Real , double , int >;

 CostGrid( unsigned w , unsigned h , std::uint64_t seed )
  : f_w( w ) , f_h( h ) , f_c( w * h ) ,
    f_eval( new std::atomic< std::uint32_t >[ w * h ]() ) ,
    f_exp( new std::atomic< std::uint32_t >[ w * h ]() ) {
  std::uint64_t x = seed * 0x9E3779B97F4A7C15ull + 7;
  for( auto & c : f_c ) {
   x ^= x << 13;
   x ^= x >> 7;
   x ^= x << 17;
   const unsigned k = unsigned( ( x >> 11 ) % 3 );
   c = Real ? cost_type( 1.1 + 0.6 * k ) : cost_type( 1 + k );
   }
  }

 [[nodiscard]] state_type initial_state( void ) const { return( 0 ); }

 [[nodiscard]] bool is_goal( state_type s ) const {
  return( s == f_w * f_h - 1 );
  }

 [[nodiscard]] cost_type heuristic( state_type s ) const {
  ++f_eval[ s ];
  return( manhattan( s ) );
  }

 [[nodiscard]] cost_type cheap_heuristic( state_type s ) const
  requires Cheap {
  return( cost_type( manhattan( s ) / 2 ) );
  }

 [[nodiscard]] CheapEstimate< cost_type > cheap_estimate( state_type s )
  const requires Exact {
  if( exact_at( s ) )
   return( CheapEstimate< cost_type >{ manhattan( s ) , true } );
  return( CheapEstimate< cost_type >{ cost_type( manhattan( s ) / 2 ) ,
                                     false } );
  }

 [[nodiscard]] std::uint64_t hash( state_type s ) const {
  return( ( std::uint64_t( s ) + 1 ) * 0x9E3779B97F4A7C15ull );
  }

 template< class F >
 void for_each_successor( state_type s , cost_type , F && f ) const {
  ++f_exp[ s ];
  moves( s , [ & ]( state_type t , cost_type c ) {
   f( t , c , heuristic( t ) );
   } );
  }

 template< class F >
 void for_each_successor_state( state_type s , F && f ) const
  requires Deferred {
  ++f_exp[ s ];
  moves( s , f );
  }

 /// the number of the states
 [[nodiscard]] std::size_t size( void ) const { return( f_c.size() ); }

 /// whether the cheap value of s is exact with Exact: the last row and
 /// column
 [[nodiscard]] bool exact_at( state_type s ) const {
  return( ( s % f_w == f_w - 1 ) || ( s / f_w == f_h - 1 ) );
  }

 /// h of s, not counted
 [[nodiscard]] cost_type manhattan( state_type s ) const {
  const unsigned x = s % f_w , y = s / f_w;
  return( cost_type( ( f_w - 1 - x ) + ( f_h - 1 - y ) ) );
  }

 /// the costs of the paths of least cost from the start, by Dijkstra
 [[nodiscard]] std::vector< cost_type > distances( void ) const {
  std::vector< cost_type > g( size() , infinite_cost< cost_type >() );
  using E = std::pair< cost_type , state_type >;
  std::priority_queue< E , std::vector< E > , std::greater< E > > q;
  g[ 0 ] = 0;
  q.push( { cost_type( 0 ) , 0 } );
  while( ! q.empty() ) {
   const cost_type d = q.top().first;
   const state_type s = q.top().second;
   q.pop();
   if( d > g[ s ] )
    continue;
   moves( s , [ & ]( state_type t , cost_type c ) {
    if( d + c < g[ t ] ) {
     g[ t ] = d + c;
     q.push( { g[ t ] , t } );
     }
    } );
   }
  return( g );
  }

 /// the evaluations of h of s
 [[nodiscard]] std::uint32_t evaluations( state_type s ) const {
  return( f_eval[ s ].load() );
  }

 /// the expansions of s
 [[nodiscard]] std::uint32_t expansions( state_type s ) const {
  return( f_exp[ s ].load() );
  }

 /// the counters set to 0
 void clear( void ) const {
  for( std::size_t s = 0 ; s < size() ; ++s ) {
   f_eval[ s ] = 0;
   f_exp[ s ] = 0;
   }
  }

 private:

 template< class F >
 void moves( state_type s , F && f ) const {
  const unsigned x = s % f_w , y = s / f_w;
  if( x + 1 < f_w )
   f( s + 1 , f_c[ s + 1 ] );
  if( y + 1 < f_h )
   f( s + f_w , f_c[ s + f_w ] );
  if( x > 0 )
   f( s - 1 , f_c[ s - 1 ] );
  if( y > 0 )
   f( s - f_w , f_c[ s - f_w ] );
  }

 unsigned f_w;                                  ///< the columns
 unsigned f_h;                                  ///< the rows
 std::vector< cost_type > f_c;                  ///< the costs of the cells
 std::unique_ptr< std::atomic< std::uint32_t >[] > f_eval;  ///< h computed
 std::unique_ptr< std::atomic< std::uint32_t >[] > f_exp;   ///< expanded

 };  // end( class( CostGrid ) )

/// the message of the std::invalid_argument thrown by f, "" if none
template< class F >
std::string refusal( F && f )
{
 try { f(); }
 catch( const std::invalid_argument & e ) {
  return( std::string( e.what() ) );
  }
 return( std::string() );
 }

/// the checks of a search in BoundMode::prove of d, whose costs of least
/// cost from the start are g, with the bound U: r is its Solution, made
/// with the counters of d cleared before; if no path is cheaper than U,
/// the status bound_optimal with the cost U and every state of
/// \f$ g^* + h < U \f$ but the goal expanded, otherwise the optimal path
/// (any path cheaper than U, if not optimal); in both cases no state of
/// \f$ g^* + h \geq U \f$ expanded and, if deferred, none of
/// \f$ g^* \geq U \f$ evaluated
template< class D , class S >
void check_prove( const D & d , const std::vector< cost_t< D > > & g ,
                  double u , const S & r , bool deferred ,
                  const std::string & who , bool optimal = true )
{
 using Cost = cost_t< D >;
 const Cost opt = g.back();
 const double slack = std::is_floating_point_v< Cost >
                      ? cost_slack( u , real_cost_tolerance ) : 0;
 const bool held = ! ( double( opt ) < u - slack );
 std::size_t beyond = 0 , missed = 0 , early = 0;
 for( std::uint32_t s = 0 ; s + 1 < g.size() ; ++s ) {
  const double f = double( g[ s ] ) + double( d.manhattan( s ) );
  if( d.expansions( s ) && ( f >= u ) )
   ++beyond;
  if( held && ( f < u - 2 * slack ) && ! d.expansions( s ) )
   ++missed;
  if( deferred && d.evaluations( s ) && ( double( g[ s ] ) >= u ) )
   ++early;
  }
 const std::string e = who + ", U = " + std::to_string( u ) + ", C* = " +
                       std::to_string( double( opt ) );
 check( ( beyond == 0 ) && ( missed == 0 ) && ( early == 0 ) ,
        "prove: " + std::to_string( beyond ) + " states of f >= U "
        "expanded, " + std::to_string( missed ) + " of f < U not, " +
        std::to_string( early ) + " of g >= U evaluated, " + e );
 if( held )
  check( ( r.status == Status::bound_optimal ) && r.path.empty() &&
         ( double( r.cost ) ==
           ( std::is_floating_point_v< Cost > ? u : std::ceil( u ) ) ) &&
         ( r.cost == r.bound ) , "prove, U optimal, " + e );
 else
  if( optimal )
   check_solution( d , r , opt , "prove, a path cheaper than U, " + e );
  else
   check_path( d , r , "prove, a path cheaper than U, " + e , u - slack );
 }

/// the bounds U tried on a grid of optimal cost opt and h( s_0 ) h0: C*,
/// above it, h0 (below C*, so that nothing is expanded) and, with real
/// costs, C* within the slack of the real costs and C* just above it
template< class Cost >
std::vector< double > bounds( Cost opt , Cost h0 )
{
 std::vector< double > u = { double( opt ) , double( opt ) + 1 ,
                             double( h0 ) };
 if constexpr( std::is_floating_point_v< Cost > ) {
  u.push_back( double( opt ) * ( 1 + 1e-12 ) );
  u.push_back( double( opt ) + 1e-3 );
  u.push_back( double( opt ) - 0.05 );
  }
 return( u );
 }

/// BoundMode::prove on grids of the costs of Real, every scheme that
/// takes it, the sequential A* deferred, lazy and weighted, against
/// Dijkstra's algorithm
template< bool Real >
void prove_grids( void )
{
 using Eager = CostGrid< Real , false >;
 using Lazy = CostGrid< Real , true , true >;
 using Cost = cost_t< Eager >;
 const std::string kind = Real ? "real costs" : "integer costs";
 const AStarScheme schemes[] = { AStarScheme::astar , AStarScheme::batch ,
                                 AStarScheme::hda , AStarScheme::farm ,
                                 AStarScheme::kbfs };
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const Eager d( 12 , 9 , seed );
  const Lazy dl( 12 , 9 , seed );
  const auto g = d.distances();
  const Cost opt = g.back() , h0 = d.manhattan( 0 );
  const std::string tag = ", " + kind + ", seed " + std::to_string( seed );
  for( double u : bounds( opt , h0 ) ) {
   ParallelOptions o;
   o.upper_bound = u;
   o.bound_mode = BoundMode::prove;
   o.batch = 4;
   for( AStarScheme s : schemes )
    for( unsigned p : { 1u , 4u } ) {
     o.threads = p;
     const std::string who = std::string( astar_scheme_name( s ) ) +
                             " on " + std::to_string( p ) + " threads" + tag;
     d.clear();
     const auto r = run_astar_scheme( s , d , o );
     check_prove( d , g , u , r , false , who );
     if( u == double( h0 ) )
      check( r.stats.expanded == 0 , "prove, h( s0 ) >= U expands "
             "nothing, " + who );
     // the deferred evaluation, eager and lazy, by A* and HDA*
     if( ( s == AStarScheme::astar ) || ( s == AStarScheme::hda ) )
      for( bool lazy : { false , true } ) {
       ParallelOptions ol = o;
       ol.lazy_heuristic = lazy;
       dl.clear();
       const auto rl = run_astar_scheme( s , dl , ol );
       check_prove( dl , g , u , rl , true , who + ", deferred" +
                    ( lazy ? ", lazy" : "" ) );
       }
     }
   // weighted A*: a path cheaper than U within w C*, or U proven optimal
   SearchOptions ow;
   ow.upper_bound = u;
   ow.bound_mode = BoundMode::prove;
   ow.weight = 2;
   d.clear();
   const auto rw = AStar< Eager >( d , ow ).solve();
   check_prove( d , g , u , rw , false , "weighted A*, w = 2" + tag ,
                false );
   if( rw.solved() )
    check( double( rw.cost ) <= 2 * double( opt ) * ( 1 + 1e-9 ) ,
           "prove, weighted A* within w C*" + tag );
   }

  // an infinite U prunes nothing: the counts of the default mode
  {
   SearchOptions od , op;
   op.bound_mode = BoundMode::prove;
   const auto a = AStar< Eager >( d , od ).solve();
   const auto b = AStar< Eager >( d , op ).solve();
   BatchOptions bd , bp;
   bd.batch = bp.batch = 4;
   bp.bound_mode = BoundMode::prove;
   const auto c = batch_astar( d , bd );
   const auto e = batch_astar( d , bp );
   check( b.solved() && ( a.cost == b.cost ) && ( a.path == b.path ) &&
          ( a.stats.expanded == b.stats.expanded ) &&
          ( a.stats.generated == b.stats.generated ) &&
          ( a.stats.stored == b.stats.stored ) && e.solved() &&
          ( c.cost == e.cost ) && ( c.path == e.path ) &&
          ( c.stats.expanded == e.stats.expanded ) &&
          ( c.stats.stored == e.stats.stored ) ,
          "prove with U infinite, the counts of the default mode" + tag );
   }

  // the reused A*, the batches on an Executor and HDA* at every run: the
  // same outcome as a new search
  {
   SearchOptions o;
   o.upper_bound = double( opt );
   o.bound_mode = BoundMode::prove;
   AStar< Eager > a( d , SearchOptions{} );
   ( void ) a.search();
   a.set_options( o );
   const auto r1 = a.search();
   const auto r0 = AStar< Eager >( d , o ).solve();
   check( ( r1.status == Status::bound_optimal ) &&
          ( r1.stats.expanded == r0.stats.expanded ) &&
          ( r1.stats.stored == r0.stats.stored ) ,
          "prove, AStar::search() after set_options()" + tag );
   BatchOptions bo;
   static_cast< SearchOptions & >( bo ) = o;
   bo.batch = 8;
   ADS::ThreadPool tp( 4 );
   BatchAStar< Eager > b1( d , bo ) , b4( d , bo );
   b4.set_executor( & tp );
   const auto s1 = b1.solve() , s4 = b4.solve();
   check( ( s1.status == Status::bound_optimal ) &&
          ( s4.status == Status::bound_optimal ) &&
          ( s1.stats.expanded == s4.stats.expanded ) &&
          ( s1.stats.generated == s4.stats.generated ) &&
          ( s1.stats.stored == s4.stats.stored ) ,
          "prove, BatchAStar on an Executor, the same search" + tag );
   for( double u : { double( opt ) , double( opt ) + 1 } ) {
    ParallelOptions po;
    po.upper_bound = u;
    po.bound_mode = BoundMode::prove;
    po.threads = 4;
    std::size_t same = 0;
    for( int k = 0 ; k < 5 ; ++k ) {
     const auto r = run_astar_scheme( AStarScheme::hda , d , po );
     same += ( u == double( opt ) ) ? ( r.status == Status::bound_optimal )
                                    : ( r.solved() &&
                                        same_cost( r.cost , opt ) );
     }
    check( same == 5 , "prove, HDA* on 4 threads, the same outcome at "
           "every run, U = C* + " + std::to_string( u - double( opt ) ) +
           tag );
    }
   SearchOptions ol = o;
   ol.node_limit = 5;
   check( AStar< Eager >( d , ol ).solve().status == Status::node_limit ,
          "prove, the node limit first" + tag );
   }
  }
 }

/// the lazy A* and HDA* on a grid whose cheap value is exact on the last
/// row and column, against the same grid without the flag
template< bool Real >
void exact_grids( void )
{
 using Plain = CostGrid< Real , true , true >;
 using Exact = CostGrid< Real , true , true , true >;
 using Pruned = DeadEndPruningDomain< Exact >;
 static_assert( ExactCheapHeuristicDomain< Exact > &&
                ExactCheapHeuristicDomain< Pruned > &&
                ! ExactCheapHeuristicDomain< Plain > &&
                ! ExactCheapHeuristicDomain< DeadEndPruningDomain< Plain > > );
 using Cost = cost_t< Exact >;
 const std::string kind = Real ? "real costs" : "integer costs";
 const DeadEndStore< std::uint32_t > store;
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const Plain dp( 14 , 10 , seed );
  const Exact de( 14 , 10 , seed );
  const Pruned dx( de , store );
  const auto g = de.distances();
  const Cost opt = g.back();
  const double slack = 1e-9 * ( 1 + double( opt ) );
  const std::string tag = ", " + kind + ", seed " + std::to_string( seed );
  // the evaluations: none of an exact state, the counter the sum of
  // those of the states but s0; the expansions: those of f < C*, and none
  // of f > C* by A* (the workers of HDA* may expand above C*)
  const auto checked = [ & ]( const auto & r , const std::string & who ,
                              bool parallel ) {
   check( r.solved() && same_cost( r.cost , opt ) ,
          "exact-cheap, optimal, " + who + tag );
   std::uint64_t ev = 0;
   bool none = true , all = true , over = false;
   for( std::uint32_t s = 0 ; s < de.size() ; ++s ) {
    ev += de.evaluations( s );
    none = none && ( ( ! de.exact_at( s ) ) || ( de.evaluations( s ) == 0 ) );
    const double f = double( g[ s ] ) + double( de.manhattan( s ) );
    if( f < double( opt ) - slack )
     all = all && ( de.expansions( s ) > 0 );
    if( f > double( opt ) + slack )
     over = over || ( de.expansions( s ) > 0 );
    }
   check( none , "exact-cheap, no exact state evaluated, " + who + tag );
   check( ev == r.stats.evaluated + 1 ,
          "exact-cheap, the counter evaluated, " + who + tag );
   check( all && ( parallel || ! over ) , "exact-cheap, the states of "
          "f < C* expanded, none of f > C* by A*, " + who + tag );
   };
  SearchOptions o;
  o.lazy_heuristic = true;
  dp.clear();
  const auto rp = AStar< Plain >( dp , o ).solve();
  de.clear();
  const auto re = AStar< Exact >( de , o ).solve();
  checked( re , "A*" , false );
  check( re.stats.evaluated < rp.stats.evaluated ,
         "exact-cheap, fewer evaluations than without the flag" + tag );
  de.clear();
  const auto rx = AStar< Pruned >( dx , o ).solve();
  checked( rx , "A* on DeadEndPruningDomain" , false );
  check( rx.stats.evaluated == re.stats.evaluated ,
         "exact-cheap, DeadEndPruningDomain forwards the flag" + tag );
  for( unsigned p : { 1u , 4u } ) {
   ParallelOptions op;
   op.lazy_heuristic = true;
   op.threads = p;
   de.clear();
   const auto rh = run_astar_scheme( AStarScheme::hda , de , op );
   checked( rh , "HDA* on " + std::to_string( p ) + " threads" , p > 1 );
   }
  }
 }

/// the portfolios on the grids: a greedy or weighted step, then a scheme in
/// BoundMode::prove, on the same grid or on its deferred view
template< bool Real >
void portfolio_grids( void )
{
 using Eager = CostGrid< Real , false >;
 using Lazy = CostGrid< Real , true , true >;
 using Cost = cost_t< Eager >;
 using Steps = std::vector< PortfolioStep< std::uint32_t , Cost > >;
 const std::string kind = Real ? "real costs" : "integer costs";
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const Eager d( 12 , 9 , seed );
  const Lazy dl( 12 , 9 , seed );
  const Cost opt = d.distances().back();
  const std::string tag = ", " + kind + ", seed " + std::to_string( seed );
  // the portfolio proves its path optimal; the last step either improves
  // the path of the first or proves it optimal
  const auto proved = [ & ]( PortfolioSearch< std::uint32_t , Cost > & p ,
                             const std::string & who ) {
   const auto r = p.solve();
   const auto & o = p.outcomes();
   check( r.solved() && same_cost( r.cost , opt ) &&
          same_cost( r.bound , r.cost ) && ( o.size() == 2 ) ,
          "portfolio, optimal and proven, " + who + tag );
   if( o.size() != 2 )
    return;
   const bool first = same_cost( o[ 0 ].cost , opt );
   check( first ? ( o[ 1 ].status == Status::bound_optimal )
                : ( o[ 1 ].status == Status::solved ) ,
          "portfolio, the last step proves or improves, " + who + tag );
   check( r.stats.expanded == o[ 0 ].stats.expanded +
                              o[ 1 ].stats.expanded ,
          "portfolio, the counters summed, " + who + tag );
   };
  GreedyOptions gbfs , wa;
  wa.weight = 2;
  for( AStarScheme s : { AStarScheme::astar , AStarScheme::batch ,
                         AStarScheme::hda , AStarScheme::farm } ) {
   ParallelOptions po;
   po.threads = s == AStarScheme::astar ? 1 : 4;
   const std::string name( astar_scheme_name( s ) );
   PortfolioSearch< std::uint32_t , Cost > p( Steps{
    greedy_step( d , gbfs ) , scheme_step( s , d , po ) } );
   proved( p , "GBFS then " + name );
   PortfolioSearch< std::uint32_t , Cost > q( Steps{
    greedy_step( d , wa ) , scheme_step( s , d , po ) } );
   proved( q , "weighted A* then " + name );
   }
  // the views: the greedy step on the grid, A* lazy on its deferred view
  ParallelOptions lz;
  lz.lazy_heuristic = true;
  PortfolioSearch< std::uint32_t , Cost > v( Steps{
   greedy_step( d , gbfs ) , scheme_step( AStarScheme::astar , dl , lz ) } );
  proved( v , "GBFS then lazy A* on the deferred view" );
  // an iterated search, GBFS and then w = 2, then A*
  IteratedOptions it;
  it.phases = { gbfs , wa };
  PortfolioSearch< std::uint32_t , Cost > i( Steps{
   iterated_step( d , it ) , scheme_step( AStarScheme::astar , d ) } );
  proved( i , "iterated then A*" );
  // a known U = C*: proven with no path, and no expansion of f = C*
  PortfolioSearch< std::uint32_t , Cost > u( Steps{
   scheme_step( AStarScheme::astar , d ) } , double( opt ) );
  const auto ru = u.solve();
  check( ( ru.status == Status::bound_optimal ) && ru.path.empty() &&
         same_cost( ru.cost , opt ) ,
         "portfolio, a known U = C* proven" + tag );
  // the node limit of the last step: the path of the first, not proven
  ParallelOptions one;
  one.node_limit = 1;
  PortfolioSearch< std::uint32_t , Cost > l( Steps{
   greedy_step( d , gbfs ) , scheme_step( AStarScheme::astar , d , one ) } );
  const auto rl = l.solve();
  check( rl.solved() && ( rl.bound == Cost( 0 ) ) &&
         ( l.outcomes().back().status == Status::node_limit ) ,
         "portfolio, the node limit of A*: the greedy path, not proven" +
         tag );
  // a weighted scheme step is not optimal: the next step still runs
  ParallelOptions w2;
  w2.weight = 2;
  PortfolioSearch< std::uint32_t , Cost > ws( Steps{
   scheme_step( AStarScheme::astar , d , w2 ) ,
   scheme_step( AStarScheme::astar , d ) } );
  const auto rw = ws.solve();
  check( rw.solved() && same_cost( rw.cost , opt ) &&
         ( ws.outcomes().size() == 2 ) ,
         "portfolio, weighted A* then A*" + tag );
  }
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/
// BoundMode::prove: the bound proven optimal or a cheaper path, the
// pruning of f >= U, the deferred evaluation, the refusals

void test_bound_prove( const std::string & )
{
 prove_grids< false >();
 prove_grids< true >();

 // the tie gaps, the weight of the searches that take 1 only, the
 // duplicate dropping and the schemes without the mode refused
 using Eager = CostGrid< false , false >;
 const Eager d( 6 , 5 , 1 );
 ParallelOptions o;
 o.bound_mode = BoundMode::prove;
 o.upper_bound = 20;
 for( AStarScheme s : { AStarScheme::astar , AStarScheme::batch ,
                        AStarScheme::hda , AStarScheme::farm } ) {
  ParallelOptions t = o;
  t.tie_gap_abs = 1;
  const std::string m = refusal( [ & ] {
   ( void ) run_astar_scheme( s , d , t ); } );
  check( m.find( "prove" ) != std::string::npos ,
         "prove, a tie gap refused by " +
         std::string( astar_scheme_name( s ) ) + ": " + m );
  if( s == AStarScheme::astar )
   continue;
  ParallelOptions w = o;
  w.weight = 2;
  const std::string mw = refusal( [ & ] {
   ( void ) run_astar_scheme( s , d , w ); } );
  check( mw.find( "prove" ) != std::string::npos ,
         "prove, the weight 2 refused by " +
         std::string( astar_scheme_name( s ) ) + ": " + mw );
  }
 SearchOptions dd = o;
 dd.weight = 2;
 dd.drop_duplicates = true;
 const std::string md = refusal( [ & ] {
  ( void ) AStar< Eager >( d , dd ).solve(); } );
 check( md.find( "prove" ) != std::string::npos ,
        "prove, the duplicate dropping refused: " + md );
 for( AStarScheme s : { AStarScheme::spastar , AStarScheme::mqastar ,
                        AStarScheme::multiastar } ) {
  const std::string m = refusal( [ & ] {
   ( void ) run_astar_scheme( s , d , o ); } );
  check( m.find( "feature prove" ) != std::string::npos ,
         "prove refused by the scheme " +
         std::string( astar_scheme_name( s ) ) + ": " + m );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the exact flag of the cheap heuristic: no exact state evaluated, the
// expansions of A*, the flag forwarded by DeadEndPruningDomain

void test_exact_cheap( const std::string & )
{
 exact_grids< false >();
 exact_grids< true >();
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the portfolios: the path optimal and proven, the last step proving or
// improving, the views, a known U, the node limit, the refusals

void test_portfolio( const std::string & )
{
 portfolio_grids< false >();
 portfolio_grids< true >();

 using Eager = CostGrid< false , false >;
 using Steps = std::vector< PortfolioStep< std::uint32_t , int > >;
 const Eager d( 6 , 5 , 1 );
 for( AStarScheme s : { AStarScheme::spastar , AStarScheme::mqastar ,
                        AStarScheme::multiastar } ) {
  const std::string m = refusal( [ & ] {
   ( void ) scheme_step( s , d ); } );
  check( m.find( "feature prove" ) != std::string::npos ,
         "portfolio, the scheme " + std::string( astar_scheme_name( s ) ) +
         " refused: " + m );
  }
 ParallelOptions gap;
 gap.tie_gap_abs = 1;
 check( refusal( [ & ] { ( void ) scheme_step( AStarScheme::astar , d ,
                                               gap ); } ) != "" ,
        "portfolio, a tie gap refused" );
 check( refusal( [ & ] { ( void ) iterated_step( d , IteratedOptions{} ); } )
        != "" , "portfolio, an iterated step without phases refused" );
 check( refusal( [ & ] {
         PortfolioSearch< std::uint32_t , int > p( Steps{} ); } ) != "" ,
        "portfolio, no step refused" );
 check( refusal( [ & ] {
         PortfolioSearch< std::uint32_t , int > p( Steps( 1 ) ); } ) != "" ,
        "portfolio, a step without search refused" );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- End File prove.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
