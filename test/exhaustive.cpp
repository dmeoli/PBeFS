/*--------------------------------------------------------------------------*/
/*-------------------------- File exhaustive.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The case of the tester of PBeFS [see test.cpp] for the searches of a
 * graph whose expansions are expensive: the canonical parent of an
 * OrderedDomain, the exhaustive termination with a tolerance and an upper
 * bound [see SearchOptions::tie_gap_abs], the budget of a BudgetDomain,
 * the dominance of a DominatingDomain, the index of the worker of a
 * WorkerDomain and the batches of BatchAStar on an Executor; the case
 * search-reuse, the searches of AStar and BatchAStar repeated on the
 * structures that the object keeps [see AStar::search()], against new
 * objects; the case astar-scheme, the searches chosen by their scheme and
 * the table of their features against what they do [see AStarScheme.h],
 * BoundMode::prove included.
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

#include <chrono>

#include <memory>

#include <thread>

#include "test.h"

#include "PBeFS/astar/AStarScheme.h"

#include "PBeFS/astar/HDAStar.h"

#include "PBeFS/astar/SlidingTile.h"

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
/// flags give order(), dominators(), the budget and the worker, and Net
/// the nblocks of the layers, a pairwise heuristic and the edges one at a
/// time, so that every scheme of AStarScheme runs on it. The states whose
/// successors are generated are recorded [see expanded()].

template< bool Order , bool Dom , bool Budget , bool Worker ,
          bool Net = false >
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
  f_seen.reset( new std::atomic< bool >[ size() ]() );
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

 [[nodiscard]] std::size_t num_nblocks( void ) const requires( Net ) {
  return( f_l + 2 );
  }

 [[nodiscard]] std::size_t nblock( state_type s ) const requires( Net ) {
  return( layer( s ) );
  }

 template< class F > requires( Net )
 void for_each_nblock_successor( std::size_t b , F && f ) const {
  if( b <= f_l )
   f( b + 1 );
  }

 [[nodiscard]] int pairwise_heuristic( state_type s , state_type t ) const
  requires( Net ) {
  return( layer( t ) > layer( s ) ? int( layer( t ) - layer( s ) ) : 0 );
  }

 template< class F > requires( Net )
 void for_each_action( state_type s , F && f ) const {
  for( std::size_t a = 0 ; a < edges( s ) ; ++a )
   f( a );
  }

 template< class F > requires( Net )
 void evaluate_edge( state_type s , int , std::size_t a , F && f ) const {
  ++calls;
  f_seen[ s ].store( true );
  const auto [ t , c ] = edge( s , a );
  ++produced;
  f( t , c , heuristic( t ) );
  }

 /// true if the successors of s have been generated
 [[nodiscard]] bool expanded( state_type s ) const {
  return( f_seen[ s ].load() );
  }

 void dominators( state_type s , std::vector< state_type > & out ) const
  requires( Dom ) {
  const unsigned l = layer( s );
  if( ( l >= 1 ) && ( l <= f_l ) )
   out.push_back( 1 + ( ( s - 1 ) ^ 1u ) );
  }

 mutable std::atomic< std::uint64_t > produced{ 0 };   ///< subproblems
 mutable std::atomic< std::uint64_t > calls{ 0 };      ///< expansions
 mutable std::atomic< std::uint64_t > cut{ 0 };        ///< over budget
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
  f_seen[ s ].store( true );
  for( std::size_t j = 0 ; j < edges( s ) ; ++j ) {
   const auto [ t , c ] = edge( s , j );
   const int h = heuristic( t );
   if( c + h > budget ) {
    ++cut;                             // beyond the budget: not solved
    continue;
    }
   ++produced;
   f( t , c , h );
   }
  if( w )
   f_busy[ w->value % 64 ].store( false );
  }

 /// the number of the successors of s
 [[nodiscard]] std::size_t edges( state_type s ) const {
  const unsigned l = layer( s );
  return( l < f_l ? f_w : l == f_l ? 1 : 0 );
  }

 /// the successor j of s and the cost of its edge
 [[nodiscard]] std::pair< state_type , int > edge( state_type s ,
                                                   std::size_t j ) const {
  const unsigned l = layer( s ) , k = unsigned( j );
  if( l == 0 )
   return( std::make_pair( state_type( 1 + k ) ,
                           1 + f_base[ f_w + k / 2 ] ) );
  const unsigned i = ( s - 1 ) % f_w;
  if( l < f_l )
   return( std::make_pair( state_type( 1 + l * f_w + k ) ,
                           1 + f_pen[ l * f_w + i / 2 ] +
                           f_base[ ( l + 1 ) * f_w + k / 2 ] ) );
  return( std::make_pair( goal() , 1 + f_pen[ l * f_w + i / 2 ] ) );
  }

 unsigned f_l;                                  ///< the layers
 unsigned f_w;                                  ///< their width
 std::vector< int > f_pen;                      ///< cost of leaving a pair
 std::vector< int > f_base;                     ///< cost of entering one
 mutable std::array< std::atomic< bool > , 64 > f_busy{};  ///< in use
 std::unique_ptr< std::atomic< bool >[] > f_seen;  ///< states expanded

 };  // end( class( LayerDag ) )

/// a DAG whose single goal is generated first by an expensive path and
/// then by cheaper ones, the states in a topological order: the root 0,
/// the chain 1, ..., M of edges of cost 1, from each state i of the chain
/// (the root included) an edge of cost 20 - 3 i to the goal M + 1, i.e., a
/// path of cost 20 - 2 i, and the hub M + 2, at cost M + 1 from the root,
/// whose W leaves cost 1, ..., W more; h = 0. With Budget the expansion
/// skips the successors beyond the budget, and the successors given are
/// counted in produced

template< bool Budget >
class LateGoalDag {

 public:

 using state_type = std::uint32_t;
 using cost_type = int;

 static constexpr unsigned M = 5;               ///< the chain
 static constexpr unsigned W = 20;              ///< the leaves of the hub

 [[nodiscard]] state_type initial_state( void ) const { return( 0 ); }

 [[nodiscard]] state_type goal( void ) const { return( M + 1 ); }

 [[nodiscard]] bool is_goal( state_type s ) const { return( s == goal() ); }

 [[nodiscard]] int heuristic( state_type ) const { return( 0 ); }

 [[nodiscard]] std::uint64_t hash( state_type s ) const {
  return( ( std::uint64_t( s ) + 1 ) * 0x9E3779B97F4A7C15ull );
  }

 [[nodiscard]] std::size_t size( void ) const { return( M + 3 + W ); }

 template< class F >
 void for_each_successor( state_type s , int , F && f ) const {
  expand( s , std::numeric_limits< int >::max() , f );
  }

 template< class F > requires( Budget )
 void for_each_successor( state_type s , SuccessorBudget< int > b ,
                          F && f ) const {
  expand( s , b.value , f );
  }

 mutable std::atomic< std::uint64_t > produced{ 0 };   ///< subproblems

 private:

 template< class F >
 void expand( state_type s , int budget , F && f ) const {
  const auto give = [ & ]( state_type t , int c ) {
   if( c > budget )
    return;                            // beyond the budget: not solved
   ++produced;
   f( t , c , 0 );
   };
  const state_type hub = M + 2;
  if( s <= M ) {
   if( s < M )
    give( s + 1 , 1 );
   give( goal() , int( 20 - 3 * s ) );
   if( s == 0 )
    give( hub , int( M + 1 ) );
   }
  if( s == hub )
   for( unsigned j = 1 ; j <= W ; ++j )
    give( hub + j , int( j ) );
  }

 };  // end( class( LateGoalDag ) )

/// two paths of real costs to the goal 3, the first one generated through
/// 1 at cost 2 and the second one through 2 cheaper by delta, less than
/// the tolerance by default of the real costs; h = 0

class TwoPaths {

 public:

 using state_type = std::uint32_t;
 using cost_type = double;

 explicit TwoPaths( double delta ) : f_delta( delta ) {}

 [[nodiscard]] state_type initial_state( void ) const { return( 0 ); }

 [[nodiscard]] bool is_goal( state_type s ) const { return( s == 3 ); }

 [[nodiscard]] double heuristic( state_type ) const { return( 0 ); }

 [[nodiscard]] std::uint64_t hash( state_type s ) const {
  return( ( std::uint64_t( s ) + 1 ) * 0x9E3779B97F4A7C15ull );
  }

 template< class F >
 void for_each_successor( state_type s , double , F && f ) const {
  if( s == 0 ) {
   f( state_type( 1 ) , 1.0 , 0.0 );
   f( state_type( 2 ) , 1.5 , 0.0 );
   }
  if( s == 1 )
   f( state_type( 3 ) , 1.0 , 0.0 );
  if( s == 2 )
   f( state_type( 3 ) , 0.5 - f_delta , 0.0 );
  }

 private:

 double f_delta;                                ///< the saving of 2

 };  // end( class( TwoPaths ) )

/// a layered DAG whose expansions are slow, of a time that changes from
/// state to state, so that the tasks of a farm come back out of order and
/// a node is reached by a cheaper path while it is being expanded: the
/// root 0, L layers of W states, each leading to every state of the next
/// one at a cost in [ 1 , 40 ], and the goal 1 + L W; h = 0. An expansion
/// of a state that another one is still expanding is counted in overlaps

class SlowDag {

 public:

 using state_type = std::uint32_t;
 using cost_type = int;

 SlowDag( unsigned layers , unsigned width , std::uint64_t seed )
  : f_l( layers ) , f_w( width ) , f_c( ( layers + 1 ) * width * width ) ,
    f_busy( new std::atomic< bool >[ 2 + layers * width ]() ) {
  std::uint64_t x = seed * 0x9E3779B97F4A7C15ull + 1;
  for( int & c : f_c ) {
   x ^= x << 13;
   x ^= x >> 7;
   x ^= x << 17;
   c = 1 + int( ( x >> 11 ) % 40 );
   }
  }

 [[nodiscard]] state_type initial_state( void ) const { return( 0 ); }

 [[nodiscard]] state_type goal( void ) const { return( 1 + f_l * f_w ); }

 [[nodiscard]] bool is_goal( state_type s ) const { return( s == goal() ); }

 [[nodiscard]] int heuristic( state_type ) const { return( 0 ); }

 [[nodiscard]] std::uint64_t hash( state_type s ) const {
  return( ( std::uint64_t( s ) + 1 ) * 0x9E3779B97F4A7C15ull );
  }

 template< class F >
 void for_each_successor( state_type s , int , F && f ) const {
  if( f_busy[ s ].exchange( true ) )
   ++overlaps;
  std::this_thread::sleep_for( std::chrono::microseconds(
                                50 + ( s * 7919 ) % 900 ) );
  const unsigned l = s == 0 ? 0 : 1 + ( s - 1 ) / f_w;
  const unsigned i = s == 0 ? 0 : ( s - 1 ) % f_w;
  if( l < f_l )
   for( unsigned j = 0 ; j < f_w ; ++j )
    f( state_type( 1 + l * f_w + j ) , f_c[ ( l * f_w + i ) * f_w + j ] ,
       0 );
  else
   if( l == f_l )
    f( goal() , 1 , 0 );
  f_busy[ s ].store( false );
  }

 mutable std::atomic< std::uint64_t > overlaps{ 0 };   ///< at once

 private:

 unsigned f_l;                                  ///< the layers
 unsigned f_w;                                  ///< their width
 std::vector< int > f_c;                        ///< the costs of the edges
 std::unique_ptr< std::atomic< bool >[] > f_busy;  ///< being expanded

 };  // end( class( SlowDag ) )

/// a root 0 with the successors 1, ..., 5, generated in this order and
/// all of the same f and g, each leading to the goal 6: the first one
/// expanded gives the path; with Order, order( s ) = s

template< class Cost , bool Order >
class TieFan {

 public:

 using state_type = std::uint32_t;
 using cost_type = Cost;

 [[nodiscard]] state_type initial_state( void ) const { return( 0 ); }

 [[nodiscard]] bool is_goal( state_type s ) const { return( s == 6 ); }

 [[nodiscard]] Cost heuristic( state_type s ) const {
  return( Cost( s == 0 ? 2 : s == 6 ? 0 : 1 ) );
  }

 [[nodiscard]] std::uint64_t hash( state_type s ) const {
  return( ( std::uint64_t( s ) + 1 ) * 0x9E3779B97F4A7C15ull );
  }

 template< class F >
 void for_each_successor( state_type s , Cost , F && f ) const {
  if( s == 0 )
   for( state_type t = 1 ; t <= 5 ; ++t )
    f( t , Cost( 1 ) , Cost( 1 ) );
  else
   if( s < 6 )
    f( state_type( 6 ) , Cost( 1 ) , Cost( 0 ) );
  }

 [[nodiscard]] state_type order( state_type s ) const requires( Order ) {
  return( s );
  }

 };  // end( class( TieFan ) )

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

/// an open grid of W x H cells, from the corner 0 to the opposite one, with
/// 4 moves of cost 1 and the Manhattan distance as h, or 0 if blind: with
/// h = 0 the search stores about all the cells
template< class Cost >
class OpenGrid {

 public:

 using state_type = std::uint32_t;
 using cost_type = Cost;

 OpenGrid( unsigned w , unsigned h , bool blind )
  : f_w( w ) , f_h( h ) , f_blind( blind ) {}

 [[nodiscard]] state_type initial_state( void ) const { return( 0 ); }

 [[nodiscard]] bool is_goal( state_type s ) const {
  return( s == f_w * f_h - 1 );
  }

 [[nodiscard]] Cost heuristic( state_type s ) const {
  if( f_blind )
   return( Cost( 0 ) );
  return( Cost( f_w - 1 - s % f_w + f_h - 1 - s / f_w ) );
  }

 [[nodiscard]] std::uint64_t hash( state_type s ) const {
  return( ( std::uint64_t( s ) + 1 ) * 0x9E3779B97F4A7C15ull );
  }

 template< class F >
 void for_each_successor( state_type s , Cost , F && f ) const {
  const unsigned x = s % f_w , y = s / f_w;
  if( x + 1 < f_w )
   f( s + 1 , Cost( 1 ) , heuristic( s + 1 ) );
  if( y + 1 < f_h )
   f( s + f_w , Cost( 1 ) , heuristic( s + f_w ) );
  if( x > 0 )
   f( s - 1 , Cost( 1 ) , heuristic( s - 1 ) );
  if( y > 0 )
   f( s - f_w , Cost( 1 ) , heuristic( s - f_w ) );
  }

 private:

 unsigned f_w;                                  ///< the columns
 unsigned f_h;                                  ///< the rows
 bool f_blind;                                  ///< h = 0

 };  // end( class( OpenGrid ) )

/// true if a and b are the same search: status, cost, bound, path and all
/// the counters but the time
template< class S >
bool same_search( const S & a , const S & b )
{
 const SearchStats & x = a.stats , & y = b.stats;
 return( ( a.status == b.status ) && ( a.cost == b.cost ) &&
         ( a.bound == b.bound ) && ( a.path == b.path ) &&
         ( x.expanded == y.expanded ) && ( x.reexpanded == y.reexpanded ) &&
         ( x.generated == y.generated ) && ( x.duplicates == y.duplicates ) &&
         ( x.stored == y.stored ) && ( x.evaluated == y.evaluated ) &&
         ( x.goals_generated == y.goals_generated ) &&
         ( x.dominated == y.dominated ) && ( x.bytes == y.bytes ) &&
         ( x.bytes_nodes == y.bytes_nodes ) &&
         ( x.bytes_closed == y.bytes_closed ) &&
         ( x.bytes_open == y.bytes_open ) &&
         ( x.expanded_by == y.expanded_by ) &&
         ( x.stored_by == y.stored_by ) );
 }

/// the searches of the domains made by make( i ), i < n, by one AStar
/// object and by a new one each: the same search each time; the AStar
/// object gets the Domain by set_domain(), every one but the first
template< class D , class Open = astar_open_t< D > , class Make >
void check_reuse( std::size_t n , Make && make , const SearchOptions & o ,
                  const std::string & what )
{
 std::size_t same = 0 , solved = 0;
 const D d0 = make( std::size_t( 0 ) );
 AStar< D , Open > a( d0 , o );
 for( std::size_t i = 0 ; i < n ; ++i ) {
  const D d = make( i );
  a.set_domain( d );
  const auto r = a.search();
  const auto f = AStar< D , Open >( d , o ).solve();
  same += same_search( r , f );
  solved += f.solved();
  }
 check( ( same == n ) && ( solved > 0 ) ,
        what + ": one AStar for " + std::to_string( n ) + " searches, " +
        std::to_string( same ) + " the same as a new one" );
 }

}  // end( namespace )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void test_search_reuse( const std::string & )
{
 // the sizes of the grids: small ones, and every 100 one of 300 x 300 with
 // h = 0, whose search grows CLOSED past its 1024 slots and the pool past
 // its first chunk, followed by small ones again
 const auto grid = []< class Cost >( std::size_t i ) {
  if( i % 100 == 50 )
   return( OpenGrid< Cost >( 300 , 300 , true ) );
  return( OpenGrid< Cost >( unsigned( 1 + i % 37 ) , unsigned( 1 + i % 23 ) ,
                            i % 3 == 0 ) );
  };
 check_reuse< OpenGrid< int > >( 1000 , [ & ]( std::size_t i ) {
  return( grid.template operator()< int >( i ) );
  } , SearchOptions() , "integer grids" );
 check_reuse< OpenGrid< double > >( 300 , [ & ]( std::size_t i ) {
  return( grid.template operator()< double >( i ) );
  } , SearchOptions() , "real grids" );
 check_reuse< OpenGrid< int > , HeapOpenList< search_node_t<
               OpenGrid< int > > > >( 300 , [ & ]( std::size_t i ) {
  return( grid.template operator()< int >( i ) );
  } , SearchOptions() , "integer grids, the heap" );
 {
  SearchOptions o;
  o.expected_nodes = 4;
  check_reuse< OpenGrid< int > >( 300 , [ & ]( std::size_t i ) {
   return( grid.template operator()< int >( i ) );
   } , o , "integer grids, 4 nodes expected" );
  o.goal_at_generation = true;
  o.weight = 2;
  check_reuse< OpenGrid< int > >( 300 , [ & ]( std::size_t i ) {
   return( grid.template operator()< int >( i ) );
   } , o , "integer grids, the weight 2 and the goal at generation" );
  }
 // the 8-puzzle, whose nodes have no parent [see CompactNode]
 check_reuse< EightPuzzle >( 1000 , []( std::size_t i ) {
  return( EightPuzzle( random_walk< EightPuzzle >( int( i % 41 ) ,
                                                   i + 1 ) ) );
  } , SearchOptions() , "8-puzzle" );

 // a small expected_nodes: CLOSED of 16 slots, a power of 2, instead of 1024
 {
  using T = closed_table_t< search_node_t< OpenGrid< int > > ,
                            ClosedSlots::index >;
  SearchOptions o;
  o.expected_nodes = 4;
  const auto r = astar( OpenGrid< int >( 2 , 2 , false ) ,
                        OpenKind::automatic , o );
  #ifdef PBEFS_STRUCTURES_ADS
   const bool bytes = r.stats.bytes_closed == 16 * 8;  // 8 bytes a slot
  #else
   const bool bytes = true;           // the bytes of the node-based tables
  #endif
  check( ( T::slots_for( 4 ) == 16 ) && r.solved() && bytes ,
         "4 nodes expected: CLOSED of 16 slots, " +
         std::to_string( r.stats.bytes_closed ) + " bytes" );
  }

 // the exhaustive termination, the canonical parent, the budget, the
 // dominance and the worker [see test_exhaustive()], on layered DAGs of
 // several sizes and seeds, one of 40 layers of 30 states that grows CLOSED
 const auto dag = []< class D >( std::size_t i ) {
  if( i % 25 == 12 )
   return( D( 40 , 30 , i + 1 ) );
  return( D( unsigned( 1 + i % 7 ) , unsigned( 2 + 2 * ( i % 6 ) ) ,
             i % 13 + 1 ) );
  };
 using Ordered = LayerDag< true , false , false , false >;
 using Budgeted = LayerDag< true , false , true , false >;
 using Dominated = LayerDag< false , true , false , false >;
 using ByWorker = LayerDag< false , false , false , true >;
 using All = LayerDag< true , true , true , true >;
 for( double eps : { 0.0 , 1.0 } ) {
  SearchOptions o;
  o.tie_gap_abs = eps;
  const std::string e = eps > 0 ? ", exhaustive" : "";
  check_reuse< Ordered >( 100 , [ & ]( std::size_t i ) {
   return( dag.template operator()< Ordered >( i ) );
   } , o , "ordered DAGs" + e );
  check_reuse< Budgeted >( 100 , [ & ]( std::size_t i ) {
   return( dag.template operator()< Budgeted >( i ) );
   } , o , "DAGs with the budget" + e );
  check_reuse< Dominated >( 100 , [ & ]( std::size_t i ) {
   return( dag.template operator()< Dominated >( i ) );
   } , o , "DAGs with the dominance" + e );
  check_reuse< ByWorker >( 100 , [ & ]( std::size_t i ) {
   return( dag.template operator()< ByWorker >( i ) );
   } , o , "DAGs with the worker" + e );
  check_reuse< All >( 100 , [ & ]( std::size_t i ) {
   return( dag.template operator()< All >( i ) );
   } , o , "DAGs of all the variants" + e );
  }
 {
  SearchOptions o;
  o.tie_gap_rel = 0.2;
  check_reuse< Ordered >( 100 , [ & ]( std::size_t i ) {
   return( dag.template operator()< Ordered >( i ) );
   } , o , "ordered DAGs, relative gap 0.2" );
  SearchOptions u;
  u.upper_bound = 9;
  check_reuse< Ordered >( 100 , [ & ]( std::size_t i ) {
   return( dag.template operator()< Ordered >( i ) );
   } , u , "ordered DAGs, upper bound 9" );
  }

 // BatchAStar: one object with one Executor of 4 threads for 1000
 // searches, and one without it, against new objects without it
 {
  ADS::ThreadPool tp( 4 );
  BatchOptions bo;
  bo.batch = 8;
  bo.tie_gap_abs = 1;
  const All d0( 3 , 6 , 1 );
  BatchAStar< All > b( d0 , bo ) , s( d0 , bo );
  b.set_executor( & tp );
  std::size_t same = 0;
  for( std::size_t i = 0 ; i < 1000 ; ++i ) {
   const All d = dag.template operator()< All >( i );
   b.set_domain( d );
   s.set_domain( d );
   const auto f = BatchAStar< All >( d , bo ).solve();
   same += same_search( b.search() , f ) && same_search( s.search() , f );
   }
  check( same == 1000 , "one BatchAStar with an Executor of 4 threads and "
         "one without for 1000 searches, " + std::to_string( same ) +
         " the same as a new one" );
  BatchOptions g;
  g.batch = 4;
  const OpenGrid< int > g0( 1 , 1 , false );
  BatchAStar< OpenGrid< int > > c( g0 , g );
  same = 0;
  for( std::size_t i = 0 ; i < 300 ; ++i ) {
   const OpenGrid< int > d = grid.template operator()< int >( i );
   c.set_domain( d );
   same += same_search( c.search() ,
                        BatchAStar< OpenGrid< int > >( d , g ).solve() );
   }
  check( same == 300 , "one BatchAStar for 300 grids, " +
         std::to_string( same ) + " the same as a new one" );
  }

 // set_options(): one object whose options change from search to search,
 // the same searches as new objects, and the options refused as the
 // constructor refuses them, the object left as it was
 {
  std::vector< ParallelOptions > opts( 7 );
  opts[ 1 ].tie_gap_abs = 1;
  opts[ 2 ].upper_bound = 9;
  opts[ 3 ].tie_gap_rel = 0.2;
  opts[ 4 ].tie_gap_abs = 2;
  opts[ 4 ].goal_at_generation = true;
  opts[ 5 ].upper_bound = 12;
  opts[ 5 ].cost_tolerance = 0;
  opts[ 6 ].weight = 2;
  for( auto & o : opts ) {
   o.batch = 4;
   o.threads = 2;
   }
  const auto batch_options = []( const ParallelOptions & o ) {
   BatchOptions bo;
   static_cast< SearchOptions & >( bo ) = o;
   bo.batch = o.batch;
   return( bo );
   };
  const auto message = []( auto && f ) {
   try { f(); }
   catch( const std::invalid_argument & e ) {
    return( std::string( e.what() ) );
    }
   return( std::string() );
   };
  const All d0( 3 , 6 , 1 );
  AStar< All > a( d0 );
  BatchAStar< All > b( d0 );
  AStarSchemeSearch< All > sa( AStarScheme::astar , d0 ) ,
                           sb( AStarScheme::batch , d0 ) ,
                           sk( AStarScheme::kbfs , d0 );
  std::size_t same = 0 , runs = 0;
  for( std::size_t i = 0 ; i < 70 ; ++i ) {
   const All d = dag.template operator()< All >( i );
   const ParallelOptions & o = opts[ i % opts.size() ];
   a.set_domain( d );
   a.set_options( o );
   same += same_search( a.search() , AStar< All >( d , o ).solve() );
   ++runs;
   if( o.weight == 1 ) {
    b.set_domain( d );
    b.set_options( batch_options( o ) );
    same += same_search( b.search() ,
                         BatchAStar< All >( d , batch_options( o ) )
                         .solve() );
    for( auto * x : { & sa , & sb , & sk } ) {
     x->set_domain( d );
     x->set_options( o );
     same += same_search( x->search() ,
                          run_astar_scheme( x->scheme() , d , o ) );
     }
    runs += 4;
    }
   }
  check( same == runs , "set_options() between " + std::to_string( runs ) +
         " searches, " + std::to_string( same ) + " the same as new objects" );

  // the refusals: the same messages as the constructors, nothing changed
  ParallelOptions bad;
  bad.tie_gap_abs = -1;
  ParallelOptions heavy;
  heavy.tie_gap_abs = 1;
  heavy.weight = 2;
  ParallelOptions tol;
  tol.cost_tolerance = -1;
  const All d( 4 , 6 , 3 );
  a.set_domain( d );
  a.set_options( opts[ 1 ] );
  const auto before = a.search();
  std::size_t refused = 0;
  for( const ParallelOptions * o : { & bad , & heavy , & tol } ) {
   const std::string m = message( [ & ] { a.set_options( *o ); } );
   refused += ( ! m.empty() ) &&
              ( m == message( [ & ] { AStar< All > x( d , *o ); } ) );
   const std::string mb = message( [ & ] {
    b.set_options( batch_options( *o ) ); } );
   refused += ( ! mb.empty() ) &&
              ( mb == message( [ & ] {
               BatchAStar< All > x( d , batch_options( *o ) ); } ) );
   ParallelOptions u = *o;
   u.weight = 1;
   const std::string ms = message( [ & ] { sa.set_options( u ); } );
   refused += ( o == & heavy ) ||
              ( ( ! ms.empty() ) &&
                ( ms == message( [ & ] {
                 AStarSchemeSearch< All > x( AStarScheme::astar , d ,
                                             u ); } ) ) );
   }
  ParallelOptions ex;
  ex.upper_bound = 9;
  const std::string mm = message( [ & ] {
   AStarSchemeSearch< All > x( AStarScheme::multiastar , d );
   x.set_options( ex ); } );
  check( ( refused == 9 ) && same_search( a.search() , before ) &&
         ( mm.find( "exhaustive" ) != std::string::npos ) ,
         "set_options() refuses " + std::to_string( refused ) + " of 9 "
         "options as the constructors do, the object unchanged; " + mm );
  }

 // reset() before a search, twice, and on an object never searched
 {
  const OpenGrid< int > d( 9 , 7 , false );
  AStar< OpenGrid< int > > a( d );
  a.reset();
  const auto r1 = a.search();
  a.reset();
  a.reset();
  const auto r2 = a.search();
  const AStar< OpenGrid< int > > copy( a );
  check( same_search( r1 , r2 ) && same_search( r1 , copy.solve() ) &&
         same_search( r1 , a.solve() ) ,
         "reset() before search(), twice, and the copy of the object" );
  }
 }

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

 // the goal at generation: the goal generated again by cheaper paths
 // lowers z each time, so that the exhaustive A* expands exactly the
 // nodes of f <= C* + eps and gives the hub the budget of C* + eps
 {
  using Late = LateGoalDag< true >;
  const Late d0;
  const auto can = canonical( d0 );
  const auto & g = can.first;
  const auto & cpath = can.second;
  const int opt = g[ d0.goal() ];
  for( double eps : { 0.0 , 0.5 , 2.0 } )
   for( bool gen : { false , true } ) {
    SearchOptions o;
    o.tie_gap_abs = eps;
    o.upper_bound = 100;
    o.goal_at_generation = gen;
    const Late d;
    const auto a = astar( d , OpenKind::automatic , o );
    const std::uint64_t in = within( d , g , opt + eps );
    // the leaves of the hub within the budget, all of them if z is not
    // known when the hub is expanded, and the successors of the root and
    // of the chain, twice since path_cost() expands the path again
    const std::uint64_t leaves = gen ? std::uint64_t( opt + eps - 6 )
                                     : Late::W;
    const std::uint64_t chain = 2 * ( 3 + 2 * ( Late::M - 1 ) + 1 );
    const std::string e = std::string( gen ? ", goal at generation" : "" ) +
                          ", eps " + std::to_string( eps );
    check( a.solved() && ( a.cost == opt ) && ( a.path == cpath ) &&
           ( a.stats.expanded == in ) &&
           ( d.produced == chain + leaves ) ,
           "exhaustive A* of a goal generated again, " +
           std::to_string( a.stats.expanded ) + " expansions (" +
           std::to_string( in ) + " of f <= C* + eps) and " +
           std::to_string( d.produced ) + " subproblems" + e );
    if( gen )
     check( a.stats.goals_generated == Late::M + 1 ,
            "exhaustive A*, the goal improved " +
            std::to_string( a.stats.goals_generated ) + " times" + e );
    }

  // the parallel searches: z lowered at the generation of the goal, and
  // the budgets with it
  SearchOptions o;
  o.tie_gap_abs = 0.5;
  o.upper_bound = 100;
  o.goal_at_generation = true;
  const std::uint64_t solved = 3 + 2 * ( Late::M - 1 ) + 1;
  const auto produced = [ & ]( auto && run , bool gen ) {
   const Late d;
   SearchOptions x = o;
   x.goal_at_generation = gen;
   const auto r = run( d , x );
   check( r.solved() && ( r.cost == opt ) && ( r.path == cpath ) &&
          ( ( r.stats.goals_generated > 0 ) == gen ) ,
          "a goal generated again, the path" );
   return( std::make_pair( std::uint64_t( d.produced ) , r ) );
   };
  for( std::size_t k : { std::size_t( 1 ) , std::size_t( 3 ) ,
                         std::size_t( 16 ) } ) {
   const auto batch = [ & ]( unsigned p ) {
    return( [ k , p ]( const Late & d , const SearchOptions & x ) {
     BatchOptions bo;
     static_cast< SearchOptions & >( bo ) = x;
     bo.batch = k;
     if( p == 0 )
      return( batch_astar( d , bo ) );
     ADS::ThreadPool tp( p );
     return( batch_astar( d , bo , & tp ) );
     } );
    };
   const auto [ n0 , r0 ] = produced( batch( 0 ) , false );
   const auto [ n1 , r1 ] = produced( batch( 0 ) , true );
   std::size_t same = 0;
   for( unsigned p : { 1u , 2u , 4u } ) {
    const auto [ np , rp ] = produced( batch( p ) , true );
    same += same_run( rp , r1 ) && ( np == n1 ) &&
            ( rp.stats.goals_generated == r1.stats.goals_generated );
    }
   const std::string e = ", K " + std::to_string( k );
   check( ( n1 < n0 ) && ( same == 3 ) &&
          ( r1.stats.expanded <= r0.stats.expanded ) ,
          "exhaustive batch A*, goal at generation: " + std::to_string( n1 ) +
          " subproblems instead of " + std::to_string( n0 ) + ", the same "
          "search on 1, 2 and 4 threads" + e );
   if( k == 1 )
    check( ( r1.stats.expanded == within( d0 , g , opt + 0.5 ) ) &&
           ( n1 == solved + 4 ) ,
           "exhaustive batch A* K 1, goal at generation: " +
           std::to_string( r1.stats.expanded ) + " expansions and " +
           std::to_string( n1 ) + " subproblems" );
   }
  for( unsigned p : { 1u , 2u , 4u } ) {
   const auto hda = [ p ]( const Late & d , const SearchOptions & x ) {
    HDAOptions ho;
    static_cast< SearchOptions & >( ho ) = x;
    ho.threads = p;
    const StateHashDistribution< Late > z( d );
    return( HDAStar< Late , decltype( z ) , ADS::ThreadPool >( d , z , ho )
            .solve() );
    };
   const auto farm = [ p ]( bool sync ) {
    return( [ p , sync ]( const Late & d , const SearchOptions & x ) {
     FarmOptions fo;
     static_cast< SearchOptions & >( fo ) = x;
     fo.threads = p;
     fo.batch = 2;
     fo.synchronous = sync;
     return( FarmAStar< Late >( d , fo ).solve() );
     } );
    };
   const std::string e = " on " + std::to_string( p ) + " threads";
   const auto [ h0 , q0 ] = produced( hda , false );
   const auto [ h1 , q1 ] = produced( hda , true );
   // one worker: the search of A*, with the budget of C* + eps at the hub
   check( ( p > 1 ) || ( ( q1.stats.expanded == within( d0 , g , opt + 0.5 ) )
                         && ( h1 == 2 * solved + 4 ) && ( h1 < h0 ) ) ,
          "exhaustive HDA*, goal at generation: " + std::to_string( h1 ) +
          " subproblems instead of " + std::to_string( h0 ) + e );
   for( bool sync : { false , true } ) {
    const auto [ f0 , s0 ] = produced( farm( sync ) , false );
    const auto [ f1 , s1 ] = produced( farm( sync ) , true );
    const std::string w = sync ? "KBFS" : "farm";
    check( ( p > 1 ) || ( f1 < f0 ) ,
           "exhaustive " + w + ", goal at generation: " + std::to_string( f1 )
           + " subproblems instead of " + std::to_string( f0 ) + e );
    if( sync ) {                         // the same round at every run
     const auto [ f2 , s2 ] = produced( farm( sync ) , true );
     check( ( f2 == f1 ) && same_run( s2 , s1 ) &&
            ( s2.stats.goals_generated == s1.stats.goals_generated ) ,
            "exhaustive KBFS, goal at generation, the same search twice" + e );
     }
    }
   }
  }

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

 // no state expanded by two workers at once: the farm, whose tasks come
 // back out of order, puts aside a node reopened while it is out; HDA*
 // without lending and the batches on an Executor never have it
 {
  for( std::uint64_t seed = 1 ; seed <= 4 ; ++seed ) {
   const int opt = int( astar( SlowDag( 8 , 16 , seed ) ).cost );
   ParallelOptions o;
   o.threads = 9;
   o.batch = 1;
   for( AStarScheme s : { AStarScheme::farm , AStarScheme::hda ,
                          AStarScheme::batch } ) {
    const SlowDag d( 8 , 16 , seed );
    const auto r = run_astar_scheme( s , d , o );
    check( r.solved() && ( r.cost == opt ) && ( d.overlaps == 0 ) ,
           std::string( astar_scheme_name( s ) ) + " on 9 threads, " +
           std::to_string( d.overlaps ) + " states expanded by two workers "
           "at once, " + std::to_string( r.stats.reexpanded ) +
           " reexpansions, seed " + std::to_string( seed ) );
    }
   }
  }

 // the ties of f and g in OPEN: by order() on an OrderedDomain, whatever
 // the order of the successors; without it, the buckets of ADS take the
 // last one, and the heaps of the other sets one of their own
 {
  const auto fan = [ & ]< class Cost , bool Order >( void ) {
   const TieFan< Cost , Order > d;
   const auto a = AStar< TieFan< Cost , Order > >( d ).solve();
   const auto b = BatchAStar< TieFan< Cost , Order > >( d ).solve();
   const auto f = astar( d );
   #ifdef PBEFS_STRUCTURES_ADS
    const bool any = false;
   #else
    const bool any = ! Order;
   #endif
   const std::uint32_t first = Order ? 1 : 5;
   bool ok = true;
   for( const auto * r : { & a , & b , & f } )
    ok = ok && r->solved() && ( r->path.size() == 3 ) &&
         ( r->stats.expanded == 3 ) &&
         ( any || ( r->path[ 1 ] == first ) );
   check( ok , std::string( "ties of f and g by order(): " ) +
          ( std::is_integral_v< Cost > ? "int" : "double" ) +
          ( Order ? ", ordered" : ", not ordered" ) + ", paths through " +
          std::to_string( a.path[ 1 ] ) + " " + std::to_string( b.path[ 1 ] ) +
          " " + std::to_string( f.path[ 1 ] ) );
   };
  fan.template operator()< int , true >();
  fan.template operator()< double , true >();
  fan.template operator()< int , false >();
  }

 // the tolerance of the real costs: the path cheaper by 1e-10 is a tie by
 // default, and wins with the tolerance 0, in every search
 {
  const TwoPaths d( 1e-10 );
  const std::vector< std::uint32_t > first{ 0 , 1 , 3 } , second{ 0 , 2 , 3 };
  for( bool exh : { false , true } )
   for( double tol : { real_cost_tolerance , 0.0 } ) {
    ParallelOptions o;
    o.cost_tolerance = tol;
    o.threads = 1;
    o.batch = 1;
    if( exh )
     o.upper_bound = 10;
    const auto & want = tol > 0 ? first : second;
    const std::string e = std::string( exh ? "exhaustive " : "" ) +
                          "with the tolerance " + std::to_string( tol );
    for( std::size_t i : { std::size_t( 0 ) , std::size_t( 1 ) ,
                           std::size_t( 2 ) , std::size_t( 3 ) } ) {
     const AStarScheme s = std::array< AStarScheme , 4 >{
      AStarScheme::astar , AStarScheme::batch , AStarScheme::hda ,
      AStarScheme::kbfs }[ i ];
     const auto r = run_astar_scheme( s , d , o );
     check( r.solved() && ( r.path == want ) &&
            ( ( r.cost < 2 ) == ( tol == 0 ) ) ,
            std::string( astar_scheme_name( s ) ) + " " + e +
            ": the path through " + std::to_string( r.path.size() > 1
                                                    ? r.path[ 1 ] : 0 ) );
     }
    }
  SearchOptions o;
  o.cost_tolerance = -1;
  bool thrown = false;
  try { ( void ) astar( d , OpenKind::automatic , o ); }
  catch( const std::invalid_argument & ) { thrown = true; }
  check( thrown , "a negative cost tolerance is refused" );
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

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void test_astar_scheme( const std::string & )
{
 using Ordered = LayerDag< true , false , false , false >;
 using Net = LayerDag< true , false , false , false , true >;
 using Budgeted = LayerDag< true , false , true , false >;
 using Dominated = LayerDag< false , true , false , false , true >;
 using ByWorker = LayerDag< false , false , false , true , true >;
 static_assert( NBlockDomain< Net > && PairwiseDomain< Net > &&
                EdgeDomain< Net > && ! NBlockDomain< Ordered > );
 static_assert( astar_scheme_runs_on< Net >( AStarScheme::epase ) &&
                ! astar_scheme_runs_on< Ordered >( AStarScheme::safepbnf ) &&
                astar_scheme_runs_on< Ordered >( AStarScheme::hda ) );
 static_assert( astar_scheme_supports( AStarScheme::batch ,
                                       AStarFeature::executor ) &&
                ! astar_scheme_supports( AStarScheme::astar ,
                                         AStarFeature::executor ) );
 constexpr std::size_t n = astar_scheme_names.size();
 const auto has = []( AStarScheme s , AStarFeature f ) {
  return( astar_scheme_supports( s , f ) );
  };
 const auto name = []( AStarScheme s ) {
  return( std::string( astar_scheme_name( s ) ) );
  };
 // the message of the std::invalid_argument thrown by f, "" if none
 const auto refusal = []( auto && f ) {
  try { f(); }
  catch( const std::invalid_argument & e ) {
   return( std::string( e.what() ) );
   }
  return( std::string() );
  };

 // the names, both ways, and an unknown one
 {
  std::size_t same = 0;
  for( std::size_t i = 0 ; i < n ; ++i )
   same += astar_scheme( astar_scheme_name( AStarScheme( i ) ) ) ==
           AStarScheme( i );
  const std::string m = refusal( [] { ( void ) astar_scheme( "astra" ); } );
  check( ( same == n ) && ( m.find( "astra" ) != std::string::npos ) &&
         ( m.find( "hda, farm" ) != std::string::npos ) ,
         "the names of the " + std::to_string( n ) + " schemes, and an "
         "unknown name refused with the list of them: " + m );
  for( std::size_t i = 0 ; i < astar_feature_names.size() ; ++i )
   check( astar_feature_name( AStarFeature( i ) ) ==
          astar_feature_names[ i ] , "the name of a feature" );
  }

 for( std::uint64_t seed = 1 ; seed <= 2 ; ++seed ) {
  const std::string tag = ", seed " + std::to_string( seed );
  const Net d( 6 , 8 , seed );
  const auto [ g , cpath ] = canonical( d );
  const int opt = g[ d.goal() ];

  // every scheme with the default options: an optimal path
  for( std::size_t i = 0 ; i < n ; ++i )
   for( unsigned p : { 1u , 4u } ) {
    ParallelOptions o;
    o.threads = p;
    o.batch = 4;
    const Net dn( 6 , 8 , seed );
    check_solution( dn , run_astar_scheme( AStarScheme( i ) , dn , o ) ,
                    opt , name( AStarScheme( i ) ) + " on " +
                    std::to_string( p ) + " threads" + tag );
    }

  for( std::size_t i = 0 ; i < n ; ++i ) {
   const AStarScheme s = AStarScheme( i );
   const std::string who = name( s ) + tag;

   // exhaustive: every node of f <= C* + eps expanded but the goal, the
   // optimum, the canonical path if ordered, and the bound held
   if( has( s , AStarFeature::exhaustive ) ) {
    for( unsigned p : { 1u , 2u , 4u , 8u } )
     for( double eps : { 0.5 , 1.0 , 2.0 } ) {
      ParallelOptions o;
      o.threads = p;
      o.batch = 4;
      o.tie_gap_abs = eps;
      const Net de( 6 , 8 , seed );
      const auto r = run_astar_scheme( s , de , o );
      std::uint64_t missed = 0;
      for( std::uint32_t t = 0 ; t + 1 < g.size() ; ++t )
       if( ( g[ t ] + de.heuristic( t ) <= opt + eps ) && ! de.expanded( t ) )
        ++missed;
      const std::string e = " on " + std::to_string( p ) + " threads, eps " +
                            std::to_string( eps ) + ", " + who;
      check( r.solved() && ( r.cost == opt ) && ( missed == 0 ) ,
             "exhaustive " + std::to_string( missed ) + " nodes of f <= C* "
             "+ eps not expanded" + e );
      if( has( s , AStarFeature::ordered ) )
       check( r.path == cpath , "exhaustive, the canonical path" + e );
      }
    for( int u : { opt - 1 , opt , opt + 1 } ) {
     ParallelOptions o;
     o.threads = 4;
     o.batch = 4;
     o.upper_bound = u;
     const auto r = run_astar_scheme( s , d , o );
     const std::string e = ", U = C* " + std::to_string( u - opt ) + ", " +
                           who;
     if( u > opt )
      check( r.solved() && ( r.cost == opt ) &&
             ( ( ! has( s , AStarFeature::ordered ) ) ||
               ( r.path == cpath ) ) ,
             "upper bound above C*, the path" + e );
     else
      check( ( r.status == Status::bound_held ) && r.path.empty() &&
             ( r.bound == opt - ( u < opt ? 1 : 0 ) ) ,
             "upper bound not above C*, the bound held" + e );
     }
    }
   else {
    ParallelOptions o;
    o.tie_gap_abs = 1;
    const std::string m = refusal( [ & ] {
     ( void ) run_astar_scheme( s , d , o ); } );
    check( ( m.find( name( s ) ) != std::string::npos ) &&
           ( m.find( "exhaustive" ) != std::string::npos ) ,
           "the exhaustive termination refused: " + m );
    }

   // prove: U = C* proven optimal, the nodes of f < C* expanded and no
   // other, and the optimal path below U = C* + 1
   if( has( s , AStarFeature::prove ) )
    for( int u : { opt , opt + 1 } ) {
     ParallelOptions o;
     o.threads = 4;
     o.batch = 4;
     o.upper_bound = u;
     o.bound_mode = BoundMode::prove;
     const Net dp( 6 , 8 , seed );
     const auto r = run_astar_scheme( s , dp , o );
     std::uint64_t wrong = 0;
     for( std::uint32_t t = 0 ; t + 1 < g.size() ; ++t )
      if( dp.expanded( t ) ? ( g[ t ] + dp.heuristic( t ) >= u )
                           : ( ( u == opt ) &&
                               ( g[ t ] + dp.heuristic( t ) < u ) ) )
       ++wrong;
     const std::string e = ", U = C* " + std::to_string( u - opt ) + ", " +
                           who;
     check( ( wrong == 0 ) &&
            ( u == opt ? ( r.status == Status::bound_optimal ) &&
                         r.path.empty() && ( r.cost == opt )
                       : r.solved() && ( r.cost == opt ) ) ,
            "prove, " + std::to_string( wrong ) + " nodes expanded "
            "against f < U" + e );
     }
   else {
    ParallelOptions o;
    o.bound_mode = BoundMode::prove;
    o.upper_bound = opt;
    const std::string m = refusal( [ & ] {
     ( void ) run_astar_scheme( s , d , o ); } );
    check( ( m.find( name( s ) ) != std::string::npos ) &&
           ( m.find( "prove" ) != std::string::npos ) ,
           "the prove mode refused: " + m );
    }

   // the goal at generation: z lowered by the goals generated, in the
   // schemes that take it, all exhaustive
   if( has( s , AStarFeature::generation ) ) {
    ParallelOptions o;
    o.threads = 4;
    o.batch = 4;
    o.tie_gap_abs = 0.5;
    o.upper_bound = 100;
    o.goal_at_generation = true;
    const LateGoalDag< true > dl;
    const auto r = run_astar_scheme( s , dl , o );
    check( has( s , AStarFeature::exhaustive ) && r.solved() &&
           ( r.cost == 10 ) && ( r.stats.goals_generated > 0 ) ,
           "the goal at generation, " +
           std::to_string( r.stats.goals_generated ) + " goals that lowered "
           "z, " + who );
    }

   // the budget: successors left unsolved, the same path; on one thread,
   // fewer subproblems an expansion (on more, the states expanded, whose
   // successors are not as many, depend on the schedule)
   if( has( s , AStarFeature::budget ) &&
       astar_scheme_runs_on< Budgeted >( s ) )
    for( unsigned p : { 1u , 4u } ) {
     ParallelOptions o;
     o.threads = p;
     o.batch = 4;
     o.upper_bound = opt + 1;
     const Budgeted db( 6 , 8 , seed );
     const Ordered dn( 6 , 8 , seed );
     const auto rb = run_astar_scheme( s , db , o );
     const auto rn = run_astar_scheme( s , dn , o );
     check( ( rb.path == cpath ) && ( rn.path == cpath ) &&
            ( db.cut > 0 ) && ( dn.cut == 0 ) &&
            ( ( p > 1 ) ||
              ( db.produced * dn.calls < dn.produced * db.calls ) ) ,
            "the budget: " + std::to_string( db.produced ) + " subproblems "
            "in " + std::to_string( db.calls ) + " expansions, " +
            std::to_string( db.cut ) + " cut, instead of " +
            std::to_string( dn.produced ) + " in " +
            std::to_string( dn.calls ) + " on " + std::to_string( p ) +
            " threads, " + who );
     }

   // the dominance: states dropped if and only if the scheme takes it
   {
    ParallelOptions o;
    o.threads = 2;
    o.batch = 4;
    const Dominated dd( 6 , 8 , seed );
    const auto r = run_astar_scheme( s , dd , o );
    check_solution( dd , r , opt , "a DominatingDomain, " + who );
    check( ( r.stats.dominated > 0 ) == has( s , AStarFeature::dominance ) ,
           "the dominance, " + std::to_string( r.stats.dominated ) +
           " states dropped, " + who );
    }

   // the worker: an index below p, never the same at once, if and only if
   // the scheme takes it
   {
    ParallelOptions o;
    o.threads = 4;
    o.batch = 4;
    const ByWorker dw( 6 , 8 , seed );
    const auto r = run_astar_scheme( s , dw , o );
    check( r.solved() && ( r.cost == opt ) &&
           ( ( dw.workers > 0 ) == has( s , AStarFeature::worker ) ) &&
           ( dw.max_worker < 4 ) && ( dw.overlaps == 0 ) ,
           "the worker, " + std::to_string( dw.workers ) + " calls with "
           "one, the largest " + std::to_string( dw.max_worker ) + ", " +
           who );
    }

   // the Executor of the caller, taken or refused
   {
    ParallelOptions o;
    o.threads = 4;
    o.batch = 4;
    ADS::ThreadPool tp( 4 );
    if( has( s , AStarFeature::executor ) ) {
     const Net de( 6 , 8 , seed );
     check_solution( de , run_astar_scheme( s , de , o , & tp ) , opt ,
                     "an Executor of 4 threads, " + who );
     if( s != AStarScheme::batch ) {
      ADS::ThreadPool small( 2 );
      o.threads = 3;
      const std::string m = refusal( [ & ] {
       ( void ) run_astar_scheme( s , d , o , & small ); } );
      check( m.find( "fewer threads" ) != std::string::npos ,
             "an Executor of 2 threads for 3 refused: " + m );
      }
     }
    else {
     const std::string m = refusal( [ & ] {
      ( void ) run_astar_scheme( s , d , o , & tp ); } );
     check( ( m.find( name( s ) ) != std::string::npos ) &&
            ( m.find( "executor" ) != std::string::npos ) ,
            "an Executor refused: " + m );
     }
    }
   }

  // a scheme on a Domain it does not run on
  {
   const Ordered dn( 6 , 8 , seed );
   const std::string m = refusal( [ & ] {
    ( void ) run_astar_scheme( AStarScheme::safepbnf , dn ); } );
   check( m.find( "does not run on" ) != std::string::npos ,
          "safepbnf refused on a Domain without nblocks: " + m );
   }

  // kbfs: the same search at every run
  {
   ParallelOptions o;
   o.threads = 4;
   o.batch = 2;
   o.tie_gap_abs = 1;
   const Net d0( 6 , 8 , seed );
   const auto ref = run_astar_scheme( AStarScheme::kbfs , d0 , o );
   std::size_t same = 0;
   for( std::size_t i = 0 ; i < 50 ; ++i )
    same += same_run( run_astar_scheme( AStarScheme::kbfs , d0 , o ) , ref );
   check( same == 50 , "kbfs on 4 threads, " + std::to_string( same ) +
          " runs of 50 the same search" + tag );
   }
  }

 // the reusable schemes: one AStarSchemeSearch for 1000 searches, the
 // same as new runs; batch on an Executor of 4 threads
 {
  const auto dag = []( std::size_t i ) {
   if( i % 25 == 12 )
    return( Net( 40 , 30 , i + 1 ) );
   return( Net( unsigned( 1 + i % 7 ) , unsigned( 2 + 2 * ( i % 6 ) ) ,
                i % 13 + 1 ) );
   };
  ADS::ThreadPool tp( 4 );
  for( std::size_t i = 0 ; i < n ; ++i ) {
   const AStarScheme s = AStarScheme( i );
   if( ! has( s , AStarFeature::reusable ) )
    continue;
   for( double eps : { 0.0 , 1.0 } ) {
    ParallelOptions o;
    o.batch = 8;
    o.tie_gap_abs = eps;
    const Net d0( 1 , 2 , 1 );
    AStarSchemeSearch< Net > a( s , d0 , o ,
                                has( s , AStarFeature::executor ) ? & tp
                                                                  : nullptr );
    std::size_t same = 0;
    for( std::size_t k = 0 ; k < 1000 ; ++k ) {
     const Net dk = dag( k );
     a.set_domain( dk );
     same += same_search( a.search() , run_astar_scheme( s , dk , o ) );
     }
    check( same == 1000 , "one AStarSchemeSearch of " + name( s ) +
           " for 1000 searches, eps " + std::to_string( eps ) + ", " +
           std::to_string( same ) + " the same as new runs" );
    }
   }
  const Net d0( 3 , 4 , 1 );
  ParallelOptions o;
  o.upper_bound = 0;
  const std::string m = refusal( [ & ] {
   AStarSchemeSearch< Net > a( AStarScheme::multiastar , d0 , o ); } );
  check( m.find( "exhaustive" ) != std::string::npos ,
         "AStarSchemeSearch refuses what run_astar_scheme refuses: " + m );
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------ End File exhaustive.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
