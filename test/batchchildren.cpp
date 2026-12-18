/*--------------------------------------------------------------------------*/
/*------------------------- File batchchildren.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The case batch-children of the tester of PBeFS [see test.cpp]: AStar and
 * HDAStar with SearchOptions::batch_heuristic on a grid whose heuristic is
 * also computed in batches [see BatchHeuristicDomain], which records each
 * call. With one worker, each call holds the new successors of the last
 * expansion, each once (on a Domain that is not deferred, HDA* evaluates
 * all of them before it sends them), and the Solution and the counters are
 * those of the same grid without the option, also in BoundMode::prove,
 * with the exhaustive termination, with dead ends, on a
 * DeadEndPruningDomain and with the lazy A*, which ignores the option;
 * with four workers, HDA* is optimal and its counter evaluated is the
 * number of the states of the batches and the root.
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

#include "test.h"

#include "PBeFS/astar/AStarScheme.h"
#include "PBeFS/astar/DeadEndStore.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// a grid of W x H cells, each with the cost of entering it (1, 2 or 3),
/// the moves in the 4 directions, the start in a corner and the goal in
/// the opposite one; h is the Manhattan distance, given with the
/// successors, by heuristic() and by heuristic_batch(). With Deferred the
/// successors come also without their h [see DeferredDomain], and with
/// Dead some cells are dead ends [see DeadEndDomain], infinite for
/// heuristic_or_dead() and heuristic_batch(). Each call of heuristic_batch()
/// is recorded: in the strict mode, its states must be the successors of
/// the last expansion, each once, those already evaluated left out unless
/// all is set.

template< bool Deferred , bool Dead = false >
class BatchGrid {

 public:

 using state_type = std::uint32_t;
 using cost_type = int;

 BatchGrid( unsigned w , unsigned h , std::uint64_t seed )
  : f_w( w ) , f_h( h ) , f_c( w * h ) {
  std::uint64_t x = seed * 0x9E3779B97F4A7C15ull + 7;
  for( auto & c : f_c ) {
   x ^= x << 13;
   x ^= x >> 7;
   x ^= x << 17;
   c = int( 1 + ( x >> 11 ) % 3 );
   }
  clear( false , false );
  }

 [[nodiscard]] state_type initial_state( void ) const { return( 0 ); }

 [[nodiscard]] bool is_goal( state_type s ) const {
  return( s == f_w * f_h - 1 );
  }

 [[nodiscard]] int heuristic( state_type s ) const {
  return( manhattan( s ) );
  }

 [[nodiscard]] int heuristic_or_dead( state_type s ) const requires Dead {
  return( dead( s ) ? infinite_cost< int >() : manhattan( s ) );
  }

 [[nodiscard]] std::uint64_t hash( state_type s ) const {
  return( ( std::uint64_t( s ) + 1 ) * 0x9E3779B97F4A7C15ull );
  }

 template< class F >
 void for_each_successor( state_type s , int , F && f ) const {
  note( s );
  moves( s , [ & ]( state_type t , int c ) {
   if constexpr( Dead )
    if( dead( t ) )
     return;
   f( t , c , manhattan( t ) );
   } );
  }

 template< class F >
 void for_each_successor_state( state_type s , F && f ) const
  requires Deferred {
  note( s );
  moves( s , f );
  }

 void heuristic_batch( std::span< const state_type > s ,
                       std::span< int > h ) const {
  const std::lock_guard< std::mutex > lock( f_mutex );
  ++f_calls;
  f_states += s.size();
  if( s.size() != h.size() )
   f_ok = false;
  for( std::size_t i = 0 ; i < s.size() ; ++i ) {
   for( std::size_t j = 0 ; j < i ; ++j )
    if( s[ j ] == s[ i ] )
     f_ok = false;                     // a state twice in a call
   h[ i ] = Dead && dead( s[ i ] ) ? infinite_cost< int >()
                                    : manhattan( s[ i ] );
   }
  if( ! f_strict )
   return;
  // the successors of the last expansion, each once, not yet evaluated
  // unless all of them are asked for
  std::vector< state_type > want;
  for( state_type t : f_last )
   if( ( f_all || ! f_seen[ t ] ) &&
       ( std::find( want.begin() , want.end() , t ) == want.end() ) )
    want.push_back( t );
  if( ( ! f_pending ) ||
      ! std::equal( want.begin() , want.end() , s.begin() , s.end() ) )
   f_ok = false;
  f_pending = false;
  for( state_type t : s )
   f_seen[ t ] = 1;
  }

 /// the records emptied, in the strict mode if strict, with all the
 /// successors expected in a call if all
 void clear( bool strict , bool all ) const {
  f_strict = strict;
  f_all = all;
  f_calls = f_states = f_expanded = 0;
  f_ok = true;
  f_pending = false;
  f_last.clear();
  f_seen.assign( f_c.size() , 0 );
  f_seen[ 0 ] = 1;                      // evaluated by heuristic()
  }

 /// the calls of heuristic_batch()
 [[nodiscard]] std::uint64_t calls( void ) const { return( f_calls ); }

 /// the states given to heuristic_batch()
 [[nodiscard]] std::uint64_t states( void ) const { return( f_states ); }

 /// the expansions
 [[nodiscard]] std::uint64_t expanded( void ) const { return( f_expanded ); }

 /// true if no call has broken the rules of the records
 [[nodiscard]] bool ok( void ) const { return( f_ok ); }

 private:

 /// whether s, neither the start nor the goal, is a dead end with Dead
 [[nodiscard]] bool dead( state_type s ) const {
  return( ( s != 0 ) && ! is_goal( s ) &&
          ( ( ( s * 2654435761u ) >> 7 ) % 7 == 0 ) );
  }

 /// h of s
 [[nodiscard]] int manhattan( state_type s ) const {
  const unsigned x = s % f_w , y = s / f_w;
  return( int( ( f_w - 1 - x ) + ( f_h - 1 - y ) ) );
  }

 /// the expansion of s recorded, with its successors
 void note( state_type s ) const {
  const std::lock_guard< std::mutex > lock( f_mutex );
  ++f_expanded;
  if( ! f_strict )
   return;
  f_last.clear();
  moves( s , [ & ]( state_type t , int ) {
   if constexpr( Dead )
    if( ( ! Deferred ) && dead( t ) )
     return;
   f_last.push_back( t );
   } );
  f_pending = true;
  }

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
 std::vector< int > f_c;                        ///< the costs of the cells
 mutable std::mutex f_mutex;                    ///< for the records
 mutable bool f_strict = false;                 ///< the strict mode
 mutable bool f_all = false;                    ///< all the successors
 mutable bool f_ok = true;                      ///< no rule broken
 mutable bool f_pending = false;                ///< expanded, no call yet
 mutable std::uint64_t f_calls = 0;             ///< the calls
 mutable std::uint64_t f_states = 0;            ///< their states
 mutable std::uint64_t f_expanded = 0;          ///< the expansions
 mutable std::vector< state_type > f_last;      ///< the last successors
 mutable std::vector< char > f_seen;            ///< the states evaluated

 };  // end( class( BatchGrid ) )

/// true if the Solutions a and b are the same, counters included
template< class S >
bool same_search( const S & a , const S & b )
{
 return( ( a.status == b.status ) && ( a.cost == b.cost ) &&
         ( a.path == b.path ) && ( a.stats.expanded == b.stats.expanded ) &&
         ( a.stats.reexpanded == b.stats.reexpanded ) &&
         ( a.stats.generated == b.stats.generated ) &&
         ( a.stats.duplicates == b.stats.duplicates ) &&
         ( a.stats.stored == b.stats.stored ) &&
         ( a.stats.evaluated == b.stats.evaluated ) &&
         ( a.stats.goals_generated == b.stats.goals_generated ) );
 }

/// the options of AStar named by k: 0 the default, 1 and 2 BoundMode::prove
/// with U = C* and U = C* + 1, 3 the exhaustive termination with the goals
/// tested when generated
template< class O >
O options_of( int k , int opt )
{
 O o;
 if( ( k == 1 ) || ( k == 2 ) ) {
  o.bound_mode = BoundMode::prove;
  o.upper_bound = double( opt + k - 1 );
  }
 if( k == 3 ) {
  o.tie_gap_abs = 1;
  o.goal_at_generation = true;
  }
 return( o );
 }

/// A* and HDA* on the grids with Deferred and Dead, with and without the
/// batches
template< bool Deferred , bool Dead >
void batch_grids( void )
{
 using G = BatchGrid< Deferred , Dead >;
 static_assert( BatchHeuristicDomain< G > &&
                ( DeferredDomain< G > == Deferred ) &&
                ( DeadEndDomain< G > == Dead ) );
 const std::string kind = std::string( Deferred ? "deferred" : "eager" ) +
                          ( Dead ? " with dead ends" : "" );
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const G d( 16 , 11 , seed );
  const std::string tag = ", " + kind + ", seed " + std::to_string( seed );
  d.clear( false , false );
  const auto ref = AStar< G >( d , SearchOptions{} ).solve();
  const int opt = ref.cost;
  check( Dead || ref.solved() , "batch-children, A* solves" + tag );

  // A*: one call per expansion with the new successors, and the search
  // of the per-child path, whatever the options
  for( int k = 0 ; k < 4 ; ++k ) {
   if( ( k > 0 ) && ! ref.solved() )
    break;
   SearchOptions o = options_of< SearchOptions >( k , opt );
   d.clear( false , false );
   const auto a = AStar< G >( d , o ).solve();
   o.batch_heuristic = true;
   d.clear( k == 0 , false );
   const auto b = AStar< G >( d , o ).solve();
   const std::string what = ", options " + std::to_string( k ) + tag;
   check( same_search( a , b ) , "batch-children, A* as without the "
          "batches" + what );
   check( d.ok() && ( d.calls() > 0 ) && ( d.calls() <= d.expanded() ) ,
          "batch-children, A* calls heuristic_batch() once per expansion, "
          "with its new successors" + what );
   if( Deferred )
    check( d.states() == b.stats.evaluated ,
           "batch-children, A* counts the states of the batches" + what );
   }

  // HDA* on 1 worker: the search of the per-child path, the new
  // successors kept by the worker on a DeferredDomain, all those of the
  // expansion otherwise
  ParallelOptions po;
  po.threads = 1;
  d.clear( false , false );
  const auto h1 = run_astar_scheme( AStarScheme::hda , d , po );
  po.batch_heuristic = true;
  d.clear( true , ! Deferred );
  const auto b1 = run_astar_scheme( AStarScheme::hda , d , po );
  // the root, inserted by its owner, is evaluated alone
  check( same_search( h1 , b1 ) && d.ok() && ( d.calls() > 0 ) &&
         ( d.calls() <= d.expanded() ) && ( Deferred ?
         ( d.states() + 1 == b1.stats.evaluated ) :
         ( b1.stats.evaluated == 0 ) ) ,
         "batch-children, HDA* on 1 thread as without the batches, " +
         std::to_string( d.calls() ) + " calls of " +
         std::to_string( d.states() ) + " states, evaluated " +
         std::to_string( b1.stats.evaluated ) + tag );

  // HDA* on 4 workers: optimal, each call with distinct states
  po.threads = 4;
  d.clear( false , false );
  const auto b4 = run_astar_scheme( AStarScheme::hda , d , po );
  check( ( b4.status == ref.status ) && ( b4.cost == ref.cost ) &&
         d.ok() && ( d.calls() > 0 ) &&
         ( ( ! Deferred ) || ( d.states() + 1 == b4.stats.evaluated ) ) ,
         "batch-children, HDA* on 4 threads, " + std::to_string( d.calls() ) +
         " calls of " + std::to_string( d.states() ) + " states" + tag );
  if constexpr( ! Dead )
   if( ref.solved() )
    check_solution( d , b4 , opt , "batch-children, HDA* on 4 threads, "
                    "the path" + tag );

  // the lazy A* ignores the option
  if constexpr( Deferred ) {
   SearchOptions ol;
   ol.lazy_heuristic = true;
   d.clear( false , false );
   const auto l0 = AStar< G >( d , ol ).solve();
   ol.batch_heuristic = true;
   const auto l1 = AStar< G >( d , ol ).solve();
   check( same_search( l0 , l1 ) && ( d.calls() == 0 ) ,
          "batch-children, the lazy A* without batches" + tag );
   }
  }
 }

}  // end( namespace )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the batches of the new successors of A* and HDA*, against the per-child
// path, and the forwarding of DeadEndPruningDomain

void test_batch_children( const std::string & )
{
 batch_grids< true , false >();
 batch_grids< false , false >();
 batch_grids< true , true >();

 using G = BatchGrid< true >;
 using P = DeadEndPruningDomain< G >;
 static_assert( BatchHeuristicDomain< P > );
 const DeadEndStore< std::uint32_t > store;
 const G d( 16 , 11 , 4 );
 const P p( d , store );
 SearchOptions o;
 d.clear( false , false );
 const auto a = AStar< P >( p , o ).solve();
 o.batch_heuristic = true;
 d.clear( true , false );
 const auto b = AStar< P >( p , o ).solve();
 check( a.solved() && same_search( a , b ) && d.ok() && ( d.calls() > 0 ) &&
        ( d.states() == b.stats.evaluated ) ,
        "batch-children, DeadEndPruningDomain forwards heuristic_batch()" );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- End File batchchildren.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
