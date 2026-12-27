/*--------------------------------------------------------------------------*/
/*---------------------------- File layout.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the three layouts of
 * the nodes of A* [see NodeLayout] on the 8-puzzle, the 15-puzzle, the
 * grids, the pancakes and the map of Romania: the same counts, and the path
 * rebuilt backward with the compact one.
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

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// A* on d in the three layouts [see NodeLayout] and both OPEN lists: the
// cost cost, the path valid, rebuilt backward with the compact one, the same
// expansions, successors, duplicates and nodes, the bytes of the nodes those
// of their type times their number, the compact one in fewer
// bytes when its nodes or its places of CLOSED are smaller (the nodes of a
// Domain that is not reversible keep the parent, and the structures of the
// standard library and of Boost have one table for both places), and in as
// many otherwise

template< class D >
static void check_layouts( const D & d , cost_t< D > cost ,
                           const std::string & what )
{
 using NodeT = Node< state_t< D > , cost_t< D > >;
 constexpr bool smaller = ReversibleDomain< D > ||
  ( ! std::is_same_v< closed_table_t< NodeT , ClosedSlots::index > ,
                      closed_table_t< NodeT , ClosedSlots::wide > > );
 for( OpenKind k : { OpenKind::buckets , OpenKind::heap } ) {
  const std::string tag = what + ( k == OpenKind::heap ? ", heap" : "" );
  const auto c = astar( d , k , {} , NodeLayout::compact );
  const auto w = astar( d , k , {} , NodeLayout::wide );
  const auto u = astar( d , k , {} , NodeLayout::compact_full );
  check_solution( d , c , cost , tag + ", compact" );
  check_solution( d , w , cost , tag + ", wide" );
  check_solution( d , u , cost , tag + ", full" );
  check( ( c.stats.expanded == w.stats.expanded ) &&
         ( c.stats.generated == w.stats.generated ) &&
         ( c.stats.duplicates == w.stats.duplicates ) &&
         ( c.stats.stored == w.stats.stored ) &&
         ( c.stats.expanded == u.stats.expanded ) &&
         ( c.stats.generated == u.stats.generated ) &&
         ( c.stats.duplicates == u.stats.duplicates ) &&
         ( c.stats.stored == u.stats.stored ) &&
         ( c.stats.bytes_nodes ==
           c.stats.stored * sizeof( search_node_t< D > ) ) &&
         ( u.stats.bytes_nodes == u.stats.stored *
           sizeof( layout_node_t< D , cost_t< D > , true > ) ) ,
         tag + ": the same counts in the three layouts" );
  check( ( c.stats.bytes > 0 ) &&
         ( smaller ? c.stats.bytes < w.stats.bytes
                   : c.stats.bytes == w.stats.bytes ) ,
         tag + ( smaller ? ": fewer bytes in the compact layout"
                         : ": as many bytes in both layouts" ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// along a random walk of n moves from the start of d, the predecessor of
// each successor by its operator is the state it comes from, and the
// operator of the parent is skipped

template< ReversibleDomain D >
static void check_predecessors( const D & d , int n , unsigned seed ,
                                const std::string & what )
{
 std::mt19937 rng( seed );
 auto s = d.initial_state();
 std::uint8_t op = no_op;
 bool ok = true;
 for( int i = 0 ; i < n ; ++i ) {
  std::vector< std::pair< state_t< D > , std::uint8_t > > kids;
  d.for_each_successor( s , d.heuristic( s ) , op ,
                        [ & ]( const state_t< D > & t , cost_t< D > ,
                               cost_t< D > , std::uint8_t o ) {
   ok = ok && ( o != no_op ) && ( d.predecessor( t , o ) == s ) &&
        ( ( op == no_op ) || ! ( t == d.predecessor( s , op ) ) );
   kids.emplace_back( t , o );
   } );
  if( kids.empty() )
   break;
  std::tie( s , op ) = kids[ rng() % kids.size() ];
  }
 check( ok , what + ": the predecessors undo the operators" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the path rebuilt backward when a state has two nodes, as in two workers
// of HDA* with a RandomDistribution: the root s and a copy of it reached
// back from its successor u, whose op leads to u again; with the copy of
// least g the path is s, u, with the other one trace_back() throws instead
// of going round s, u for ever

static void check_trace_back( void )
{
 using N = CompactNode< EightPuzzle::state_type , int >;
 const EightPuzzle d( EightPuzzle::korf_goal() );
 const auto s = d.initial_state();
 std::vector< std::pair< EightPuzzle::state_type , std::uint8_t > > kids;
 d.for_each_successor( s , d.heuristic( s ) , no_op ,
                       [ & ]( const auto & t , int , int , std::uint8_t o ) {
  kids.emplace_back( t , o );
  } );
 const auto u = kids.front().first;
 std::uint8_t back = no_op;
 d.for_each_successor( u , d.heuristic( u ) , no_op ,
                       [ & ]( const auto & t , int , int , std::uint8_t o ) {
  if( t == s )
   back = o;
  } );
 const N root{ s , 0 , 0 , true , true , no_op , 0 };
 const N copy{ s , 2 , 0 , true , true , back , 0 };
 const N goal{ u , 1 , 0 , true , true , kids.front().second , 0 };
 const auto least = [ & ]( const auto & t ) -> const N * {
  return( t == s ? &root : ( t == u ? &goal : nullptr ) );
  };
 const auto stale = [ & ]( const auto & t ) -> const N * {
  return( t == s ? &copy : ( t == u ? &goal : nullptr ) );
  };
 const auto path = trace_back( d , &goal , least );
 check( ( path.size() == 2 ) && ( path[ 0 ] == s ) && ( path[ 1 ] == u ) ,
        "trace_back: the path through the copy of least g" );
 bool thrown = false;
 try {
  static_cast< void >( trace_back( d , &goal , stale ) );
  }
 catch( const std::logic_error & ) {
  thrown = true;
  }
 check( thrown , "trace_back: a copy whose op leads back throws" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the layouts of A* on the reversible domains (the 8-puzzle, the 15-puzzle,
// the grids, the pancakes) and on one that is not (the map of Romania)

void test_layout( const std::string & data )
{
 static_assert( ReversibleDomain< FifteenPuzzle > &&
                ReversibleDomain< Grid< 8 > > &&
                ReversibleDomain< PancakePuzzle< 12 > > );
 static_assert( sizeof( CompactNode< FifteenPuzzle::state_type , int > ) <
                sizeof( Node< FifteenPuzzle::state_type , int > ) );
 check_trace_back();
 const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
 std::size_t k = 0;
 for( const auto & [ s , dst ] : dist )
  if( ( k++ % 9071 ) == 0 ) {                  // 20 states, spread out
   const EightPuzzle d( EightPuzzle::unpack( s ) );
   check_layouts( d , dst , "8-puzzle" );
   check_predecessors( d , 200 , unsigned( k ) , "8-puzzle" );
   }
 const auto inst = korf( data );
 for( int id : easy_korf ) {
  const FifteenPuzzle d( inst[ id - 1 ].board );
  check_layouts( d , inst[ id - 1 ].cost , "Korf #" + std::to_string( id ) );
  check_predecessors( d , 500 , unsigned( id ) ,
                      "Korf #" + std::to_string( id ) );
  }
 for( unsigned seed = 1 ; seed <= 3 ; ++seed ) {
  const auto m = GridMap::random( 120 , 80 , 0.25 , seed );
  const Grid< 4 > g4( m , 0 , 79 , 119 , 79 );
  const Grid< 8 > g8( m , 0 , 79 , 119 , 79 );
  const std::string tag = "grid seed " + std::to_string( seed );
  check_layouts( g4 , astar( Blind< Grid< 4 > >{ g4 } ).cost , tag + ", 4" );
  check_layouts( g8 , astar( Blind< Grid< 8 > >{ g8 } ).cost , tag + ", 8" );
  check_predecessors( g8 , 1000 , seed , tag );
  const PancakePuzzle< 12 > pc( PancakePuzzle< 12 >::random( seed ) );
  check_layouts( pc , astar( pc , OpenKind::buckets , {} ,
                             NodeLayout::wide ).cost ,
                 "pancakes seed " + std::to_string( seed ) );
  check_predecessors( pc , 300 , seed ,
                      "pancakes seed " + std::to_string( seed ) );
  }
 const auto r = romania( Arad );
 static_assert( ! ReversibleDomain< std::remove_cvref_t< decltype( r ) > > );
 check_layouts( r , 418 , "Romania" );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- End File layout.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
