/*--------------------------------------------------------------------------*/
/*---------------------------- File search.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the sequential
 * searches of the 8-puzzle, the 15-puzzle, the 24-puzzle, the grids and the
 * graphs: A* with both OPEN lists, IDA*, the limits and DDD.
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

#include "PBeFS/Factory.h"

#include "PBeFS/astar/DomainModel.h"

#include "PBeFS/astar/MissionariesCannibals.h"

#include "PBeFS/astar/Romania.h"

#include "PBeFS/astar/SlowDomain.h"

#include "PBeFS/astar/TowersOfHanoi.h"

#include "PBeFS/astar/TravelingSalesman.h"

#include "PBeFS/astar/VacuumWorld.h"

#include "PBeFS/astar/WaterJugs.h"

#include "PBeFS/bnb/Flowshop.h"

#include "PBeFS/bnb/MaxClique.h"

#include "PBeFS/bnb/MaxCommonSubgraph.h"

#include "PBeFS/bnb/ProblemModel.h"

#include "PBeFS/bnb/QAP.h"

#include "PBeFS/bnb/SubgraphIsomorphism.h"

#include "PBeFS/bnb/UTS.h"

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
// the example domains and problems are models of the searches, observable
// when they tell their changes [see SearchModel.h]; checked at compile time

void test_models( const std::string & )
{
 static_assert( GraphModel< DomainModel< const EightPuzzle > > );
 static_assert( GraphModel< DomainModel< const FifteenPuzzle > > );
 static_assert( GraphModel< DomainModel< const Grid< 4 > > > );
 static_assert( GraphModel< DomainModel< const Grid< 8 > > > );
 static_assert( GraphModel< DomainModel< const PancakePuzzle< 12 > > > );
 static_assert( GraphModel< DomainModel< const Romania > > );
 static_assert( GraphModel< DomainModel< const TowersOfHanoi< 8 > > > );
 static_assert( GraphModel< DomainModel< const TopSpin< 12 > > > );
 static_assert( GraphModel< DomainModel< const RubiksCube > > );
 static_assert( GraphModel< DomainModel< const VacuumWorld > > );
 static_assert( GraphModel< DomainModel< const WaterJugs > > );
 static_assert( GraphModel< DomainModel< const MissionariesCannibals > > );
 static_assert( GraphModel< DomainModel< const TravelingSalesman > > );
 static_assert( ! ObservableModel< DomainModel< const EightPuzzle > > );
 static_assert( ObservableModel< DomainModel< DynamicGraph<> > > );
 static_assert( ! ObservableModel< DomainModel< const DynamicGraph<> > > );
 static_assert( TreeModel< ProblemModel< const Knapsack > > );
 static_assert( TreeModel< ProblemModel< const MaxClique > > );
 static_assert( TreeModel< ProblemModel< const Flowshop > > );
 static_assert( TreeModel< ProblemModel< const QAP > > );
 static_assert( TreeModel< ProblemModel< const MaxCommonSubgraph > > );
 static_assert( TreeModel< ProblemModel< const SubgraphIsomorphism > > );
 static_assert( TreeModel< ProblemModel< const UTS > > );
 static_assert( ObservableModel< ProblemModel< Knapsack > > );
 static_assert( ObservableModel< ProblemModel< MaxClique > > );
 static_assert( ObservableModel< ProblemModel< Flowshop > > );
 static_assert( ! ObservableModel< ProblemModel< const Knapsack > > );
 check( true , "the example domains and problems are models" );
 }

/*--------------------------------------------------------------------------*/
// a type whose code the loop of the search inlines, by its choice [see
// flattens_search_v]: the same searches, with the same counts

namespace {

struct FlatPuzzle : FifteenPuzzle {
 using FifteenPuzzle::FifteenPuzzle;
 static constexpr bool flatten_search = true;
 };

struct FlatKnapsack : Knapsack {
 explicit FlatKnapsack( const Knapsack & k ) : Knapsack( k ) {}
 static constexpr bool flatten_search = true;
 };

}  // end( namespace )

void test_flatten( const std::string & data )
{
 static_assert( ! flattens_search_v< FifteenPuzzle > );
 static_assert( ! DomainModel< const FifteenPuzzle >::flatten );
 static_assert( flattens_search_v< FlatPuzzle > );
 static_assert( DomainModel< const FlatPuzzle >::flatten );
 static_assert( flattens_search_v< SlowDomain< FlatPuzzle > > );
 static_assert( ! flattens_search_v< SlowDomain< FifteenPuzzle > > );
 static_assert( ! ProblemModel< const Knapsack >::flatten );
 static_assert( ProblemModel< const FlatKnapsack >::flatten );

 const auto inst = korf( data );
 for( int id : easy_korf ) {
  const auto & ki = inst[ id - 1 ];
  const FifteenPuzzle d( ki.board );
  const FlatPuzzle fd( ki.board );
  for( OpenKind k : { OpenKind::buckets , OpenKind::heap } ) {
   const auto a = astar( d , k );
   const auto b = astar( fd , k );
   check( a.solved() && b.solved() && ( a.cost == b.cost ) &&
          ( a.stats.expanded == b.stats.expanded ) &&
          ( a.stats.generated == b.stats.generated ) ,
          "A* " + std::string( k == OpenKind::heap ? "heap" : "buckets" ) +
          " inlined, Korf #" + std::to_string( id ) );
   }
  }

 for( std::uint64_t seed : { 1 , 2 , 3 } ) {
  const Knapsack kp = Knapsack::random( 2 , 40 , 1000 , seed );
  const FlatKnapsack fkp( kp );
  const auto a = BranchAndBoundSearch< Knapsack >( kp ).solve();
  const auto b = BranchAndBoundSearch< FlatKnapsack >( fkp ).solve();
  check( ( a.status == b.status ) && ( a.value == b.value ) &&
         ( a.stats.evaluated == b.stats.evaluated ) ,
         "B&B inlined, knapsack " + std::to_string( seed ) );
  }
 }

/*--------------------------------------------------------------------------*/
// the searches by name of a list given by the caller [see searches]: only
// its names, with the counters of the class

void test_factory_list( const std::string & )
{
 using L = searches< IDAStarEntry , SPAStarEntry >;
 const auto names = search_names< EightPuzzle , L >();
 check( ( names.size() == 2 ) && ( names[ 0 ] == "ida" ) &&
        ( names[ 1 ] == "spa" ) , "search_names of a list" );
 check( search_names< EightPuzzle >().size() ==
        std::tuple_size_v< domain_searches > ,
        "search_names of all the searches by default" );

 const EightPuzzle e( EightPuzzle::parse( "7 2 4 5 0 6 8 3 1" ) );
 const auto a = run_by_name< EightPuzzle , ADS::ThreadPool , L >( e , "IDA" );
 const auto b = IDAStar< EightPuzzle >( e ).solve();
 check( a.solved() && ( a.cost == b.cost ) &&
        ( a.stats.expanded == b.stats.expanded ) ,
        "run_by_name of a list gives the counters of the class" );
 const auto c = run_by_name< EightPuzzle , ADS::ThreadPool , L >( e , "spa" ,
                 ParamSource::pairs{ { "threads" , "2" } } );
 check( c.solved() && ( c.cost == b.cost ) , "run_by_name of a list, SPA*" );

 std::string what;
 try { ( void ) run_by_name< EightPuzzle , ADS::ThreadPool , L >( e ,
                                                                 "astar" ); }
 catch( const std::invalid_argument & x ) { what = x.what(); }
 check( what.find( "not among ida, spa" ) != std::string::npos ,
        "a name out of the list is unknown, and the list is given" );
 }

/*--------------------------------------------------------------------------*/
// sequential A*, both OPEN lists, on the 8-puzzle and the 15-puzzle

void test_astar( const std::string & data )
{
 const EightPuzzle any( EightPuzzle::korf_goal() );
 const auto dist = eight_distances( any );
 check( dist.size() == 181440 , "the 8-puzzle has 9! / 2 states" );
 std::size_t k = 0;
 for( const auto & [ s , dst ] : dist ) {
  if( ( k++ % 907 ) != 0 )                     // 200 states, spread out
   continue;
  const EightPuzzle d( EightPuzzle::unpack( s ) );
  const auto sb = astar( d , OpenKind::buckets );
  const auto sh = astar( d , OpenKind::heap );
  if( ! ( sb.solved() && ( sb.cost == dst ) && sh.solved() &&
          ( sh.cost == dst ) ) ) {
   check_solution( d , sb , dst , "8-puzzle, buckets" );
   check_solution( d , sh , dst , "8-puzzle, heap" );
   }
  }
 check( failures == 0 , "A* on 200 states of the 8-puzzle" );

 const auto inst = korf( data );
 for( int id : easy_korf ) {
  const auto & ki = inst[ id - 1 ];
  const FifteenPuzzle d( ki.board );
  check_solution( d , astar( d , OpenKind::buckets ) , ki.cost ,
                  "A* buckets, Korf #" + std::to_string( id ) );
  check_solution( d , astar( d , OpenKind::heap ) , ki.cost ,
                  "A* heap, Korf #" + std::to_string( id ) );
  }

 for( OpenKind k : { OpenKind::buckets , OpenKind::heap } )
  check_astar_edges( SearchOptions() , [ k ]( const EightPuzzle & d ,
                                              const SearchOptions & o ) {
   return( astar( d , k , o ) );
   } , std::string( "A* " ) + ( k == OpenKind::heap ? "heap" : "buckets" ) );
 }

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

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// whether CLOSED of the nodes NodeT has places as many as the nodes need,
// i.e., is the IndexNodeTable of ADS, whose places take 8 bytes (the sets
// std and boost have one table for both places [see closed_table_t])

template< class NodeT >
static constexpr bool exact_closed =
 ! std::is_same_v< closed_table_t< NodeT , ClosedSlots::index > ,
                   closed_table_t< NodeT , ClosedSlots::wide > >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the memory of A* on d: bytes the sum of the bytes of the nodes, of CLOSED
// and of OPEN, those of the nodes as many as the nodes stored take; with
// expected_nodes the nodes stored, the same cost and counts; with the
// places of ADS, CLOSED at the end the first table of the doublings from
// 1024 places that holds the nodes at a load of at most 7 / 10, and
// with expected_nodes built once for them, in slots_for( n ) places, the
// least m >= 16 with 10 n <= 7 m; with half as many expected nodes, the
// same search, CLOSED grown from slots_for( n / 2 ) places to the least
// power of 2 at least 3 / 2 of them, and doubled from there

template< class D >
static void check_headroom( const D & d , const std::string & what )
{
 using NodeT = search_node_t< D >;
 using Table = closed_table_t< NodeT , ClosedSlots::index >;
 const auto a = astar( d );
 const SearchStats & s = a.stats;
 check( ( s.bytes == s.bytes_nodes + s.bytes_closed + s.bytes_open ) &&
        ( s.bytes_nodes == s.stored * sizeof( NodeT ) ) &&
        ( s.bytes_closed > 0 ) && ( s.bytes_open > 0 ) ,
        what + ": the bytes of the nodes, of CLOSED and of OPEN" );
 SearchOptions o;
 o.expected_nodes = s.stored;
 const auto e = astar( d , OpenKind::automatic , o );
 check( ( e.cost == a.cost ) && ( e.stats.expanded == s.expanded ) &&
        ( e.stats.generated == s.generated ) &&
        ( e.stats.duplicates == s.duplicates ) &&
        ( e.stats.stored == s.stored ) &&
        ( e.stats.bytes_nodes == s.bytes_nodes ) &&
        ( e.stats.bytes_open == s.bytes_open ) ,
        what + ": the same search with expected_nodes" );
 if constexpr( exact_closed< NodeT > ) {
  std::size_t m = 1024;
  while( s.stored * 10 > m * 7 )
   m *= 2;
  const std::size_t x = Table::slots_for( s.stored );
  check( s.bytes_closed == 8 * m ,
         what + ": CLOSED doubled from 1024 places" );
  check( ( x == std::max< std::size_t >( 16 , ( 10 * s.stored + 6 ) / 7 ) ) &&
         ( e.stats.bytes_closed == 8 * x ) &&
         ( e.stats.bytes_closed <= s.bytes_closed ) ,
         what + ": CLOSED built once for the nodes, at the load 7 / 10" );
  o.expected_nodes = std::max< std::size_t >( 1 , s.stored / 2 );
  const auto u = astar( d , OpenKind::automatic , o );
  std::size_t g = Table::slots_for( o.expected_nodes );
  while( s.stored * 10 > g * 7 )
   g = std::bit_ceil( g + g / 2 );
  check( ( u.cost == a.cost ) && ( u.stats.expanded == s.expanded ) &&
         ( u.stats.generated == s.generated ) &&
         ( u.stats.stored == s.stored ) &&
         ( u.stats.bytes_closed == 8 * g ) ,
         what + ": CLOSED built for half the nodes, then grown" );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

void test_headroom( const std::string & data )
{
 const auto inst = korf( data );
 for( int id : easy_korf ) {
  const FifteenPuzzle d( inst[ id - 1 ].board );
  check_headroom( d , "Korf #" + std::to_string( id ) );
  }
 for( unsigned seed = 1 ; seed <= 3 ; ++seed ) {
  const auto m = GridMap::random( 400 , 300 , 0.25 , seed );
  check_headroom( Grid< 8 >( m , 0 , 299 , 399 , 299 ) ,
                  "grid seed " + std::to_string( seed ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// A* with expected_nodes 0.7 * 2^27 + 1: with the places of ADS, CLOSED is
// built with 2^27 + 1 places of 8 bytes, 1 GiB of address space (untouched
// but by the probes), where the least power of 2 above 10 n / 7 places,
// 2^28, took 2 GiB; the test PBeFS.headroom-ulimit runs the case under
// ulimit -v 1600000 (KiB), where the power of 2 throws std::bad_alloc. The
// same cost and counts as without expected_nodes. With the sets std and
// boost, whose tables write their buckets, the case only checks that.

void test_headroom_limit( const std::string & data )
{
 const auto inst = korf( data );
 const FifteenPuzzle d( inst[ easy_korf[ 0 ] - 1 ].board );
 using NodeT = search_node_t< FifteenPuzzle >;
 const std::size_t n = 93952410;                // 0.7 * 2^27 + 1
 SearchOptions o;
 o.expected_nodes = exact_closed< NodeT > ? n : 0;
 const auto a = astar( d );
 const auto e = astar( d , OpenKind::automatic , o );
 check( ( e.cost == a.cost ) && ( e.stats.expanded == a.stats.expanded ) &&
        ( e.stats.stored == a.stats.stored ) &&
        ( ( ! exact_closed< NodeT > ) ||
          ( e.stats.bytes_closed ==
            8 * ( ( std::size_t( 1 ) << 27 ) + 1 ) ) ) ,
        "Korf #" + std::to_string( easy_korf[ 0 ] ) +
        ": CLOSED for 0.7 * 2^27 + 1 nodes in 2^27 + 1 places" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// a line of states 0 , 1 , 2 , ..., each move costing 100, the costs stored
// in one byte: the state 3 is at the cost 300, which does not fit

struct HeavyLine {
 using state_type = int;
 using cost_type = int;
 using stored_cost_type = std::uint8_t;
 [[nodiscard]] int initial_state( void ) const { return( 0 ); }
 [[nodiscard]] bool is_goal( int s ) const { return( s == 3 ); }
 [[nodiscard]] int heuristic( int ) const { return( 0 ); }
 [[nodiscard]] std::uint64_t hash( int s ) const {
  return( ( std::uint64_t( s ) + 1 ) * 0x9E3779B97F4A7C15ull );
  }
 template< class F >
 void for_each_successor( int s , int , F && f ) const {
  f( s + 1 , 100 , 0 );
  }
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// a line of states 0 , 1 , ... , n from start, the goal n, each one leading
// also to the trap -1, which leads nowhere and whose h is infinite; each
// move costs 1, the costs stored in 2 bytes; with Deferred the successors
// come without their h [see DeferredDomain] and the trap is a dead end
// [see DeadEndDomain], kept closed by the searches, without it they come
// with the infinite h of the trap

template< bool Deferred >
struct TrapLine {
 using state_type = int;
 using cost_type = int;
 using stored_cost_type = std::uint16_t;
 int n = 6;
 int start = 0;
 [[nodiscard]] int initial_state( void ) const { return( start ); }
 [[nodiscard]] bool is_goal( int s ) const { return( s == n ); }
 [[nodiscard]] int heuristic( int s ) const {
  return( s < 0 ? infinite_cost< int >() : n - s );
  }
 [[nodiscard]] int heuristic_or_dead( int s ) const requires Deferred {
  return( heuristic( s ) );
  }
 [[nodiscard]] std::uint64_t hash( int s ) const {
  return( ( std::uint64_t( s + 2 ) ) * 0x9E3779B97F4A7C15ull );
  }
 template< class F >
 void for_each_successor_state( int s , F && f ) const requires Deferred {
  moves( s , f );
  }
 template< class F >
 void for_each_successor( int s , int , F && f ) const {
  moves( s , [ & ]( int t , int c ) {
   if( ! Deferred || ( t >= 0 ) )
    f( t , c , heuristic( t ) );
   } );
  }
 template< class F >
 void moves( int s , F && f ) const {
  if( s < 0 )
   return;
  if( s > 0 )
   f( s - 1 , 1 );
  if( s < n )
   f( s + 1 , 1 );
  f( -1 , 1 );
  }
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// HDA* of d with the distribution x on p workers of the Executor E, with the
// nodes NodeT in the OPEN list Open

template< class NodeT , class E , class D , class X ,
          class Open = BucketOpenList< NodeT > >
static auto hda_of( const D & d , const X & x , unsigned p )
{
 HDAOptions o;
 o.threads = p;
 return( HDAStar< D , X , E , Open >( d , x , o ).solve() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// HDA* of d with the distribution x, on 1 thread and on 4 workers
// interleaved, whose runs are the same at every execution: the same cost
// and counts with the key computed again at each expansion, with it stored
// in the nodes, and with the costs in int too [see NodeKey], the sent bytes
// those of a message of 16, 24 and 24 bytes

template< class X >
static void check_node_key( const FifteenPuzzle & d , const X & x , int cost ,
                            const std::string & what )
{
 using F = FifteenPuzzle;
 using R = search_node_t< F >;
 using S = search_node_t< F , NodeKey::stored >;
 using U = layout_node_t< F , int , true >;
 static_assert( sizeof( typename HDAStar< F , X , ADS::ThreadPool ,
                         BucketOpenList< R > >::Msg ) == 16 );
 static_assert( sizeof( typename HDAStar< F , X , ADS::ThreadPool ,
                         BucketOpenList< S > >::Msg ) == 24 );
 static_assert( sizeof( typename HDAStar< F , X , ADS::ThreadPool ,
                         BucketOpenList< U > >::Msg ) == 24 );
 const auto same = [ & ]( const auto & a , const auto & b ) {
  return( ( a.cost == b.cost ) && ( a.stats.expanded == b.stats.expanded ) &&
          ( a.stats.generated == b.stats.generated ) &&
          ( a.stats.duplicates == b.stats.duplicates ) &&
          ( a.stats.stored == b.stats.stored ) &&
          ( a.stats.sent == b.stats.sent ) &&
          ( a.stats.messages == b.stats.messages ) );
  };
 const auto r1 = hda_of< R , ADS::ThreadPool >( d , x , 1 );
 const auto s1 = hda_of< S , ADS::ThreadPool >( d , x , 1 );
 const auto u1 = hda_of< U , ADS::ThreadPool >( d , x , 1 );
 check_solution( d , r1 , cost , what + ", 1 thread" );
 check( same( r1 , s1 ) && same( r1 , u1 ) ,
        what + ", 1 thread: the same counts with the key recomputed" );
 const auto r4 = hda_of< R , InterleavedExecutor >( d , x , 4 );
 const auto s4 = hda_of< S , InterleavedExecutor >( d , x , 4 );
 const auto u4 = hda_of< U , InterleavedExecutor >( d , x , 4 );
 const auto i4 = hda_of< R , InterleavedExecutor , F , X ,
                         IndexBucketOpenList< R > >( d , x , 4 );
 check_solution( d , r4 , cost , what + ", 4 interleaved" );
 check( same( r4 , s4 ) && same( r4 , u4 ) ,
        what + ", 4 interleaved: the same counts with the key recomputed" );
 check( same( r4 , i4 ) && ( r4.stats.reexpanded == i4.stats.reexpanded ) &&
        ( i4.stats.bytes_open * open_entry_bytes< BucketOpenList< R > >() ==
          r4.stats.bytes_open *
          open_entry_bytes< IndexBucketOpenList< R > >() ) ,
        what + ", 4 interleaved: the same counts with the indices in OPEN" );
 check( ( r4.stats.sent_bytes == 16 * r4.stats.sent ) &&
        ( s4.stats.sent_bytes == 24 * s4.stats.sent ) &&
        ( u4.stats.bytes_nodes == 24 * u4.stats.stored ) &&
        ( r4.stats.bytes_nodes == 16 * r4.stats.stored ) ,
        what + ": messages and nodes of 16 bytes, 24 with the key" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the sliding-tile puzzle D with the Manhattan distance of the states of odd
// hash only, 0 for the others: admissible but inconsistent, so that A*
// reopens closed nodes and pushes again nodes that are not the last ones
// allocated

template< class D >
struct HalfManhattan {
 using state_type = typename D::state_type;
 using cost_type = int;
 using stored_cost_type = std::uint16_t;
 const D & d;
 [[nodiscard]] state_type initial_state( void ) const {
  return( d.initial_state() );
  }
 [[nodiscard]] bool is_goal( state_type s ) const { return( d.is_goal( s ) ); }
 [[nodiscard]] int heuristic( state_type s ) const {
  return( ( d.hash( s ) & 1 ) ? d.heuristic( s ) : 0 );
  }
 [[nodiscard]] std::uint64_t hash( state_type s ) const {
  return( d.hash( s ) );
  }
 template< class F >
 void for_each_successor( state_type s , int , F && f ) const {
  d.for_each_successor( s , d.heuristic( s ) ,
                        [ & ]( state_type t , int c , int ) {
   f( t , c , heuristic( t ) );
   } );
  }
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the memory of a node [see stored_cost_t and NodeKey]: 16 bytes on the
// 15-puzzle, 24 with the costs in int and the key; a cost beyond the stored
// type throws std::overflow_error, an infinite h does not; NodePool::
// index_of() of every node; the
// key of a state from scratch is the one computed from its parent along
// random walks; HDA* with Z and AZ, the same counts with the key
// recomputed, stored, and with the costs in int; A* and HDA* with the
// indices in OPEN [see IndexBucketOpenList], the same counts as with the
// pointers, in half the bytes of OPEN with the structures of ADS, also with
// an inconsistent heuristic, which reopens nodes

void test_node_memory( const std::string & data )
{
 using F = FifteenPuzzle;
 static_assert( sizeof( search_node_t< F > ) == 16 );
 static_assert( sizeof( search_node_t< F , NodeKey::stored > ) == 24 );
 static_assert( sizeof( layout_node_t< F , int , true > ) == 24 );
 static_assert( sizeof( search_node_t< TwentyFourPuzzle > ) <
                sizeof( layout_node_t< TwentyFourPuzzle , int , true > ) );
 static_assert( std::is_same_v< stored_cost_t< F > , std::uint16_t > &&
                std::is_same_v< stored_cost_t< Grid< 8 > > , double > );

 bool thrown = false;
 try {
  static_cast< void >( astar( HeavyLine{} ) );
  }
 catch( const std::overflow_error & ) {
  thrown = true;
  }
 check( thrown , "A* throws on a cost beyond the stored cost type" );
 check( store_cost< std::uint16_t >( 65535 ) == 65535 ,
        "store_cost: the largest stored cost" );

 // an infinite h with the costs in 2 bytes [see stored_cost_t]: the dead
 // ends kept closed, or dropped, the same optimum and counts as with the
 // costs in int; a dead initial state, no solution
 {
  using DT = TrapLine< true >;
  using NT = TrapLine< false >;
  static_assert( DeferredDomain< DT > && DeadEndDomain< DT > &&
                 ! DeferredDomain< NT > &&
                 std::is_same_v< stored_cost_t< DT > , std::uint16_t > );
  const auto same = [ & ]( const auto & a , const auto & b ) {
   return( ( a.solved() == b.solved() ) && ( a.cost == b.cost ) &&
           ( a.stats.expanded == b.stats.expanded ) &&
           ( a.stats.generated == b.stats.generated ) &&
           ( a.stats.evaluated == b.stats.evaluated ) &&
           ( a.stats.stored == b.stats.stored ) );
   };
  const DT dt;
  const NT nt;
  const auto a = astar( dt );
  const auto w = astar( dt , OpenKind::automatic , {} ,
                        NodeLayout::compact_full );
  const auto x = astar( nt );
  check( a.solved() && ( a.cost == 6 ) && same( a , w ) &&
         x.solved() && ( x.cost == 6 ) &&
         ( x.stats.expanded == a.stats.expanded ) ,
         "an infinite h in 2 bytes: A*, the optimum and the counts of int" );
  ParallelOptions po;
  po.threads = 2;
  const StateHashDistribution< DT > hd( dt );
  const StateHashDistribution< NT > hn( nt );
  const auto hda = HDAStar< DT , decltype( hd ) >( dt , hd , po ).solve();
  const auto hdn = HDAStar< NT , decltype( hn ) >( nt , hn , po ).solve();
  check( hda.solved() && ( hda.cost == 6 ) && hdn.solved() &&
         ( hdn.cost == 6 ) , "an infinite h in 2 bytes: HDA*, the optimum" );
  const DT dead{ 6 , -1 };
  const NT ndead{ 6 , -1 };
  const StateHashDistribution< DT > hx( dead );
  check( ! astar( dead ).solved() && ! astar( ndead ).solved() &&
         ! astar( dead , OpenKind::automatic , {} ,
                  NodeLayout::compact_full ).solved() &&
         ! HDAStar< DT , decltype( hx ) >( dead , hx , po ).solve().solved() ,
         "an infinite h in 2 bytes: a dead initial state, no solution" );
  }

 // the index of every node of a pool of chunks of 16 and of 12 nodes, in
 // any order, with the pools that have index_of()
 [] < class Pool > () {
  if constexpr( requires( const Pool & q , const int * p ) {
                 q.index_of( p );
                 } )
   for( const std::size_t chunk : { 16 , 12 } ) {
    Pool pool( chunk );
    std::vector< int * > v;
    for( int i = 0 ; i < 1000 ; ++i )
     v.push_back( pool.allocate() );
    bool all = true;
    for( std::size_t i = v.size() ; i-- > 0 ; )
     all = all && ( pool.index_of( v[ i ] ) == i ) &&
           ( pool.at( i ) == v[ i ] );
    check( all , "NodePool::index_of: 1000 nodes in chunks of " +
                 std::to_string( chunk ) );
    }
 }.template operator()< NodePool< int > >();

 const auto inst = korf( data );
 for( int id : { easy_korf[ 0 ] , easy_korf[ 2 ] } ) {
  const F d( inst[ id - 1 ].board );
  const std::string tag = "Korf #" + std::to_string( id );
  const ZobristDistribution< F > z( d );
  const AbstractZobristDistribution< F > az( d );
  bool walk = true;                   // the keys along a random walk
  std::mt19937_64 rng{ std::uint64_t( id ) };
  auto s = d.initial_state();
  std::uint32_t kz = z.key( s ) , ka = az.key( s );
  for( int step = 0 ; step < 2000 ; ++step ) {
   std::vector< state_t< F > > kids;
   d.for_each_successor( s , d.heuristic( s ) ,
                         [ & ]( const auto & t , int , int ) {
    kids.push_back( t );
    } );
   const auto t = kids[ rng() % kids.size() ];
   kz = z.key( kz , s , t );
   ka = az.key( ka , s , t );
   walk = walk && ( kz == z.key( t ) ) && ( ka == az.key( t ) );
   s = t;
   }
  check( walk , tag + ": the keys of Z and AZ from scratch along a walk" );
  const auto c = astar( d );
  const auto u = astar( d , OpenKind::automatic , {} ,
                        NodeLayout::compact_full );
  using CO = IndexBucketOpenList< search_node_t< F > >;
  using UO = BucketOpenList< layout_node_t< F , int , true > >;
  check( ( c.cost == u.cost ) && ( c.stats.expanded == u.stats.expanded ) &&
         ( c.stats.generated == u.stats.generated ) &&
         ( c.stats.stored == u.stats.stored ) &&
         ( c.stats.bytes_open * open_entry_bytes< UO >() ==
           u.stats.bytes_open * open_entry_bytes< CO >() ) ,
         tag + ": A*, the OPEN of the indices, the same counts" );

  check_node_key( d , z , inst[ id - 1 ].cost , tag + ", HDA*-Z" );
  check_node_key( d , az , inst[ id - 1 ].cost , tag + ", HDA*-AZ" );
  }

 // A* with reopenings, on the farthest states of the 8-puzzle
 const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
 int far = 0;
 for( const auto & [ x , c ] : dist )
  far = std::max( far , c );
 int k = 0;
 for( const auto & [ x , c ] : dist ) {
  if( ( c != far ) || ( k++ == 2 ) )
   continue;
  using H = HalfManhattan< EightPuzzle >;
  const EightPuzzle e( EightPuzzle::unpack( x ) );
  const H hm{ e };
  const auto hi = AStar< H >( hm ).solve();
  const auto hb = AStar< H , BucketOpenList< search_node_t< H > > >( hm )
                  .solve();
  check( ( hi.cost == c ) && ( hi.cost == hb.cost ) &&
         ( hi.stats.reexpanded > 0 ) &&
         ( hi.stats.expanded == hb.stats.expanded ) &&
         ( hi.stats.reexpanded == hb.stats.reexpanded ) &&
         ( hi.stats.generated == hb.stats.generated ) &&
         ( hi.stats.duplicates == hb.stats.duplicates ) &&
         ( hi.stats.stored == hb.stats.stored ) ,
         "8-puzzle at " + std::to_string( c ) + ": A* with " +
         std::to_string( hi.stats.reexpanded ) + " reopenings, the same "
         "counts with the indices in OPEN" );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// both OPEN lists against an ordered set on random pushes and pops: the
// least f moving back below the f of the last pop, as in a worker of HDA*,
// and the values of g below and above D = 256, the bound between the dense
// lists and the sparse runs of a layer of the bucket queue

template< class Open >
static void check_open( const std::string & name )
{
 using N = Node< unsigned int , int >;
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed )
  for( int top_g : { 200 , 2000 } ) {
   std::mt19937_64 rng( seed );
   std::deque< N > nodes;
   Open open;
   std::multiset< std::pair< int , int > > ref;  // ( f , - g )
   bool ok = true;
   int last_f = 0;
   for( int i = 0 ; ( i < 20000 ) && ok ; ++i ) {
    if( ( rng() % 3 != 0 ) || ref.empty() ) {
     // a g up to top_g, grown along the run, and an f near the last pop
     const int g = static_cast< int >( rng() % ( 1 + ( top_g * i ) / 20000 ) );
     const int f = std::max( g , last_f - 20 +
                                 static_cast< int >( rng() % 60 ) );
     nodes.push_back( N{ 0u , g , f - g , nullptr , false , false } );
     open.push( &nodes.back() , g );
     ref.emplace( f , -g );
     }
    else {
     const auto e = open.pop();
     const auto it = ref.begin();
     ok = ( e.g == -it->second ) && ( e.g + e.node->h == it->first );
     last_f = it->first;
     ref.erase( it );
     }
    ok = ok && ( open.size() == ref.size() );
    }
   for( ; ok && ! ref.empty() ; ref.erase( ref.begin() ) ) {
    const auto e = open.pop();
    ok = ( e.g == -ref.begin()->second ) &&
         ( e.g + e.node->h == ref.begin()->first );
    }
   check( ok && open.empty() , name + ", seed " + std::to_string( seed ) +
                               ", g up to " + std::to_string( top_g ) );
   }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// OffsetOpenList against the bucket queue that it wraps, on the same pushes
// and pops: the same f and g in the same order, with keys far from 0 that
// fall below the first one of a filling, so that the offset moves down, and
// with the list emptied now and then; with the structures of ADS, whose
// bucket queue is LIFO among the entries of equal f and g, the same nodes,
// the ties included (a heap breaks them in its own order when the offset
// moves and the entries are pushed again)

static void check_offset_order( void )
{
 using N = Node< unsigned int , int >;
 #ifdef PBEFS_STRUCTURES_ADS
  constexpr bool same_ties = true;
 #else
  constexpr bool same_ties = false;
 #endif
 const auto same = []( const OpenEntry< N > & a , const OpenEntry< N > & b ) {
  return( ( a.g == b.g ) && ( a.node->h == b.node->h ) &&
          ( ! same_ties || ( a.node == b.node ) ) );
  };
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  std::mt19937_64 rng( seed );
  std::deque< N > nodes;
  BucketOpenList< N > plain;
  OffsetOpenList< BucketOpenList< N > > shifted;
  bool ok = true;
  int base = 100000;
  for( int i = 0 ; ( i < 20000 ) && ok ; ++i ) {
   if( ( rng() % 3 != 0 ) || plain.empty() ) {
    if( rng() % 500 == 0 )
     base -= static_cast< int >( rng() % 3000 );   // a band far below
    const int g = static_cast< int >( rng() % 300 );
    const int f = base + static_cast< int >( rng() % 40 );
    nodes.push_back( N{ 0u , g , f - g , nullptr , false , false } );
    plain.push( &nodes.back() , g );
    shifted.push( &nodes.back() , g );
    }
   else {
    ok = plain.top_f() == shifted.top_f();
    const auto a = plain.pop() , b = shifted.pop();
    ok = ok && same( a , b );
    }
   ok = ok && ( plain.size() == shifted.size() );
   }
  while( ok && ! plain.empty() )
   ok = same( plain.pop() , shifted.pop() );
  check( ok && shifted.empty() , "the buckets with an offset pop as the "
                                 "plain ones, seed " +
                                 std::to_string( seed ) );
  }
 }

void test_open( void )
{
 using N = Node< unsigned int , int >;
 check_open< HeapOpenList< N > >( "the heap against an ordered set" );
 check_open< BucketOpenList< N > >( "the buckets against an ordered set" );
 check_open< OffsetOpenList< BucketOpenList< N > > >(
  "the buckets with an offset against an ordered set" );
 check_offset_order();

 // the packed key: g and h not negative and g + h below 2^32, checked
 // with the contracts of ADS
 check( packed_fg( 3 , 4 ) < packed_fg( 2 , 6 ) , "the packed key by f" );
 if constexpr( ADS_CONTRACTS >= 1 ) {
  int refused = 0;
  const auto refuses = [ & ]( long long g , long long h ) {
   try {
    static_cast< void >( packed_fg( g , h ) );
    }
   catch( const ADS::contract_violation & ) {
    ++refused;
    }
   };
  refuses( 1 , -1 );
  refuses( -1 , 2 );
  refuses( 1 , ( 1LL << 32 ) - 1 );
  refuses( 1LL << 33 , 0 );
  check( refused == 4 , "the packed key refuses what does not fit" );
  }

 // real keys: 0.2 + 0.1 and 0.0 + 0.3 differ in the last bit, which the
 // exact heap follows and the rounded one takes for a tie, won by the
 // larger g
 using R = Node< unsigned int , double >;
 using Q = QuantizedOpenList< HeapOpenList< R > >;
 R a{ 1u , 0.2 , 0.1 , nullptr , false , false };
 R b{ 2u , 0.0 , 0.3 , nullptr , false , false };
 HeapOpenList< R > exact;
 Q rounded;
 for( R * n : { & a , & b } ) {
  exact.push( n );
  rounded.push( n );
  }
 check( ( a.f() != b.f() ) && ( exact.pop().node == & b ) &&
        ( rounded.pop().node == & a ) &&
        ( open_key< Q >( a.f() ) == open_key< Q >( b.f() ) ) &&
        ( open_key< HeapOpenList< R > >( a.f() ) == a.f() ) ,
        "the rounded keys break the ties of f up to the rounding by g" );

 // f = i + j sqrt( 2 ) summed in two orders, against an ordered set of
 // ( q( f ) , - g )
 std::mt19937_64 rng( 7 );
 std::deque< R > nodes;
 Q open;
 std::multiset< std::pair< double , double > > ref;
 bool ok = true;
 for( int k = 0 ; ( k < 20000 ) && ok ; ++k )
  if( ( rng() % 3 != 0 ) || ref.empty() ) {
   const int i = int( rng() % 40 ) , j = int( rng() % 40 ) ,
             m = int( rng() % ( i + 1 ) );
   double g = 0 , h = 0;
   for( int t = 0 ; t < m ; ++t )
    g += 1.0;
   for( int t = 0 ; t < j ; ++t )
    ( rng() % 2 ? g : h ) += grid_sqrt2;
   for( int t = m ; t < i ; ++t )
    h += 1.0;
   nodes.push_back( R{ 0u , g , h , nullptr , false , false } );
   open.push( & nodes.back() , g );
   ref.emplace( Q::key( g + h ) , - g );
   }
  else {
   const auto e = open.pop();
   ok = ( e.g == - ref.begin()->second ) &&
        ( Q::key( e.g + e.node->h ) == ref.begin()->first );
   ref.erase( ref.begin() );
   }
 check( ok , "the rounded heap against an ordered set" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// A* on random grids against Dijkstra, with 4 and 8 moves, on maps of unit
// costs and of costs 1 to 5

void test_grid( void )
{
 std::size_t rounded = 0 , exact = 0;  // the expansions on grids of 8
 for( std::uint64_t seed = 1 ; seed <= 6 ; ++seed ) {
  const auto m = GridMap::random( 300 , 200 , 0.25 , seed );
  const Grid< 4 > g4( m , 0 , 199 , 299 , 199 );
  const auto ref4 = astar( Blind< Grid< 4 > >{ g4 } );
  if( ref4.solved() )
   check_solution( g4 , astar( g4 ) , ref4.cost ,
                   "grid 4, seed " + std::to_string( seed ) );
  else
   check( ! astar( g4 ).solved() , "grid 4 unsolvable, seed " +
                                    std::to_string( seed ) );
  const Grid< 8 > g8( m , 0 , 199 , 299 , 199 );
  const auto ref8 = astar( Blind< Grid< 8 > >{ g8 } );
  if( ref8.solved() ) {
   const std::string t = ", seed " + std::to_string( seed );
   const auto q8 = astar( g8 );
   check_solution( g8 , q8 , ref8.cost , "grid 8" + t );
   const auto e8 = astar( g8 , OpenKind::heap );
   check_solution( g8 , e8 , ref8.cost , "grid 8, exact keys" + t );
   SearchOptions go;
   go.goal_at_generation = true;
   const auto n8 = astar( g8 , OpenKind::automatic , go );
   check_solution( g8 , n8 , ref8.cost , "grid 8, goal at generation" + t );
   check( n8.stats.expanded < q8.stats.expanded ,
          "grid 8, the goal at generation expands fewer" + t );
   rounded += q8.stats.expanded;
   exact += e8.stats.expanded;
   }
  }
 // on one grid either order of the last layer may expand fewer, not in all
 check( rounded <= exact , "grid 8, the rounded keys expand in all no "
                           "more than the exact ones" );

 // the weighted map of the old FindPath example: costs 1 to 5, 9 = wall
 GridMap w( 20 , 20 );
 for( int y = 0 ; y < 20 ; ++y )
  for( int x = 0 ; x < 20 ; ++x )
   w.set_cost( x , y , 1 + ( 7 * x + 3 * y ) % 5 );
 for( int y = 2 ; y < 18 ; ++y )
  w.set_cost( 10 , y , 0 );
 const Grid< 4 > gw( w , 3 , 6 , 17 , 15 );
 check_solution( gw , astar( gw ) , astar( Blind< Grid< 4 > >{ gw } ).cost ,
                 "weighted grid 4" );
 const double dw4 = grid_dijkstra( w , 4 , 3 , 6 , 17 , 15 );
 check_solution( gw , astar( gw ) , int( std::lround( dw4 ) ) ,
                 "weighted grid 4 against Dijkstra on the map" );
 const Grid< 8 > gw8( w , 3 , 6 , 17 , 15 );
 const double dw8 = grid_dijkstra( w , 8 , 3 , 6 , 17 , 15 );
 check_solution( gw8 , astar( gw8 ) , dw8 ,
                 "weighted grid 8 against Dijkstra on the map" );

 // random maps of costs 1 to 5, whose moves cost differently both ways
 for( std::uint64_t seed = 1 ; seed <= 4 ; ++seed ) {
  const auto mc = GridMap::random( 120 , 80 , 0.25 , seed , 5 );
  const std::string t = ", costs 1 to 5, seed " + std::to_string( seed );
  const double r4 = grid_dijkstra( mc , 4 , 0 , 79 , 119 , 79 );
  const Grid< 4 > c4( mc , 0 , 79 , 119 , 79 );
  if( r4 >= 0 )
   check_solution( c4 , astar( c4 ) , int( std::lround( r4 ) ) ,
                   "grid 4" + t );
  else
   check( ! astar( c4 ).solved() , "grid 4 unsolvable" + t );
  const double r8 = grid_dijkstra( mc , 8 , 0 , 79 , 119 , 79 );
  const Grid< 8 > c8( mc , 0 , 79 , 119 , 79 );
  if( r8 >= 0 )
   check_solution( c8 , astar( c8 ) , r8 , "grid 8" + t );
  else
   check( ! astar( c8 ).solved() , "grid 8 unsolvable" + t );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// A* on the map of Romania

void test_graph( void )
{
 auto g = romania( Arad );
 const auto s = astar( g );
 check_solution( g , s , 418 , "Romania, Arad to Bucharest" );
 check( ( s.path.size() == 5 ) && ( s.path[ 1 ] == Sibiu ) &&
        ( s.path[ 2 ] == RimnicuVilcea ) && ( s.path[ 3 ] == Pitesti ) ,
        "Romania, through Sibiu, Rimnicu Vilcea and Pitesti" );
 for( int c = 0 ; c < n_cities ; ++c ) {
  auto gc = romania( City( c ) );
  check_solution( gc , astar( gc ) , romania_distance( City( c ) ) ,
                  "Romania, city " + std::to_string( c ) );
  }

 // the hypotheses on h: never negative, and a dead end of integer costs
 // generated but not stored, whose key g + h would overflow
 ExplicitGraph< int > neg( 2 , 0 , 1 );
 neg.add_edge( 0 , 1 , 1 );
 bool refused = false;
 try {
  neg.set_heuristic( 0 , -1 );
  }
 catch( const std::invalid_argument & ) {
  refused = true;
  }
 struct Negative : ExplicitGraph< int > {
  using ExplicitGraph< int >::ExplicitGraph;
  [[nodiscard]] int heuristic( std::uint32_t ) const noexcept {
   return( -1 );
   }
  };
 Negative nh( 2 , 0 , 1 );
 nh.add_edge( 0 , 1 , 1 );
 bool root = false;
 try {
  static_cast< void >( astar( nh ) );
  }
 catch( const std::invalid_argument & ) {
  root = true;
  }
 ExplicitGraph< int > dead( 3 , 0 , 2 );        // s 0, x 1, t 2
 dead.add_edge( 0 , 1 , 1 , true );
 dead.add_edge( 0 , 2 , 5 , true );
 dead.set_heuristic( 1 , infinite_cost< int >() );
 const auto d = astar( dead );
 check( refused && root && d.solved() && ( d.cost == 5 ) &&
        ( d.stats.stored == 2 ) , "A* refuses a negative heuristic, and "
        "does not store a dead end of integer costs" );
 // IDA* cuts the dead end for good, and DDD-A* does not write it (its
 // g + h overflowed into a key below the parent's, an inconsistency)
 const auto di = idastar( dead );
 bool written = false;
 try {
  ADS::TempDirectory dir;
  DDDOptions x;
  x.directory = dir.path();
  const auto dd = ddd_astar( dead , SearchOptions{} , x );
  written = dd.solved() && ( dd.cost == 5 );
  }
 catch( const std::logic_error & ) {
  written = false;
  }
 const auto df = fringe_search( dead );
 check( di.solved() && ( di.cost == 5 ) && ( di.stats.expanded == 2 ) &&
        written && df.solved() && ( df.cost == 5 ) &&
        ( df.stats.expanded == 1 ) ,
        "IDA*, DDD-A* and the fringe search skip a dead end of integer "
        "costs" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the node limit and the unsolvable instances

void test_limits( const std::string & data )
{
 const auto inst = korf( data );
 const FifteenPuzzle d( inst[ 0 ].board );
 SearchOptions o;
 o.node_limit = 10000;
 const auto s = astar( d , OpenKind::automatic , o );
 check( ( s.status == Status::node_limit ) && ( s.stats.stored >= 10000 ) &&
        s.path.empty() , "A* stops at the node limit" );

 GridMap m( 50 , 50 );
 for( int y = 0 ; y < 50 ; ++y )
  m.set_cost( 25 , y , 0 );
 const Grid< 4 > g( m , 0 , 0 , 49 , 49 );
 const auto u = astar( g );
 check( ( u.status == Status::unsolvable ) && ( u.stats.expanded == 25 * 50 ) ,
        "A* proves the wall unsolvable after the 1250 cells it reaches" );

 ParallelOptions po;
 po.threads = 4;
 const StateHashDistribution< Grid< 4 > > hd( g );
 const auto hu = HDAStar< Grid< 4 > , decltype( hd ) >( g , hd , po ).solve();
 check( hu.status == Status::unsolvable , "HDA* proves the wall unsolvable" );
 const auto su = SPAStar< Grid< 4 > >( g , po ).solve();
 check( su.status == Status::unsolvable , "SPA* proves the wall unsolvable" );
 const auto mu = MQAStar< Grid< 4 > >( g , po ).solve();
 check( mu.status == Status::unsolvable ,
        "MultiQueue A* proves the wall unsolvable" );

 po.node_limit = 5000;
 const ZobristDistribution< FifteenPuzzle > z( d );
 const auto hl = HDAStar< FifteenPuzzle , decltype( z ) >( d , z , po )
                  .solve();
 check( hl.status == Status::node_limit , "HDA* stops at the node limit" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// IDA* against the exact distances of the 8-puzzle, the optima of Korf on
// the 15-puzzle, A* on the grids and the map of Romania (where the parent
// is pruned by its state, with no operator), and the node limit

void test_idastar( const std::string & data )
{
 const EightPuzzle any( EightPuzzle::korf_goal() );
 const auto dist = eight_distances( any );
 std::size_t k = 0;
 int wrong = 0;
 for( const auto & [ s , dst ] : dist ) {
  if( ( k++ % 1814 ) != 0 )                    // 100 states, spread out
   continue;
  const EightPuzzle d( EightPuzzle::unpack( s ) );
  const auto r = idastar( d );
  if( ! ( r.solved() && ( r.cost == dst ) ) ) {
   ++wrong;
   check_solution( d , r , dst , "IDA* 8-puzzle" );
   }
  }
 check( wrong == 0 , "IDA* on 100 states of the 8-puzzle" );

 const auto inst = korf( data );
 for( int id : { easy_korf[ 0 ] , easy_korf[ 1 ] , easy_korf[ 2 ] } ) {
  const auto & ki = inst[ id - 1 ];
  const FifteenPuzzle d( ki.board );
  const auto r = idastar( d );
  check_solution( d , r , ki.cost , "IDA*, Korf #" + std::to_string( id ) );
  check( r.stats.stored == std::uint64_t( ki.cost ) + 1 , "IDA* holds only "
         "the path, Korf #" + std::to_string( id ) );
  }

 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const auto m = GridMap::random( 7 , 5 , 0.2 , seed , 3 );
  const Grid< 4 > g4( m , 0 , 4 , 6 , 4 );
  const auto a4 = astar( g4 );
  if( a4.solved() )
   check_solution( g4 , idastar( g4 ) , a4.cost , "IDA* grid 4, seed " +
                   std::to_string( seed ) );
  const Grid< 8 > g8( m , 0 , 4 , 6 , 4 );
  const auto a8 = astar( g8 );
  if( a8.solved() ) {
   check_solution( g8 , idastar( g8 ) , a8.cost , "IDA* grid 8, seed " +
                   std::to_string( seed ) );
   // IDA*-CR: optimal with the iteration of the goal completed, and within
   // the bound of Deepening.h without
   IDAOptions cr;
   cr.growth = 2;
   check_solution( g8 , idastar( g8 , cr ) , a8.cost ,
                   "IDA*-CR grid 8, seed " + std::to_string( seed ) );
   cr.optimal = false;
   const auto f = idastar( g8 , cr );
   check_solution( g8 , f , f.cost , "IDA*-CR first path, grid 8, seed " +
                   std::to_string( seed ) );
   check( f.cost >= a8.cost , "IDA*-CR first path not below the optimum" );
   }
  }

 // IDA*-CR on the 15-puzzle, optimal
 for( int id : { easy_korf[ 0 ] , easy_korf[ 5 ] } ) {
  const auto & ki = inst[ id - 1 ];
  const FifteenPuzzle d( ki.board );
  IDAOptions cr;
  cr.growth = 2;
  check_solution( d , idastar( d , cr ) , ki.cost ,
                  "IDA*-CR, Korf #" + std::to_string( id ) );
  }

 auto g = romania( Arad );
 check_solution( g , idastar( g ) , 418 , "IDA* Romania, Arad to Bucharest" );
 const auto at_goal = idastar( EightPuzzle( EightPuzzle::korf_goal() ) );
 check( at_goal.solved() && ( at_goal.cost == 0 ) &&
        ( at_goal.stats.stored == 1 ) , "IDA* from a goal holds the root" );

 ExplicitGraph< int > dag( 4 , 0 , 3 );         // the target not reachable
 dag.add_edge( 0 , 1 , 1 , true );
 dag.add_edge( 1 , 2 , 1 , true );
 dag.add_edge( 0 , 2 , 1 , true );
 check( idastar( dag ).status == Status::unsolvable ,
        "IDA* proves an acyclic graph unsolvable" );

 // BPMX on a directed graph: s0 -> a (1), a -> t (10), a -> x (1), x a
 // dead end of h 100, s0 -> b (1), b -> t (50), h( a ) = 10, h( b ) = 50,
 // h( s0 ) = 11, C* = 11; the lift of a to 99 would cut it at every bound
 // below 100 and return the path through b, of cost 51. The search refuses
 // bpmx there, and keeps it on the same graph with edges (and h( x ) = 0)
 const auto bpmx_graph = []( bool directed ) {
  ExplicitGraph< int > g( 6 , 0 , 3 );         // s0 0, a 1, b 2, t 3, x 4
  g.add_edge( 0 , 1 , 1 , directed );
  g.add_edge( 1 , 3 , 10 , directed );
  g.add_edge( 1 , 4 , 1 , directed );
  g.add_edge( 0 , 2 , 1 , directed );
  g.add_edge( 2 , 3 , 50 , directed );
  g.set_heuristic( 0 , 11 );
  g.set_heuristic( 1 , 10 );
  g.set_heuristic( 2 , 50 );
  g.set_heuristic( 4 , directed ? 100 : 0 );   // admissible in both
  return( g );
  };
 IDAOptions lift;
 lift.bpmx = true;
 const auto arcs = bpmx_graph( true );
 bool refused = false;
 try {
  static_cast< void >( idastar( arcs , lift ) );
  }
 catch( const std::invalid_argument & ) {
  refused = true;
  }
 const auto edges = bpmx_graph( false );
 check( refused && ( idastar( arcs ).cost == 11 ) &&
        ( idastar( edges , lift ).cost == 11 ) ,
        "IDA* refuses BPMX on a directed graph, where it would return 51 "
        "for C* = 11" );

 SearchOptions o;
 o.node_limit = 1000;
 const FifteenPuzzle d( inst[ 0 ].board );
 const auto l = idastar( d , o );
 check( ( l.status == Status::node_limit ) && ( l.stats.expanded == 1000 ) &&
        l.path.empty() , "IDA* stops at the expansion limit" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the 24-puzzle: the integer of 128 bits, the packed board, A* and IDA*
// with the Manhattan distance and with a pattern database, the parallel
// searches, and the 50 instances of the data

void test_tiles24( const std::string & data )
{
 const Word128 one( 1 );
 const Word128 w = one << 70;
 check( ( w.lo == 0 ) && ( w.hi == 64 ) && ( ( w >> 70 ) == one ) &&
        ( countr_zero( w ) == 70 ) && ( countr_zero( Word128() ) == 128 ) &&
        ( ( Word128( ~std::uint64_t( 0 ) ) << 4 ).hi == 15 ) &&
        ( ( Word128( 0 , 1 ) >> 1 ).lo == ( std::uint64_t( 1 ) << 63 ) ) &&
        ( ( ~Word128() & w ) == w ) , "the shifts and the bits of Word128" );

 using D = TwentyFourPuzzle;
 static_assert( std::is_same_v< D::state_type , Word128 > &&
                std::is_trivially_copyable_v< Word128 > &&
                ! PerfectHashDomain< D > && PerfectHashDomain< FifteenPuzzle >
                && OperatorDomain< D > && FeatureDomain< D > );
 bool cells = true;
 for( int c = 0 ; c < D::cells ; ++c ) {
  auto b = D::korf_goal();
  std::swap( b[ 0 ] , b[ c ] );
  const auto s = D::pack( b );
  cells = cells && ( D::blank( s ) == c ) && ( D::unpack( s ) == b );
  for( int i = 0 ; i < D::cells ; ++i )
   cells = cells && ( D::tile( s , i ) == b[ i ] );
  }
 check( cells , "the blank and the tiles of every cell of the 24-puzzle" );

 PDBOptions po;
 Partition triples;
 for( int t = 1 ; t < D::cells ; t += 3 )
  triples.push_back( { t , t + 1 , t + 2 } );
 const AdditivePDB< 5 , 5 , NibbleEntries > pdb( triples , D::korf_goal() ,
                                                 po );
 for( std::uint64_t seed = 1 ; seed <= 4 ; ++seed ) {
  const auto b = random_walk< D >( 40 , seed );
  const D d( b );
  const std::string tag = ", walk " + std::to_string( seed );
  const auto a = astar( d );
  check( a.solved() , "A* on the 24-puzzle" + tag );
  check_solution( d , a , a.cost , "A* on the 24-puzzle" + tag );
  check_solution( d , idastar( d ) , a.cost , "IDA* on the 24-puzzle" + tag );
  const SlidingTilePDB< 5 , 5 , NibbleEntries > dp( b , pdb );
  check( dp.heuristic( dp.initial_state() ) >= d.heuristic(
          d.initial_state() ) , "the 3-tile patterns dominate Manhattan" +
         tag );
  check_solution( dp , idastar( dp ) , a.cost , "IDA* with the 3-tile "
                  "patterns" + tag );
  ParallelOptions o;
  o.threads = 3;
  const ZobristDistribution< D > z( d );
  check_solution( d , HDAStar< D , decltype( z ) >( d , z , o ).solve() ,
                  a.cost , "HDA*[Z] on the 24-puzzle" + tag );
  check_solution( d , SPAStar< D >( d , o ).solve() , a.cost ,
                  "SPA* on the 24-puzzle" + tag );
  }

 std::ifstream in( data + "/24-puzzle/instances50.txt" );
 std::string line;
 int n = 0 , bad = 0;
 while( std::getline( in , line ) ) {
  if( line.empty() || ( line[ 0 ] == '#' ) )
   continue;
  try {
   const D d( D::parse( line ) );
   if( d.heuristic( d.initial_state() ) <= 0 )
    ++bad;
   }
  catch( std::invalid_argument & ) {
   ++bad;
   }
  ++n;
  }
 check( ( n == 50 ) && ( bad == 0 ) , "the 50 instances of the 24-puzzle "
        "are boards from which the goal is reachable" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// A* with delayed duplicate detection on the disk against the exact
// distances of the 8-puzzle (with one file per bucket, a prime number of
// them and the default), A* on the 15-puzzle, the grids and Romania; the
// directory of its files removed at the end, the unsolvable wall, the node
// limit, and the errors of an inconsistent heuristic and of no partition

void test_ddd( const std::string & data )
{
 ADS::TempDirectory dir;                       // where the runs go
 DDDOptions o;
 o.directory = dir.path();

 const EightPuzzle any( EightPuzzle::korf_goal() );
 const auto dist = eight_distances( any );
 for( std::size_t parts :
      { std::size_t( 1 ) , std::size_t( 7 ) , std::size_t( 64 ) } ) {
  o.partitions = parts;
  std::size_t k = 0;
  int wrong = 0;
  for( const auto & [ s , dst ] : dist ) {
   if( ( k++ % 3628 ) != 0 )                   // 50 states, spread out
    continue;
   const EightPuzzle d( EightPuzzle::unpack( s ) );
   const auto r = ddd_astar( d , {} , o );
   if( ! ( r.solved() && ( r.cost == dst ) ) ) {
    ++wrong;
    check_solution( d , r , dst , "DDD-A* 8-puzzle" );
    }
   }
  check( wrong == 0 , "DDD-A* on 50 states of the 8-puzzle, " +
                       std::to_string( parts ) + " partitions" );
  }
 check( std::filesystem::is_empty( dir.path() ) ,
        "DDD-A* removes the directory of its files" );

 o.partitions = 16;
 o.buffer_bytes = 4096;                        // some records per write
 const auto inst = korf( data );
 {
  const int id = easy_korf[ 0 ];               // 2 * 10^5 expansions
  const auto & ki = inst[ id - 1 ];
  const FifteenPuzzle d( ki.board );
  const auto r = ddd_astar( d , {} , o );
  check_solution( d , r , ki.cost , "DDD-A*, Korf #" + std::to_string( id ) );
  check( r.stats.expanded <= r.stats.stored , "DDD-A* expands a state at"
                                             " most once, Korf #" +
                                               std::to_string( id ) );
  }

 o = DDDOptions{};
 o.directory = dir.path();
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const auto m = GridMap::random( 7 , 5 , 0.2 , seed , 3 );
  const Grid< 4 > g4( m , 0 , 4 , 6 , 4 );
  const auto a4 = astar( g4 );
  const auto r4 = ddd_astar( g4 , {} , o );
  if( a4.solved() )
   check_solution( g4 , r4 , a4.cost ,
                   "DDD-A* grid 4, seed " + std::to_string( seed ) );
  else
   check( r4.status == Status::unsolvable ,
          "DDD-A* unsolvable grid, seed " + std::to_string( seed ) );
  }
 auto g = romania( Arad );
 check_solution( g , ddd_astar( g , {} , o ) , 418 ,
                 "DDD-A* Romania, Arad to Bucharest" );

 GridMap w( 50 , 50 );
 for( int y = 0 ; y < 50 ; ++y )
  w.set_cost( 25 , y , 0 );
 const Grid< 4 > wall( w , 0 , 0 , 49 , 49 );
 const auto u = ddd_astar( wall , {} , o );
 check( ( u.status == Status::unsolvable ) &&
          ( u.stats.expanded == 25 * 50 ) && ( u.stats.stored == 25 * 50 ) ,
        "DDD-A* proves the wall unsolvable"
        " after the 1250 cells it reaches" );
 check( u.stats.generated + 1 == u.stats.stored + u.stats.duplicates ,
        "DDD-A* stores each record of the wall once or drops it as a copy" );

 SearchOptions lim;
 lim.node_limit = 10000;
 const FifteenPuzzle hard( inst[ 0 ].board );
 const auto l = ddd_astar( hard , lim , o );
 check( ( l.status == Status::node_limit ) && ( l.stats.stored >= 10000 ) &&
          l.path.empty() ,
        "DDD-A* stops at the node limit" );

 ExplicitGraph< int > bad( 5 , 0 , 4 );         // that of test_reopen
 bad.add_edge( 0 , 1 , 1 , true );
 bad.add_edge( 1 , 2 , 1 , true );
 bad.add_edge( 0 , 2 , 3 , true );
 bad.add_edge( 2 , 3 , 1 , true );
 bad.add_edge( 3 , 4 , 1 , true );
 const int h[ 5 ] = { 0 , 3 , 0 , 1 , 0 };
 for( std::uint32_t v = 0 ; v < 5 ; ++v )
  bad.set_heuristic( v , h[ v ] );
 bool threw = false;
 try {
  ( void ) ddd_astar( bad , {} , o );
  }
 catch( const std::logic_error & ) {
  threw = true;
  }
 check( threw , "DDD-A* refuses an inconsistent heuristic" );
 threw = false;
 try {
  DDDOptions none = o;
  none.partitions = 0;
  ( void ) ddd_astar( g , {} , none );
  }
 catch( const std::invalid_argument & ) {
  threw = true;
  }
 check( threw , "DDD-A* refuses no partition" );
 check( std::filesystem::is_empty( dir.path() ) ,
        "DDD-A* leaves no file, also when it stops or throws" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// n flags, all false at the start and all true in the goal, the operator i
// setting the flag i at cost 1; the pruning applies in a state only the
// operator of its first false flag, a strong stubborn set (it achieves a
// false fact of the goal, and no other operator interferes with it), so
// that the 2^n states become the n + 1 of one order; the operators are
// 16-bit indices without codes, and the pruning takes them from the
// applicable ones that the search generates

namespace {

 struct Flags;

 // the pruning of Flags: the operator of the first false flag
 struct FirstFalseFlag {
  PruningSwitchOff switch_off;
  FirstFalseFlag( bool on , double min_pruned , std::uint64_t after ,
                  bool strict = false )
   : switch_off( on , min_pruned , after , strict ) {}
  bool select( const Flags & d , const std::uint32_t & s ,
               const ApplicableOperators< Flags > & app ,
               std::vector< std::uint16_t > & out ) const;
  PruningStats stats( void ) const { return( switch_off.stats() ); }
  };

 struct Flags {
  using state_type = std::uint32_t;
  using cost_type = int;
  using operator_type = std::uint16_t;
  unsigned n = 0;
  std::shared_ptr< const FirstFalseFlag > p;     // nullptr: no pruning
  std::shared_ptr< std::atomic< std::uint64_t > > calls =
   std::make_shared< std::atomic< std::uint64_t > >( 0 );
  state_type initial_state( void ) const { return( 0 ); }
  bool is_goal( state_type s ) const { return( s == ( 1u << n ) - 1 ); }
  int heuristic( state_type ) const { return( 0 ); }
  std::uint64_t hash( state_type s ) const { return( ADS::splitmix64( s ) ); }
  template< class F >
  void for_each_successor( state_type s , int , F && f ) const {
   for( unsigned i = 0 ; i < n ; ++i )
    if( ! ( s & ( 1u << i ) ) )
     f( s | ( 1u << i ) , 1 , 0 );
   }
  const FirstFalseFlag * pruning( void ) const { return( p.get() ); }
  void applicable_operators( state_type s ,
                             std::vector< operator_type > & ops ) const {
   ++*calls;
   for( unsigned i = 0 ; i < n ; ++i )
    if( ! ( s & ( 1u << i ) ) )
     ops.push_back( operator_type( i ) );
   }
  template< class F >
  void for_each_successor_of( state_type s ,
                              std::span< const operator_type > ops ,
                              F && f ) const {
   for( const operator_type i : ops )
    f( s | ( 1u << i ) , 1 );
   }
  };

 bool FirstFalseFlag::select( const Flags & d , const std::uint32_t & s ,
                              const ApplicableOperators< Flags > & app ,
                              std::vector< std::uint16_t > & out ) const {
  out.clear();
  if( switch_off.off() || d.is_goal( s ) )
   return( false );
  const auto a = app.get();                 // the first is the first flag
  out.push_back( a.front() );
  if( switch_off.counting() )
   switch_off.record( a.size() , 1 );
  return( true );
  }

 }  // end( namespace )

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the successor pruning on Flags: the optimal cost with A*, IDA* and HDA*,
// n expansions instead of 2^n - 1, the switch-off, and the domains of the
// library that model the concept

void test_pruning_search( void )
{
 static_assert( PruningDomain< Flags > );
 static_assert( ! PruningDomain< FifteenPuzzle > );
 static_assert( PruningDomain< Planning< 4 > > );
 static_assert( PruningDomain< Planning< 1 > > );
 static_assert( SuccessorPruning< PlanningBase::StubbornSets , Planning<> > );

 const unsigned n = 10;
 Flags all;
 all.n = n;
 const auto r = astar( all );
 check( r.solved() && ( r.cost == int( n ) ) &&
        ( r.stats.expanded + 1 >= ( 1u << n ) - 1 ) ,
        "A* without the pruning expands the states of cost below n (" +
        std::to_string( r.stats.expanded ) + ")" );

 Flags one = all;
 one.p = std::make_shared< const FirstFalseFlag >( false , 0.2 , 1000 );
 const auto z = astar( one );
 check( z.solved() && ( z.cost == int( n ) ) &&
        ( z.stats.expanded <= n + 1 ) &&
        ( one.pruning()->stats().states == 0 ) &&
        ( *one.calls <= z.stats.expanded + 1 ) ,
        "A* with the pruning expands one order, generating the applicable "
        "operators once per expansion (" +
        std::to_string( z.stats.expanded ) + ")" );
 const auto zi = idastar( one );
 check( zi.solved() && ( zi.cost == int( n ) ) &&
        ( zi.stats.expanded <= std::uint64_t( n + 1 ) * ( n + 1 ) ) ,
        "IDA* with the pruning (" + std::to_string( zi.stats.expanded ) +
        ")" );
 ParallelOptions po;
 po.threads = 2;
 const StateHashDistribution< Flags > hd( one );
 const auto zh = HDAStar< Flags , decltype( hd ) >( one , hd , po ).solve();
 check( zh.solved() && ( zh.cost == int( n ) ) &&
        ( zh.stats.expanded < r.stats.expanded ) ,
        "HDA* with the pruning (" + std::to_string( zh.stats.expanded ) +
        ")" );

 // the switch-off: a pruning ratio of 1 gives up after 3 states, and the
 // search goes on without the pruning
 Flags off = all;
 off.p = std::make_shared< const FirstFalseFlag >( true , 1 , 3 );
 const auto zo = astar( off );
 const PruningStats s = off.pruning()->stats();
 check( zo.solved() && ( zo.cost == int( n ) ) && s.off &&
        ( s.states == 3 ) && ( s.kept == 3 ) &&
        ( s.applicable == n + ( n - 1 ) + ( n - 2 ) ) &&
        ( zo.stats.expanded > n + 1 ) , "the switch-off of the pruning (" +
        std::to_string( zo.stats.expanded ) + " expansions)" );
 bool thrown = false;
 try {
  const PruningSwitchOff bad( true , 1.5 , 10 );
  }
 catch( const std::invalid_argument & ) { thrown = true; }
 check( thrown , "the switch-off wants a fraction in [ 0 , 1 ]" );

 // a state with no applicable operator is not recorded, and the strict
 // switch-off keeps a pruning that prunes exactly min_pruned
 for( const bool strict : { false , true } ) {
  const PruningSwitchOff w( true , 0.75 , 2 , strict );
  w.record( 0 , 0 );
  w.record( 4 , 1 );
  w.record( 0 , 0 );
  const bool undecided = w.counting() && ( w.stats().states == 1 );
  w.record( 4 , 1 );
  const PruningStats ws = w.stats();
  check( undecided && ! w.counting() && ( ws.states == 2 ) &&
         ( ws.applicable == 8 ) && ( ws.kept == 2 ) && ( ws.off != strict ) ,
         std::string( "the switch-off on a pruned share equal to "
                      "min_pruned, " ) + ( strict ? "strict" : "not "
                                                    "strict" ) );
  }
 Flags eight = all;
 eight.n = 8;                               // 7 of 8 pruned at the start
 for( const bool strict : { false , true } ) {
  eight.p = std::make_shared< const FirstFalseFlag >( true , 0.875 , 1 ,
                                                      strict );
  const auto ze = astar( eight );
  check( ze.solved() && ( ze.cost == 8 ) &&
         ( eight.pruning()->stats().off != strict ) &&
         ( ( ze.stats.expanded <= 9 ) == strict ) ,
         std::string( "A* with the switch-off at 7 / 8, " ) +
         ( strict ? "strict" : "not strict" ) + " (" +
         std::to_string( ze.stats.expanded ) + " expansions)" );
  }
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- End File search.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
