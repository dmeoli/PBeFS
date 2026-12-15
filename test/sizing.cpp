/*--------------------------------------------------------------------------*/
/*---------------------------- File sizing.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The case of the tester of PBeFS [see test.cpp] for the size of CLOSED:
 * the tables built for n nodes, and the searches that size their tables
 * for SearchOptions::expected_nodes, against the same searches with the
 * tables grown from 1024 slots.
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

#include "PBeFS/astar/MultiObjectiveGrid.h"

#include "PBeFS/astar/ParallelMOAStar.h"

#include "test.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- HELPERS ---------------------------------*/
/*--------------------------------------------------------------------------*/
// a hash of the state i, spread over the 64 bits (splitmix64)

static std::uint64_t spread( std::uint64_t i )
{
 i += 0x9E3779B97F4A7C15ull;
 i = ( i ^ ( i >> 30 ) ) * 0xBF58476D1CE4E5B9ull;
 i = ( i ^ ( i >> 27 ) ) * 0x94D049BB133111EBull;
 return( i ^ ( i >> 31 ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the table Table built with slots_for( n ) slots on a pool of the nodes
// NodeT: n distinct states inserted, then reset() and n inserted again,
// all found, and with the places of ADS (exact) bytes() never changing,
// i.e., the table never grows; one more state past the load 7 / 10 of
// the slots then grows it

template< class Table , class NodeT >
static void check_table( std::size_t n , bool exact ,
                         const std::string & what )
{
 using State = decltype( NodeT::state );
 NodePool< NodeT > pool;
 const std::size_t m = Table::slots_for( n );
 Table t( m , pool );
 const std::size_t b0 = t.bytes();
 const auto fill = [ & ]( std::size_t from , std::size_t to ) {
  for( std::size_t i = from ; i < to ; ++i )
   t.find_or_insert( State( i ) , spread( i ) , [ & ] {
    NodeT * x = pool.allocate();
    x->state = State( i );
    return( x );
    } );
  };
 bool same = true , found = true;
 for( int round = 0 ; round < 2 ; ++round ) {
  if( round == 1 ) {
   pool.clear();
   t.reset();
   }
  fill( 0 , n );
  same = same && ( t.size() == n ) && ( t.bytes() == b0 );
  for( std::size_t i = 0 ; i < n ; ++i ) {
   const NodeT * x = t.find( State( i ) , spread( i ) );
   found = found && x && ( x->state == State( i ) );
   }
  }
 check( found , what + ": the " + std::to_string( n ) + " nodes found" );
 if( ! exact )
  return;
 check( same && ( m == std::max< std::size_t >( 16 , ( 10 * n + 6 ) / 7 ) ) ,
        what + ": " + std::to_string( n ) + " nodes in slots_for( n ) = " +
        std::to_string( m ) + " slots, twice, with no growth" );
 const std::size_t over = ( 7 * m ) / 10 + 1;  // past the load 7 / 10
 fill( n , over );
 check( ( t.size() == over ) && ( t.bytes() > b0 ) ,
        what + ": grown past the load 7 / 10 of " + std::to_string( m ) +
        " slots" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// whether the Solutions a and b are the same, counters included

template< class S >
static bool same_search( const S & a , const S & b )
{
 return( ( a.status == b.status ) && ( a.cost == b.cost ) &&
         ( a.path == b.path ) &&
         ( a.stats.expanded == b.stats.expanded ) &&
         ( a.stats.reexpanded == b.stats.reexpanded ) &&
         ( a.stats.generated == b.stats.generated ) &&
         ( a.stats.duplicates == b.stats.duplicates ) &&
         ( a.stats.stored == b.stats.stored ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the search run( o ) with 1 worker: the same Solution and counters with
// expected_nodes (or expected_states, by the member set) the nodes stored,
// half of them and 0, i.e., with CLOSED built for them, built for half and
// grown, and grown from 1024 slots

template< class Opt , class Run , class Set >
static void check_expected( Opt o , Run && run , Set && set ,
                            const std::string & what )
{
 o.threads = 1;
 const auto a = run( o );
 const std::size_t n = std::max< std::uint64_t >( 1 , a.stats.stored );
 set( o , n );
 const auto e = run( o );
 set( o , std::max< std::size_t >( 1 , n / 2 ) );
 const auto h = run( o );
 check( a.solved() && same_search( a , e ) && same_search( a , h ) ,
        what + ": the same search with " + std::to_string( n ) + " and " +
        std::to_string( std::max< std::size_t >( 1 , n / 2 ) ) +
        " nodes expected as with none" );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/
// the tables built for n nodes, and the searches that size them for the
// expected nodes [see SearchOptions::expected_nodes]

void test_closed_sizing( const std::string & data )
{
 #ifdef PBEFS_STRUCTURES_ADS
  constexpr bool exact = true;
 #else
  constexpr bool exact = false;
 #endif
 using NodeT = search_node_t< FifteenPuzzle >;
 for( std::size_t n : { std::size_t( 5 ) , std::size_t( 1000 ) ,
                        std::size_t( 45875 ) , std::size_t( 100000 ) } ) {
  check_table< closed_table_t< NodeT , ClosedSlots::index > , NodeT >(
   n , exact , "the table of 8 bytes" );
  check_table< closed_table_t< NodeT , ClosedSlots::wide > , NodeT >(
   n , exact , "the table of 16 bytes" );
  }

 const auto set_nodes = []( auto & o , std::size_t n ) {
  o.expected_nodes = n;
  };

 // HDA*, TDS, HDGBFS and the farm on the 15-puzzle: HDA* with CLOSED of
 // slots_for( n ) places of 8 bytes for the n nodes stored
 const auto inst = korf( data );
 for( std::size_t i = 0 ; i < 3 ; ++i ) {
  const int id = easy_korf[ i ];
  const FifteenPuzzle d( inst[ id - 1 ].board );
  const ZobristDistribution< FifteenPuzzle > z( d );
  const std::string tag = ", Korf #" + std::to_string( id );
  check_expected( HDAOptions() , [ & ]( const HDAOptions & o ) {
   return( HDAStar< FifteenPuzzle , decltype( z ) >( d , z , o ).solve() );
   } , set_nodes , "HDA*" + tag );
  if constexpr( exact ) {
   HDAOptions o;
   o.expected_nodes = HDAStar< FifteenPuzzle , decltype( z ) >( d , z , o )
                       .solve().stats.stored;
   const auto e = HDAStar< FifteenPuzzle , decltype( z ) >( d , z , o )
                   .solve();
   check( e.stats.bytes_closed ==
          8 * closed_table_t< NodeT , ClosedSlots::index >::slots_for(
               o.expected_nodes ) ,
          "HDA*" + tag + ": CLOSED built once for the nodes" );
   }
  check_expected( TDSOptions() , [ & ]( const TDSOptions & o ) {
   return( TDS< FifteenPuzzle , decltype( z ) >( d , z , o ).solve() );
   } , set_nodes , "TDS" + tag );
  check_expected( ParallelGreedyOptions() ,
                  [ & ]( const ParallelGreedyOptions & o ) {
   return( HDGBFS< FifteenPuzzle , decltype( z ) >( d , z , o ).solve() );
   } , set_nodes , "HDGBFS" + tag );
  check_expected( FarmOptions() , [ & ]( const FarmOptions & o ) {
   return( FarmAStar< FifteenPuzzle >( d , o ).solve() );
   } , set_nodes , "FarmA*" + tag );
  }

 // PA*SE on the 8-puzzle
 const EightPuzzle e8( random_walk< EightPuzzle >( 60 , 7 ) );
 check_expected( PASEOptions() , [ & ]( const PASEOptions & o ) {
  return( PASE< EightPuzzle >( e8 , o ).solve() );
  } , set_nodes , "PA*SE, 8-puzzle" );

 // PwA*, ePA*SE and MPLP on a grid whose edges are evaluated one at a time
 const auto gm = GridMap::random( 60 , 40 , 0.2 , 5 );
 const Grid< 8 > g8( gm , 0 , 39 , 59 , 39 );
 const SlowEdgeDomain< Grid< 8 > > ge( g8 , EdgeWork() );
 using GE = std::remove_cvref_t< decltype( ge ) >;
 check_expected( PWAStarOptions() , [ & ]( const PWAStarOptions & o ) {
  return( PWAStar< GE >( ge , o ).solve() );
  } , set_nodes , "PwA*, grid" );
 check_expected( EPASEOptions() , [ & ]( const EPASEOptions & o ) {
  return( EPASE< GE >( ge , o ).solve() );
  } , set_nodes , "ePA*SE, grid" );
 check_expected( MPLPOptions() , [ & ]( const MPLPOptions & o ) {
  return( MPLP< GE >( ge , o ).solve() );
  } , set_nodes , "MPLP, grid" );

 // LTMOA*-par and HDMOA* on a grid of 2 objectives
 const GridMap empty10( 10 , 10 );
 MultiObjectiveGrid< long , 2 > mg( empty10 , 4 , 0 , 0 , 9 , 9 , 1 , 10 ,
                                    8 );
 using MG = MultiObjectiveGrid< long , 2 >;
 const auto mo = [ & ]( auto && run , const std::string & what ) {
  ParallelMOOptions o;
  o.threads = 1;
  const auto a = run( o );
  o.expected_states = 1;
  const auto h = run( o );
  o.expected_states = 1000;
  const auto e = run( o );
  check( a.solved() && ( a.costs() == e.costs() ) &&
         ( a.costs() == h.costs() ) &&
         ( a.stats.expanded == e.stats.expanded ) &&
         ( a.stats.expanded == h.stats.expanded ) &&
         ( a.stats.generated == e.stats.generated ) &&
         ( a.stats.generated == h.stats.generated ) ,
         what + ": the same front and counters with 1 and 1000 states "
                "expected as with none" );
  };
 mo( [ & ]( const ParallelMOOptions & o ) {
  return( MOAStarPar< MG >( mg , o ).solve() );
  } , "LTMOA*-par" );
 mo( [ & ]( const ParallelMOOptions & o ) {
  return( HDMOAStar< MG >( mg , o ).solve() );
  } , "HDMOA*" );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- End File sizing.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
