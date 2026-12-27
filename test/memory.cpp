/*--------------------------------------------------------------------------*/
/*---------------------------- File memory.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the memory of the
 * sequential searches: the bytes of the nodes, of CLOSED and of OPEN, CLOSED
 * built for the expected nodes, and the nodes of 16 bytes with narrow costs
 * and the key recomputed.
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
// ulimit -v 2000000 (KiB), where the power of 2 throws std::bad_alloc. The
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

/*--------------------------------------------------------------------------*/
/*-------------------------- End File memory.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
