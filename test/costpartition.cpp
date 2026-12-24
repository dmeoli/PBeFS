/*--------------------------------------------------------------------------*/
/*-------------------------- File costpartition.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the cost
 * partitionings over abstractions [see CostPartitioning.h].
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

#include "PBeFS/astar/CostPartitioning.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

using Tile8 = TileAbstraction< 3 , 3 >;
using Explicit = ExplicitAbstraction< int >;

// the unit costs of the labels of the 8-puzzle
std::vector< std::int64_t > unit8( void )
{
 return( std::vector< std::int64_t >( Tile8( { 1 } ).num_labels() , 1 ) );
 }

// the heuristic of the store at every state of the 8-puzzle against dist:
// admissible, 0 at the goal, consistent along every move if so said
void check_store8( const CostPartitionStore< std::uint64_t > & st ,
                   const std::unordered_map< std::uint64_t , int > & dist ,
                   bool consistent , const std::string & what )
{
 const EightPuzzle any( EightPuzzle::korf_goal() );
 bool admissible = true , cons = true;
 for( const auto & [ s , d ] : dist ) {
  const std::int64_t hs = st( s );
  admissible = admissible && ( hs <= d );
  any.for_each_successor( s , 0 , [ & ]( std::uint64_t t , int , int ) {
   cons = cons && ( hs <= 1 + st( t ) );
   } );
  }
 check( st( EightPuzzle::pack( EightPuzzle::korf_goal() ) ) == 0 ,
        what + ": h = 0 at the goal" );
 check( admissible , what + ": admissible on all the 9! / 2 states" );
 if( consistent )
  check( cons , what + ": consistent along every move" );
 }

 }  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/
// the cost partitionings: the goal distances and the saturated costs on
// small systems (a cycle of cost zero, a negative cycle), the tables of the
// tiles against those of PatternTable, the projections of the factored
// view with and without mutexes, the saturated cost partitioning of the
// tiles (with the blank ignored it is the additive sum) admissible and
// consistent on the whole 8-puzzle, the orders added from outside with
// general and real costs, and A*, IDA* and HDA* with the store

void test_cost_partition( const std::string & )
{
 const auto none = []( const int & ) { return( std::uint64_t( 0 ) ); };

 // a cycle of cost zero: 0 <-> 1 by the labels 0 and 1, 1 -> 2 by the
 // label 2, 2 the goal, 3 a dead end
 {
  const Explicit x( 4 , { 2 } , { { 0 , 0 , 1 } , { 1 , 1 , 0 } ,
                                  { 1 , 2 , 2 } , { 3 , 3 , 3 } } , 4 , {} ,
                    none );
  const std::vector< std::int64_t > c{ 0 , 0 , 3 , 1 };
  const auto h = goal_distances( x , std::span< const std::int64_t >( c ) );
  check( ( h[ 0 ] == 3 ) && ( h[ 1 ] == 3 ) && ( h[ 2 ] == 0 ) &&
         ( h[ 3 ] == cp_infinity ) , "a zero cycle: the goal distances" );
  const auto s = saturated_costs( x , std::span< const std::int64_t >( h ) );
  check( ( s[ 0 ] == 0 ) && ( s[ 1 ] == 0 ) && ( s[ 2 ] == 3 ) &&
         ( s[ 3 ] == -cp_infinity ) ,
         "a zero cycle: the saturated costs, -inf for a dead end only" );
  const std::vector< Explicit > two{ x , x };
  const std::vector< std::uint32_t > order{ 0 , 1 };
  const auto t = saturated_partition( std::span< const Explicit >( two ) ,
                                      std::span< const std::uint32_t >(
                                       order ) ,
                                      std::span< const std::int64_t >( c ) );
  check( ( t[ 0 ][ 0 ] == 3 ) && ( t[ 1 ][ 0 ] == 0 ) &&
         ( t[ 1 ][ 3 ] == cp_dead_end ) ,
         "a zero cycle: the second copy gets nothing" );
  // a negative cycle on the way to the goal, and a negative edge
  const std::vector< std::int64_t > g{ -1 , 0 , 3 , 1 };
  const auto hn = goal_distances( x , std::span< const std::int64_t >( g ) );
  check( ( hn[ 0 ] == -cp_infinity ) && ( hn[ 1 ] == -cp_infinity ) &&
         ( hn[ 2 ] == 0 ) && ( hn[ 3 ] == cp_infinity ) ,
         "a negative cycle: -inf before it" );
  const std::vector< std::int64_t > e{ 5 , 5 , -2 , 1 };
  const auto he = goal_distances( x , std::span< const std::int64_t >( e ) );
  check( ( he[ 0 ] == 3 ) && ( he[ 1 ] == -2 ) ,
         "a negative edge: the label-correcting search" );
  // no cycle at all, a state lowered more times than the states but in
  // fewer passes: its distance, not -inf
  {
   const Explicit y( 5 , { 0 } , { { 4 , 0 , 2 } , { 4 , 1 , 1 } ,
                                   { 2 , 2 , 0 } , { 3 , 3 , 2 } ,
                                   { 4 , 4 , 3 } , { 1 , 5 , 0 } ,
                                   { 2 , 6 , 1 } , { 4 , 7 , 0 } } , 8 , {} ,
                     none );
   const std::vector< std::int64_t > a{ -2 , 0 , 3 , -2 , -3 , 0 , -1 , 6 };
   const auto hy = goal_distances( y , std::span< const std::int64_t >( a ) );
   check( ( hy[ 0 ] == 0 ) && ( hy[ 1 ] == 0 ) && ( hy[ 2 ] == -1 ) &&
          ( hy[ 3 ] == -3 ) && ( hy[ 4 ] == -6 ) ,
          "no cycle: a state lowered 6 times in fewer than 5 passes" );
   }
  bool negative = false;
  try {
   static_cast< void >( saturated_partition(
    std::span< const Explicit >( two ) ,
    std::span< const std::uint32_t >( order ) ,
    std::span< const std::int64_t >( e ) ) );
   }
  catch( const std::invalid_argument & ) {
   negative = true;
   }
  check( negative , "a negative cost: the saturated partitioning refuses "
         "it" );
  }

 // the tables of the tiles with the blank ignored are those of
 // PatternTable, rank by rank
 const auto c8 = unit8();
 for( const auto & tiles : std::vector< std::vector< int > >{
       { 1 , 2 , 3 } , { 5 , 6 , 7 , 8 } , { 2 , 4 , 6 , 8 } } ) {
  const Tile8 a( tiles );
  const auto h = goal_distances( a , std::span< const std::int64_t >( c8 ) );
  const auto ref = PatternTable< 3 , 3 , ByteEntries >::distances(
   TilePattern< 3 , 3 >( tiles ) , BlankRule::ignored , 1 );
  bool same = h.size() == ref.size();
  for( std::size_t r = 0 ; same && ( r < h.size() ) ; ++r )
   same = ( ref[ r ] == 255 ) ? ( h[ r ] == cp_infinity )
                              : ( h[ r ] == ref[ r ] );
  check( same , "tiles " + std::to_string( tiles.size() ) +
                ": the distances of TilePattern, blank ignored" );
  }

 // the projections of the factored view: with the mutexes, those of the
 // tiles (blank ignored, then with the blank); without, never above
 {
  const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
  const TileFactoredView< 3 , 3 > view( EightPuzzle::korf_goal() );
  check( has_conditional_effects( view ) == false , "the view: no "
         "conditional effects" );
  ProjectionOptions mx;
  mx.mutexes = true;
  const auto p3 = projection( view , { 1 , 2 , 3 } , mx );
  const auto q3 = projection( view , { 1 , 2 , 3 } );
  const auto pb = projection( view , { 0 , 1 , 2 } , mx );
  const Tile8 t3( { 1 , 2 , 3 } ) , tb( { 1 , 2 } , true );
  const std::vector< std::int64_t > cv( view.num_operators() , 1 );
  const std::span< const std::int64_t > sv( cv ) , s8( c8 );
  const auto hp3 = goal_distances( p3 , sv ) ,
             hq3 = goal_distances( q3 , sv ) ,
             hpb = goal_distances( pb , sv );
  const auto ht3 = goal_distances( t3 , s8 ) , htb = goal_distances( tb , s8 );
  bool same3 = true , sameb = true , below = true , weaker = false;
  for( const auto & [ s , d ] : dist ) {
   const std::int64_t a = hp3[ p3.abstract_state( s ) ] ,
                      b = hq3[ q3.abstract_state( s ) ];
   same3 = same3 && ( a == ht3[ t3.abstract_state( s ) ] );
   sameb = sameb && ( hpb[ pb.abstract_state( s ) ] ==
                      htb[ tb.abstract_state( s ) ] );
   below = below && ( b <= a );
   weaker = weaker || ( b < a );
   }
  check( same3 , "projection with mutexes = tiles, blank ignored" );
  check( sameb , "projection with mutexes = tiles, blank included" );
  check( below && weaker , "projection without mutexes: below, somewhere "
                           "strictly" );
  bool thrown = false;
  try {
   static_cast< void >( projection( view , { 1 , 1 } ) );
   }
  catch( std::invalid_argument & ) {
   thrown = true;
   }
  check( thrown , "projection: a variable twice is refused" );
  }

 // the saturated cost partitioning of the tiles on the whole 8-puzzle
 const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
 const std::uint64_t start = EightPuzzle::pack( walk8( { 1 , 2 , 5 , 4 , 3 ,
                                                         6 , 7 , 8 , 5 , 2 ,
                                                         1 , 0 } ) );
 for( bool blank : { false , true } ) {
  const std::string tag = blank ? "blank included" : "blank ignored";
  const std::vector< Tile8 > a{ Tile8( { 1 , 2 , 3 } , blank ) ,
                                Tile8( { 4 , 5 , 6 } , blank ) ,
                                Tile8( { 7 , 8 } , blank ) };
  const std::span< const Tile8 > sa( a );
  const std::span< const std::int64_t > sc( c8 );
  std::vector< std::uint64_t > at;
  for( const Tile8 & x : a )
   at.push_back( x.abstract_state( start ) );
  const auto greedy = greedy_order( sa , std::span< const std::uint64_t >(
                                          at ) , sc );
  const auto tg = saturated_partition( sa ,
                                       std::span< const std::uint32_t >(
                                        greedy ) , sc );
  CostPartitionStore< std::uint64_t > st( sa );
  st.add_order( tg );
  if( ! blank ) {
   // the additive sum of the tables of the partition 3-3-2
   PDBOptions o;
   o.reflect = false;
   const AdditivePDB< 3 , 3 , ByteEntries > add( Partition{ { 1 , 2 , 3 } ,
                                                            { 4 , 5 , 6 } ,
                                                            { 7 , 8 } } ,
                                                 EightPuzzle::korf_goal() ,
                                                 o );
   bool same = true;
   for( const auto & [ s , d ] : dist )
    same = same && ( st( s ) == add.heuristic( cells8( s ).data() ) );
   check( same , "SCP, " + tag + ": the additive sum" );
   }
  // random orders, and the maximum with the greedy one
  for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
   const auto ro = random_order( a.size() , seed );
   st.add_order( saturated_partition( sa , std::span< const std::uint32_t >(
                                             ro ) , sc ) );
   }
  check( st.num_orders() == 4 , "SCP, " + tag + ": 4 orders" );
  check_store8( st , dist , true , "SCP, " + tag );
  if( blank ) {
   // the maximum of the three tables under the whole costs, against SCP
   std::vector< std::vector< std::vector< std::int32_t > > > full( 3 );
   for( std::size_t i = 0 ; i < 3 ; ++i ) {
    full[ i ].resize( 3 );
    full[ i ][ i ] = cp_table( goal_distances( a[ i ] , sc ) );
    }
   CostPartitionStore< std::uint64_t > mx( sa );
   for( auto & t : full )
    mx.add_order( t );
   std::uint64_t smax = 0 , sscp = 0;
   for( const auto & [ s , d ] : dist ) {
    smax += std::uint64_t( mx( s ) );
    sscp += std::uint64_t( st( s ) );
    }
   check_store8( mx , dist , true , "max, " + tag );
   std::cout << "  8-puzzle 3-3-2, blank included: sum of h over 9!/2 "
             << "states, max " << smax << ", SCP 4 orders " << sscp
             << std::endl;
   }
  }

 // an order from outside with general costs: a move of the tile 1 to the
 // right costs 2 to the first abstraction and -1 to the second, one to the
 // left 0 and 1, so that the second has no negative cycle
 {
  const std::vector< Tile8 > a{ Tile8( { 1 , 2 } , true ) ,
                                Tile8( { 1 , 3 } , true ) };
  std::vector< std::int64_t > c1( c8 ) , c2( c8.size() , 0 );
  for( int x = 0 ; x < 9 ; ++x )
   for( int y : { x - 1 , x + 1 } )
    if( ( y >= 0 ) && ( y < 9 ) && ( y / 3 == x / 3 ) ) {
     const std::uint32_t l = Tile8::label( 1 , x , y );
     c1[ l ] = y > x ? 2 : 0;
     c2[ l ] = y > x ? -1 : 1;
     }
  const auto h1 = goal_distances( a[ 0 ] , std::span< const std::int64_t >(
                                              c1 ) );
  const auto h2 = goal_distances( a[ 1 ] , std::span< const std::int64_t >(
                                              c2 ) );
  bool negative = false;
  for( std::int64_t v : h2 )
   negative = negative || ( ( v < 0 ) && ( v > -cp_infinity ) );
  check( negative , "general costs: some negative distance" );
  CostPartitionStore< std::uint64_t > st{ std::span< const Tile8 >( a ) };
  st.add_order( { cp_table( h1 ) , cp_table( h2 ) } );
  check_store8( st , dist , false , "general costs" );
  // the same in reals, scaled by 4, and a quarter added to each entry
  std::vector< std::vector< double > > real( 2 );
  for( std::size_t r = 0 ; r < h1.size() ; ++r )
   real[ 0 ].push_back( h1[ r ] >= cp_infinity
                        ? std::numeric_limits< double >::infinity()
                        : double( h1[ r ] ) + 0.25 );
  for( std::size_t r = 0 ; r < h2.size() ; ++r )
   real[ 1 ].push_back( double( h2[ r ] ) - 0.25 );
  CostPartitionStore< std::uint64_t > sr{ std::span< const Tile8 >( a ) };
  sr.add_order( real , 4.0 );
  bool equal = true;
  for( const auto & [ s , d ] : dist )
   equal = equal && ( sr( s ) == st( s ) );
  check( equal , "real tables, scale 4: the same heuristic, rounded up" );
  bool thrown = false;
  try {
   st.add_order( { cp_table( h1 ) } );
   }
  catch( std::invalid_argument & ) {
   thrown = true;
   }
  check( thrown , "add_order: one table per abstraction" );
  }

 // orders added while other threads read the store
 {
  const std::vector< Tile8 > a{ Tile8( { 1 , 2 , 3 } , true ) ,
                                Tile8( { 4 , 5 , 6 } , true ) ,
                                Tile8( { 7 , 8 } , true ) };
  const std::span< const Tile8 > sa( a );
  const std::span< const std::int64_t > sc( c8 );
  CostPartitionStore< std::uint64_t > st( sa );
  std::atomic< bool > done{ false };
  std::atomic< bool > admissible{ true };
  std::vector< std::thread > readers;
  for( int k = 0 ; k < 3 ; ++k )
   readers.emplace_back( [ & ] {
    while( ! done.load() )
     for( const auto & [ s , d ] : eight_sample( dist ) )
      if( st( s ) > d )
       admissible = false;
    } );
  for( std::uint64_t seed = 1 ; seed <= 40 ; ++seed )
   st.add_order( saturated_partition( sa , std::span< const std::uint32_t >(
                                             random_order( 3 , seed ) ) ,
                                      sc ) );
  done = true;
  for( auto & t : readers )
   t.join();
  check( admissible && ( st.num_orders() == 40 ) ,
         "40 orders added online, read by 3 threads" );
  }

 // A*, IDA* and HDA* with the store, against the optimal cost
 {
  const std::vector< Tile8 > a{ Tile8( { 1 , 2 , 3 } , true ) ,
                                Tile8( { 4 , 5 , 6 } , true ) ,
                                Tile8( { 7 , 8 } , true ) };
  const std::span< const Tile8 > sa( a );
  CostPartitionStore< std::uint64_t > st( sa );
  for( std::uint64_t seed = 1 ; seed <= 4 ; ++seed )
   st.add_order( saturated_partition( sa , std::span< const std::uint32_t >(
                                             random_order( 3 , seed ) ) ,
                                      std::span< const std::int64_t >(
                                       c8 ) ) );
  for( const auto & [ s , d ] : eight_sample( dist ) ) {
   const EightPuzzle p( EightPuzzle::unpack( s ) );
   using D = CostPartitionDomain< EightPuzzle >;
   const D cp( p , st );
   const auto x = astar( cp );
   check_path( cp , x , "A* with the store" );
   check( x.cost == d , "A* with the store: optimal" );
   const auto y = IDAStar< D >( cp ).solve();
   check( y.solved() && ( y.cost == d ) , "IDA* with the store: optimal" );
   HDAOptions po;
   po.threads = 2;
   const ZobristDistribution< D > z( cp );
   const auto w = HDAStar< D , ZobristDistribution< D > , ADS::ThreadPool >(
                   cp , z , po ).solve();
   check( w.solved() && ( w.cost == d ) , "HDA* with the store: optimal" );
   }
  }

 // the maps of the projections without their transitions, the batch map,
 // more than 64 abstractions, and the scaled real costs
 {
  const TileFactoredView< 3 , 3 > view( EightPuzzle::korf_goal() );
  using State = TileFactoredView< 3 , 3 >::state_type;
  ProjectionOptions mx;
  mx.mutexes = true;
  const std::vector< std::vector< std::uint32_t > > pats{ { 1 , 2 , 3 } ,
                                                          { 4 , 5 , 6 } ,
                                                          { 7 , 8 } };
  const std::vector< std::int64_t > cv( view.num_operators() , 1 );
  const std::span< const std::int64_t > sv( cv );
  std::vector< std::vector< std::int32_t > > tables;
  std::vector< CostPartitionStore< State >::map_type > kept;
  bool same = true;
  {
   std::vector< ExplicitAbstraction< State > > p;
   for( const auto & q : pats )
    p.push_back( projection( view , q , mx ) );
   const ProjectionMap< TileFactoredView< 3 , 3 > > m0( view , pats[ 0 ] );
   for( const auto & [ s , d ] : dist )
    same = same && ( m0( s ) == p[ 0 ].abstract_state( s ) );
   tables = saturated_partition( std::span< const ExplicitAbstraction<
                                  State > >( p ) ,
                                 std::span< const std::uint32_t >(
                                  random_order( 3 , 7 ) ) , sv );
   for( const auto & x : p )
    kept.push_back( x.map() );
   }                               // the transitions are freed here
  check( same , "ProjectionMap: the numbering of projection()" );
  const ProjectionMaps< TileFactoredView< 3 , 3 > > pm( view , pats );
  CostPartitionStore< State > one( pm.sizes() , kept ) ,
                              batch( pm.sizes() , pm );
  one.add_order( tables );
  batch.add_order( tables );
  bool equal = true;
  for( const auto & [ s , d ] : dist )
   equal = equal && ( one( s ) == batch( s ) ) && ( one( s ) <= d );
  check( equal , "the kept maps and the batch map: the same heuristic" );
  // 70 abstractions, the tables in 3 of them
  std::vector< std::uint64_t > sizes;
  std::vector< CostPartitionStore< State >::map_type > maps;
  std::vector< std::vector< std::int32_t > > wide( 70 );
  for( std::size_t i = 0 ; i < 70 ; ++i ) {
   sizes.push_back( pm.sizes()[ i % 3 ] );
   maps.push_back( kept[ i % 3 ] );
   }
  for( std::size_t i = 0 ; i < 3 ; ++i )
   wide[ 67 + i ] = tables[ ( 67 + i ) % 3 ];
  CostPartitionStore< State > big( sizes , maps );
  big.add_order( wide );
  bool same64 = true;
  for( const auto & [ s , d ] : dist )
   same64 = same64 && ( big( s ) == one( s ) );
  check( same64 , "70 abstractions: the heuristic of the 3 used" );
  check( ( scaled_cost( 1.3 , 2 ) == 5 ) && ( scaled_cost( 2.0 , 3 ) == 16 ) ,
         "scaled_cost: rounded down in units of 2^-k" );
  bool thrown = false;
  try {
   static_cast< void >( scaled_cost( -1.0 , 2 ) );
   }
  catch( std::invalid_argument & ) {
   thrown = true;
   }
  check( thrown , "scaled_cost: a negative cost is refused" );
  }

 // the diverse orders on sample states
 {
  const std::vector< Tile8 > a{ Tile8( { 1 , 2 , 3 } , true ) ,
                                Tile8( { 4 , 5 , 6 } , true ) ,
                                Tile8( { 7 , 8 } , true ) };
  const std::span< const Tile8 > sa( a );
  const std::span< const std::int64_t > sc( c8 );
  CostPartitionStore< std::uint64_t > st( sa );
  const auto t0 = saturated_partition( sa , std::span< const std::uint32_t >(
                                             random_order( 3 , 1 ) ) , sc );
  st.add_order( t0 );
  std::vector< std::uint64_t > samples;
  for( const auto & [ s , d ] : eight_sample( dist ) )
   samples.push_back( s );
  DiverseOrders< std::uint64_t > div( st , std::span< const std::uint64_t >(
                                            samples ) );
  bool known = div.improves( t0 ) == 0;
  known = known && ! div.add_if_improves( t0 );
  known = known && ! div.add_if_improves( std::vector< std::vector<
                                           std::int32_t > >( 3 ) );
  std::size_t kept = 1 , tried = 1;
  bool each = true;
  for( std::uint64_t seed = 2 ; seed <= 30 ; ++seed ) {
   const auto t = saturated_partition( sa , std::span< const std::uint32_t >(
                                            random_order( 3 , seed ) ) , sc );
   const std::size_t better = div.improves( t );
   const std::size_t before = st.num_orders();
   const bool added = div.add_if_improves( t );
   each = each && ( added == ( better > 0 ) ) &&
          ( st.num_orders() == before + ( added ? 1 : 0 ) );
   kept += added ? 1 : 0;
   ++tried;
   }
  bool values = true;
  for( std::size_t j = 0 ; j < samples.size() ; ++j )
   values = values && ( div.value( j ) == st.value( samples[ j ] ) );
  check( known , "diverse orders: an order already there, or of value 0, "
                 "is dropped" );
  check( each , "diverse orders: an order is added iff it improves some "
                "sample" );
  check( values , "diverse orders: the values kept are those of the "
                  "store" );
  check_store8( st , dist , true , "diverse orders" );
  std::cout << "  diverse orders: " << kept << " of " << tried
            << " random orders kept on " << samples.size() << " samples"
            << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File costpartition.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
