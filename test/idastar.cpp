/*--------------------------------------------------------------------------*/
/*---------------------------- File idastar.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the OPEN lists
 * against an ordered set, A* on random grids against Dijkstra and on the
 * map of Romania, the node limit and the unsolvable instances, IDA* against
 * A*, and the 24-puzzle, sequential and parallel.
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

/*--------------------------------------------------------------------------*/
/*-------------------------- End File idastar.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
