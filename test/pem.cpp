/*--------------------------------------------------------------------------*/
/*------------------------------ File pem.cpp ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the parallel external
 * MM, A* with immediate duplicate detection and A* with delayed duplicate
 * detection by sorting, in memory.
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
// the parallel external-memory searches with 1, 2 and 4 workers: PEM-A*,
// PEM-rA*, PEMM and PEM-BAE* on the 8-puzzle, the grids and Romania, and on
// random walks of the 15-puzzle with 2 workers, the directory removed at
// the end, the cap on the disk, the node limit and the inconsistent
// heuristic refused

// the PEM searches run on 3 states of the 8-puzzle and on 2 walks of 40
// moves of the 15-puzzle, and in a light run [see light_run()] with 1 and 4
// workers only, on 2 states and on 1 walk of 30 moves

template< class Executor >
void test_pem( const std::string & data )
{
 const std::string rt = executor_name< Executor >();
 ADS::TempDirectory dir;
 PEMOptions po;
 po.directory = dir.path();
 po.partitions = 5;
 po.buffer_bytes = 1024;
 const auto all = [ & ]( const auto & d , auto expected ,
                         const std::string & tag , unsigned p ) {
  using DD = std::decay_t< decltype( d ) >;
  const auto one = [ & ]( const std::string & name , const auto & s ) {
   if( expected < 0 )
    check( s.status == Status::unsolvable , name + " unsolvable, " + tag );
   else
    check_solution( d , s , expected , name + ", " + tag );
   };
  const std::string w = " " + rt + " p " + std::to_string( p );
  one( "PEM-A*" + w , PEMSearch< DD , PEMKind::astar , Executor >(
                        d , p , {} , po ).solve() );
  one( "PEMM" + w , PEMSearch< DD , PEMKind::mm , Executor >(
                      d , p , {} , po ).solve() );
  one( "PEM-BAE*" + w , PEMSearch< DD , PEMKind::bae , Executor >(
                          d , p , {} , po ).solve() );
  auto r = PEMSearch< ReverseDomain< DD > , PEMKind::astar , Executor >(
            ReverseDomain< DD >( d ) , p , {} , po ).solve();
  std::reverse( r.path.begin() , r.path.end() );
  one( "PEM-rA*" + w , r );
  };
 const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
 const std::size_t stride = light_run() ? 90720 : 60482;
 for( unsigned p : case_workers( { 1 , 2 , 4 } , { 1 , 4 } ) ) {
  std::size_t k = 0;
  int wrong = 0;
  for( const auto & [ s , dst ] : dist ) {
   if( ( k++ % stride ) != 0 )
    continue;
   const int before = failures;
   all( EightPuzzle( EightPuzzle::unpack( s ) ) , dst , "8-puzzle" , p );
   wrong += failures - before;
   }
  check( wrong == 0 , "the PEM searches on " +
                      std::to_string( ( dist.size() + stride - 1 ) /
                                      stride ) +
                      " states of the 8-puzzle, " + rt + " p " +
                      std::to_string( p ) );
  for( std::uint64_t seed = 1 ; seed <= 2 ; ++seed ) {
   const auto m = GridMap::random( 14 , 9 , 0.25 , seed , 3 );
   if( ! m.cost( 0 , 8 ) || ! m.cost( 13 , 0 ) )
    continue;
   const Grid< 4 > g( m , 0 , 8 , 13 , 0 );
   const auto a = astar( g );
   all( g , a.solved() ? a.cost : -1 , "grid, seed " +
        std::to_string( seed ) , p );
   }
  all( romania( Arad ) , 418 , "Romania" , p );
  }
 for( std::uint64_t seed = 1 ; seed <= ( light_run() ? 1u : 2u ) ;
      ++seed ) {
  const FifteenPuzzle w( random_walk< FifteenPuzzle >( light_run() ? 30
                                                                 : 40 ,
                                                      seed ) );
  all( w , astar( w ).cost , "15-puzzle, walk " + std::to_string( seed ) ,
       2 );
  }
 const auto inst = korf( data );
 const FifteenPuzzle d( inst[ easy_korf[ 0 ] - 1 ].board );
 check( std::filesystem::is_empty( dir.path() ) ,
        "the PEM searches remove their files, " + rt );

 PEMOptions cap = po;
 cap.disk_limit = 4096;
 check( PEMSearch< FifteenPuzzle , PEMKind::bae , Executor >(
         d , 2 , {} , cap ).solve().status == Status::disk_limit ,
        "PEM-BAE* stops at the cap on the disk, " + rt );
 SearchOptions lim;
 lim.node_limit = 1000;
 check( PEMSearch< FifteenPuzzle , PEMKind::mm , Executor >(
         d , 2 , lim , po ).solve().status == Status::node_limit ,
        "PEMM stops at the node limit, " + rt );
 ExplicitGraph< int > bad( 5 , 0 , 4 );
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
  ( void ) PEMSearch< ExplicitGraph< int > , PEMKind::astar , Executor >(
            bad , 2 , {} , po ).solve();
  }
 catch( const std::logic_error & ) {
  threw = true;
  }
 check( threw , "PEM-A* refuses an inconsistent heuristic, " + rt );
 check( std::filesystem::is_empty( dir.path() ) ,
        "the PEM searches leave no file when they stop or throw, " + rt );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// A*-IDD against the exact distances of the 8-puzzle (with blocks small
// enough that most of the closed list is on the disk), on the 15-puzzle,
// the grids and Romania, the reopening of an inconsistent heuristic, the
// limits on the table and on the disk, and the files removed

void test_idd( const std::string & data )
{
 ADS::TempDirectory dir;
 IDDOptions o;
 o.directory = dir.path();
 o.slots = 1 << 19;                        // 458752 closed states
 o.block = 16;
 o.partitions = 7;
 o.open_block = 8;
 const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
 std::size_t k = 0;
 int wrong = 0;
 for( const auto & [ s , dst ] : dist ) {
  if( ( k++ % 3628 ) != 0 )                    // 50 states
   continue;
  const EightPuzzle d( EightPuzzle::unpack( s ) );
  const auto r = idd_astar( d , {} , o );
  if( ! ( r.solved() && ( r.cost == dst ) ) ) {
   ++wrong;
   check_solution( d , r , dst , "A*-IDD 8-puzzle" );
   }
  }
 check( wrong == 0 , "A*-IDD on 50 states of the 8-puzzle" );
 const auto inst = korf( data );
 const auto & ki = inst[ easy_korf[ 0 ] - 1 ];
 const FifteenPuzzle d( ki.board );
 const auto r = idd_astar( d , {} , o );
 check_solution( d , r , ki.cost , "A*-IDD, Korf #55" );
 check( ( r.stats.expanded == r.stats.stored ) && ( r.stats.messages > 0 ) ,
        "A*-IDD expands each state once and reads the closed file" );
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const auto m = GridMap::random( 9 , 7 , 0.2 , seed , 3 );
  const Grid< 4 > g( m , 0 , 6 , 8 , 6 );
  const auto a = astar( g );
  const auto x = idd_astar( g , {} , o );
  if( a.solved() )
   check_solution( g , x , a.cost , "A*-IDD grid, seed " +
                   std::to_string( seed ) );
  else
   check( x.status == Status::unsolvable , "A*-IDD unsolvable grid, seed " +
          std::to_string( seed ) );
  }
 check_solution( romania( Arad ) , idd_astar( romania( Arad ) , {} , o ) ,
                 418 , "A*-IDD Romania" );
 ExplicitGraph< int > bad( 5 , 0 , 4 );
 bad.add_edge( 0 , 1 , 1 , true );
 bad.add_edge( 1 , 2 , 1 , true );
 bad.add_edge( 0 , 2 , 3 , true );
 bad.add_edge( 2 , 3 , 1 , true );
 bad.add_edge( 3 , 4 , 1 , true );
 const int h[ 5 ] = { 0 , 3 , 0 , 1 , 0 };
 for( std::uint32_t v = 0 ; v < 5 ; ++v )
  bad.set_heuristic( v , h[ v ] );
 const auto b = idd_astar( bad , {} , o );
 check_solution( bad , b , 4 , "A*-IDD, inconsistent heuristic" );
 check( b.stats.reexpanded > 0 , "A*-IDD reopens a closed state" );
 IDDOptions small = o;
 small.slots = 1024;
 small.block = 64;
 const FifteenPuzzle hard( inst[ 0 ].board );
 check( idd_astar( hard , {} , small ).status == Status::node_limit ,
        "A*-IDD stops when its table is full" );
 IDDOptions cap = o;
 cap.disk_limit = 4096;
 check( idd_astar( hard , {} , cap ).status == Status::disk_limit ,
        "A*-IDD stops at the cap on the disk" );
 check( std::filesystem::is_empty( dir.path() ) ,
        "A*-IDD removes its files" );
 bool threw = false;
 try {
  IDDOptions none = o;
  none.slots = 8;
  ( void ) idd_astar( d , {} , none );
  }
 catch( const std::invalid_argument & ) {
  threw = true;
  }
 check( threw , "A*-IDD refuses a table smaller than 8 blocks" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// a path 0 - 1 - ... - 9 with the goal 9, whose heuristic jumps by 2 from
// the state 4 to the state 5, which SortedDDDAStar must refuse

struct JumpLine {
 using state_type = std::uint64_t;
 using cost_type = int;
 static constexpr bool unit_undirected = true;
 state_type initial_state( void ) const { return( 0 ); }
 bool is_goal( state_type s ) const { return( s == 9 ); }
 int heuristic( state_type s ) const { return( s <= 4 ? 0 : 2 ); }
 std::uint64_t hash( state_type s ) const { return( s ); }
 std::uint64_t perfect_hash( state_type s ) const { return( s ); }
 state_type perfect_unhash( std::uint64_t r ) const { return( r ); }
 template< class F >
 void for_each_successor( state_type s , int , F && f ) const {
  if( s > 0 )
   f( s - 1 , 1 , heuristic( s - 1 ) );
  if( s < 9 )
   f( s + 1 , 1 , heuristic( s + 1 ) );
  }
 };

// the path s0 = 0 - 1 - 2 with the goal 2 and h = 0, whose goal is
// generated with g + 1 above the f of its bucket and found only when its
// own bucket is taken

struct ShortLine {
 using state_type = std::uint64_t;
 using cost_type = int;
 static constexpr bool unit_undirected = true;
 state_type initial_state( void ) const { return( 0 ); }
 bool is_goal( state_type s ) const { return( s == 2 ); }
 int heuristic( state_type ) const { return( 0 ); }
 std::uint64_t hash( state_type s ) const { return( s ); }
 std::uint64_t perfect_hash( state_type s ) const { return( s ); }
 state_type perfect_unhash( std::uint64_t r ) const { return( r ); }
 template< class F >
 void for_each_successor( state_type s , int , F && f ) const {
  if( s > 0 )
   f( s - 1 , 1 , 0 );
  if( s < 2 )
   f( s + 1 , 1 , 0 );
  }
 };

// the g* of every state reachable from the start of d, by a breadth-first
// search (the costs are 1)

template< class D >
static std::unordered_map< std::uint64_t , int > distances_from( const D & d )
{
 std::unordered_map< std::uint64_t , int > dist;
 std::queue< std::uint64_t > q;
 dist[ d.initial_state() ] = 0;
 q.push( d.initial_state() );
 while( ! q.empty() ) {
  const auto s = q.front();
  q.pop();
  const int g = dist[ s ];
  d.for_each_successor( s , d.heuristic( s ) ,
                        [ & ]( std::uint64_t t , int , int ) {
   if( dist.emplace( t , g + 1 ).second )
    q.push( t );
   } );
  }
 return( dist );
 }

// A* with delayed duplicate detection by sorting with 1 worker (in the
// case of the threads only) and with 2 to 4 on the Executor: the locality
// of the copies by brute force on the 8-puzzle (bipartite: copies 0 or 2
// apart in g) and on the Towers of Hanoi (1 apart too); against the exact
// distances of the 8-puzzle, with the expansions of each layer f < C* equal
// to the states of g* + h = f, by diving and by the least g; Korf's easy
// instances and walks of the 15-puzzle against A*, a walk of the 24-puzzle
// (a perfect hash of two words); the node limit, the weight and the
// inconsistent heuristic refused

template< class Executor >
void test_sorted_ddd( const std::string & data )
{
 const std::string rt = executor_name< Executor >();
 const bool seq = std::is_same_v< Executor , ADS::ThreadPool >;
 using S8 = SortedDDDAStar< EightPuzzle , Executor >;

 if( seq ) {                                   // the locality of the copies
  const EightPuzzle any( EightPuzzle::korf_goal() );
  const auto dist = distances_from( any );
  int bad = 0;
  for( const auto & e : dist )
   any.for_each_successor( e.first , 0 , [ & ]( std::uint64_t t , int ,
                                                int ) {
    const int gap = e.second + 1 - dist.at( t );       // a copy of t from s
    bad += ( gap != 0 ) && ( gap != 2 );
    } );
  check( ( dist.size() == 181440 ) && ( bad == 0 ) , "the copies of a "
         "state of the 8-puzzle have g* or g* + 2" );
  const TowersOfHanoi< 5 > hanoi( 0 , 0x3FF );
  const auto dh = distances_from( hanoi );
  int odd = 0;
  bad = 0;
  for( const auto & e : dh )
   hanoi.for_each_successor( e.first , 0 , [ & ]( std::uint64_t t , int ,
                                                  int ) {
    const int gap = e.second + 1 - dh.at( t );
    bad += ( gap < 0 ) || ( gap > 2 );
    odd += gap == 1;
    } );
  check( ( dh.size() == 1024 ) && ( bad == 0 ) && ( odd > 0 ) , "the copies "
         "of a state of the Towers of Hanoi have g* to g* + 2, g* + 1 too" );
  }

 // the 8-puzzle against the exact distances and the layers of g* + h
 const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
 const std::size_t stride = light_run() ? 18144 : 6048;
 for( unsigned p : case_workers( { 1 , 2 , 4 } , { 1 , 3 } ) ) {
  if( ( p == 1 ) && ! seq )
   continue;
  std::size_t k = 0;
  int wrong = 0 , layers = 0 , n = 0;
  for( const auto & [ s , dst ] : dist ) {
   if( ( k++ % stride ) != 0 )
    continue;
   ++n;
   const EightPuzzle d( EightPuzzle::unpack( s ) );
   const auto gs = distances_from( d );
   std::vector< std::uint64_t > want( std::size_t( dst ) + 1 , 0 );
   for( const auto & [ x , g ] : gs ) {
    const int f = g + d.heuristic( x );
    if( f < dst )
     ++want[ std::size_t( f ) ];
    }
   for( bool dive : { true , false } ) {
    SortedDDDOptions o;
    o.dive = dive;
    SortedDDDReport rep;
    const auto r = S8( d , p , {} , o ).solve( rep );
    if( ! ( r.solved() && ( r.cost == dst ) ) ) {
     ++wrong;
     check_solution( d , r , dst , "sorted DDD-A* 8-puzzle" );
     }
    for( int f = 0 ; f < dst ; ++f )
     if( ( std::size_t( f ) < rep.layers.size() ? rep.layers[ f ] : 0 ) !=
         want[ std::size_t( f ) ] )
      ++layers;
    if( r.stats.expanded > r.stats.stored )
     ++wrong;
    }
   }
  check( wrong == 0 , "sorted DDD-A* on " + std::to_string( n ) +
         " states of the 8-puzzle, " + rt + " p " + std::to_string( p ) );
  check( layers == 0 , "sorted DDD-A* expands the states of g* + h = f in "
         "the layers f < C*, " + rt + " p " + std::to_string( p ) );
  }

 // the start a goal, and a goal found only in its bucket (h = 0)
 for( unsigned p : case_workers( { 1 , 2 } , { 1 , 2 } ) ) {
  if( ( p == 1 ) && ! seq )
   continue;
  const std::string w = ", " + rt + " p " + std::to_string( p );
  const EightPuzzle g8( EightPuzzle::korf_goal() );
  check_solution( g8 , S8( g8 , p ).solve() , 0 ,
                  "sorted DDD-A*, the start a goal" + w );
  for( bool dive : { true , false } ) {
   SortedDDDOptions o;
   o.dive = dive;
   const ShortLine d;
   check_solution( d , SortedDDDAStar< ShortLine , Executor >( d , p , {} ,
                                                                o ).solve() ,
                   2 , std::string( "sorted DDD-A*, h 0 on the path s0 - a "
                   "- t" ) + ( dive ? ", diving" : ", least g" ) + w );
   }
  }

 // the 15-puzzle and the 24-puzzle against A*
 const auto inst = korf( data );
 for( unsigned p : case_workers( { 1 , 2 , 4 } , { 1 , 2 } ) ) {
  if( ( p == 1 ) && ! seq )
   continue;
  const std::string w = ", " + rt + " p " + std::to_string( p );
  const std::size_t nk = light_run() ? 1 : 2;
  for( std::size_t i = 0 ; i < nk ; ++i ) {
   const auto & ki = inst[ easy_korf[ i ] - 1 ];
   const FifteenPuzzle d( ki.board );
   SortedDDDReport rep;
   const auto r = SortedDDDAStar< FifteenPuzzle , Executor >( d , p )
                  .solve( rep );
   check_solution( d , r , ki.cost , "sorted DDD-A*, Korf #" +
                   std::to_string( easy_korf[ i ] ) + w );
   check( ( rep.closed_bytes > 0 ) && ( rep.peak_bytes >= rep.closed_bytes )
          && ( rep.runs > 0 ) , "sorted DDD-A* reports its memory, Korf #" +
          std::to_string( easy_korf[ i ] ) + w );
   }
  for( std::uint64_t seed = 1 ; seed <= 2 ; ++seed ) {
   const FifteenPuzzle d( random_walk< FifteenPuzzle >( 40 , seed ) );
   check_solution( d , SortedDDDAStar< FifteenPuzzle , Executor >( d , p )
                       .solve() , astar( d ).cost ,
                   "sorted DDD-A*, 15-puzzle walk " + std::to_string( seed ) +
                   w );
   }
  const TwentyFourPuzzle d24( random_walk< TwentyFourPuzzle >( 40 , 1 ) );
  check_solution( d24 , SortedDDDAStar< TwentyFourPuzzle , Executor >( d24 ,
                   p ).solve() , astar( d24 ).cost ,
                  "sorted DDD-A*, 24-puzzle walk" + w );
  const TowersOfHanoi< 6 > h( 0 , 0xFFF );
  const auto rh = SortedDDDAStar< TowersOfHanoi< 6 > , Executor >( h , p )
                  .solve();
  check_solution( h , rh , astar( h ).cost , "sorted DDD-A*, Hanoi" + w );
  check( ( rh.stats.expanded <= rh.stats.stored ) &&
         ( rh.stats.stored <= 4096 ) , "sorted DDD-A* stores each state of "
         "the Towers of Hanoi once" + w );
  }

 if( ! seq )
  return;
 const FifteenPuzzle hard( inst[ 0 ].board );
 SearchOptions lim;
 lim.node_limit = 1000;
 check( SortedDDDAStar< FifteenPuzzle , Executor >( hard , 1 , lim ).solve()
        .status == Status::node_limit , "sorted DDD-A* stops at the node "
        "limit" );
 bool threw = false;
 try {
  SearchOptions wo;
  wo.weight = 2;
  ( void ) SortedDDDAStar< FifteenPuzzle , Executor >( hard , 1 , wo );
  }
 catch( const std::invalid_argument & ) {
  threw = true;
  }
 check( threw , "sorted DDD-A* refuses a weight" );
 threw = false;
 try {
  ( void ) sorted_ddd_astar( JumpLine() );
  }
 catch( const std::logic_error & ) {
  threw = true;
  }
 check( threw , "sorted DDD-A* refuses an inconsistent heuristic" );
 static_assert( SortedDDDDomain< EightPuzzle > &&
                SortedDDDDomain< TwentyFourPuzzle > &&
                SortedDDDDomain< TowersOfHanoi< 4 > > &&
                ! SortedDDDDomain< Grid< 4 > > );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- INSTANTIATIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

template void test_pem< ADS::ThreadPool >( const std::string & );
template void test_sorted_ddd< ADS::ThreadPool >( const std::string & );
#ifdef PBEFS_HAS_OPENMP
 template void test_pem< ADS::OpenMPExecutor >( const std::string & );
 template void test_sorted_ddd< ADS::OpenMPExecutor >(
  const std::string & );
#endif
#ifdef PBEFS_HAS_FASTFLOW
 template void test_pem< ADS::FastFlowExecutor >( const std::string & );
 template void test_sorted_ddd< ADS::FastFlowExecutor >(
  const std::string & );
#endif

/*--------------------------------------------------------------------------*/
/*---------------------------- End File pem.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
