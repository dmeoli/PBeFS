/*--------------------------------------------------------------------------*/
/*------------------------------ File ddd.cpp ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for A* with delayed
 * duplicate detection on the disk and for the successor pruning of A*, IDA*
 * and HDA*.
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
/*---------------------------- End File ddd.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
