/*--------------------------------------------------------------------------*/
/*--------------------------- File parallel.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the parallel
 * searches: HDA*, SPA*, MQA*, PBNF and PA*SE, and the exception of an
 * expansion in a worker of each of them.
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

#ifdef ADS_WITH_TBB
 #include "ADS/parallel/TBBExecutor.h"
#endif

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/
// successors of the states of random walks from the key of their parent,
// against those computed from scratch

template< class D >
static void check_successor_owners( void )
{
 int bad = 0;
 for( std::uint64_t seed = 1 ; seed <= 20 ; ++seed ) {
  const D d( random_walk< D >( 30 , seed ) );
  const ZobristDistribution< D > z( d );
  const AbstractZobristDistribution< D > az( d );
  const FeatureModel< D > m( d , 200 );
  const auto oz = make_distribution( m , "OZ:1" );
  static_assert( IncrementalDistribution< decltype( z ) , D > &&
                 IncrementalDistribution< decltype( az ) , D > &&
                 IncrementalDistribution< decltype( oz ) , D > );
  const auto s = d.initial_state();
  for( unsigned p : { 1u , 2u , 3u , 7u , 64u } ) {
   const auto sz = successor_owners< D >( z , s , z.key( s ) , p );
   const auto saz = successor_owners< D >( az , s , az.key( s ) , p );
   const auto soz = successor_owners< D >( oz , s , oz.key( s ) , p );
   d.for_each_successor( s , 0 , [ & ]( const auto & t , int , int ) {
    if( ( sz( t ) != std::pair( z.owner( t , p ) , z.key( t ) ) ) ||
        ( saz( t ) != std::pair( az.owner( t , p ) , az.key( t ) ) ) ||
        ( soz( t ) != std::pair( oz.owner( t , p ) , oz.key( t ) ) ) )
     ++bad;
    } );
   }
  }
 check( bad == 0 , "the owners and the keys of the successors from the "
                   "key of the parent, " + std::to_string( D::cells ) +
                   " cells" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// HDA* with every distribution, 1 to 8 workers, on the given runtime

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// HDA* and SPA* with one worker on the random maps of 60 x 60 cells with 8
// moves, whose real costs reached in two orders differ in the last bits:
// no node is reopened by the rounding, and the cost is that of A*

template< class Executor >
static void check_rounding( void )
{
 for( std::uint64_t k = 1 ; k <= 3 ; ++k ) {
  const auto m = GridMap::random( 60 , 60 , 0.25 , k );
  const Grid< 8 > g( m , 0 , 59 , 59 , 59 );
  const auto a = astar( g );
  if( ! a.solved() )
   continue;
  const std::string n = " on the random map " + std::to_string( k ) +
                        " of 60 x 60 cells, 8 moves";
  ParallelOptions o;
  o.threads = 1;
  const AbstractZobristDistribution< Grid< 8 > > z( g );
  const auto h = HDAStar< Grid< 8 > , decltype( z ) , Executor >( g , z , o )
                  .solve();
  const auto s = SPAStar< Grid< 8 > , Executor >( g , o ).solve();
  check_solution( g , h , a.cost , "HDA* with one worker" + n );
  check_solution( g , s , a.cost , "SPA* with one worker" + n );
  check( ( a.stats.reexpanded == 0 ) && ( h.stats.reexpanded == 0 ) &&
         ( s.stats.reexpanded == 0 ) ,
         "A*, HDA* and SPA* reopen no node, the rounding of g aside" + n );
  }
 }

template< class Executor >
void test_hda( const std::string & data )
{
 check_successor_owners< EightPuzzle >();
 check_successor_owners< FifteenPuzzle >();
 check_successor_owners< TwentyFourPuzzle >();
 const auto inst = korf( data );
 const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
 // the 15-puzzle [see fifteen_cases()]: the first one takes the cases
 // below too
 const auto fifteen = fifteen_cases( inst , 2 );
 for( unsigned p : case_workers( { 1 , 2 , 3 , 8 } , { 1 , 3 } ) ) {
  ParallelOptions o;
  o.threads = p;
  for( const auto & ki : fifteen ) {
   const FifteenPuzzle d( ki.board );
   const std::string tag = " p " + std::to_string( p ) + ", " + ki.name;
   const ZobristDistribution< FifteenPuzzle > z( d );
   check_solution( d , HDAStar< FifteenPuzzle , decltype( z ) , Executor >(
                        d , z , o ).solve() , ki.cost , "HDA*[Z]" + tag );
   const AbstractZobristDistribution< FifteenPuzzle > az( d );
   check_solution( d , HDAStar< FifteenPuzzle , decltype( az ) , Executor >(
                        d , az , o ).solve() , ki.cost , "HDA*[AZ]" + tag );
   const AbstractStateDistribution< FifteenPuzzle > a( d );
   check_solution( d , HDAStar< FifteenPuzzle , decltype( a ) , Executor >(
                        d , a , o ).solve() , ki.cost , "HDA*[A]" + tag );
   const PerfectHashDistribution< FifteenPuzzle > ph( d );
   check_solution( d , HDAStar< FifteenPuzzle , decltype( ph ) , Executor >(
                        d , ph , o ).solve() , ki.cost , "HDA*[P]" + tag );
   if( &ki != &fifteen.front() )
    continue;
   // the nodes without the parent and their messages with the operator,
   // against the layout with the pointers [see HDAStar]
   using Open = BucketOpenList< Node< FifteenPuzzle::state_type , int > >;
   const auto cz = HDAStar< FifteenPuzzle , decltype( z ) , Executor >(
                    d , z , o ).solve();
   const auto wz = HDAStar< FifteenPuzzle , decltype( z ) , Executor , Open ,
                            ADS::ChannelsOf< Executor > ,
                            ClosedSlots::wide >( d , z , o ).solve();
   check_solution( d , wz , ki.cost , "HDA*[Z] wide layout" + tag );
   check( ( cz.stats.bytes > 0 ) && ( wz.stats.bytes > 0 ) &&
          ( cz.stats.sent_bytes * wz.stats.sent <=
            wz.stats.sent_bytes * cz.stats.sent ) &&
          ( ( p == 1 ) || ( cz.stats.sent_bytes * wz.stats.sent <
                            wz.stats.sent_bytes * cz.stats.sent ) ) ,
          "HDA*[Z] smaller messages in the compact layout" + tag );
   // the synchronous sends, the locked inboxes (PRA*, APRA*) and the
   // lending of the nodes
   using Locked = LockedChannelsOf< Executor >;
   HDAOptions so( o );
   so.sync_send = true;
   const auto ss = HDAStar< FifteenPuzzle , decltype( z ) , Executor >(
                    d , z , so ).solve();
   check_solution( d , ss , ki.cost , "HDA*[Z] synchronous sends" + tag );
   check_solution( d , HDAStar< FifteenPuzzle , decltype( z ) , Executor ,
                                Open , Locked >( d , z , o ).solve() ,
                   ki.cost , "HDA*[Z] locked inboxes" + tag );
   check_solution( d , HDAStar< FifteenPuzzle , decltype( z ) , Executor ,
                                Open , Locked >( d , z , so ).solve() ,
                   ki.cost , "PRA*" + tag );
   check_solution( d , HDAStar< FifteenPuzzle , decltype( a ) , Executor ,
                                Open , Locked >( d , a , so ).solve() ,
                   ki.cost , "APRA*" + tag );
   HDAOptions lo( o );
   lo.outsource = 2;
   check_solution( d , HDAStar< FifteenPuzzle , decltype( z ) , Executor >(
                        d , z , lo ).solve() , ki.cost ,
                   "HDA*[Z] lending at a gap of 2" + tag );
   // the idle workers that sleep instead of yielding the processor; with
   // one worker none waits
   HDAOptions yo( o );
   yo.idle_sleep = true;
   const auto ys = HDAStar< FifteenPuzzle , decltype( z ) , Executor >(
                    d , z , yo ).solve();
   check_solution( d , ys , ki.cost , "HDA*[Z] idle workers sleeping" + tag );
   check( ( cz.stats.sleeps == 0 ) &&
          ( ( p > 1 ) || ( ys.stats.sleeps == 0 ) ) ,
          "HDA*[Z] sleeps only with idle_sleep and more workers" + tag );
   // the distributions built on a sample, and two hand-made ones
   const FeatureModel< FifteenPuzzle > m( d , 4096 );
   std::vector< TableZobristDistribution< FifteenPuzzle > > tz;
   for( const auto & n : auto_distribution_names() )
    tz.push_back( make_distribution( m , n ) );
   tz.push_back( auto_distribution( m , p ) );
   const auto blocks = FifteenPuzzle::tile_abstraction( TileRegions::block ,
                                                        { 1 , 2 , 3 , 4 } );
   tz.emplace_back( d , FeatureAbstraction::of( blocks ) , 1 ,
                    "tile:block:1-4" );
   for( const auto & x : tz )
    check_solution( d , HDAStar< FifteenPuzzle , TableZobristDistribution<
                                  FifteenPuzzle > , Executor >( d , x , o )
                         .solve() , ki.cost , "HDA*[" + x.name() + "]" + tag );
   }

  // the random owner on the 8-puzzle, whose 9! / 2 states bound the p
  // copies that it may store of each state, whatever the timing
  std::size_t k = 0;
  const std::size_t stride = light_run() ? 27021 : 9007;  // 7 or 21 states
  for( const auto & [ s , dst ] : dist ) {
   if( ( k++ % stride ) != 0 )
    continue;
   const EightPuzzle e( EightPuzzle::unpack( s ) );
   const RandomDistribution< EightPuzzle > r( e );
   const auto sol = HDAStar< EightPuzzle , decltype( r ) , Executor >(
                     e , r , o ).solve();
   if( ! sol.solved() || ( sol.cost != dst ) )
    check_solution( e , sol , dst , "HDA*[R] 8-puzzle, p " +
                                    std::to_string( p ) );
   }
  check( failures == 0 , "HDA*[R] on the states of the 8-puzzle, p " +
                         std::to_string( p ) );

  const int gw = light_run() ? 100 : 300 , gh = light_run() ? 60 : 200;
  const auto m = GridMap::random( gw , gh , 0.25 , 2 );
  const Grid< 8 > g( m , 0 , gh - 1 , gw - 1 , gh - 1 , 20 );
  const auto ref = astar( Blind< Grid< 8 > >{ g } );
  const AbstractZobristDistribution< Grid< 8 > > gz( g );
  check_solution( g , HDAStar< Grid< 8 > , decltype( gz ) , Executor >(
                       g , gz , o ).solve() , ref.cost ,
                  "HDA*[AZ] grid 8, p " + std::to_string( p ) );
  HDAOptions lo( o );
  lo.outsource = 3;
  lo.sync_send = true;
  check_solution( g , HDAStar< Grid< 8 > , decltype( gz ) , Executor >(
                       g , gz , lo ).solve() , ref.cost ,
                  "HDA*[AZ] grid 8, synchronous sends and lending, p " +
                  std::to_string( p ) );

  auto rg = romania( Arad );
  const ZobristDistribution< ExplicitGraph< int > > rz( rg );
  check_solution( rg , HDAStar< ExplicitGraph< int > , decltype( rz ) ,
                                Executor >( rg , rz , o ).solve() , 418 ,
                  "HDA*[Z] Romania, p " + std::to_string( p ) );

  using M = SequenceAlignment<>;
  const M md( fasta( data + "/msa/easy/test3.tfa" ) , pam250 , 4 , 6 );
  const std::string mt = " MSA test3, p " + std::to_string( p );
  const ZobristDistribution< M > mz( md );
  check_solution( md , HDAStar< M , decltype( mz ) , Executor >(
                        md , mz , o ).solve() , 2022 , "HDA*[Z]" + mt );
  const AbstractZobristDistribution< M > maz( md );
  check_solution( md , HDAStar< M , decltype( maz ) , Executor >(
                        md , maz , o ).solve() , 2022 , "HDA*[AZ]" + mt );
  const AbstractStateDistribution< M > ma( md );
  check_solution( md , HDAStar< M , decltype( ma ) , Executor >(
                        md , ma , o ).solve() , 2022 , "HDA*[A]" + mt );
  for( const auto & [ planes , split ] : { std::pair( 1u , 1u ) ,
                                           std::pair( 3u , 1u ) ,
                                           std::pair( 1u , 4u ) ,
                                           HyperplaneDistribution< M >::
                                            thickness( md , p ) } ) {
   const HyperplaneDistribution< M > mh( md , 1 , planes , split );
   check_solution( md , HDAStar< M , decltype( mh ) , Executor >(
                         md , mh , o ).solve() , 2022 ,
                   "HDA*[Hyperplane] d " + std::to_string( planes ) + "/" +
                   std::to_string( split ) + mt );
   }

  const auto lb = random_board( 60 , 40 , 0.3 , 2 , 8 , GridCost::life );
  const Grid< 8 > lg( lb , 10 , 8 );
  const AbstractZobristDistribution< Grid< 8 > > lz( lg );
  check_solution( lg , HDAStar< Grid< 8 > , decltype( lz ) , Executor >(
                        lg , lz , o ).solve() , board_dijkstra( lb ) ,
                  "HDA*[AZ] life board 8, p " + std::to_string( p ) );
  }

 const auto hda = []( const EightPuzzle & d , const ParallelOptions & o ) {
  const ZobristDistribution< EightPuzzle > z( d );
  return( HDAStar< EightPuzzle , decltype( z ) , Executor >( d , z , o )
          .solve() );
  };
 ParallelOptions o;
 o.threads = 8;
 check_astar_edges( o , hda , "HDA* 8 workers" );
 o.threads = 0;
 o.batch = 0;
 o.flush_period = 0;
 check_astar_edges( o , hda , "HDA* parameters 0" );
 o = ParallelOptions();
 o.threads = 3;
 o.batch = 1;
 o.flush_period = 1;
 check_astar_edges( o , hda , "HDA* batches of 1" );
 const auto pra = []( const EightPuzzle & d , const HDAOptions & x ) {
  const ZobristDistribution< EightPuzzle > z( d );
  return( HDAStar< EightPuzzle , decltype( z ) , Executor ,
                   BucketOpenList< Node< EightPuzzle::state_type , int > > ,
                   LockedChannelsOf< Executor > >( d , z , x ).solve() );
  };
 HDAOptions x;
 x.threads = 8;
 x.sync_send = true;
 x.outsource = 1;
 check_astar_edges( x , pra , "PRA* with lending, 8 workers" );
 check_rounding< Executor >();
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// HDA* on the InterleavedExecutor: the cases of test_hda(), and, on the
// 15-puzzle, the same counters at every run, for 1 to 8 workers and slices
// of 1 and 64 turns

void test_hda_interleaved( const std::string & data )
{
 test_hda< InterleavedExecutor >( data );
 const auto inst = korf( data );
 const auto & ki = inst[ easy_korf[ 0 ] - 1 ];
 const FifteenPuzzle d( ki.board );
 const ZobristDistribution< FifteenPuzzle > z( d );
 for( unsigned p : { 1u , 2u , 4u , 8u } )
  for( unsigned slice : { 1u , 64u } ) {
   const std::string tag = " p " + std::to_string( p ) + ", slice " +
                           std::to_string( slice );
   ParallelOptions o;
   o.threads = p;
   InterleavedExecutor ex( p , slice );
   HDAStar< FifteenPuzzle , decltype( z ) , InterleavedExecutor > s( d , z ,
                                                                    o );
   s.set_executor( ex );
   const auto a = s.solve();
   const auto b = s.solve();
   check_solution( d , a , ki.cost , "HDA*[Z] interleaved" + tag );
   check( a.stats.expanded_by == b.stats.expanded_by ,
          "HDA*[Z] interleaved, the same expansions per worker at every "
          "run" + tag );
   }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// SPA* with 1 to 8 workers, on the given runtime

template< class Executor >
void test_spa( const std::string & data )
{
 const auto inst = korf( data );
 for( unsigned p : { 1u , 2u , 3u , 8u } ) {
  ParallelOptions o;
  o.threads = p;
  for( int id : { easy_korf[ 0 ] , easy_korf[ 1 ] } ) {
   const auto & ki = inst[ id - 1 ];
   const FifteenPuzzle d( ki.board );
   check_solution( d , SPAStar< FifteenPuzzle , Executor >( d , o ).solve() ,
                   ki.cost , "SPA* p " + std::to_string( p ) + ", Korf #" +
                             std::to_string( id ) );
   }
  auto rg = romania( Arad );
  check_solution( rg , SPAStar< ExplicitGraph< int > , Executor >( rg , o )
                        .solve() , 418 ,
                  "SPA* Romania, p " + std::to_string( p ) );
  const SequenceAlignment<> md( fasta( data + "/msa/easy/test0.tfa" ) );
  check_solution( md , SPAStar< SequenceAlignment<> , Executor >( md , o )
                        .solve() , 1741 ,
                  "SPA* MSA test0, p " + std::to_string( p ) );
  }

 const auto spa = []( const EightPuzzle & d , const ParallelOptions & o ) {
  return( SPAStar< EightPuzzle , Executor >( d , o ).solve() );
  };
 ParallelOptions o;
 o.threads = 8;
 check_astar_edges( o , spa , "SPA* 8 workers" );
 o.threads = 0;
 check_astar_edges( o , spa , "SPA* 0 workers" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// MultiQueue A* with 1 to 8 workers, on the given runtime; on Korf's
// instances also with the stickiness 4 and 16 and the decrements of the
// counter gathered 8 at a time, on an executor lent to all the searches

template< class Executor >
void test_mqa( const std::string & data )
{
 const auto inst = korf( data );
 for( unsigned p : { 1u , 2u , 3u , 8u } ) {
  ParallelOptions o;
  o.threads = p;
  Executor ex( p );
  for( int id : { easy_korf[ 0 ] , easy_korf[ 1 ] } ) {
   const auto & ki = inst[ id - 1 ];
   const FifteenPuzzle d( ki.board );
   check_solution( d , MQAStar< FifteenPuzzle , Executor >( d , o ).solve() ,
                   ki.cost , "MQA* p " + std::to_string( p ) + ", Korf #" +
                             std::to_string( id ) );
   for( const unsigned s : { 4u , 16u } ) {
    ParallelOptions x = o;
    x.stickiness = s;
    x.pending_batch = 8;
    MQAStar< FifteenPuzzle , Executor > m( d , x );
    m.set_executor( ex );
    check_solution( d , m.solve() , ki.cost , "MQA* p " +
                    std::to_string( p ) + ", stickiness " +
                    std::to_string( s ) + ", pending 8, Korf #" +
                    std::to_string( id ) );
    }
   }
  auto rg = romania( Arad );
  check_solution( rg , MQAStar< ExplicitGraph< int > , Executor >( rg , o )
                        .solve() , 418 ,
                  "MQA* Romania, p " + std::to_string( p ) );
  const SequenceAlignment<> md( fasta( data + "/msa/easy/test0.tfa" ) );
  check_solution( md , MQAStar< SequenceAlignment<> , Executor >( md , o )
                        .solve() , 1741 ,
                  "MQA* MSA test0, p " + std::to_string( p ) );
  }

 const auto mqa = []( const EightPuzzle & d , const ParallelOptions & o ) {
  return( MQAStar< EightPuzzle , Executor >( d , o ).solve() );
  };
 ParallelOptions o;
 o.threads = 8;
 check_astar_edges( o , mqa , "MQA* 8 workers" );
 o.threads = 0;
 check_astar_edges( o , mqa , "MQA* 0 workers" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// SafePBNF with 1 to 8 workers, on the given runtime; in a light run [see
// light_run()] with 1 and 3 workers, on the walk of fifteen_cases() and on
// grids of 100 by 60 cells

template< class Executor >
void test_pbnf( const std::string & data )
{
 const auto fifteen = fifteen_cases( korf( data ) , 2 );
 const int gw = light_run() ? 100 : 300 , gh = light_run() ? 60 : 200;
 for( unsigned p : case_workers( { 1 , 2 , 3 , 8 } , { 1 , 3 } ) ) {
  PBNFOptions o;
  o.threads = p;
  for( const auto & ki : fifteen ) {
   const FifteenPuzzle d( ki.board );
   check_solution( d , SafePBNF< FifteenPuzzle , Executor >( d , o ).solve() ,
                   ki.cost , "SafePBNF p " + std::to_string( p ) + ", " +
                             ki.name );
   PBNFOptions u = o;
   u.safe = false;
   check_solution( d , SafePBNF< FifteenPuzzle , Executor >( d , u ).solve() ,
                   ki.cost , "PBNF p " + std::to_string( p ) + ", " +
                             ki.name );
   }
  for( std::uint64_t seed : { 2u , 3u } ) {
   const auto m = GridMap::random( gw , gh , 0.25 , seed );
   const Grid< 4 > g4( m , 0 , gh - 1 , gw - 1 , gh - 1 , 100 , 10 );
   const auto r4 = astar( Blind< Grid< 4 > >{ g4 } );
   if( r4.solved() )
    check_solution( g4 , SafePBNF< Grid< 4 > , Executor >( g4 , o ).solve() ,
                    r4.cost , "SafePBNF grid 4, p " + std::to_string( p ) );
   if( r4.solved() && ( p == 1 ) ) {
    // one worker is deterministic: the offset of the keys of the nblocks
    // changes no expansion, and the worker never sleeps
    using Plain = BucketOpenList< Node< state_t< Grid< 4 > > , int > >;
    const auto a = SafePBNF< Grid< 4 > , Executor >( g4 , o ).solve();
    const auto b = SafePBNF< Grid< 4 > , Executor , Plain >( g4 , o ).solve();
    check( ( a.cost == b.cost ) && ( a.stats.expanded == b.stats.expanded ) &&
           ( a.stats.generated == b.stats.generated ) &&
           ( a.stats.locks == b.stats.locks ) && ( a.stats.locks > 0 ) &&
           ( a.stats.sleeps == 0 ) ,
           "SafePBNF grid 4, p 1, the same search with plain buckets" );
    }
   const Grid< 8 > g8( m , 0 , gh - 1 , gw - 1 , gh - 1 , 100 , 10 );
   const auto r8 = astar( Blind< Grid< 8 > >{ g8 } );
   if( r8.solved() )
    check_solution( g8 , SafePBNF< Grid< 8 > , Executor >( g8 , o ).solve() ,
                    r8.cost , "SafePBNF grid 8, p " + std::to_string( p ) );
   PBNFOptions u = o;
   u.safe = false;
   if( r4.solved() )
    check_solution( g4 , SafePBNF< Grid< 4 > , Executor >( g4 , u ).solve() ,
                    r4.cost , "PBNF grid 4, p " + std::to_string( p ) );
   }
  using M = SequenceAlignment<>;
  const M md( fasta( data + "/msa/easy/test3.tfa" ) , pam250 , 4 , 5 );
  check_solution( md , SafePBNF< M , Executor >( md , o ).solve() , 2022 ,
                  "SafePBNF MSA test3, p " + std::to_string( p ) );
  const auto lb = random_board( 60 , 40 , 0.3 , 3 , 4 , GridCost::life );
  const Grid< 4 > lg( lb , 10 , 8 );
  check_solution( lg , SafePBNF< Grid< 4 > , Executor >( lg , o ).solve() ,
                  int( std::lround( board_dijkstra( lb ) ) ) ,
                  "SafePBNF life board 4, p " + std::to_string( p ) );
  }

 GridMap m( 60 , 60 );
 for( int y = 0 ; y < 60 ; ++y )
  m.set_cost( 30 , y , 0 );
 const Grid< 4 > g( m , 0 , 0 , 59 , 59 , 100 , 7 );
 PBNFOptions o;
 o.threads = 4;
 check( SafePBNF< Grid< 4 > , Executor >( g , o ).solve().status ==
        Status::unsolvable , "SafePBNF proves the wall unsolvable" );

 const auto pbnf = []( const EightPuzzle & d , const PBNFOptions & x ) {
  return( SafePBNF< EightPuzzle , Executor >( d , x ).solve() );
  };
 o.threads = 8;
 check_astar_edges( o , pbnf , "SafePBNF 8 workers" );
 o.threads = 0;
 check_astar_edges( o , pbnf , "SafePBNF 0 workers" );
 o.safe = false;
 check_astar_edges( o , pbnf , "PBNF 0 workers" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// PA*SE with 1 to 8 workers: every state is expanded at most once; the
// grid of 100 by 60 cells and the walk of 50 moves of the 15-puzzle keep
// the case short without optimization and under the sanitizers

template< class Executor >
void test_pase( const std::string & )
{
 // a key b g + a h of 2^32 + 2, with the weight 3, refused in every
 // build instead of being cut to 2
 {
  struct Huge : Grid< 4 > {
   using Grid< 4 >::Grid;
   [[nodiscard]] int heuristic( std::uint32_t ) const noexcept {
    return( 1431655766 );
    }
   };
  const GridMap open3( 3 , 3 );
  const Huge hg( open3 , 0 , 0 , 2 , 2 );
  PASEOptions w3;
  w3.weight = 3;
  bool refused = false;
  try {
   static_cast< void >( PASE< Huge , Executor >( hg , w3 ).solve() );
   }
  catch( const std::overflow_error & ) {
   refused = true;
   }
  check( refused , "PA*SE refuses a key b g + a h above 2^32" );
  }
 const FifteenPuzzle d( random_walk< FifteenPuzzle >( 50 , 3 ) );
 const int cost = astar( d ).cost;
 const EightPuzzle e8( random_walk< EightPuzzle >( 40 , 3 ) );
 const int cost8 = astar( e8 ).cost;
 const EightPuzzle any( EightPuzzle::korf_goal() );
 const auto dist = eight_distances( any );
 const std::size_t stride = light_run() ? 27021 : 9007;  // 7 or 21 states
 for( unsigned p : case_workers( { 1 , 2 , 3 , 8 } , { 1 , 3 } ) ) {
  PASEOptions o;
  o.threads = p;
  std::size_t k = 0;
  for( const auto & [ s , dst ] : dist ) {
   if( ( k++ % stride ) != 0 )
    continue;
   const EightPuzzle d( EightPuzzle::unpack( s ) );
   const auto sol = PASE< EightPuzzle , Executor >( d , o ).solve();
   if( ! sol.solved() || ( sol.cost != dst ) )
    check_solution( d , sol , dst , "PA*SE 8-puzzle, p " +
                                    std::to_string( p ) );
   }
  check( failures == 0 , "PA*SE on the states of the 8-puzzle, p " +
                         std::to_string( p ) );

  const auto m = GridMap::random( 100 , 60 , 0.25 , 3 );
  const Grid< 8 > g8( m , 0 , 59 , 99 , 59 );
  const auto r8 = astar( Blind< Grid< 8 > >{ g8 } );
  const SlowDomain< Grid< 8 > > slow( g8 , 2000 );
  if( r8.solved() ) {
   check_solution( g8 , PASE< Grid< 8 > , Executor >( g8 , o ).solve() ,
                   r8.cost , "PA*SE grid 8, p " + std::to_string( p ) );
   const auto ss = PASE< SlowDomain< Grid< 8 > > , Executor >( slow , o )
                    .solve();
   check_solution( slow , ss , r8.cost , "PA*SE slow grid 8, p " +
                                          std::to_string( p ) );
   check( ss.stats.reexpanded == 0 , "PA*SE expands each state once" );
   }
  const auto lb = random_board( 60 , 40 , 0.3 , 1 , 8 , GridCost::life );
  const Grid< 8 > lg( lb );
  check_solution( lg , PASE< Grid< 8 > , Executor >( lg , o ).solve() ,
                  board_dijkstra( lb ) , "PA*SE life board 8, p " +
                                         std::to_string( p ) );

  o.eps = 1.5;
  const auto se = PASE< FifteenPuzzle , Executor >( d , o ).solve();
  check( se.solved() && ( se.cost >= cost ) && ( se.cost <= 1.5 * cost ) ,
         "PA*SE eps 1.5 within the bound, p " + std::to_string( p ) );

  // wPA*SE: the weight in the keys, eps raised to it, and the scan of all
  // of OPEN; with integer costs a weight of 1.3 is taken as 333 / 256. The
  // scan of all of OPEN costs up to |OPEN| tests of safety per selection,
  // under the lock, and with more workers than cores it may expand states
  // far down OPEN, several times as many as with a bounded scan: it runs on
  // the 8-puzzle, and the bounded scan on the 15-puzzle and the grid
  for( double w : { 1.3 , 2.0 , 3.0 } )
   for( std::size_t k : { std::size_t( 64 ) , std::size_t( 0 ) } ) {
    PASEOptions ow;
    ow.threads = p;
    ow.weight = w;
    ow.candidates = k;
    const std::string tag = "wPA*SE w " + std::to_string( w ) + " scan " +
                            std::to_string( k ) + " within the bound, p " +
                            std::to_string( p );
    if( k == 0 ) {
     const auto se8 = PASE< EightPuzzle , Executor >( e8 , ow ).solve();
     check( se8.solved() && ( se8.cost >= cost8 ) &&
            ( se8.cost <= w * cost8 ) && ( se8.stats.reexpanded == 0 ) ,
            tag + ", 8-puzzle" );
     continue;
     }
    const auto sw = PASE< FifteenPuzzle , Executor >( d , ow ).solve();
    check( sw.solved() && ( sw.cost >= cost ) &&
           ( sw.cost <= w * cost ) && ( sw.stats.reexpanded == 0 ) , tag );
    if( r8.solved() ) {
     const auto gw = PASE< Grid< 8 > , Executor >( g8 , ow ).solve();
     check( gw.solved() && ( gw.cost <= w * r8.cost + 1e-9 ) ,
            "wPA*SE grid 8 w " + std::to_string( w ) + ", p " +
            std::to_string( p ) );
     }
    }
  }

 GridMap m( 40 , 40 );
 for( int y = 0 ; y < 40 ; ++y )
  m.set_cost( 20 , y , 0 );
 const Grid< 8 > g( m , 0 , 0 , 39 , 39 );
 PASEOptions o;
 o.threads = 4;
 check( PASE< Grid< 8 > , Executor >( g , o ).solve().status ==
        Status::unsolvable , "PA*SE proves the wall unsolvable" );

 const auto pase = []( const EightPuzzle & d , const PASEOptions & x ) {
  return( PASE< EightPuzzle , Executor >( d , x ).solve() );
  };
 o.threads = 8;
 check_astar_edges( o , pase , "PA*SE 8 workers" );
 o.threads = 0;
 check_astar_edges( o , pase , "PA*SE 0 workers" );
 }

/*--------------------------------------------------------------------------*/
// the Domain D whose k-th call of the callback where, counted over all
// the workers, throws std::domain_error: an expansion (and, if D is an
// EdgeDomain, an evaluation of an edge), a heuristic, which then gives the
// h of each successor, or a goal test

enum class ThrowIn { successors , heuristic , goal };

template< class D >
class ThrowingDomain {

 public:

 using state_type = state_t< D >;
 using cost_type = cost_t< D >;

 ThrowingDomain( const D & d , std::atomic< std::uint64_t > & calls ,
                 std::uint64_t k , ThrowIn where = ThrowIn::successors )
  : f_d( d ) , f_calls( calls ) , f_k( k ) , f_where( where ) {}

 [[nodiscard]] state_type initial_state( void ) const {
  return( f_d.initial_state() );
  }
 [[nodiscard]] bool is_goal( const state_type & s ) const {
  if( f_where == ThrowIn::goal )
   tick();
  return( f_d.is_goal( s ) );
  }
 [[nodiscard]] std::uint64_t hash( const state_type & s ) const {
  return( f_d.hash( s ) );
  }
 [[nodiscard]] cost_type heuristic( const state_type & s ) const {
  if( f_where == ThrowIn::heuristic )
   tick();
  return( f_d.heuristic( s ) );
  }
 template< class F >
 void for_each_successor( const state_type & s , cost_type h , F && f ) const
 {
  if( f_where == ThrowIn::successors )
   tick();
  if( f_where != ThrowIn::heuristic ) {
   f_d.for_each_successor( s , h , std::forward< F >( f ) );
   return;
   }
  f_d.for_each_successor( s , h , [ & ]( const state_type & t , cost_type c ,
                                         cost_type ) {
   f( t , c , heuristic( t ) );
   } );
  }
 template< class F >
 void for_each_predecessor( const state_type & s , F && f ) const
  requires PredecessorDomain< D > {
  f_d.for_each_predecessor( s , std::forward< F >( f ) );
  }
 template< class F >
 void for_each_action( const state_type & s , F && f ) const
  requires EdgeDomain< D > {
  f_d.for_each_action( s , std::forward< F >( f ) );
  }
 template< class F >
 void evaluate_edge( const state_type & s , cost_type h , std::size_t a ,
                     F && f ) const requires EdgeDomain< D > {
  if( f_where == ThrowIn::successors )
   tick();
  f_d.evaluate_edge( s , h , a , std::forward< F >( f ) );
  }
 [[nodiscard]] std::size_t num_nblocks( void ) const {
  return( f_d.num_nblocks() );
  }
 [[nodiscard]] std::size_t nblock( const state_type & s ) const {
  return( f_d.nblock( s ) );
  }
 template< class F >
 void for_each_nblock_successor( std::size_t b , F && f ) const {
  f_d.for_each_nblock_successor( b , std::forward< F >( f ) );
  }
 [[nodiscard]] cost_type pairwise_heuristic( const state_type & s ,
                                             const state_type & t ) const {
  return( f_d.pairwise_heuristic( s , t ) );
  }

 private:

 void tick( void ) const {
  if( ++f_calls == f_k )
   throw( std::domain_error( "ThrowingDomain: call " +
                             std::to_string( f_k ) ) );
  }

 const D & f_d;
 std::atomic< std::uint64_t > & f_calls;
 std::uint64_t f_k;
 ThrowIn f_where;

 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// an observer whose k-th expansion, counted over all the workers, throws
// std::domain_error

struct ThrowingObserver : NullObserver {

 std::atomic< std::uint64_t > * calls = nullptr;
 std::uint64_t k = 0;

 template< class S , class C >
 void on_expand( unsigned , const S & , C , C , C ) {
  if( ++*calls == k )
   throw( std::domain_error( "ThrowingObserver::on_expand" ) );
  }

 template< class S , class C >
 void on_expand( unsigned w , const S & s , C g , C h , C f , const S * ) {
  on_expand( w , s , g , h , f );
  }

 };

/*--------------------------------------------------------------------------*/
// an expansion, a heuristic or a goal test that throws in a worker of the
// parallel searches of a Domain, or an observer that throws: the search
// ends, the other workers too, and solve() throws the exception again

// the searches that can be named on the executor X
template< class X >
concept farm_on = requires { typename FarmAStar< Grid< 8 > , X >; };
template< class X >
concept hda_on = requires {
 typename HDAStar< Grid< 8 > , StateHashDistribution< Grid< 8 > > , X >; };
template< class X >
concept spa_on = requires { typename SPAStar< Grid< 8 > , X >; };

template< class Executor >
void test_astar_throw( const std::string & )
{
 // the searches whose workers wait for each other take the executors that
 // run them all at once, that of oneTBB too [see ConcurrentExecutor]
 static_assert( farm_on< Executor > && hda_on< Executor > &&
                spa_on< Executor > );
#ifdef ADS_WITH_TBB
 static_assert( farm_on< ADS::TBBExecutor > && hda_on< ADS::TBBExecutor > &&
                spa_on< ADS::TBBExecutor > );
#endif
 const auto m = GridMap::random( 100 , 60 , 0.25 , 3 );
 const Grid< 8 > g( m , 0 , 59 , 99 , 59 );
 using T = ThrowingDomain< Grid< 8 > >;
 for( const ThrowIn where : { ThrowIn::successors , ThrowIn::heuristic ,
                              ThrowIn::goal } )
 for( const std::uint64_t k : { std::uint64_t( 1 ) , std::uint64_t( 40 ) } )
  for( const unsigned p : { 2u , 4u } ) {
   std::atomic< std::uint64_t > calls{ 0 };
   const T d( g , calls , k , where );
   const std::string tag = std::string( where == ThrowIn::successors
                                        ? ", expansion " :
                                        where == ThrowIn::heuristic
                                        ? ", heuristic " : ", goal test " ) +
                           std::to_string( k ) + ", p " +
                           std::to_string( p );
   ParallelOptions o;
   o.threads = p;
   const auto run = [ & ]( const std::string & name , auto && solve ) {
    calls = 0;
    check( throws_domain_error( solve , name + tag ) ,
           "the exception of " + name + tag );
    };
   run( "HDA*" , [ & ] {
    const StateHashDistribution< T > z( d );
    return( HDAStar< T , decltype( z ) , Executor >( d , z , o ).solve() );
    } );
   run( "SPA*" , [ & ] {
    return( SPAStar< T , Executor >( d , o ).solve() );
    } );
   run( "MQA*" , [ & ] {
    return( MQAStar< T , Executor >( d , o ).solve() );
    } );
   run( "MultiA*" , [ & ] {
    return( MultiAStar< T , Executor >( d , o ).solve() );
    } );
   run( "PA*SE" , [ & ] {
    PASEOptions po;
    po.threads = p;
    return( PASE< T , Executor >( d , po ).solve() );
    } );
   run( "PBNF" , [ & ] {
    PBNFOptions bo;
    bo.threads = p;
    return( SafePBNF< T , Executor >( d , bo ).solve() );
    } );
   run( "FarmA*" , [ & ] {
    FarmOptions fo;
    fo.threads = p;
    return( FarmAStar< T , Executor >( d , fo ).solve() );
    } );
   run( "HD-LPA*" , [ & ] {
    HDLPAOptions lo;
    lo.threads = p;
    const StateHashDistribution< T > z( d );
    return( HDLPAStar< T , decltype( z ) , Executor >( d , z , lo )
            .solve() );
    } );
   // with 30 inline expansions, the k-th expansion throws in the inline
   // start for k = 1 and in the workers after it for k = 40
   run( "HD-LPA* inline" , [ & ] {
    HDLPAOptions lo;
    lo.threads = p;
    lo.inline_work = 30;
    const StateHashDistribution< T > z( d );
    return( HDLPAStar< T , decltype( z ) , Executor >( d , z , lo )
            .solve() );
    } );
   run( "TDS" , [ & ] {
    TDSOptions to;
    to.threads = p;
    const StateHashDistribution< T > z( d );
    return( TDS< T , decltype( z ) , Executor >( d , z , to ).solve() );
    } );
   run( "parallel GBFS" , [ & ] {
    ParallelGreedyOptions go;
    go.threads = p;
    return( ParallelGreedy< T , Executor >( d , go ).solve() );
    } );
   run( "HDGBFS" , [ & ] {
    ParallelGreedyOptions go;
    go.threads = p;
    const StateHashDistribution< T > z( d );
    return( HDGBFS< T , decltype( z ) , Executor >( d , z , go ).solve() );
    } );
   run( "PSDD" , [ & ] {
    PSDDOptions so;
    so.threads = p;
    return( PSDD< T , Executor >( d , so ).solve() );
    } );
   }

 // an observer that throws at the k-th expansion of the workers
 for( const std::uint64_t k : { std::uint64_t( 1 ) , std::uint64_t( 40 ) } )
  for( const unsigned p : { 2u , 4u } ) {
   std::atomic< std::uint64_t > calls{ 0 };
   ThrowingObserver ob;
   ob.calls = & calls;
   ob.k = k;
   ParallelOptions o;
   o.threads = p;
   const std::string tag = ", observer " + std::to_string( k ) + ", p " +
                           std::to_string( p );
   const auto run = [ & ]( const std::string & name , auto && solve ) {
    calls = 0;
    check( throws_domain_error( solve , name + tag ) ,
           "the exception of " + name + tag );
    };
   using G = Grid< 8 >;
   run( "HDA*" , [ & ] {
    const StateHashDistribution< G > z( g );
    HDAStar< G , StateHashDistribution< G > , Executor , search_open_t< G > ,
             ADS::ChannelsOf< Executor > , ClosedSlots::index ,
             ThrowingObserver > a( g , z , o );
    a.set_observer( ob );
    return( a.solve() );
    } );
   run( "SPA*" , [ & ] {
    SPAStar< G , Executor , HeapOpenList< Node< std::uint32_t , double > > ,
             ThrowingObserver > a( g , o );
    a.set_observer( ob );
    return( a.solve() );
    } );
   }

 // the searches that evaluate the edges of an expansion in parallel: an
 // evaluation that throws, in the master or in a helper
 const SlowEdgeDomain< Grid< 8 > > se( g , EdgeWork{} );
 using E = ThrowingDomain< SlowEdgeDomain< Grid< 8 > > >;
 for( const std::uint64_t k : { std::uint64_t( 1 ) , std::uint64_t( 2 ) ,
                                std::uint64_t( 3 ) , std::uint64_t( 40 ) ,
                                std::uint64_t( 41 ) } )
  for( const unsigned p : { 2u , 4u } ) {
   std::atomic< std::uint64_t > calls{ 0 };
   const E d( se , calls , k );
   const std::string tag = ", evaluation " + std::to_string( k ) +
                           ", p " + std::to_string( p );
   const auto run = [ & ]( const std::string & name , auto && solve ) {
    calls = 0;
    check( throws_domain_error( solve , name + tag ) ,
           "the exception of " + name + tag );
    };
   run( "PWA*" , [ & ] {
    PWAStarOptions po;
    po.threads = p;
    return( PWAStar< E , Executor >( d , po ).solve() );
    } );
   run( "ePA*SE" , [ & ] {
    EPASEOptions eo;
    eo.threads = p;
    return( EPASE< E , Executor >( d , eo ).solve() );
    } );
   if constexpr( LazyEdgeDomain< E > )
    run( "MPLP" , [ & ] {
     MPLPOptions mo;
     mo.threads = p;
     return( MPLP< E , Executor >( d , mo ).solve() );
     } );
   }
 }

/*--------------------------------------------------------------------------*/
// the pools of the parallel schemes: both model WorkPool, and a tree of
// 3 roots whose nodes of depth below 12 have 2 children, processed by p
// workers through each pool (the MultiQueue ended by a PendingCount, the
// frontier by itself), is processed node by node once, with the bounds
// popped not below the least bound of the pool when it is known; the
// entries pushed and not popped are the leftovers

template< class Executor >
void test_pools( const std::string & )
{
 using MQ = MultiQueuePool< long , unsigned >;
 using SP = StealPool< long , long , unsigned >;
 static_assert( WorkPool< MQ > && WorkPool< SP > );
 static_assert( ChoosingPool< SP , std::size_t ( * )( std::size_t ) > );
 static_assert( ! ChoosingPool< MQ , std::size_t ( * )( std::size_t ) > );
 constexpr unsigned D = 12;
 constexpr std::uint64_t all = 3 * ( ( std::uint64_t( 1 ) << ( D + 1 ) ) -
                                     1 );
 for( const unsigned p : { 1u , 2u , 4u , 8u } ) {
  const std::string tag = ", p " + std::to_string( p );
  {  // the MultiQueue, ended by the count of the scheme
   MQ q( p , 7 );
   PendingCount pending( 3 );
   for( unsigned r = 0 ; r < 3 ; ++r )
    q.push( p , 0 , {} , 0u );
   std::atomic< std::uint64_t > done{ 0 };
   std::atomic< bool > over{ false };
   run_workers( static_cast< Executor * >( nullptr ) , p ,
                [ & ]( unsigned i ) {
    std::vector< typename MQ::entry_type > kids;
    while( ! over.load( std::memory_order_acquire ) ) {
     auto e = q.pop( i );
     if( ! e ) {
      if( pending.none() )
       over.store( true , std::memory_order_release );
      continue;
      }
     done.fetch_add( 1 , std::memory_order_relaxed );
     kids.clear();
     if( e->item < D )
      for( int c = 0 ; c < 2 ; ++c )
       kids.push_back( { e->key + 1 , e->item + 1 } );
     ( void ) pending.replace( kids.size() );
     q.push_all( i , kids.begin() , kids.end() );
     }
    } );
   check( done.load() == all , "MultiQueuePool processes every node" +
          tag );
   check( q.empty() && ( q.leftovers( []( auto && ) {} ) == 0 ) ,
          "MultiQueuePool is empty at the end" + tag );
   for( unsigned r = 0 ; r < 5 ; ++r )
    q.push( 0 , long( r ) , {} , r );
   check( q.leftovers( []( auto && ) {} ) == 5 ,
          "MultiQueuePool gives its leftovers" + tag );
   }
  {  // the frontier of work stealing, which tells the end itself
   SP f( p , 7 );
   for( unsigned r = 0 ; r < 3 ; ++r )
    f.push( r % p , 0 , 0 , 0u );
   std::atomic< std::uint64_t > done{ 0 };
   std::atomic< bool > below{ false };
   Executor ex( p );
   f.run( ex , [ & ]( std::size_t i ) {
    while( auto e = f.pop( i ) ) {
     done.fetch_add( 1 , std::memory_order_relaxed );
     if( const auto b = f.min_bound( i ) ; b && ( *b < e->bound ) )
      below.store( true , std::memory_order_relaxed );
     if( e->item < D )
      for( int c = 0 ; c < 2 ; ++c )
       f.push( i , e->key + 1 , e->bound + 1 , e->item + 1 );
     }
    } );
   check( done.load() == all , "StealPool processes every node" + tag );
   check( ! below.load() , "StealPool pops the least bound of its queue" +
          tag );
   check( f.empty() && ( f.leftovers( []( auto && ) {} ) == 0 ) ,
          "StealPool is empty at the end" + tag );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- INSTANTIATIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

template void test_hda< ADS::ThreadPool >( const std::string & );
template void test_hda< InterleavedExecutor >( const std::string & );
template void test_spa< ADS::ThreadPool >( const std::string & );
template void test_mqa< ADS::ThreadPool >( const std::string & );
template void test_pbnf< ADS::ThreadPool >( const std::string & );
template void test_pase< ADS::ThreadPool >( const std::string & );
template void test_astar_throw< ADS::ThreadPool >( const std::string & );
template void test_pools< ADS::ThreadPool >( const std::string & );
#ifdef PBEFS_HAS_OPENMP
 template void test_hda< ADS::OpenMPExecutor >( const std::string & );
 template void test_spa< ADS::OpenMPExecutor >( const std::string & );
 template void test_mqa< ADS::OpenMPExecutor >( const std::string & );
 template void test_pbnf< ADS::OpenMPExecutor >( const std::string & );
 template void test_pase< ADS::OpenMPExecutor >( const std::string & );
 template void test_astar_throw< ADS::OpenMPExecutor >(
  const std::string & );
 template void test_pools< ADS::OpenMPExecutor >( const std::string & );
#endif
#ifdef PBEFS_HAS_FASTFLOW
 template void test_hda< ADS::FastFlowExecutor >( const std::string & );
 template void test_pbnf< ADS::FastFlowExecutor >( const std::string & );
 template void test_pase< ADS::FastFlowExecutor >( const std::string & );
#endif

/*--------------------------------------------------------------------------*/
/*------------------------- End File parallel.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
