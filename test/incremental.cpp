/*--------------------------------------------------------------------------*/
/*-------------------------- File incremental.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the incremental
 * searches: LPA* and D* Lite on grids, gridworlds and digraphs whose costs
 * change, and HD-LPA* and HD-D* Lite on the workers of HDA*.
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
// true if the path of sol is one of d from the start to a goal of the cost
// of sol and of the cost of A* from scratch, or if both find none

template< class D , class S >
static bool same_as_astar( const D & d , const S & sol )
{
 const auto a = astar( d );
 if( a.solved() != sol.solved() )
  return( false );
 if( ! a.solved() )
  return( true );
 if( ! same_cost( sol.cost , a.cost ) || sol.path.empty() ||
     ! ( sol.path.front() == d.initial_state() ) ||
     ! d.is_goal( sol.path.back() ) )
  return( false );
 cost_t< D > sum = 0;
 for( std::size_t i = 1 ; i < sol.path.size() ; ++i ) {
  cost_t< D > best = infinite_cost< cost_t< D > >();
  d.for_each_successor( sol.path[ i - 1 ] , d.heuristic( sol.path[ i - 1 ] ) ,
                        [ & ]( const state_t< D > & t , cost_t< D > c ,
                               cost_t< D > ) {
   if( ( t == sol.path[ i ] ) && ( c < best ) )
    best = c;
   } );
  if( best == infinite_cost< cost_t< D > >() )
   return( false );
  sum += best;
  }
 return( same_cost( sum , sol.cost ) );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// a random digraph of 6 to 25 nodes, out-degrees 1 to 3, costs 1 to 5, 1 to
// 3 goals among the candidates cands (the goals and two more nodes), whose
// hop distance is h, or h = 0 in a quarter of them, as in the simulator of
// the design of HD-LPA*

static DynamicGraph< int > random_digraph( std::mt19937_64 & r ,
                                           std::vector< std::uint32_t > &
                                           cands )
{
 const auto n = std::uint32_t( 6 + random_below( r , 20 ) );
 DynamicGraph< int > g( n , 0 );
 for( std::uint32_t u = 0 ; u < n ; ++u ) {
  const auto d = 1 + random_below( r , 3 );
  for( std::uint64_t k = 0 ; k < d ; ++k ) {
   const auto v = std::uint32_t( random_below( r , n ) );
   if( v != u )
    g.add_edge( u , v , 1 + int( random_below( r , 5 ) ) );
   }
  }
 cands.clear();
 const auto goals = 1 + random_below( r , 3 );
 for( std::uint64_t k = 0 ; k < goals + 2 ; ++k ) {
  const auto t = std::uint32_t( 1 + random_below( r , n - 1 ) );
  if( std::find( cands.begin() , cands.end() , t ) == cands.end() )
   cands.push_back( t );
  }
 for( std::size_t k = 0 ; ( k < goals ) && ( k < cands.size() ) ; ++k )
  g.set_goal( cands[ k ] , true );
 // the hop distance to the nearest candidate, over all the arcs
 std::vector< int > hop( n , -1 );
 std::vector< std::uint32_t > q( cands );
 for( const auto t : cands )
  hop[ t ] = 0;
 std::vector< std::vector< std::uint32_t > > in( n );
 for( std::size_t e = 0 ; e < g.edges() ; ++e )
  in[ g.head( e ) ].push_back( g.tail( e ) );
 for( std::size_t i = 0 ; i < q.size() ; ++i )
  for( const auto u : in[ q[ i ] ] )
   if( hop[ u ] < 0 ) {
    hop[ u ] = hop[ q[ i ] ] + 1;
    q.push_back( u );
    }
 const bool zero = random_below( r , 4 ) == 0;
 for( std::uint32_t v = 0 ; v < n ; ++v )
  g.set_heuristic( v , zero || ( hop[ v ] < 0 ) ? 0 : hop[ v ] );
 g.drain_events( []( const auto & ) {} );
 return( g );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the changes of an episode of a random digraph: 1 to 4 arcs, a fifth of
// them removed and the others given a cost of 1 to 5, and, if goals, a
// candidate that becomes a goal or stops being one, keeping one at least

static void digraph_change( DynamicGraph< int > & g ,
                            const std::vector< std::uint32_t > & cands ,
                            bool goals , std::mt19937_64 & r )
{
 const auto k = 1 + random_below( r , 4 );
 for( std::uint64_t j = 0 ; j < k ; ++j ) {
  const auto e = random_below( r , g.edges() );
  g.set_cost( e , random_below( r , 5 ) == 0 ? infinite_cost< int >()
                  : 1 + int( random_below( r , 5 ) ) );
  }
 if( goals ) {
  const auto t = cands[ random_below( r , cands.size() ) ];
  if( ! g.is_goal( t ) || ( g.goals().size() > 1 ) )
   g.set_goal( t , ! g.is_goal( t ) );
  }
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// LPA* on grids whose costs change, told by the events of the cells or by
// update() of the 3 x 3 cells around each, against A* from scratch after
// each change

template< int Moves >
static void check_lpa_grid( std::uint64_t seed , bool typed )
{
 using G = Grid< Moves >;
 auto m = GridMap::random( 60 , 40 , 0.2 , seed , 5 );
 G g( m , 0 , 39 , 59 , 39 );
 LPAStar< G > lpa( g );
 const std::string t = " grid " + std::to_string( Moves ) + ", seed " +
                       std::to_string( seed ) + ( typed ? ", typed"
                                                        : ", update()" );
 std::uint64_t replan = 0 , scratch = 0;
 int bad = 0;
 std::mt19937_64 rng( seed );
 for( int round = 0 ; round <= 10 ; ++round ) {
  if( round > 0 ) {
   std::vector< std::pair< int , int > > changed;
   for( int k = 0 ; k < 15 ; ++k ) {
    const int x = int( rng() % 60 ) , y = int( rng() % 40 );
    if( ( ( x == 0 ) && ( y == 39 ) ) || ( ( x == 59 ) && ( y == 39 ) ) )
     continue;
    const int old = m.cost( x , y );
    m.set_cost( x , y , int( rng() % 6 ) );   // 0, a wall, to 5
    if( typed )
     g.cell_changed( x , y , old );
    changed.emplace_back( x , y );
    }
   if( typed )
    lpa.take_events( g );
   else {
    g.refresh();
    for( auto [ x , y ] : changed )
     for( int dy = -1 ; dy <= 1 ; ++dy )
      for( int dx = -1 ; dx <= 1 ; ++dx )
       if( ( x + dx >= 0 ) && ( x + dx < 60 ) && ( y + dy >= 0 ) &&
           ( y + dy < 40 ) )
        lpa.update( g.index( x + dx , y + dy ) );
    }
   }
  const auto s = lpa.solve();
  const auto a = astar( g );
  if( round > 0 ) {
   replan += s.stats.expanded;
   scratch += a.stats.expanded;
   }
  if( ! same_as_astar( g , s ) )
   ++bad;
  }
 check( bad == 0 , "LPA*" + t + ", 11 rounds against A*" );
 check( replan < scratch , "LPA* replanning on" + t + " (" +
        std::to_string( replan ) + " expansions, A* from scratch " +
        std::to_string( scratch ) + ")" );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the moves of the w x h cells of g with their costs, as
// for_each_successor() gives them

template< class G >
static std::map< std::pair< std::uint32_t , std::uint32_t > , cost_t< G > >
 grid_moves( const G & g , int w , int h )
{
 std::map< std::pair< std::uint32_t , std::uint32_t > , cost_t< G > > a;
 for( std::uint32_t s = 0 ; s < std::uint32_t( w * h ) ; ++s )
  g.for_each_successor( s , g.heuristic( s ) ,
                        [ & ]( std::uint32_t t , cost_t< G > c ,
                               cost_t< G > ) { a[ { s , t } ] = c; } );
 return( a );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the events of the changes of random cells of a board with the costs of
// the cells or the life ones, with or without corner cutting (a GridBoard
// cuts them), against the moves of for_each_successor() before and after
// each round, and, with the costs of the cells, LPA* told by them against
// A* from scratch (the life costs are 0 on the row 0, and LPA* needs
// positive ones)

template< int Moves >
static void check_grid_events( GridCost cost , bool cut ,
                               std::uint64_t seed )
{
 using G = Grid< Moves >;
 using C = cost_t< G >;
 const int w = 40 , h = 30;
 auto b = random_board( w , h , 0.25 , seed , Moves , cost );
 G g = cut ? G( b ) : G( b.map , b.sx , b.sy , b.gx , b.gy , 100 , {} ,
                         b.cost , false );
 const auto same = []( C x , C y ) {
  return( ( x == y ) || same_cost( x , y ) );
  };
 const bool lpa_too = cost == GridCost::cells;
 LPAStar< G > lpa( g );
 auto moves = grid_moves( g , w , h );
 int wrong = 0 , bad = lpa_too && ! same_as_astar( g , lpa.solve() );
 std::uint64_t events = 0;
 std::mt19937_64 rng( seed );
 for( int round = 0 ; round < 10 ; ++round ) {
  for( int k = 0 ; k < 25 ; ++k ) {
   const int x = int( rng() % w ) , y = int( rng() % h );
   if( ( ( x == b.sx ) && ( y == b.sy ) ) ||
       ( ( x == b.gx ) && ( y == b.gy ) ) )
    continue;
   const int old = b.map.cost( x , y );
   b.map.set_cost( x , y , int( rng() % 6 ) );   // 0, a wall, to 5
   g.cell_changed( x , y , old );
   }
  g.drain_events( [ & ]( const auto & e ) {
   ++events;
   const auto it = moves.find( { e.u , e.v } );
   if( ! same( it == moves.end() ? infinite_cost< C >() : it->second ,
               e.from ) )
    ++wrong;
   if( e.to == infinite_cost< C >() )
    moves.erase( { e.u , e.v } );
   else
    moves[ { e.u , e.v } ] = e.to;
   if( lpa_too )
    lpa.edge_changed( e.u , e.v , e.from , e.to );
   } );
  const auto now = grid_moves( g , w , h );
  if( now.size() != moves.size() )
   ++wrong;
  else
   for( auto i = now.cbegin() , j = moves.cbegin() ; i != now.cend() ;
        ++i , ++j )
    if( ( i->first != j->first ) || ! same( i->second , j->second ) ) {
     ++wrong;
     break;
     }
  if( lpa_too )
   bad += ! same_as_astar( g , lpa.solve() );
  }
 const std::string t = " grid " + std::to_string( Moves ) +
                       ( cost == GridCost::life ? ", life" : ", cells" ) +
                       ( cut ? ", corners cut" : "" ) + ", seed " +
                       std::to_string( seed );
 check( ( wrong == 0 ) && ( events > 0 ) , "events of the cells match the "
        "moves (" + std::to_string( events ) + " events)," + t );
 if( lpa_too )
  check( bad == 0 , "LPA* told by the events, 11 rounds against A*," + t );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the gridworld of DynamicGraph::grid() on a random map, with or without
// corner cutting, against the Grid of the same map: the same moves at the
// same costs and the same heuristic before and after each round of changes
// of the cells, told to the graph by set_cell(), and LPA* on the graph
// against A* from scratch on the Grid

template< int Moves >
static void check_graph_grid( bool cut , std::uint64_t seed )
{
 using G = Grid< Moves >;
 using C = cost_t< G >;
 using D = DynamicGraph< C >;
 const int w = 40 , h = 30;
 auto m = GridMap::random( w , h , 0.2 , seed , 5 );
 G g( m , 0 , h - 1 , w - 1 , h - 1 , 100 , {} , GridCost::cells , cut );
 D d = D::grid( m , Moves , std::uint32_t( ( h - 1 ) * w ) , cut );
 d.set_goal( std::uint32_t( h * w - 1 ) , true );
 d.drain_events( []( const auto & ) {} );
 LPAStar< D > lpa( d );
 const auto same = []( C x , C y ) {
  return( ( x == y ) || same_cost( x , y ) );
  };
 int wrong = 0 , bad = 0;
 std::mt19937_64 rng( seed );
 for( int round = 0 ; round <= 10 ; ++round ) {
  if( round > 0 )
   for( int k = 0 ; k < 25 ; ++k ) {
    const int x = int( rng() % w ) , y = int( rng() % h );
    if( ( y == h - 1 ) && ( ( x == 0 ) || ( x == w - 1 ) ) )
     continue;
    const int old = m.cost( x , y );
    m.set_cost( x , y , rng() % 4 ? 1 + int( rng() % 5 ) : 0 );  // 1 to 5
    g.cell_changed( x , y , old );
    d.set_cell( m , x , y );
    }
  g.drain_events( []( const auto & ) {} );
  const auto a = grid_moves( g , w , h ) , b = grid_moves( d , w , h );
  if( a.size() != b.size() )
   ++wrong;
  else
   for( auto i = a.cbegin() , j = b.cbegin() ; i != a.cend() ; ++i , ++j )
    if( ( i->first != j->first ) || ! same( i->second , j->second ) ) {
     ++wrong;
     break;
     }
  for( std::uint32_t s = 0 ; s < std::uint32_t( w * h ) ; ++s )
   if( ! same( g.heuristic( s ) , d.heuristic( s ) ) ) {
    ++wrong;
    break;
    }
  lpa.take_events( d );
  const auto sol = lpa.solve();
  const auto ref = astar( g );
  if( ( sol.solved() != ref.solved() ) ||
      ( ref.solved() && ! same_cost( sol.cost , ref.cost ) ) ||
      ! same_as_astar( d , sol ) )
   ++bad;
  }
 const std::string t = " grid " + std::to_string( Moves ) +
                       ( cut ? ", corners cut" : "" ) + ", seed " +
                       std::to_string( seed );
 check( wrong == 0 , "DynamicGraph::grid() and set_cell(): the moves and "
        "the heuristic of Grid," + t );
 check( bad == 0 , "LPA* on DynamicGraph::grid(), 11 rounds against A* on "
        "Grid," + t );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// LPA* in the gridworlds of figures 8 and 9 of Koenig, Likhachev and Furcy
// (AIJ 2004): 51 x 51 cells, 0.6 percent of the arcs given a cost of 1 or
// 2, or 8 cells blocked and 8 freed in a world of 20 percent of them
// blocked, after each episode; every episode against A* from scratch, the
// expansions of LPA* below an eighth of those of A* with the ties to the
// smaller g (version 1 of the paper, as LPA*), which the paper finds 23.71
// against 307.93 and 15.56 against 241.77, and the probability that the
// cost of the path changes near the 7.3 percent of its figure 11

static void check_lpa_paper( bool blocks )
{
 const std::string t = blocks ? "figure 9" : "figure 8";
 std::uint64_t lpa = 0 , a1 = 0 , episodes = 0 , moved = 0;
 int bad = 0;
 for( int world = 0 ; world < 10 ; ++world ) {
  std::mt19937_64 rng( 1000 + std::uint64_t( world ) );
  auto g = DynamicGraph< int >::gridworld( 51 , blocks ? 0.2 : 0 , rng );
  LPAStar< DynamicGraph< int > > s( g );
  int last = s.solve().cost;
  for( int e = 0 ; e < 50 ; ++e ) {
   g.perturb( 0.006 , blocks ? 8 : 0 , rng );
   s.take_events( g );
   const auto x = s.solve();
   const auto y = astar( g , OpenKind::heap_low_g );
   bad += ( x.solved() != y.solved() ) ||
          ( x.solved() && ( x.cost != y.cost ) );
   lpa += x.stats.expanded;
   a1 += y.stats.expanded;
   moved += x.cost != last;
   last = x.cost;
   ++episodes;
   }
  }
 check( bad == 0 , "LPA* " + t + ", 500 episodes against A*" );
 check( 8 * lpa < a1 , "LPA* " + t + ": " + std::to_string( double( lpa ) /
        double( episodes ) ) + " expansions per episode, A* " +
        std::to_string( double( a1 ) / double( episodes ) ) );
 if( ! blocks )
  check( ( 100 * moved > 4 * episodes ) && ( 100 * moved < 11 * episodes ) ,
         "LPA* figure 8: the cost changes in " + std::to_string( moved ) +
         " of " + std::to_string( episodes ) + " episodes" );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// D* Lite: a robot that walks its path on a gridworld of LPA* whose costs
// change after each step, against A* from the robot

static void check_dstar_lite( void )
{
 int bad = 0 , steps = 0;
 for( int world = 0 ; world < 6 ; ++world ) {
  std::mt19937_64 rng( 77 + std::uint64_t( world ) );
  auto g = DynamicGraph< int >::gridworld( 31 , world % 2 ? 0.2 : 0 ,
                                          rng );
  const auto goal = g.goals().front();
  const auto start = g.initial_state();
  DStarLite< DynamicGraph< int > > d( g , goal , start );
  for( int step = 0 ; step < 40 ; ++step ) {
   const auto x = d.solve();
   RobotDomain< DynamicGraph< int > > r( g , goal , d.robot() );
   const auto a = astar( r );
   ++steps;
   if( ( a.solved() != x.solved() ) || ( a.solved() && ( a.cost != x.cost ) )
       || ( x.solved() && ! ( x.path.front() == d.robot() ) ) ) {
    ++bad;
    break;
    }
   if( ! x.solved() || ( x.path.size() < 2 ) )
    break;
   d.move_to( x.path[ 1 ] );
   g.perturb( 0.01 , world % 2 ? 4 : 0 , rng );
   d.take_events();
   }
  }
 check( bad == 0 , "D* Lite, " + std::to_string( steps ) +
                   " steps of a robot against A*" );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// LPA* on random digraphs whose arcs and goals change, against A*

static void check_lpa_digraphs( void )
{
 int bad = 0;
 std::vector< std::uint32_t > cands;
 for( std::uint64_t t = 0 ; t < 300 ; ++t ) {
  std::mt19937_64 r( 5 * 1000003 + t );
  auto g = random_digraph( r , cands );
  g.set_heuristic_goals( cands );
  LPAStar< DynamicGraph< int > > s( g );
  bad += ! same_as_astar( g , s.solve() );
  for( int e = 0 ; e < 8 ; ++e ) {
   digraph_change( g , cands , true , r );
   s.take_events( g );
   bad += ! same_as_astar( g , s.solve() );
   }
  }
 check( bad == 0 , "LPA* on 300 random digraphs, 9 episodes each" );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// an observer that records the typed modifications it receives

struct ModRecorder {
 using S = std::uint32_t;
 std::vector< std::string > seen;
 void on( const EdgeCostRaised< S , int > & e ) {
  seen.push_back( "up " + std::to_string( e.u ) + ">" + std::to_string( e.v )
                  + " " + std::to_string( e.from ) + ":" +
                  std::to_string( e.to ) );
  }
 void on( const EdgeCostLowered< S , int > & e ) {
  seen.push_back( "down " + std::to_string( e.u ) + ">" +
                  std::to_string( e.v ) + " " + std::to_string( e.from ) +
                  ":" + std::to_string( e.to ) );
  }
 void on( const StateBlocked< S > & e ) {
  seen.push_back( "block " + std::to_string( e.s ) );
  }
 void on( const StateFreed< S > & e ) {
  seen.push_back( "free " + std::to_string( e.s ) );
  }
 void on( const GoalAdded< S > & e ) {
  seen.push_back( "goal+ " + std::to_string( e.t ) );
  }
 void on( const GoalRemoved< S > & e ) {
  seen.push_back( "goal- " + std::to_string( e.t ) );
  }
 void on( const TargetMoved< S > & e ) {
  seen.push_back( "move " + std::to_string( e.from ) + ">" +
                  std::to_string( e.to ) );
  }
 };

// the typed modifications of an observable DynamicGraph and of a Grid:
// the events told at once and coalesced in a batch, none with no observer
// (an empty subject), and LPA* and D* Lite attached to gridworlds and
// digraphs whose costs, cells, goals and robot change, by single changes
// and by batches, against A* from scratch

// LPA* and D* Lite attached to a Grid whose map is read again by
// refresh(), which tells them ADS::mod::Rebuilt, against A* and a new
// D* Lite

static void check_rebuilt( std::uint64_t seed )
{
 using G = Grid< 4 , ADS::Dynamic<> >;
 auto m = GridMap::random( 40 , 30 , 0.2 , seed , 5 );
 G g( m , 0 , 29 , 39 , 29 );
 LPAStar< G > lpa( g );
 DStarLite< G > dsl( g , g.index( 39 , 29 ) , g.initial_state() );
 g.subject().attach( lpa );
 g.subject().attach( dsl );
 std::mt19937_64 rng( seed );
 int bad = 0;
 for( int round = 0 ; round <= 5 ; ++round ) {
  if( round > 0 ) {
   for( int k = 0 ; k < 40 ; ++k ) {
    const int x = int( rng() % 40 ) , y = int( rng() % 30 );
    if( ( y != 29 ) || ( ( x != 0 ) && ( x != 39 ) ) )
     m.set_cost( x , y , int( rng() % 6 ) );   // 0, a wall, to 5
    }
   g.refresh();
   }
  if( ! same_as_astar( g , lpa.solve() ) )
   ++bad;
  const auto d = dsl.solve();               // against a new D* Lite
  const auto f = DStarLite< G >( g , g.index( 39 , 29 ) ,
                                 g.initial_state() ).solve();
  if( ( d.solved() != f.solved() ) ||
      ( f.solved() && ! same_cost( d.cost , f.cost ) ) )
   ++bad;
  }
 check( bad == 0 , "LPA* and D* Lite told a Rebuilt by Grid::refresh(), 6 "
        "rounds from scratch" );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

static void check_observers( void )
{
 using OG = DynamicGraph< int , ADS::Dynamic<> >;
 static_assert( std::is_empty_v< DomainSubject< ADS::NoObservers ,
                DomainModifications< std::uint32_t , int > > > ,
                "no subject without observers" );
 static_assert( DynamicGraph< int >::Subject::none , "no observers" );

 // 0 -> 1 -> 2 and 2 -> 0, unit costs
 OG g( 3 , 0 );
 const auto e01 = g.add_edge( 0 , 1 , 1 );
 const auto e12 = g.add_edge( 1 , 2 , 1 );
 g.add_edge( 2 , 0 , 1 );
 ModRecorder r;
 const int id = g.subject().attach( r );
 g.set_cost( e01 , 3 );
 g.set_cost( e01 , 2 );
 check( r.seen == std::vector< std::string >{ "up 0>1 1:3" ,
                                              "down 0>1 3:2" } ,
        "observable graph: a change told at once, typed by its direction" );
 r.seen.clear();
 {
  auto b = ADS::batch( g );
  g.set_cost( e01 , 5 );
  g.set_cost( e01 , 2 );                       // back: nothing
  g.set_cost( e12 , 4 );
  g.set_cost( e12 , 2 );                       // up 1 -> 2 net
  g.set_blocked( 1 , true );
  g.set_blocked( 1 , false );                  // cancel
  g.set_goal( 2 , true );
  g.set_start( 1 );
  g.set_start( 2 );                            // one move 0 -> 2
  check( r.seen.empty() , "observable graph: nothing told within a batch" );
  }
 check( r.seen == std::vector< std::string >{ "up 1>2 1:2" , "goal+ 2" ,
                                              "move 0>2" } ,
        "observable graph: the net effect of a batch, in the order of the"
        " first changes" );
 r.seen.clear();
 g.set_blocked( 2 , true );
 check( ( r.seen.size() == 3 ) && ( r.seen[ 0 ] == "block 2" ) ,
        "observable graph: a state blocked, then its edges" );
 g.subject().detach( id );
 r.seen.clear();
 g.set_blocked( 2 , false );
 check( r.seen.empty() , "observable graph: nothing told once detached" );

 // a Grid with 8 moves: the cell blocked and its moves
 {
  GridMap m( 5 , 5 );
  Grid< 8 , ADS::Dynamic<> > gr( m , 0 , 0 , 4 , 4 );
  struct Count {
   int up = 0 , down = 0 , blocked = 0;
   void on( const EdgeCostRaised< std::uint32_t , double > & ) { ++up; }
   void on( const EdgeCostLowered< std::uint32_t , double > & ) { ++down; }
   void on( const StateBlocked< std::uint32_t > & ) { ++blocked; }
   } c;
  gr.subject().attach( c );
  const int old = m.cost( 2 , 2 );
  m.set_cost( 2 , 2 , 0 );
  gr.cell_changed( 2 , 2 , old );
  check( ( c.blocked == 1 ) && ( c.up == 24 ) && ( c.down == 0 ) ,
         "observable grid: a cell blocked, its 16 moves and the 8 diagonals"
         " that cut it raised (" +
         std::to_string( c.up ) + ")" );
  }

 // LPA* and D* Lite attached to gridworlds, changes one by one or in a
 // batch, the robot of D* Lite moved by the start of the graph
 int bad = 0 , steps = 0;
 for( int world = 0 ; world < 6 ; ++world ) {
  std::mt19937_64 rng( 700 + std::uint64_t( world ) );
  auto w = OG::gridworld( 31 , world % 2 ? 0.2 : 0 , rng );
  const auto goal = w.goals().front();
  DStarLite< OG > d( w , goal , w.initial_state() );
  w.subject().attach( d );
  for( int e = 0 ; e <= 25 ; ++e ) {
   if( e > 0 ) {
    if( world < 3 ) {
     auto b = ADS::batch( w );
     w.perturb( 0.02 , world % 2 ? 4 : 0 , rng );
     }
    else
     w.perturb( 0.02 , world % 2 ? 4 : 0 , rng );
    }
   w.drain_events( []( const auto & ) {} );
   const auto y = d.solve();
   const auto a = astar( w );
   bad += ( a.solved() != y.solved() ) ||
          ( a.solved() && ( a.cost != y.cost ) );
   ++steps;
   if( ! y.solved() || ( y.path.size() < 2 ) )
    break;
   w.set_start( y.path[ 1 ] );                // TargetMoved
   }
  }
 check( bad == 0 , "D* Lite attached, the robot moved by TargetMoved, " +
        std::to_string( steps ) + " steps against A*" );

 bad = 0;
 for( int world = 0 ; world < 6 ; ++world ) {
  std::mt19937_64 rng( 800 + std::uint64_t( world ) );
  auto w = OG::gridworld( 31 , world % 2 ? 0.2 : 0 , rng );
  LPAStar< OG , LPABuckets > l( w );
  w.subject().attach( l );
  for( int e = 0 ; e <= 25 ; ++e ) {
   if( e > 0 ) {
    auto b = ADS::batch( w );
    w.perturb( 0.02 , world % 2 ? 4 : 0 , rng );
    }
   bad += ! same_as_astar( w , l.solve() );
   }
  }
 check( bad == 0 , "LPA* attached, 156 episodes in batches against A*" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
void test_lpa( const std::string & )
{
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  check_lpa_grid< 4 >( seed , true );
  check_lpa_grid< 8 >( seed , true );
  check_lpa_grid< 4 >( seed , false );
  }
 for( std::uint64_t seed = 1 ; seed <= 4 ; ++seed )
  for( GridCost cost : { GridCost::cells , GridCost::life } ) {
   check_grid_events< 4 >( cost , false , seed );
   check_grid_events< 8 >( cost , false , seed );
   check_grid_events< 8 >( cost , true , seed );
   }
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  check_graph_grid< 4 >( false , seed );
  check_graph_grid< 8 >( false , seed );
  check_graph_grid< 8 >( true , seed );
  }
 check_lpa_paper( false );
 check_lpa_paper( true );
 check_lpa_digraphs();
 check_dstar_lite();
 check_observers();
 check_rebuilt( 3 );

 const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
 for( const auto & [ s , dst ] : eight_sample( dist ) ) {
  const EightPuzzle e( EightPuzzle::unpack( s ) );
  LPAStar< EightPuzzle > lpa( e );
  const auto x = lpa.solve();
  check_solution( e , x , dst , "LPA* 8-puzzle" );
  const auto y = lpa.solve();
  check( ( y.cost == x.cost ) && ( y.stats.expanded == 0 ) ,
         "LPA* with no change expands nothing" );
  }

 // a directed graph: 0 -> 1 -> 3 costs 2, 0 -> 2 -> 3 costs 4
 ExplicitGraph< int > g( 4 , 0 , 3 );
 g.add_edge( 0 , 1 , 1 , true );
 g.add_edge( 1 , 3 , 1 , true );
 g.add_edge( 0 , 2 , 2 , true );
 g.add_edge( 2 , 3 , 2 , true );
 g.add_edge( 3 , 0 , 1 , true );
 LPAStar< ExplicitGraph< int > > lg( g );
 check_solution( g , lg.solve() , 2 , "LPA* directed graph" );
 auto rg = romania( Arad );
 check_solution( rg , LPAStar< ExplicitGraph< int > >( rg ).solve() , 418 ,
                 "LPA* Romania" );
 check_solution( rg , LPAStar< ExplicitGraph< int > , LPABuckets >( rg )
                      .solve() , 418 , "LPA* Romania, buckets" );
 GridMap m( 30 , 30 );
 for( int y = 0 ; y < 30 ; ++y )
  m.set_cost( 15 , y , 0 );
 const Grid< 4 > wall( m , 0 , 0 , 29 , 29 );
 check( LPAStar< Grid< 4 > >( wall ).solve().status == Status::unsolvable ,
        "LPA* proves the wall unsolvable" );
 const EightPuzzle goal( EightPuzzle::korf_goal() );
 const auto z = LPAStar< EightPuzzle >( goal ).solve();
 check( z.solved() && ( z.cost == 0 ) && ( z.path.size() == 1 ) ,
        "LPA* initial state that is the goal" );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the owner of a node of a DynamicGraph given by a table, so that a test
// places the nodes on the workers

template< class D >
struct TableDistribution {
 std::vector< unsigned > o;                   // the owner of each node
 [[nodiscard]] unsigned owner( std::uint32_t s , unsigned p ) const {
  return( o[ s ] % p );
  }
 [[nodiscard]] static std::string name( void ) { return( "T" ); }
 };
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// HD-LPA* on gridworlds whose costs change and on random digraphs whose
// arcs and goals change, every episode against A* from scratch with the
// invariants audited at each barrier, with 1 to 8 workers, both rules of
// phase 1, the three policies, batches of 1 and 64, with and without the
// window on the least key; with Freeze::all no
// state expanded underconsistent twice in an episode (theorem 3), with
// one worker the expansions of LPA* within a tenth; the episode of the
// count to infinity of the design, which ends; HD-D* Lite with a robot
// that walks, and the restarts when a repair goes over its budget

template< class Executor >
void test_hdlpa( const std::string & )
{
 using G = DynamicGraph< int >;
 using P = IncrementalOptions::Policy;
 using F = IncrementalOptions::Freeze;
 const std::string rt = ", " + executor_name< Executor >();
 for( unsigned p : { 1u , 2u , 3u , 8u } ) {
  Executor ex( p );
  for( F fz : { F::all , F::raised_parent } )
   for( P pol : { P::repair , P::adaptive , P::restart } ) {
    if( ( pol != P::repair ) && ( fz == F::raised_parent ) )
     continue;
    int bad = 0;
    std::uint32_t raises = 0;
    std::uint64_t hx = 0 , lx = 0 , restarts = 0;
    for( int world = 0 ; world < 6 ; ++world ) {
     std::mt19937_64 rng( 300 + std::uint64_t( world ) );
     auto g = G::gridworld( world < 3 ? 21 : 31 , world % 2 ? 0.2 : 0 ,
                            rng );
     const StateHashDistribution< G > dist( g , 3 );
     HDLPAOptions o;
     o.threads = p;
     o.audit = true;
     o.freeze = fz;
     o.policy = pol;
     o.batch = world % 3 ? 64 : 1;
     o.flush_period = world % 3 ? 64 : 1;
     o.window = world % 2 ? 2 : -1;
     HDLPAStar< G , StateHashDistribution< G > , Executor > h( g , dist , o );
     h.set_executor( ex );
     LPAStar< G > l( g );
     for( int e = 0 ; e <= 20 ; ++e ) {
      if( e > 0 ) {
       g.perturb( 0.02 , world % 2 ? 4 : 0 , rng );
       g.drain_events( [ & ]( const auto & x ) {
        if constexpr( requires { x.from; } ) {
         h.edge_changed( x.u , x.v , x.from , x.to );
         l.edge_changed( x.u , x.v , x.from , x.to );
         }
        } );
       }
      const auto x = h.solve();
      const auto y = l.solve();
      bad += ! same_as_astar( g , x );
      raises = std::max( raises , h.max_raises() );
      if( e > 0 ) {
       hx += x.stats.expanded;
       lx += y.stats.expanded;
       restarts += x.stats.restarts;
       }
      }
     }
    const std::string t = " p " + std::to_string( p ) + ( fz == F::all ?
                          ", freeze all" : ", freeze raised parent" ) +
                          ( pol == P::repair ? ", repair" : pol ==
                            P::restart ? ", restart" : ", adaptive" ) + rt;
    check( bad == 0 , "HD-LPA* gridworlds, 126 episodes against A*" + t );
    if( fz == F::all )
     check( raises <= 1 , "HD-LPA* no state raised twice in an episode" + t );
    if( pol == P::restart )
     check( restarts == 120 , "HD-LPA* restarts every episode" + t );
    if( ( p == 1 ) && ( pol == P::repair ) )
     check( 10 * hx <= 11 * lx , "HD-LPA* one worker: " + std::to_string( hx )
            + " expansions, LPA* " + std::to_string( lx ) + t );
    }
  }

 // random digraphs whose arcs and goals change, batches of 1
 for( unsigned p : { 2u , 4u , 6u } ) {
  Executor ex( p );
  int bad = 0;
  std::vector< std::uint32_t > cands;
  for( std::uint64_t t = 0 ; t < 150 ; ++t ) {
   std::mt19937_64 r( 7 * 1000003 + t + 1000 * p );
   auto g = random_digraph( r , cands );
   g.set_heuristic_goals( cands );
   const StateHashDistribution< G > dist( g , t );
   HDLPAOptions o;
   o.threads = p;
   o.audit = true;
   o.batch = 1;
   o.flush_period = 1;
   o.freeze = t % 2 ? F::all : F::raised_parent;
   o.window = t % 3 == 0 ? -1 : double( t % 3 - 1 );
   HDLPAStar< G , StateHashDistribution< G > , Executor > h( g , dist , o );
   h.set_executor( ex );
   bad += ! same_as_astar( g , h.solve() );
   for( int e = 0 ; e < 8 ; ++e ) {
    digraph_change( g , cands , true , r );
    h.take_events( g );
    bad += ! same_as_astar( g , h.solve() );
    }
   }
  check( bad == 0 , "HD-LPA* 150 random digraphs, 9 episodes, p " +
                    std::to_string( p ) + rt );
  }

 // s0 -> u (1), u <-> v (1), v -> t (1), u and v on two workers: the
 // episode that removes s0 -> u, after which t is unreachable, ends
 Executor ex2( 2 ) , ex3( 3 ) , ex4( 4 );
 for( int k = 0 ; k < 50 ; ++k ) {
  G g( 4 , 0 );
  const auto e = g.add_edge( 0 , 1 , 1 );
  g.add_edge( 1 , 2 , 1 );
  g.add_edge( 2 , 1 , 1 );
  g.add_edge( 2 , 3 , 1 );
  g.set_goal( 3 , true );
  g.drain_events( []( const auto & ) {} );
  const TableDistribution< G > dist{ { 0 , 0 , 1 , unsigned( k % 2 ) } };
  HDLPAOptions o;
  o.threads = 2;
  o.audit = true;
  o.batch = 1;
  o.flush_period = 1;
  o.policy = P::repair;
  o.freeze = k % 4 < 2 ? F::all : F::raised_parent;
  HDLPAStar< G , TableDistribution< G > , Executor > h( g , dist , o );
  h.set_executor( ex2 );
  const bool first = h.solve().cost == 3;
  g.set_cost( e , infinite_cost< int >() );
  h.take_events( g );
  const auto x = h.solve();
  if( ! first || x.solved() ) {
   check( false , "HD-LPA* the count to infinity of the design" + rt );
   break;
   }
  if( k == 49 )
   check( true , "HD-LPA* the count to infinity of the design ends, 50 runs"
                 + rt );
  }

 // the table of CZHDA* for 4 workers, built on a sample of a gridworld
 // before its costs change, over 10 episodes
 {
  using G = DynamicGraph< int >;
  std::mt19937_64 rng( 11 );
  auto g = G::gridworld( 31 , 0.2 , rng );
  const auto x = make_distribution( FeatureModel< G >( g , 4096 ) , "CZ" ,
                                    1 , 1 , 4 );
  HDLPAOptions o;
  o.threads = 4;
  o.audit = true;
  Executor ex4( 4 );
  HDLPAStar< G , TableZobristDistribution< G > , Executor > h( g , x , o );
  h.set_executor( ex4 );
  int bad = 0;
  for( int e = 0 ; e < 10 ; ++e ) {
   if( e > 0 ) {
    g.perturb( 0.02 , 0 , rng );
    g.drain_events( [ & ]( const auto & y ) {
     if constexpr( requires { y.from; } )
      h.edge_changed( y.u , y.v , y.from , y.to );
     } );
    }
   bad += ! same_as_astar( g , h.solve() );
   }
  check( bad == 0 , "HD-LPA*[CZ] gridworld, 10 episodes against A*" + rt );
  }

 // grids of cells with 8 moves, told by the events of the cells, without
 // and then with corner cutting (a board)
 for( int v = 0 ; v < 2 ; ++v ) {
  using G8 = Grid< 8 >;
  auto b = random_board( 60 , 40 , 0.2 , 4 , 8 , GridCost::cells );
  G8 g = v ? G8( b ) : G8( b.map , b.sx , b.sy , b.gx , b.gy );
  const AbstractStateDistribution< G8 > dist( g );
  HDLPAOptions o;
  o.threads = 3;
  o.audit = true;
  HDLPAStar< G8 , AbstractStateDistribution< G8 > , Executor > h( g , dist ,
                                                                  o );
  h.set_executor( ex3 );
  std::mt19937_64 rng( 4 );
  int bad = ! same_as_astar( g , h.solve() );
  for( int round = 0 ; round < 10 ; ++round ) {
   for( int k = 0 ; k < 15 ; ++k ) {
    const int x = int( rng() % 60 ) , y = int( rng() % 40 );
    if( ( ( x == b.sx ) && ( y == b.sy ) ) ||
        ( ( x == b.gx ) && ( y == b.gy ) ) )
     continue;
    const int old = b.map.cost( x , y );
    b.map.set_cost( x , y , int( rng() % 6 ) );
    g.cell_changed( x , y , old );
    }
   h.take_events( g );
   bad += ! same_as_astar( g , h.solve() );
   }
  check( bad == 0 , std::string( "HD-LPA* grid 8" ) + ( v ? ", board" : "" )
         + ", 11 rounds against A*, p 3" + rt );
  }

 // HD-D* Lite: a robot that walks its path, with 3 workers
 {
  int bad = 0 , steps = 0;
  for( int world = 0 ; world < 4 ; ++world ) {
   std::mt19937_64 rng( 91 + std::uint64_t( world ) );
   auto g = G::gridworld( 31 , world % 2 ? 0.2 : 0 , rng );
   const auto goal = g.goals().front();
   const StateHashDistribution< G > dist( g , 5 );
   HDLPAOptions o;
   o.threads = 3;
   o.audit = true;
   HDDStarLite< G , StateHashDistribution< G > , Executor > d(
    g , dist , goal , g.initial_state() , o );
   d.set_executor( ex3 );
   for( int step = 0 ; step < 30 ; ++step ) {
    const auto x = d.solve();
    RobotDomain< G > r( g , goal , d.robot() );
    const auto a = astar( r );
    ++steps;
    if( ( a.solved() != x.solved() ) ||
        ( a.solved() && ( a.cost != x.cost ) ) ) {
     ++bad;
     break;
     }
    if( ! x.solved() || ( x.path.size() < 2 ) )
     break;
    d.move_to( x.path[ 1 ] );
    g.perturb( 0.01 , world % 2 ? 4 : 0 , rng );
    d.take_events();
    }
   }
  check( bad == 0 , "HD-D* Lite, " + std::to_string( steps ) +
                    " steps of a robot against A*, p 3" + rt );
  }

 // a budget too small for any repair: every repair stopped and restarted
 {
  std::mt19937_64 rng( 17 );
  auto g = G::gridworld( 31 , 0 , rng );
  const StateHashDistribution< G > dist( g , 3 );
  HDLPAOptions o;
  o.threads = 4;
  o.audit = true;
  o.beta = 0.01;
  o.rho = 1e9;
  o.gamma = 1e9;
  HDLPAStar< G , StateHashDistribution< G > , Executor > h( g , dist , o );
  h.set_executor( ex4 );
  int bad = ! same_as_astar( g , h.solve() );
  std::uint64_t restarts = 0;
  for( int e = 0 ; e < 20 ; ++e ) {
   g.perturb( 0.05 , 0 , rng );
   h.take_events( g );
   const auto x = h.solve();
   bad += ! same_as_astar( g , x );
   restarts += x.stats.restarts;
   }
  check( ( bad == 0 ) && ( restarts > 0 ) , "HD-LPA* repairs over budget "
         "restarted (" + std::to_string( restarts ) + " of 20), p 4" + rt );
  }

 // attached to an observable gridworld and a random geometric digraph,
 // the changes of an episode in one batch, with and without the
 // coalescing of the Relax messages: the same costs, as A*, and some
 // messages merged with batches of 64
 {
  using OG = DynamicGraph< int , ADS::Dynamic<> >;
  int bad = 0;
  std::uint64_t merged = 0 , sent[ 2 ] = { 0 , 0 };
  for( int world = 0 ; world < 4 ; ++world )
   for( int co = 0 ; co < 2 ; ++co ) {
    std::mt19937_64 rng( 500 + std::uint64_t( world ) );
    auto g = OG::gridworld( 41 , world % 2 ? 0.2 : 0 , rng );
    const StateHashDistribution< OG > dist( g , 3 );
    HDLPAOptions o;
    o.threads = 4;
    o.audit = true;
    o.coalesce = co == 1;
    o.policy = P::repair;
    HDLPAStar< OG , StateHashDistribution< OG > , Executor > h( g , dist ,
                                                               o );
    h.set_executor( ex4 );
    g.subject().attach( h );
    for( int e = 0 ; e <= 15 ; ++e ) {
     if( e > 0 ) {
      auto b = ADS::batch( g );
      g.perturb( 0.02 , world % 2 ? 6 : 0 , rng );
      }
     const auto x = h.solve();
     bad += ! same_as_astar( g , x );
     merged += x.stats.merged;
     sent[ co ] += x.stats.sent;
     if( ( co == 0 ) && ( x.stats.merged != 0 ) )
      bad += 1000;
     }
    }
  check( ( bad == 0 ) && ( merged > 0 ) , "HD-LPA* attached, 128 episodes "
         "in batches against A*, " + std::to_string( merged ) +
         " messages merged of " + std::to_string( sent[ 1 ] ) + ", p 4" + rt );
  }
 {
  using OG = DynamicGraph< int , ADS::Dynamic<> >;
  int bad = 0 , steps = 0;
  for( int world = 0 ; world < 3 ; ++world ) {
   std::mt19937_64 rng( 950 + std::uint64_t( world ) );
   auto g = OG::gridworld( 31 , world % 2 ? 0.2 : 0 , rng );
   const auto goal = g.goals().front();
   const StateHashDistribution< OG > dist( g , 7 );
   HDLPAOptions o;
   o.threads = 3;
   o.audit = true;
   o.freeze = F::all;
   HDDStarLite< OG , StateHashDistribution< OG > , Executor > d(
    g , dist , goal , g.initial_state() , o );
   d.set_executor( ex3 );
   g.subject().attach( d );
   for( int step = 0 ; step < 25 ; ++step ) {
    const auto x = d.solve();
    const auto a = astar( g );
    ++steps;
    bad += ( a.solved() != x.solved() ) ||
           ( a.solved() && ( a.cost != x.cost ) ) || ( d.max_raises() > 1 );
    if( ! x.solved() || ( x.path.size() < 2 ) )
     break;
    auto b = ADS::batch( g );
    g.set_start( x.path[ 1 ] );
    g.perturb( 0.01 , world % 2 ? 4 : 0 , rng );
    }
   }
  check( bad == 0 , "HD-D* Lite attached, the robot moved by TargetMoved, "
         + std::to_string( steps ) + " steps against A*, p 3" + rt );
  }

 // the 8-puzzle: a search from scratch, then one with no change
 const EightPuzzle e( EightPuzzle::unpack( eight_sample( eight_distances(
                       EightPuzzle( EightPuzzle::korf_goal() ) ) ).back()
                       .first ) );
 const ZobristDistribution< EightPuzzle > z( e );
 HDLPAOptions o;
 o.threads = 4;
 HDLPAStar< EightPuzzle , ZobristDistribution< EightPuzzle > , Executor >
  h8( e , z , o );
 h8.set_executor( ex4 );
 const auto x = h8.solve();
 check( same_as_astar( e , x ) , "HD-LPA* 8-puzzle, p 4" + rt );
 const auto y = h8.solve();
 check( y.solved() && ( y.cost == x.cost ) && ( y.stats.expanded == 0 ) ,
        "HD-LPA* with no change expands nothing" + rt );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- INSTANTIATIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

template void test_hdlpa< ADS::ThreadPool >( const std::string & );
#ifdef PBEFS_HAS_OPENMP
 template void test_hdlpa< ADS::OpenMPExecutor >( const std::string & );
#endif
#ifdef PBEFS_HAS_FASTFLOW
 template void test_hdlpa< ADS::FastFlowExecutor >( const std::string & );
#endif

/*--------------------------------------------------------------------------*/
/*------------------------ End File incremental.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
