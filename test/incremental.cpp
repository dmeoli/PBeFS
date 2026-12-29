/*--------------------------------------------------------------------------*/
/*-------------------------- File incremental.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the incremental
 * searches: LPA*, D* Lite and GAA* on grids, gridworlds and digraphs
 * whose costs change, and HD-LPA* and HD-D* Lite on the workers of HDA*.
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
// the design of HD-LPA*; observable, so that an EventLog takes its changes

using ObsGraph = DynamicGraph< int , ADS::Dynamic<> >;

static ObsGraph random_digraph( std::mt19937_64 & r ,
                                std::vector< std::uint32_t > & cands )
{
 const auto n = std::uint32_t( 6 + random_below( r , 20 ) );
 ObsGraph g( n , 0 );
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
 return( g );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the changes of an episode of a random digraph: 1 to 4 arcs, a fifth of
// them removed and the others given a cost of 1 to 5, and, if goals, a
// candidate that becomes a goal or stops being one, keeping one at least

static void digraph_change( ObsGraph & g ,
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
// LPA* on grids whose costs change, told by the events of the cells taken
// from an EventLog or by update() of the 3 x 3 cells around each, against
// A* from scratch after each change

template< int Moves >
static void check_lpa_grid( std::uint64_t seed , bool typed )
{
 using G = Grid< Moves , ADS::Dynamic<> >;
 auto m = GridMap::random( 60 , 40 , 0.2 , seed , 5 );
 G g( m , 0 , 39 , 59 , 39 );
 LPAStar< G > lpa( g );
 EventLog< G > log( g );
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
    lpa.take_events( log );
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
 using G = Grid< Moves , ADS::Dynamic<> >;
 using C = cost_t< G >;
 const int w = 40 , h = 30;
 auto b = random_board( w , h , 0.25 , seed , Moves , cost );
 G g = cut ? G( b ) : G( b.map , b.sx , b.sy , b.gx , b.gy , 100 , {} ,
                         b.cost , false );
 EventLog< G > log( g );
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
  log.drain_events( [ & ]( const auto & e ) {
   if constexpr( requires { e.from; } ) {         // a Grid has no goal event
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
    }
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
 using D = DynamicGraph< C , ADS::Dynamic<> >;
 const int w = 40 , h = 30;
 auto m = GridMap::random( w , h , 0.2 , seed , 5 );
 G g( m , 0 , h - 1 , w - 1 , h - 1 , 100 , {} , GridCost::cells , cut );
 D d = D::grid( m , Moves , std::uint32_t( ( h - 1 ) * w ) , cut );
 d.set_goal( std::uint32_t( h * w - 1 ) , true );
 LPAStar< D > lpa( d );
 EventLog< D > log( d );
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
  lpa.take_events( log );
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
  auto g = ObsGraph::gridworld( 51 , blocks ? 0.2 : 0 , rng );
  LPAStar< ObsGraph > s( g );
  EventLog< ObsGraph > log( g );
  int last = s.solve().cost;
  for( int e = 0 ; e < 50 ; ++e ) {
   g.perturb( 0.006 , blocks ? 8 : 0 , rng );
   s.take_events( log );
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
  auto g = ObsGraph::gridworld( 31 , world % 2 ? 0.2 : 0 , rng );
  const auto goal = g.goals().front();
  const auto start = g.initial_state();
  DStarLite< ObsGraph > d( g , goal , start );
  EventLog< ObsGraph > log( g );
  for( int step = 0 ; step < 40 ; ++step ) {
   const auto x = d.solve();
   RobotDomain< ObsGraph > r( g , goal , d.robot() );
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
   d.take_events( log );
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
  LPAStar< ObsGraph > s( g );
  EventLog< ObsGraph > log( g );
  bad += ! same_as_astar( g , s.solve() );
  for( int e = 0 ; e < 8 ; ++e ) {
   digraph_change( g , cands , true , r );
   s.take_events( log );
   bad += ! same_as_astar( g , s.solve() );
   }
  }
 check( bad == 0 , "LPA* on 300 random digraphs, 9 episodes each" );

 // attached, the changes of an episode in a batch: the arcs from one tail
 // to one head are one edge, of the least of their costs, so that the
 // changes of two such arcs compose
 bad = 0;
 std::uint64_t parallel = 0;
 for( std::uint64_t t = 0 ; t < 300 ; ++t ) {
  std::mt19937_64 r( 9 * 1000003 + t );
  auto g = random_digraph( r , cands );
  g.set_heuristic_goals( cands );
  for( std::size_t e = 0 ; e < g.edges() ; ++e )
   for( std::size_t f = e + 1 ; f < g.edges() ; ++f )
    parallel += ( g.tail( e ) == g.tail( f ) ) &&
                ( g.head( e ) == g.head( f ) );
  LPAStar< ObsGraph > s( g );
  g.subject().attach( s );
  bad += ! same_as_astar( g , s.solve() );
  for( int e = 0 ; e < 8 ; ++e ) {
   {
    auto b = ADS::batch( g );
    digraph_change( g , cands , true , r );
    digraph_change( g , cands , false , r );
    }
   bad += ! same_as_astar( g , s.solve() );
   }
  }
 check( ( bad == 0 ) && ( parallel > 0 ) , "LPA* attached to 300 random "
        "digraphs (" + std::to_string( parallel ) + " pairs of parallel "
        "arcs), 9 episodes in batches each" );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// an observer that records the typed modifications it receives

struct ModRecorder {
 using S = std::uint32_t;
 std::vector< std::string > seen;
 void on( const EdgeCostRaised< S , int > & e ) {
  seen.push_back( "up " + std::to_string( e.h.u ) + ">" +
                  std::to_string( e.h.v ) + " " + std::to_string( e.from ) +
                  ":" + std::to_string( e.to ) );
  }
 void on( const EdgeCostLowered< S , int > & e ) {
  seen.push_back( "down " + std::to_string( e.h.u ) + ">" +
                  std::to_string( e.h.v ) + " " + std::to_string( e.from ) +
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
 {
  auto b = ADS::batch( g );
  g.set_cost( e01 , 3 );
  g.set_goal( 1 , true );
  g.set_cost( e01 , 5 );                       // after the goal
  g.set_start( 0 );
  g.set_cost( e01 , 4 );                       // after the move
  g.set_cost( e12 , 7 );
  g.set_cost( e12 , 2 );                       // back: nothing
  }
 check( r.seen == std::vector< std::string >{ "up 0>1 2:3" , "goal+ 1" ,
                                              "up 0>1 3:5" , "move 2>0" ,
                                              "down 0>1 5:4" } ,
        "observable graph: a batch keeps a change of an arc after the "
        "change of a goal and the move told before it" );
 {
  EventLog< OG > log( g );
  g.set_cost( e01 , 6 );
  g.set_goal( 1 , false );
  g.set_cost( e01 , 4 );                       // after the goal
  g.set_cost( e12 , 3 );
  g.set_cost( e12 , 5 );                       // one change 2 -> 5
  std::vector< std::string > seen;
  log.drain_events( [ & ]( const auto & e ) {
   if constexpr( requires { e.from; } )
    seen.push_back( std::to_string( e.u ) + ">" + std::to_string( e.v ) +
                    " " + std::to_string( e.from ) + ":" +
                    std::to_string( e.to ) );
   else
    seen.push_back( "goal " + std::to_string( e.t ) +
                    ( e.added ? "+" : "-" ) );
   } );
  check( seen == std::vector< std::string >{ "0>1 4:6" , "goal 1-" ,
                                             "0>1 6:4" , "1>2 2:5" } ,
         "EventLog: a change of an arc after the change of a goal told "
         "before it is kept after it" );
  log.drain_events( [ & ]( const auto & ) { seen.clear(); } );
  check( seen.size() == 4 , "EventLog: the changes forgotten once taken" );
  g.set_cost( e12 , 2 );
  }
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

 // a cost below the smallest of the map at the build, which the Manhattan
 // distance times it would overestimate, refused by both changes
 {
  GridMap m( 4 , 4 );
  for( int y = 0 ; y < 4 ; ++y )
   for( int x = 0 ; x < 4 ; ++x )
    m.set_cost( x , y , 2 );
  Grid< 4 > g( m , 0 , 0 , 3 , 3 );
  const int old = m.cost( 1 , 1 );
  m.set_cost( 1 , 1 , 1 );
  int refused = 0;
  try {
   g.cell_changed( 1 , 1 , old );
   }
  catch( const std::invalid_argument & ) {
   ++refused;
   }
  try {
   g.refresh();
   }
  catch( const std::invalid_argument & ) {
   ++refused;
   }
  m.set_cost( 1 , 1 , 3 );
  g.cell_changed( 1 , 1 , 1 );
  g.refresh();
  check( refused == 2 , "Grid refuses a cost below the smallest of the map "
                        "at the build, by cell_changed() and refresh()" );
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
// a forward search f and a backward one b (from the goal to the robot, at
// the start) attached to the observable grid g of the map m, solved after
// each change of a cell told by Grid::cell_changed() outside a batch, so
// that each event is handled as it is told, against A* from scratch; one
// change in two is on the path of f, so that most of them matter: the
// number of solutions that differ from A*

template< class G , class F , class B >
static int cells_one_by_one( GridMap & m , G & g , F & f , B & b ,
                             std::uint64_t seed )
{
 const int w = m.width() , h = m.height();
 std::mt19937_64 rng( seed );
 int bad = 0;
 for( int step = 0 ; step <= 80 ; ++step ) {
  const auto x = f.solve();
  bad += ! same_as_astar( g , x );
  const auto a = astar( g );
  const auto y = b.solve();
  bad += ( a.solved() != y.solved() ) ||
         ( a.solved() && ! same_cost( a.cost , y.cost ) );
  auto s = std::uint32_t( rng() % std::uint32_t( w * h ) );
  if( ( step % 2 == 0 ) && x.solved() && ( x.path.size() > 2 ) )
   s = x.path[ 1 + rng() % ( x.path.size() - 2 ) ];
  if( ( s == g.initial_state() ) || ( s == g.goal_state() ) )
   continue;
  const int cx = int( s % std::uint32_t( w ) ) ,
            cy = int( s / std::uint32_t( w ) ) , old = m.cost( cx , cy );
  m.set_cost( cx , cy , int( rng() % 6 ) );   // 0, a wall, to 5
  g.cell_changed( cx , cy , old );
  }
 return( bad );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// LPA* and D* Lite attached to a Grid whose cells are changed one at a
// time outside a batch, against A* from scratch after each change

template< int Moves >
static void check_unbatched_grid( std::uint64_t seed )
{
 using G = Grid< Moves , ADS::Dynamic<> >;
 auto m = GridMap::random( 30 , 20 , 0.2 , seed , 5 );
 G g( m , 0 , 19 , 29 , 19 );
 LPAStar< G > lpa( g );
 DStarLite< G > dsl( g , g.goal_state() , g.initial_state() );
 g.subject().attach( lpa );
 g.subject().attach( dsl );
 check( cells_one_by_one( m , g , lpa , dsl , seed ) == 0 ,
        "LPA* and D* Lite attached to a grid " + std::to_string( Moves ) +
        ", 80 steps of a cell changed outside a batch against A*, "
        "seed " + std::to_string( seed ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// with Ties::deep the key in U of an overconsistent state across a move of
// the robot of D* Lite that leaves its first key unchanged (k_m rises by 1,
// h falls by 1): a of m = 5, h = 3 queued before the move, c of m = 4,
// h = 3 after it, both of first key 8; the key of a stays the stored one,
// a, of larger g, comes before c, and both after an underconsistent state
// of first key 8

static void check_lpa_ties_move( void )
{
 using K = LPAKey< int >;
 const auto qk = []( int m , int h , int km ) {
  return( detail::lpa_queue_key( K{ m + h + km , m } , true , true ) );
  };
 const K a0 = qk( 5 , 3 , 0 );                  // a stored before the move
 const K a1 = qk( 5 , 2 , 1 );                  // a after the move
 const K c1 = qk( 4 , 3 , 1 );                  // c queued after the move
 const K u1{ 8 , 7 };                           // m = 7 = k_1 - k_m
 check( ( a0 == a1 ) && ( a1 < c1 ) && ( u1 < a1 ) &&
        ( qk( 5 , 3 , 0 ) < qk( 4 , 4 , 0 ) ) ,
        "LPA* with Ties::deep: the key of an overconsistent state across a "
        "move of the robot" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// LPA* and D* Lite with the choice between repair and restart and the ties
// of HD-LPA* [see IncrementalOptions], on gridworlds whose costs change,
// every episode against A* from scratch: with Policy::repair and Ties::lpa
// the expansions of each episode equal to those of LPA* without options;
// with Policy::restart and Ties::deep (and the queue LPABuckets) every
// episode after the first a restart that expands at most 1.05 times the
// states of A*, which breaks its ties toward the larger g; with a budget
// too small for any repair every repair stopped and restarted, the
// expansions of the repair in aborted_work; the default policy (adaptive,
// beta 2) with both ties; the heads of the changes counted; D* Lite with a
// robot that walks, restarted at each step or whenever the budget stops a
// repair

static void check_lpa_policy( void )
{
 using G = ObsGraph;
 using I = IncrementalOptions;
 const auto opts = []( I::Policy p , I::Ties t , double beta ) {
  I o;
  o.policy = p;
  o.ties = t;
  o.beta = beta;
  o.rho = beta < 1 ? 1e9 : o.rho;
  return( o );
  };
 int bad = 0 , same = 0;
 std::uint64_t ax = 0 , rx = 0 , restarts = 0 , aborts = 0 , heads = 0 ,
               episodes = 0;
 for( int world = 0 ; world < 6 ; ++world ) {
  std::mt19937_64 rng( 300 + std::uint64_t( world ) );
  auto g = G::gridworld( world < 3 ? 21 : 31 , world % 2 ? 0.2 : 0 , rng );
  LPAStar< G > l0( g );
  LPAStar< G > l1( g , {} , opts( I::Policy::repair , I::Ties::lpa , 2 ) );
  LPAStar< G , LPABuckets > l2( g , {} , opts( I::Policy::restart ,
                                                I::Ties::deep , 2 ) );
  LPAStar< G > l3( g , {} , opts( I::Policy::adaptive , I::Ties::deep ,
                                  0.01 ) );
  LPAStar< G > l4( g , {} , opts( I::Policy::adaptive , I::Ties::lpa , 2 ) );
  LPAStar< G > l5( g , {} , opts( I::Policy::adaptive , I::Ties::deep , 2 ) );
  EventLog< G > log( g );
  for( int e = 0 ; e <= 20 ; ++e ) {
   if( e > 0 ) {
    g.perturb( 0.02 , world % 2 ? 4 : 0 , rng );
    log.drain_events( [ & ]( const auto & x ) {
     if constexpr( requires { x.from; } ) {
      for( auto * l : { & l0 , & l1 , & l3 , & l4 , & l5 } )
       l->edge_changed( x.u , x.v , x.from , x.to );
      l2.edge_changed( x.u , x.v , x.from , x.to );
      }
     } );
    }
   const auto x0 = l0.solve() , x1 = l1.solve() , x2 = l2.solve() ,
              x3 = l3.solve() , x4 = l4.solve() , x5 = l5.solve();
   for( const auto * x : { & x0 , & x1 , & x2 , & x3 , & x4 , & x5 } )
    bad += ! same_as_astar( g , *x ) ||
           ( ( x->stats.aborts == 0 ) != ( x->stats.aborted_work == 0 ) ) ||
           ( x->stats.aborted_work > x->stats.expanded ) ||
           ( x->stats.head_place < 0 ) || ( x->stats.head_place > 7 );
   same += x0.stats.expanded == x1.stats.expanded;
   bad += ( x0.stats.restarts != 0 ) || ( x1.stats.restarts != 0 );
   if( e > 0 ) {
    ax += astar( g ).stats.expanded;
    rx += x2.stats.expanded;
    restarts += x2.stats.restarts;
    bad += x2.stats.aborts != 0;
    aborts += x3.stats.aborts;
    bad += x3.stats.aborts != x3.stats.restarts;
    heads += x0.stats.heads;
    ++episodes;
    }
   }
  }
 check( bad == 0 , "LPA* with the policies and the ties of HD-LPA*, 756 "
                   "episodes against A*" );
 check( same == 126 , "LPA* with Policy::repair and Ties::lpa expands as "
                      "LPA*, " + std::to_string( same ) + " of 126 episodes" );
 check( ( restarts == episodes ) && ( 100 * rx <= 105 * ax ) ,
        "LPA* restarts with Ties::deep: " + std::to_string( rx ) +
        " expansions, A* " + std::to_string( ax ) );
 check( ( aborts > 0 ) && ( heads > 0 ) , "LPA* repairs over budget "
        "restarted (" + std::to_string( aborts ) + " of " +
        std::to_string( episodes ) + "), " + std::to_string( heads ) +
        " heads" );

 // D* Lite, restarted at each step or by the budget, with the deep ties
 int dbad = 0 , steps = 0;
 for( int world = 0 ; world < 4 ; ++world )
  for( const auto pol : { I::Policy::restart , I::Policy::adaptive } ) {
   std::mt19937_64 rng( 77 + std::uint64_t( world ) );
   auto g = G::gridworld( 31 , world % 2 ? 0.2 : 0 , rng );
   const auto goal = g.goals().front();
   DStarLite< G > d( g , goal , g.initial_state() , {} ,
                     opts( pol , I::Ties::deep ,
                           pol == I::Policy::adaptive ? 0.01 : 2 ) );
   EventLog< G > log( g );
   for( int step = 0 ; step < 25 ; ++step ) {
    const auto x = d.solve();
    RobotDomain< G > r( g , goal , d.robot() );
    const auto a = astar( r );
    ++steps;
    if( ( a.solved() != x.solved() ) ||
        ( a.solved() && ( a.cost != x.cost ) ) ) {
     ++dbad;
     break;
     }
    if( ! x.solved() || ( x.path.size() < 2 ) )
     break;
    d.move_to( x.path[ 1 ] );
    g.perturb( 0.01 , world % 2 ? 4 : 0 , rng );
    d.take_events( log );
    }
   }
 check( dbad == 0 , "D* Lite restarted at each step or over budget, deep "
                    "ties, " + std::to_string( steps ) + " steps of a robot "
                    "against A*" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// true if the heuristic learned by the GAA* s is consistent on the arcs of
// g present and 0 on its goals, hence admissible

template< class S >
static bool gaa_consistent( const ObsGraph & g , const S & s )
{
 for( const auto t : g.goals() )
  if( s.heuristic( t ) != 0 )
   return( false );
 for( std::size_t e = 0 ; e < g.edges() ; ++e ) {
  const int c = g.cost( e );
  if( ( c == infinite_cost< int >() ) || g.is_goal( g.tail( e ) ) )
   continue;
  if( s.heuristic( g.tail( e ) ) > c + s.heuristic( g.head( e ) ) )
   return( false );
  }
 return( true );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// GAA* attached to the gridworlds of figures 8 and 9 of Koenig, Likhachev
// and Furcy (AIJ 2004), the changes of an episode in a batch: every
// episode against A* from scratch, the heuristic learned consistent after
// each one, and fewer expansions than A* with the heuristic of the world

static void check_gaa_paper( bool blocks )
{
 const std::string t = blocks ? "figure 9" : "figure 8";
 std::uint64_t gaa = 0 , a = 0 , lowered = 0;
 int bad = 0 , inconsistent = 0;
 for( int world = 0 ; world < 10 ; ++world ) {
  std::mt19937_64 rng( 1000 + std::uint64_t( world ) );
  auto g = ObsGraph::gridworld( 51 , blocks ? 0.2 : 0 , rng );
  GAAStar< ObsGraph > s( g );
  g.subject().attach( s );
  static_cast< void >( s.solve() );
  for( int e = 0 ; e < 50 ; ++e ) {
   {
    auto b = ADS::batch( g );
    g.perturb( 0.006 , blocks ? 8 : 0 , rng );
    }
   const auto x = s.solve();
   const auto y = astar( g );
   bad += ( x.solved() != y.solved() ) ||
          ( x.solved() && ( x.cost != y.cost ) );
   inconsistent += ! gaa_consistent( g , s );
   gaa += x.stats.expanded;
   a += y.stats.expanded;
   lowered += x.stats.relaxes;
   }
  }
 check( ( bad == 0 ) && ( inconsistent == 0 ) , "GAA* " + t + ", 500 "
        "episodes against A*, the heuristic learned consistent" );
 check( gaa < a , "GAA* " + t + ": " + std::to_string( gaa / 500 ) +
        " expansions per episode, A* " + std::to_string( a / 500 ) + ", " +
        std::to_string( lowered / 500 ) + " h lowered" );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the heuristic of a random digraph made consistent: a node that reaches
// no candidate has h = 0, admissible but not consistent with an arc into
// it from a node of positive h, and gets the number of the nodes instead,
// still a lower bound, since its distance to a goal stays infinite (the
// arcs change their costs, and none appears anew)

static void unreachable_far( ObsGraph & g ,
                             const std::vector< std::uint32_t > & cands )
{
 std::vector< char > reach( g.size() , 0 );
 std::vector< std::uint32_t > q( cands );
 for( const auto t : cands )
  reach[ t ] = 1;
 std::vector< std::vector< std::uint32_t > > in( g.size() );
 for( std::size_t e = 0 ; e < g.edges() ; ++e )
  in[ g.head( e ) ].push_back( g.tail( e ) );
 for( std::size_t i = 0 ; i < q.size() ; ++i )
  for( const auto u : in[ q[ i ] ] )
   if( ! reach[ u ] ) {
    reach[ u ] = 1;
    q.push_back( u );
    }
 for( std::uint32_t v = 0 ; v < g.size() ; ++v )
  if( ! reach[ v ] )
   g.set_heuristic( v , int( g.size() ) );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// GAA* on random digraphs whose arcs and goals change, with a consistent
// heuristic, told by an EventLog and attached with the changes in batches,
// against A* from scratch, the heuristic learned consistent after each
// episode; then a robot that walks
// its path on gridworlds whose costs change after each step, the start of
// the world moved and not told

static void check_gaa_digraphs( void )
{
 int bad = 0 , inconsistent = 0;
 std::vector< std::uint32_t > cands;
 for( std::uint64_t t = 0 ; t < 300 ; ++t ) {
  std::mt19937_64 r( 5 * 1000003 + t );
  auto g = random_digraph( r , cands );
  g.set_heuristic_goals( cands );
  unreachable_far( g , cands );
  GAAStar< ObsGraph > s( g );
  EventLog< ObsGraph > log( g );
  bad += ! same_as_astar( g , s.solve() );
  for( int e = 0 ; e < 8 ; ++e ) {
   digraph_change( g , cands , true , r );
   s.take_events( log );
   bad += ! same_as_astar( g , s.solve() );
   inconsistent += ! gaa_consistent( g , s );
   }
  }
 for( std::uint64_t t = 0 ; t < 300 ; ++t ) {
  std::mt19937_64 r( 9 * 1000003 + t );
  auto g = random_digraph( r , cands );
  g.set_heuristic_goals( cands );
  unreachable_far( g , cands );
  GAAStar< ObsGraph > s( g );
  g.subject().attach( s );
  bad += ! same_as_astar( g , s.solve() );
  for( int e = 0 ; e < 8 ; ++e ) {
   {
    auto b = ADS::batch( g );
    digraph_change( g , cands , true , r );
    digraph_change( g , cands , false , r );
    }
   bad += ! same_as_astar( g , s.solve() );
   inconsistent += ! gaa_consistent( g , s );
   }
  }
 check( ( bad == 0 ) && ( inconsistent == 0 ) , "GAA* on 600 random "
        "digraphs, by an EventLog and attached, 9 episodes each against "
        "A*, the heuristic learned consistent" );

 bad = 0;
 int steps = 0;
 for( int world = 0 ; world < 6 ; ++world ) {
  std::mt19937_64 rng( 77 + std::uint64_t( world ) );
  auto g = ObsGraph::gridworld( 31 , world % 2 ? 0.2 : 0 , rng );
  GAAStar< ObsGraph > s( g );
  g.subject().attach( s );
  for( int step = 0 ; step < 40 ; ++step ) {
   const auto x = s.solve();
   ++steps;
   if( ! same_as_astar( g , x ) || ! gaa_consistent( g , s ) ) {
    ++bad;
    break;
    }
   if( ! x.solved() || ( x.path.size() < 2 ) )
    break;
   auto b = ADS::batch( g );
   g.set_start( x.path[ 1 ] );
   g.perturb( 0.01 , world % 2 ? 4 : 0 , rng );
   }
  }
 check( bad == 0 , "GAA*, " + std::to_string( steps ) + " steps of a robot "
                   "against A*" );

 // with no change, the heuristic learned expands no more states, and
 // restart() gives back the search of A*
 const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
 bad = 0;
 std::uint64_t first = 0 , second = 0;
 for( const auto & [ st , dst ] : eight_sample( dist ) ) {
  const EightPuzzle e( EightPuzzle::unpack( st ) );
  GAAStar< EightPuzzle > s( e );
  const auto x = s.solve();
  check_solution( e , x , dst , "GAA* 8-puzzle" );
  bad += s.learned() == 0;
  const auto y = s.solve();
  s.restart();
  const auto z = s.solve();
  bad += ( y.cost != x.cost ) || ( z.stats.expanded != x.stats.expanded );
  first += x.stats.expanded;
  second += y.stats.expanded;
  }
 check( ( bad == 0 ) && ( second <= first ) , "GAA* 8-puzzle with no "
        "change: " + std::to_string( second ) + " expansions after " +
        std::to_string( first ) + ", and restart() searches as at first" );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the graph with real costs of the band of lpa_band(), with u = 2^-52:
// s0 -> t1 (1), s0 -> x (1), s0 -> y (1/2), y -> t2 (1/2 - u/2), t1 and t2
// the goals, h( x ) = u and h( y ) = 1/2 + 2 u (above the cost from y by
// less than the tolerance); x, of key [1 + u; 1], is not below the key
// [1; 1] of t* once t1 is expanded, and comes in U before y, of key
// [1 + 2 u; 1/2], which is below with the slack, and the path through y
// costs 1 - u/2

using RealGraph = DynamicGraph< double , ADS::Dynamic<> >;

static RealGraph band_graph( void )
{
 const double u = std::ldexp( 1.0 , -52 );
 RealGraph g( 5 , 0 );
 g.add_edge( 0 , 1 , 1 );
 g.add_edge( 0 , 2 , 1 );
 g.add_edge( 0 , 3 , 0.5 );
 g.add_edge( 3 , 4 , 0.5 - u / 2 );
 g.set_heuristic( 2 , u );
 g.set_heuristic( 3 , 0.5 + 2 * u );
 g.set_goal( 1 , true );
 g.set_goal( 4 , true );
 return( g );
 }

static constexpr double c_band_cost = 1.0 - 0x1p-53;  // 1 - u/2

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// LPA* on the graph of band_graph(): y, below the key of t* only by the
// slack and behind x, which is not, is expanded, and the path costs
// 1 - u/2

static void check_lpa_band( void )
{
 const RealGraph g = band_graph();
 LPAStar< RealGraph > lpa( g );
 const auto x = lpa.solve();
 check( x.solved() && ( x.cost == c_band_cost ) &&
        ( x.path.size() == 3 ) && ( x.path.back() == 4 ) ,
        "LPA* with real costs, a state below the key of t* by the slack "
        "behind one that is not, expanded" );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
void test_lpa( const std::string & )
{
 check_lpa_band();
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
 check_lpa_policy();
 check_lpa_ties_move();
 check_observers();
 check_rebuilt( 3 );
 check_gaa_paper( false );
 check_gaa_paper( true );
 check_gaa_digraphs();
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  check_unbatched_grid< 4 >( seed );
  check_unbatched_grid< 8 >( seed );
  }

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
// the events of a DynamicGraph as text, and an observer that writes down
// those it receives

using GraphEvent = ADS::mod::variant_t< DomainModifications< std::uint32_t ,
                                                             int > >;

static std::string event_text( const GraphEvent & x )
{
 return( std::visit( []< class E >( const E & e ) -> std::string {
  using S = std::uint32_t;
  const auto n = []( auto v ) { return( std::to_string( v ) ); };
  if constexpr( std::is_same_v< E , EdgeCostRaised< S , int > > )
   return( "up " + n( e.h.u ) + ">" + n( e.h.v ) + " " + n( e.from ) + ":" +
           n( e.to ) );
  else if constexpr( std::is_same_v< E , EdgeCostLowered< S , int > > )
   return( "down " + n( e.h.u ) + ">" + n( e.h.v ) + " " + n( e.from ) +
           ":" + n( e.to ) );
  else if constexpr( std::is_same_v< E , StateBlocked< S > > )
   return( "block " + n( e.s ) );
  else if constexpr( std::is_same_v< E , StateFreed< S > > )
   return( "free " + n( e.s ) );
  else if constexpr( std::is_same_v< E , GoalAdded< S > > )
   return( "goal+ " + n( e.t ) );
  else if constexpr( std::is_same_v< E , GoalRemoved< S > > )
   return( "goal- " + n( e.t ) );
  else if constexpr( std::is_same_v< E , TargetMoved< S > > )
   return( "move " + n( e.from ) + ">" + n( e.to ) );
  else
   return( "rebuilt" );
  } , x ) );
 }

struct EventTape {
 std::vector< GraphEvent > v;
 template< class E >
  requires( ADS::mod::contains_v< E , DomainModifications< std::uint32_t ,
                                                           int > > &&
            ! std::is_same_v< E , ADS::mod::Rebuilt > )
 void on( const E & e ) { v.emplace_back( e ); }
 };
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the net effect of the events x by the rule of a FIFO queue, written
// plainly: x is cut into maximal runs whose events commute (the arcs and
// the states, the goals and the states, the moves and the states), and in
// each run the events of an arc, a state, a goal or the robot are merged
// into one at the place of the first, a no-op dropped

static std::vector< std::string > reference_net(
                                          const std::vector< GraphEvent > & x )
{
 using S = std::uint32_t;
 // the part of an event: 0 an arc, 1 a state, 2 a goal, 3 the robot
 const auto part = []( const GraphEvent & e ) {
  const int k = int( e.index() );
  return( k < 2 ? 0 : k < 4 ? 1 : k < 6 ? 2 : 3 );
  };
 struct Net {
  int part;
  S a , b;
  int from , to;                           // costs, or 1 if in, 0 if out
  };
 std::vector< std::string > out;
 std::vector< std::optional< Net > > run;
 std::vector< std::pair< std::tuple< int , S , S > , std::size_t > > at;
 unsigned parts = 0;
 const auto flush = [ & ]( void ) {
  for( const auto & n : run )
   if( n && ( n->from != n->to ) ) {
    const auto t = [ & ]( auto v ) { return( std::to_string( v ) ); };
    if( n->part == 0 )
     out.push_back( ( n->to > n->from ? "up " : "down " ) + t( n->a ) + ">" +
                    t( n->b ) + " " + t( n->from ) + ":" + t( n->to ) );
    else if( n->part == 1 )
     out.push_back( ( n->to ? "block " : "free " ) + t( n->a ) );
    else if( n->part == 2 )
     out.push_back( ( n->to ? "goal+ " : "goal- " ) + t( n->a ) );
    else
     out.push_back( "move " + t( n->a ) + ">" + t( n->b ) );
    }
  run.clear();
  at.clear();
  parts = 0;
  };
 for( const auto & e : x ) {
  const int p = part( e );
  for( int q = 0 ; q < 4 ; ++q )
   if( ( parts >> q ) & 1u )
    if( ( p != q ) && ( p != 1 ) && ( q != 1 ) ) {
     flush();
     break;
     }
  parts |= 1u << p;
  Net n{ p , 0 , 0 , 0 , 0 };
  std::visit( [ & ]< class E >( const E & y ) {
   if constexpr( requires { y.h.u; } )
    n = Net{ 0 , y.h.u , y.h.v , y.from , y.to };
   else if constexpr( requires { y.s; } )
    n = Net{ 1 , y.s , y.s , std::is_same_v< E , StateBlocked< S > > ? 0 : 1 ,
             std::is_same_v< E , StateBlocked< S > > ? 1 : 0 };
   else if constexpr( requires { y.t; } )
    n = Net{ 2 , y.t , y.t , y.added ? 0 : 1 , y.added ? 1 : 0 };
   else if constexpr( requires { y.from; } )
    n = Net{ 3 , y.from , y.to , 0 , 1 };
   } , e );
  const auto key = std::make_tuple( p , p == 3 ? S( 0 ) : n.a ,
                                    p == 3 ? S( 0 ) : n.b );
  auto it = std::find_if( at.begin() , at.end() , [ & ]( const auto & z ) {
   return( z.first == key );
   } );
  if( it == at.end() ) {
   at.emplace_back( key , run.size() );
   run.emplace_back( n );
   continue;
   }
  auto & m = run[ it->second ];
  if( ! m )
   m = n;
  else if( p == 3 ) {
   m->b = n.b;
   if( m->a == m->b )
    m.reset();
   }
  else {
   m->to = n.to;
   if( ( p != 0 ) && ( m->from == m->to ) )
    m.reset();
   }
  }
 flush();
 return( out );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the changes of arcs interleaved, in one batch, with those of the goals
// (LPA* and HD-LPA*) and with the moves of the robot (D* Lite and HD-D*
// Lite), each arc changed before and after a goal or a move: the events of
// the batch against the net effect by the rule of a FIFO queue of those of
// a twin graph told at once, and the four searches attached to their
// gridworlds against A* from scratch after every batch, with p workers

template< class Executor >
static void check_interleaved( unsigned p )
{
 using OG = DynamicGraph< int , ADS::Dynamic<> >;
 using Dist = StateHashDistribution< OG >;
 Executor ex( p );
 int bad = 0 , order = 0 , episodes = 0;
 for( int world = 0 ; world < 8 ; ++world ) {
  std::mt19937_64 rng( 1300 + std::uint64_t( world ) );
  auto gl = OG::gridworld( 15 , 0 , rng );      // arcs and goals
  auto gd = OG::gridworld( 15 , 0 , rng );      // arcs and the robot
  OG tl = gl , td = gd;                         // the twins, no batch
  std::vector< std::uint32_t > cands{ gl.goals().front() };
  while( cands.size() < 4 ) {
   const auto t = std::uint32_t( random_below( rng , gl.size() ) );
   if( ( t != gl.initial_state() ) &&
       ( std::find( cands.begin() , cands.end() , t ) == cands.end() ) )
    cands.push_back( t );
   }
  gl.set_heuristic_goals( cands );
  const auto goal = gd.goals().front();
  const Dist distl( gl , 3 ) , distd( gd , 5 );
  HDLPAOptions o;
  o.threads = p;
  o.audit = true;
  o.policy = IncrementalOptions::Policy::repair;
  LPAStar< OG > lpa( gl );
  HDLPAStar< OG , Dist , Executor > hl( gl , distl , o );
  DStarLite< OG > dsl( gd , goal , gd.initial_state() );
  HDDStarLite< OG , Dist , Executor > hd( gd , distd , goal ,
                                          gd.initial_state() , o );
  hl.set_executor( ex );
  hd.set_executor( ex );
  EventTape bl_tape , bd_tape , tl_tape , td_tape;
  gl.subject().attach( lpa );
  gl.subject().attach( hl );
  gl.subject().attach( bl_tape );
  gd.subject().attach( dsl );
  gd.subject().attach( hd );
  gd.subject().attach( bd_tape );
  tl.subject().attach( tl_tape );
  td.subject().attach( td_tape );
  const auto cost = [ & ]( void ) {
   return( random_below( rng , 5 ) == 0 ? infinite_cost< int >()
                                        : 1 + int( random_below( rng , 3 ) ) );
   };
  for( int e = 0 ; e <= 12 ; ++e ) {
   if( e > 0 ) {
    for( auto * t : { & bl_tape , & bd_tape , & tl_tape , & td_tape } )
     t->v.clear();
    {
     auto bl = ADS::batch( gl );
     auto bd = ADS::batch( gd );
     for( int k = 0 ; k < 3 ; ++k ) {
      std::vector< std::size_t > al , ad;
      for( int j = 0 ; j < 4 ; ++j ) {
       al.push_back( std::size_t( random_below( rng , gl.edges() ) ) );
       ad.push_back( std::size_t( random_below( rng , gd.edges() ) ) );
       }
      const auto arcs = [ & ]( void ) {
       for( const auto a : al ) {
        const int c = cost();
        gl.set_cost( a , c );
        tl.set_cost( a , c );
        }
       for( const auto a : ad ) {
        const int c = cost();
        gd.set_cost( a , c );
        td.set_cost( a , c );
        }
       };
      arcs();
      const auto t = cands[ random_below( rng , cands.size() ) ];
      if( ! gl.is_goal( t ) || ( gl.goals().size() > 1 ) ) {
       tl.set_goal( t , ! gl.is_goal( t ) );
       gl.set_goal( t , ! gl.is_goal( t ) );
       }
      const auto r = std::uint32_t( random_below( rng , gd.size() ) );
      if( r != goal ) {
       gd.set_start( r );
       td.set_start( r );
       }
      arcs();
      }
     }
    for( const auto & [ b , t ] : { std::pair( & bl_tape , & tl_tape ) ,
                                    std::pair( & bd_tape , & td_tape ) } ) {
     std::vector< std::string > got;
     for( const auto & x : b->v )
      got.push_back( event_text( x ) );
     order += got != reference_net( t->v );
     }
    }
   bad += ! same_as_astar( gl , lpa.solve() );
   bad += ! same_as_astar( gl , hl.solve() );
   const auto a = astar( gd );
   for( const auto & x : { dsl.solve() , hd.solve() } )
    bad += ( a.solved() != x.solved() ) ||
           ( a.solved() && ( a.cost != x.cost ) );
   ++episodes;
   }
  }
 const std::string t = ", p " + std::to_string( p ) + ", " +
                       executor_name< Executor >();
 check( order == 0 , "the events of " + std::to_string( 2 * ( episodes - 8 ) )
        + " batches, arcs changed before and after a goal or a move, as "
        "those of a FIFO queue merged only where they commute" + t );
 check( bad == 0 , "LPA*, HD-LPA*, D* Lite and HD-D* Lite attached, arcs "
        "changed before and after a goal or a move in one batch, " +
        std::to_string( episodes ) + " episodes against A*" + t );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// HD-LPA* and HD-D* Lite with 3 workers attached to a Grid whose cells
// are changed one at a time outside a batch, against A* from scratch after
// each change [see check_unbatched_grid()]

template< int Moves , class Executor >
static void check_unbatched_hd( Executor & ex , const std::string & rt )
{
 using G = Grid< Moves , ADS::Dynamic<> >;
 using D = AbstractStateDistribution< G >;
 auto m = GridMap::random( 30 , 20 , 0.2 , 5 , 5 );
 G g( m , 0 , 19 , 29 , 19 );
 const D dist( g );
 HDLPAOptions o;
 o.threads = 3;
 o.audit = true;
 HDLPAStar< G , D , Executor > h( g , dist , o );
 HDDStarLite< G , D , Executor > d( g , dist , g.goal_state() ,
                                    g.initial_state() , o );
 h.set_executor( ex );
 d.set_executor( ex );
 g.subject().attach( h );
 g.subject().attach( d );
 check( cells_one_by_one( m , g , h , d , 5 ) == 0 ,
        "HD-LPA* and HD-D* Lite attached to a grid " +
        std::to_string( Moves ) + ", 80 steps of a cell changed outside a "
        "batch against A*, p 3" + rt );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// whether the classes of the expansions of an episode of HD-LPA* are a
// partition of them

static bool hdlpa_partition( const SearchStats & a )
{
 return( a.matched + a.aborted_work + a.excess_beyond + a.excess_reexpanded +
         a.frozen + a.excess_lowered == a.expanded );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// HD-LPA* on gridworlds whose costs change and on random digraphs whose
// arcs and goals change, every episode against A* from scratch with the
// invariants audited at each barrier, with 1 to 8 workers, both rules of
// phase 1, the three policies, batches of 1 and 64, with and without the
// window on the least key; with Freeze::all no
// state expanded underconsistent twice in an episode (theorem 3), with
// one worker the expansions of LPA* within a tenth and none of a first key
// above B + k_m at the end of the episode, the expansions of a repair
// stopped by its budget counted only with its restart; the episode of the
// count to infinity of the design, which ends; a goal added
// underconsistent raised in phase 1, and a goal of rhs above the B of the
// start of phase 1 deferred to phase 2, which the audit checks along with
// the other rules of the phases; with real costs a state below the key of
// t* only by the slack, behind one that is not; HD-D* Lite with a robot
// that walks, and the restarts when a repair goes over its budget; both
// attached to a grid whose cells change one at a time; the restarts with
// the ties of A* against A*, the policy of before and the stop in phase 1

template< class Executor >
void test_hdlpa( const std::string & )
{
 using G = ObsGraph;
 using P = IncrementalOptions::Policy;
 using F = HDLPAOptions::Freeze;
 const std::string rt = ", " + executor_name< Executor >();
 for( unsigned p : { 1u , 3u } )
  check_interleaved< Executor >( p );
 for( unsigned p : { 1u , 2u , 3u , 8u } ) {
  Executor ex( p );
  for( F fz : { F::all , F::raised_parent } )
   for( P pol : { P::repair , P::adaptive , P::restart } ) {
    if( ( pol != P::repair ) && ( fz == F::raised_parent ) )
     continue;
    int bad = 0;
    std::uint32_t raises = 0;
    std::uint64_t hx = 0 , lx = 0 , restarts = 0 , beyond = 0 , frozen = 0;
    std::uint64_t excess = 0 , unmatched = 0 , under = 0;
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
     EventLog< G > log( g );
     for( int e = 0 ; e <= 20 ; ++e ) {
      if( e > 0 ) {
       g.perturb( 0.02 , world % 2 ? 4 : 0 , rng );
       log.drain_events( [ & ]( const auto & x ) {
        if constexpr( requires { x.from; } ) {
         h.edge_changed( x.u , x.v , x.from , x.to );
         l.edge_changed( x.u , x.v , x.from , x.to );
         }
        } );
       }
      const auto x = h.solve();
      const auto y = l.solve();
      bad += ! same_as_astar( g , x );
      bad += ( ( x.stats.aborts == 0 ) != ( x.stats.aborted_work == 0 ) ) ||
             ( x.stats.aborted_work > x.stats.expanded ) ||
             ( x.stats.frozen > x.stats.under ) ||
             ( ( e == 0 ) && ( x.stats.frozen > 0 ) ) ||
             ! hdlpa_partition( x.stats ) ||
             ( x.stats.excess_beyond > x.stats.beyond );
      beyond += x.stats.beyond;
      frozen += x.stats.frozen;
      if( e > 0 )
       under += x.stats.under;
      excess += x.stats.expanded - x.stats.matched;
      unmatched += x.stats.matched != y.stats.expanded;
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
    if( p == 1 )
     check( beyond == 0 , "HD-LPA* one worker: no expansion of a first key "
            "above B + k_m at the end of its episode" + t );
    if( ( p == 1 ) || ( pol == P::restart ) )
     check( frozen == 0 , "HD-LPA* no raise undone (frozen) with one "
            "worker or with restarts only" + t );
    if( ( p == 1 ) && ( pol == P::repair ) )
     check( under > 0 , "HD-LPA* one worker: " + std::to_string( under ) +
            " raises, none undone" + t );
    if( ( p == 1 ) && ( pol == P::repair ) )
     check( ( excess == 0 ) && ( unmatched == 0 ) , "HD-LPA* one worker: "
            "every expansion matched, as many as those of LPA*, excess " +
            std::to_string( excess ) + " in " + std::to_string( unmatched ) +
            " episodes" + t );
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
   EventLog< G > log( g );
   const auto x0 = h.solve();
   bad += ! same_as_astar( g , x0 ) || ! hdlpa_partition( x0.stats );
   for( int e = 0 ; e < 8 ; ++e ) {
    digraph_change( g , cands , true , r );
    h.take_events( log );
    const auto x = h.solve();
    bad += ! same_as_astar( g , x ) || ! hdlpa_partition( x.stats );
    }
   }
  check( bad == 0 , "HD-LPA* 150 random digraphs, 9 episodes, the classes "
                    "of the expansions a partition, p " +
                    std::to_string( p ) + rt );
  }

 // s0 -> u (1), u <-> v (1), v -> t (1), u and v on two workers: the
 // episode that removes s0 -> u, after which t is unreachable, ends
 Executor ex1( 1 ) , ex2( 2 ) , ex3( 3 ) , ex4( 4 );
 for( int k = 0 ; k < 50 ; ++k ) {
  G g( 4 , 0 );
  const auto e = g.add_edge( 0 , 1 , 1 );
  g.add_edge( 1 , 2 , 1 );
  g.add_edge( 2 , 1 , 1 );
  g.add_edge( 2 , 3 , 1 );
  g.set_goal( 3 , true );
  EventLog< G > log( g );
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
  LPAStar< G > l( g );
  const bool first = ( h.solve().cost == 3 ) && ( l.solve().cost == 3 );
  g.set_cost( e , infinite_cost< int >() );
  h.take_events( log );
  l.edge_changed( 0 , 1 , 1 , infinite_cost< int >() );
  const auto x = h.solve();
  const auto y = l.solve();
  // the excess over LPA*, which raises u, v and t once each, whatever
  // the interleaving: the reexpansions, and no expansion stopped, beyond
  // or frozen, since every raise holds (t is unreachable)
  const auto & a = x.stats;
  const bool split = ( y.stats.expanded == 3 ) && ( a.aborted_work == 0 ) &&
                     ( a.beyond == 0 ) && ( a.frozen == 0 ) &&
                     ( a.expanded == y.stats.expanded + a.reexpanded +
                                     a.aborted_work + a.beyond + a.frozen ) &&
                     hdlpa_partition( a ) && ( a.matched == 3 ) &&
                     ( a.excess_reexpanded == a.reexpanded ) &&
                     ( a.excess_lowered == 0 );
  if( ! first || x.solved() || y.solved() || ! split ) {
   check( false , "HD-LPA* the count to infinity of the design, "
          "expanded " + std::to_string( a.expanded ) + " reexpanded " +
          std::to_string( a.reexpanded ) + " frozen " +
          std::to_string( a.frozen ) + ", LPA* " +
          std::to_string( y.stats.expanded ) + " " +
          std::to_string( y.stats.reexpanded ) + rt );
   break;
   }
  if( k == 49 )
   check( true , "HD-LPA* the count to infinity of the design ends, 50 runs,"
                 " its excess over LPA* split into reexpanded, aborted_work,"
                 " beyond and frozen" + rt );
  }

 // the inline start: the count to infinity of the design handed over to
 // the workers after the first raise (one expansion) and after two
 for( int k = 0 ; k < 40 ; ++k ) {
  G g( 4 , 0 );
  const auto e = g.add_edge( 0 , 1 , 1 );
  g.add_edge( 1 , 2 , 1 );
  g.add_edge( 2 , 1 , 1 );
  g.add_edge( 2 , 3 , 1 );
  g.set_goal( 3 , true );
  EventLog< G > log( g );
  const TableDistribution< G > dist{ { 0 , 0 , 1 , unsigned( k % 2 ) } };
  HDLPAOptions o;
  o.threads = 2;
  o.audit = true;
  o.batch = 1;
  o.flush_period = 1;
  o.policy = P::repair;
  o.freeze = k % 4 < 2 ? F::all : F::raised_parent;
  o.inline_work = 1 + k % 3 / 2;
  HDLPAStar< G , TableDistribution< G > , Executor > h( g , dist , o );
  h.set_executor( ex2 );
  const bool first = h.solve().cost == 3;
  g.set_cost( e , infinite_cost< int >() );
  h.take_events( log );
  const auto x = h.solve();
  if( ! first || x.solved() || ( x.stats.phases == 0 ) ||
      ( x.stats.inlined != std::uint64_t( o.inline_work ) ) ) {
   check( false , "HD-LPA* the count to infinity handed over" + rt );
   break;
   }
  if( k == 39 )
   check( true , "HD-LPA* the count to infinity handed over after 1 and 2 "
                 "expansions ends, 40 runs" + rt );
  }

 // s0 -> a (1), a -> t (1), s0 -> u (3), u the goal: the second episode
 // raises a -> t to 5 and lowers s0 -> u to 2, which leaves t
 // underconsistent with g( t ) = B = 2, and the third makes t a goal and
 // changes nothing else, so that its episode has no increase and B does not
 // rise; t, which only a raise makes consistent, is raised in phase 1 and
 // not in phase 2, which the audit checks
 for( int k = 0 ; k < 8 ; ++k ) {
  G g( 4 , 0 );
  g.add_edge( 0 , 1 , 1 );
  const auto at = g.add_edge( 1 , 2 , 1 );
  const auto su = g.add_edge( 0 , 3 , 3 );
  g.set_goal( 3 , true );
  EventLog< G > log( g );
  const unsigned p = k % 2 ? 2 : 1;
  const TableDistribution< G > dist{ { 0 , unsigned( k / 2 % 2 ) % p ,
                                       unsigned( k / 4 ) % p , 0 } };
  HDLPAOptions o;
  o.threads = p;
  o.audit = true;
  o.batch = 1;
  o.flush_period = 1;
  o.policy = P::repair;
  HDLPAStar< G , TableDistribution< G > , Executor > h( g , dist , o );
  h.set_executor( p == 1 ? ex1 : ex2 );
  std::string why;
  bool ok = false;
  try {
   const bool first = h.solve().cost == 3;
   g.set_cost( at , 5 );
   g.set_cost( su , 2 );
   h.take_events( log );
   const bool second = h.solve().cost == 2;
   g.set_goal( 2 , true );
   h.take_events( log );
   const auto x = h.solve();
   ok = first && second && ( x.cost == 2 ) && ( x.stats.phases == 2 ) &&
        ( x.stats.under == 1 );
   }
  catch( const std::logic_error & e ) {
   why = std::string( ": " ) + e.what();
   }
  if( ! ok ) {
   check( false , "HD-LPA* a goal added underconsistent, raised in phase 1" +
          why + rt );
   break;
   }
  if( k == 7 )
   check( true , "HD-LPA* a goal added underconsistent with g = B, in an "
                 "episode with no increase, raised in phase 1 and not in "
                 "phase 2, 1 and 2 workers" + rt );
  }

 // s0 -> u (2), s0 -> a (1), a -> w (4), u and w the goals, on 2 workers:
 // the second episode removes s0 -> u, and phase 1 raises u, after which B
 // rises from 2 to 5; w, overconsistent with rhs( w ) = 5 above the B of
 // the start of phase 1, waits for phase 2, which the audit checks
 for( int k = 0 ; k < 8 ; ++k ) {
  G g( 4 , 0 );
  const auto su = g.add_edge( 0 , 2 , 2 );
  g.add_edge( 0 , 1 , 1 );
  g.add_edge( 1 , 3 , 4 );
  g.set_goal( 2 , true );
  g.set_goal( 3 , true );
  EventLog< G > log( g );
  const TableDistribution< G > dist{ { unsigned( k % 2 ) ,
                                       unsigned( k / 2 % 2 ) ,
                                       unsigned( k / 4 ) , 1 } };
  HDLPAOptions o;
  o.threads = 2;
  o.audit = true;
  o.batch = 1;
  o.flush_period = 1;
  o.policy = P::repair;
  o.freeze = k % 2 ? F::all : F::raised_parent;
  HDLPAStar< G , TableDistribution< G > , Executor > h( g , dist , o );
  h.set_executor( ex2 );
  std::string why;
  bool ok = false;
  try {
   const bool first = h.solve().cost == 2;
   g.set_cost( su , infinite_cost< int >() );
   h.take_events( log );
   const auto x = h.solve();
   ok = first && ( x.cost == 5 ) && ( x.stats.phases == 2 );
   }
  catch( const std::logic_error & e ) {
   why = std::string( ": " ) + e.what();
   }
  if( ! ok ) {
   check( false , "HD-LPA* a goal of rhs above the B of the start of "
          "phase 1 deferred" + why + rt );
   break;
   }
  if( k == 7 )
   check( true , "HD-LPA* a goal of rhs above the B of the start of phase "
                 "1, which a raise makes the least, deferred to phase 2, 2 "
                 "workers" + rt );
  }

 // the graph of band_graph() on 1 to 4 workers, with the audit: without
 // the inline start all the states on the owner of t*, which sets B at
 // once, and with it (every message applied at once) x and y on one worker
 // and the others spread; y, below the key of t* only by the slack and
 // behind x, which is not, is expanded, and the path costs 1 - u/2
 {
  Executor * exs[] = { & ex1 , & ex2 , & ex3 , & ex4 };
  const RealGraph g = band_graph();
  int runs = 0;
  bool ok = true;
  std::string why;
  for( unsigned p = 1 ; ok && ( p <= 4 ) ; ++p )
   for( double inl : { 0.0 , 1e9 } )
    for( unsigned w = 0 ; ok && ( w < p ) ; ++w ) {
     HDLPAOptions o;
     o.threads = p;
     o.audit = true;
     o.batch = 1;
     o.flush_period = 1;
     o.inline_work = inl;
     const unsigned t = unsigned( ADS::splitmix64( o.seed ) % p );
     const TableDistribution< RealGraph > dist{ inl > 0 ?
      std::vector< unsigned >{ 0 , w + 1 , w , w , w + 2 } :
      std::vector< unsigned >( 5 , t ) };
     HDLPAStar< RealGraph , TableDistribution< RealGraph > , Executor >
      h( g , dist , o );
     h.set_executor( *exs[ p - 1 ] );
     try {
      const auto x = h.solve();
      ok = x.solved() && ( x.cost == c_band_cost ) &&
           ( x.path.size() == 3 ) && ( x.path.back() == 4 );
      }
     catch( const std::logic_error & e ) {
      ok = false;
      why = std::string( ": " ) + e.what();
      }
     if( ! ok )
      why = ", " + std::to_string( p ) + " workers" +
            ( inl > 0 ? " inline" : "" ) + why;
     ++runs;
     }
  check( ok , "HD-LPA* with real costs, a state below the key of t* by "
              "the slack behind one that is not, expanded, 1 to 4 "
              "workers, " + std::to_string( runs ) + " runs" + why + rt );
  }

 // the inline start of 0, 16 and all the expansions of an episode, on
 // gridworlds whose costs change and on random digraphs whose arcs and
 // goals change, every episode against A* with the audit: with 0 none,
 // with all of them no phase, no message and the expansions of one worker
 // within a tenth of LPA*, with 16 some episodes ended inline and some
 // handed over, the raises of phase 1 at most 1 with Freeze::all, and a
 // budget too small for any repair stopping some inline
 {
  int bad = 0;
  std::uint64_t ix = 0 , lx = 0 , ended = 0 , handed = 0 , stopped = 0;
  for( unsigned p : { 2u , 4u } ) {
   Executor ex( p );
   for( const double tau : { 0.0 , 16.0 , HUGE_VAL } )
    for( int world = 0 ; world < 4 ; ++world ) {
     std::mt19937_64 rng( 300 + std::uint64_t( world ) );
     auto g = G::gridworld( world < 2 ? 21 : 31 , world % 2 ? 0.2 : 0 ,
                            rng );
     const StateHashDistribution< G > dist( g , 3 );
     HDLPAOptions o;
     o.threads = p;
     o.audit = true;
     o.inline_work = tau;
     o.freeze = world % 2 ? F::all : F::raised_parent;
     o.policy = world == 3 ? P::adaptive : P::repair;
     o.ties = IncrementalOptions::Ties::lpa;
     if( world == 3 ) {
      o.beta = 0.01;
      o.rho = 1e9;
      o.gamma = 1e9;
      }
     o.window = world == 2 ? 2 : -1;
     HDLPAStar< G , StateHashDistribution< G > , Executor > h( g , dist , o );
     h.set_executor( ex );
     LPAStar< G > l( g );
     EventLog< G > log( g );
     for( int e = 0 ; e <= 20 ; ++e ) {
      if( e > 0 ) {
       g.perturb( 0.02 , world % 2 ? 4 : 0 , rng );
       log.drain_events( [ & ]( const auto & y ) {
        if constexpr( requires { y.from; } ) {
         h.edge_changed( y.u , y.v , y.from , y.to );
         l.edge_changed( y.u , y.v , y.from , y.to );
         }
        } );
       }
      const auto x = h.solve();
      const auto y = l.solve();
      const auto & st = x.stats;
      std::uint64_t by = 0;
      for( const auto c : st.expanded_by )
       by += c;
      bad += ! same_as_astar( g , x ) || ( by + st.inlined != st.expanded ) ||
             ( ( st.aborts == 0 ) != ( st.aborted_work == 0 ) ) ||
             ( st.inlined > std::uint64_t( std::min( tau , 1e18 ) ) );
      if( tau == 0 )
       bad += st.inlined != 0;
      if( tau == HUGE_VAL ) {
       bad += ( st.phases != 0 ) || ( st.sent != 0 ) ||
              ( st.messages != 0 );
       if( ( world < 3 ) && ( e > 0 ) ) {
        ix += st.expanded;
        lx += y.stats.expanded;
        }
       }
      if( tau == 16 ) {
       ended += st.phases == 0;
       handed += ( st.phases > 0 ) && ( st.inlined == 16 );
       stopped += ( world == 3 ) && ( st.aborts > 0 ) && ( e > 0 ) &&
                  ( st.aborted_work <= 16 );
       if( ( st.phases > 0 ) && ( o.freeze == F::all ) )
        bad += h.max_raises() > 1;
       }
      }
     }
   }
  check( bad == 0 , "HD-LPA* the inline start of 0, 16 and all the "
                    "expansions, 504 episodes against A*, p 2 and 4" + rt );
  check( 10 * ix <= 11 * lx , "HD-LPA* all inline: " + std::to_string( ix ) +
         " expansions, LPA* " + std::to_string( lx ) + rt );
  check( ( ended > 0 ) && ( handed > 0 ) && ( stopped > 0 ) ,
         "HD-LPA* 16 inline: " + std::to_string( ended ) + " episodes "
         "ended inline, " + std::to_string( handed ) + " handed over, " +
         std::to_string( stopped ) + " stopped inline by the budget" + rt );
  }

 // random digraphs whose arcs and goals change, with the inline start of
 // 4 expansions, batches of 1
 {
  Executor ex( 3 );
  int bad = 0;
  std::vector< std::uint32_t > cands;
  for( std::uint64_t t = 0 ; t < 100 ; ++t ) {
   std::mt19937_64 r( 11 * 1000003 + t );
   auto g = random_digraph( r , cands );
   g.set_heuristic_goals( cands );
   const StateHashDistribution< G > dist( g , t );
   HDLPAOptions o;
   o.threads = 3;
   o.audit = true;
   o.batch = 1;
   o.flush_period = 1;
   o.inline_work = 4;
   o.freeze = t % 2 ? F::all : F::raised_parent;
   HDLPAStar< G , StateHashDistribution< G > , Executor > h( g , dist , o );
   h.set_executor( ex );
   EventLog< G > log( g );
   bad += ! same_as_astar( g , h.solve() );
   for( int e = 0 ; e < 8 ; ++e ) {
    digraph_change( g , cands , true , r );
    h.take_events( log );
    bad += ! same_as_astar( g , h.solve() );
    }
   }
  check( bad == 0 , "HD-LPA* 100 random digraphs, 9 episodes, 4 inline, "
                    "p 3" + rt );
  }

 // the table of CZHDA* for 4 workers, built on a sample of a gridworld
 // before its costs change, over 10 episodes
 {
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
  EventLog< G > log( g );
  int bad = 0;
  for( int e = 0 ; e < 10 ; ++e ) {
   if( e > 0 ) {
    g.perturb( 0.02 , 0 , rng );
    log.drain_events( [ & ]( const auto & y ) {
     if constexpr( requires { y.from; } )
      h.edge_changed( y.u , y.v , y.from , y.to );
     } );
    }
   bad += ! same_as_astar( g , h.solve() );
   }
  check( bad == 0 , "HD-LPA*[CZ] gridworld, 10 episodes against A*" + rt );
  }

 check_unbatched_hd< 4 >( ex3 , rt );
 check_unbatched_hd< 8 >( ex3 , rt );

 // grids of cells with 8 moves, told by the events of the cells, without
 // and then with corner cutting (a board)
 for( int v = 0 ; v < 2 ; ++v ) {
  using G8 = Grid< 8 , ADS::Dynamic<> >;
  auto b = random_board( 60 , 40 , 0.2 , 4 , 8 , GridCost::cells );
  G8 g = v ? G8( b ) : G8( b.map , b.sx , b.sy , b.gx , b.gy );
  const AbstractStateDistribution< G8 > dist( g );
  HDLPAOptions o;
  o.threads = 3;
  o.audit = true;
  HDLPAStar< G8 , AbstractStateDistribution< G8 > , Executor > h( g , dist ,
                                                                  o );
  h.set_executor( ex3 );
  EventLog< G8 > log( g );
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
   h.take_events( log );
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
   EventLog< G > log( g );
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
    d.take_events( log );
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
  EventLog< G > log( g );
  int bad = ! same_as_astar( g , h.solve() );
  std::uint64_t restarts = 0 , aborted = 0 , heads = 0;
  for( int e = 0 ; e < 20 ; ++e ) {
   g.perturb( 0.05 , 0 , rng );
   h.take_events( log );
   const auto x = h.solve();
   bad += ! same_as_astar( g , x );
   restarts += x.stats.restarts;
   aborted += x.stats.aborted_work;
   heads += x.stats.heads;
   bad += ( ( x.stats.aborts == 0 ) != ( x.stats.aborted_work == 0 ) ) ||
          ( x.stats.aborted_work > x.stats.expanded ) ||
          ( x.stats.head_place < 0 ) || ( x.stats.head_place > 7 ) ||
          ( ( x.stats.heads == 0 ) && ( x.stats.head_place != 0 ) );
   }
  check( ( bad == 0 ) && ( restarts > 0 ) && ( aborted > 0 ) &&
         ( heads > 0 ) , "HD-LPA* repairs over budget restarted (" +
         std::to_string( restarts ) + " of 20, " + std::to_string( aborted ) +
         " expansions of the repairs stopped, " + std::to_string( heads ) +
         " heads), p 4" + rt );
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

 // the order of the overconsistent states and the policy: with
 // Ties::deep a restart of one worker expands at most the states of A*
 // (its ties toward the larger g), fewer than with Ties::lpa on the
 // gridworlds with blocked cells, and every episode has the cost of A*
 // with the invariants audited, with the default policy on 3 workers
 // (Ties::lpa, Predictor::uniform, beta 2, no prediction) and with the
 // predictor by bucket, beta 1 and the stop in phase 1 (kappa) on 3
 // workers with Ties::lpa, whose stops are restarts; the rule of that stop
 // is checked on given counts
 {
  std::uint64_t ax = 0 , dx = 0 , bx = 0 , lx = 0 , aborts = 0 ,
                restarts = 0;
  int bad = 0;
  for( int world = 0 ; world < 4 ; ++world )
   for( int v = 0 ; v < 4 ; ++v ) {
    std::mt19937_64 rng( 700 + std::uint64_t( world ) );
    auto g = G::gridworld( 41 , world % 2 ? 0.25 : 0 , rng );
    const StateHashDistribution< G > dist( g , 5 );
    HDLPAOptions o;
    o.audit = true;
    o.threads = v < 2 ? 1 : 3;
    o.ties = v == 1 ? IncrementalOptions::Ties::lpa
                    : IncrementalOptions::Ties::deep;
    if( v < 2 )
     o.policy = P::restart;
    if( v == 2 ) {
     o.ties = IncrementalOptions::Ties::lpa;
     o.predictor = IncrementalOptions::Predictor::uniform;
     o.beta = 2;
     o.gamma = HUGE_VAL;
     }
    if( v == 3 ) {
     o.ties = IncrementalOptions::Ties::lpa;
     o.predictor = IncrementalOptions::Predictor::bucket;
     o.beta = 1;
     o.kappa = 0.5;
     }
    HDLPAStar< G , StateHashDistribution< G > , Executor > h( g , dist , o );
    Executor ex( o.threads );
    h.set_executor( ex );
    EventLog< G > log( g );
    for( int e = 0 ; e <= 15 ; ++e ) {
     if( e > 0 ) {
      g.perturb( 0.03 , world % 2 ? 6 : 0 , rng );
      h.take_events( log );
      }
     const auto x = h.solve();
     bad += ! same_as_astar( g , x );
     if( v == 0 ) {
      ax += astar( g ).stats.expanded;
      dx += x.stats.expanded;
      if( world % 2 )
       bx += x.stats.expanded;
      }
     if( ( v == 1 ) && ( world % 2 ) )
      lx += x.stats.expanded;
     aborts += x.stats.aborts;
     restarts += x.stats.restarts;
     bad += x.stats.aborts > x.stats.restarts;
     }
    }
  check( bad == 0 , "HD-LPA* the ties and the policies, 256 episodes "
                    "against A*" + rt );
  check( ( 100 * dx <= 105 * ax ) && ( bx < lx ) , "HD-LPA* deep ties: "
         "restarts of " + std::to_string( dx ) + " expansions, A* " +
         std::to_string( ax ) + ", blocked cells " + std::to_string( bx ) +
         ", with the ties of LPA* " + std::to_string( lx ) + rt );
  IncrementalOptions io;
  io.kappa = 0.5;
  detail::incremental_reopt r( io );
  ADS::ReoptStats st;
  st.lastScratch = 100;
  r.predicted = 40;
  const bool early = ! r.abandon_early( st , 50 , 20 ) &&
                     r.abandon_early( st , 60 , 41 ) &&
                     ! r.abandon_early( st , 30 , 25 );
  r.predicted = 0;
  check( early && ! r.abandon_early( st , 60 , 41 ) && ( restarts >= aborts ) ,
         "HD-LPA* stops in phase 1 over kappa times the prediction and a "
         "restart, " + std::to_string( aborts ) + " of " +
         std::to_string( restarts ) + " restarts" + rt );
  }

 // a goal that loses its only parent on 2 workers: s0 -> a -> b -> t (1
 // each) and s0 -> x_i (5) with chains of 20 arcs of cost 1 from each x_i,
 // h 0; raising s0 -> a to 2 raises b and t in phase 1, b frozen, so that
 // B is infinite until phase 2, and the x_i, not eligible with the B of
 // the start of phase 1, wait for phase 2, where the cost 4 leaves them in
 // U (a worker may still expand some while B is infinite), with both ties
 {
  std::uint64_t worst = 0 , lpa = 0;
  int bad = 0;
  for( int k = 0 ; k < 20 ; ++k )
   for( const bool deep : { true , false } ) {
    const int fan = 30 , len = 20;
    G g( std::size_t( 4 + fan * len ) , 0 );
    const auto e = g.add_edge( 0 , 1 , 1 );
    g.add_edge( 1 , 2 , 1 );
    g.add_edge( 2 , 3 , 1 );
    for( int i = 0 ; i < fan ; ++i ) {
     const auto x = G::state_type( 4 + i * len );
     g.add_edge( 0 , x , 5 );
     for( int j = 1 ; j < len ; ++j )
      g.add_edge( x + G::state_type( j - 1 ) , x + G::state_type( j ) , 1 );
     }
    g.set_goal( 3 , true );
    EventLog< G > log( g );
    std::vector< unsigned > own( g.size() );
    for( std::size_t v = 0 ; v < own.size() ; ++v )
     own[ v ] = unsigned( ( v + std::size_t( k ) ) % 2 );
    const TableDistribution< G > dist{ own };
    HDLPAOptions o;
    o.threads = 2;
    o.audit = true;
    o.policy = P::repair;
    o.ties = deep ? IncrementalOptions::Ties::deep
                  : IncrementalOptions::Ties::lpa;
    HDLPAStar< G , TableDistribution< G > , Executor > h( g , dist , o );
    h.set_executor( ex2 );
    bad += h.solve().cost != 3;
    g.set_cost( e , 2 );
    h.take_events( log );
    const auto x = h.solve();
    bad += ! same_as_astar( g , x );
    if( deep )
     worst = std::max( worst , x.stats.expanded );
    else
     lpa = std::max( lpa , x.stats.expanded );
    }
  check( ( bad == 0 ) && ( 4 * std::max( worst , lpa ) < 30 * 20 ) ,
         "HD-LPA* a goal raised with its parent frozen: at most " +
         std::to_string( worst ) + " expansions in 20 repairs with the deep "
         "ties, " + std::to_string( lpa ) + " with those of LPA*, p 2" + rt );
  }

 // the threshold of Ties::automatic, per search: HD-LPA* takes the deep
 // ties from 2 workers, HD-D* Lite never, deep_from overrides both (with
 // deep_never too) and Ties::lpa and Ties::deep the threshold, and real
 // costs keep the ties of LPA*; HD-LPA* with the default ties on 2
 // workers repairs as A*
 {
  using I = IncrementalOptions;
  std::mt19937_64 rng( 77 );
  auto g = G::gridworld( 21 , 0.2 , rng );
  const auto goal = g.goals().front();
  const StateHashDistribution< G > dist( g , 3 );
  const auto lpa = [ & ]( unsigned p , I::Ties t , unsigned from ) {
   HDLPAOptions o;
   o.threads = p;
   o.ties = t;
   o.deep_from = from;
   return( HDLPAStar< G , StateHashDistribution< G > , Executor >(
            g , dist , o ).deep_ties() );
   };
  const auto robot = [ & ]( unsigned p , I::Ties t , unsigned from ) {
   HDLPAOptions o;
   o.threads = p;
   o.ties = t;
   o.deep_from = from;
   return( HDDStarLite< G , StateHashDistribution< G > , Executor >(
            g , dist , goal , g.initial_state() , o ).deep_ties() );
   };
  const auto A = I::Ties::automatic;
  const auto never = I::deep_never;
  bool ok = ! lpa( 1 , A , 0 ) && lpa( 2 , A , 0 ) && lpa( 4 , A , 0 ) &&
            ! lpa( 16 , A , never ) && ! robot( 2 , A , 0 ) &&
            ! robot( 4 , A , 0 ) && ! robot( 16 , A , 0 ) &&
            ! lpa( 2 , A , 3 ) && lpa( 3 , A , 3 ) && robot( 2 , A , 2 ) &&
            robot( 16 , A , 4 ) && ! lpa( 4 , I::Ties::lpa , 0 ) &&
            ! robot( 4 , I::Ties::lpa , 0 ) &&
            robot( 2 , I::Ties::deep , 0 ) && robot( 4 , I::Ties::deep , 0 ) &&
            robot( 16 , I::Ties::deep , never );
  using R = DynamicGraph< double , ADS::Dynamic<> >;
  R rg( 3 , 0 );
  rg.add_edge( 0 , 1 , 0.5 );
  rg.add_edge( 1 , 2 , 0.5 );
  rg.set_goal( 2 , true );
  const StateHashDistribution< R > rd( rg , 3 );
  HDLPAOptions ro;
  ro.threads = 4;
  ok = ok && ! HDLPAStar< R , StateHashDistribution< R > , Executor >(
                rg , rd , ro ).deep_ties();
  HDLPAOptions o;
  o.threads = 2;
  o.audit = true;
  HDLPAStar< G , StateHashDistribution< G > , Executor > h( g , dist , o );
  h.set_executor( ex2 );
  EventLog< G > log( g );
  int bad = 0;
  for( int ep = 0 ; ep < 20 ; ++ep ) {
   bad += ! same_as_astar( g , h.solve() );
   g.perturb( 0.02 , 4 , rng );
   h.take_events( log );
   }
  check( ok && h.deep_ties() && ( bad == 0 ) ,
         "Ties::automatic deep from 2 workers in HD-LPA*, never in HD-D* "
         "Lite, overridden by deep_from, lpa or deep, never with real "
         "costs; 20 episodes of HD-LPA* against A*, p 2" + rt );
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
