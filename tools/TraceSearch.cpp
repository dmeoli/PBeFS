/*--------------------------------------------------------------------------*/
/*-------------------------- File TraceSearch.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Records the trace of a search [see TraceRecorder.h]: it runs one search
 * on one instance with a TraceRecorder and writes the events, one JSON
 * object per line after a header line, with a summary of the search on the
 * standard error.
 *
 *     TraceSearch [options]
 *
 *     --domain   8puzzle | 15puzzle | grid | queens | rubik | hanoi |
 *                pancake | topspin | knapsack               (8puzzle)
 *     --heur     h1 | h2 (8puzzle), h2 | 555 (15puzzle), none | korf
 *                (rubik), none | pdb (hanoi)                (h2, none)
 *     --algo     a search of Factory.h (astar, bfs, ida or idastar,
 *                rbfs, fringe, hda, spa, mqa, safepbnf or pbnf, tds;
 *                those with no observer write no events), pase or farm
 *                for the Domains, a scheme of BranchAndBoundScheme.h
 *                (bb, bb-shared and bb-dist aliases of sequential,
 *                shared and distributed) for knapsack       (astar, bb)
 *     --threads  <workers of the parallel searches>         (1)
 *     --board    <tiles of the start, the blank 0, row by row>
 *     --instance <line of data/15-puzzle/korf100.txt or of
 *                data/rubik/korf10.txt>                     (79, 1)
 *     --walk     <moves of a random walk from the goal, in place of
 *                --board or --instance>                     (none)
 *     --size     <n of queens, items of knapsack, side of grid,
 *                disks of hanoi, 8 or 10, pancakes, 10 or 14,
 *                tokens of topspin, 12>          (8, 40, 64, 8, 10, 12)
 *     --seed     <seed of --walk, of grid and of knapsack>  (1)
 *     --data     <directory of the data>                    (data)
 *     --cache    <directory of the tables of korf>          (none)
 *     --cap      <events recorded, 0 none>                  (1000000)
 *     --every    <one event recorded every k>               (1)
 *     --events   <kinds recorded, comma-separated, or all>  (all)
 *     --limit    <nodes stored, expansions of IDA*, evaluations of B&B,
 *                0 none>                                    (0)
 *     --out      <file of the trace, - for the standard output>  (-)
 *
 * The 8-puzzle starts by default from the board of figure 3.28 of Russell
 * and Norvig, "Artificial Intelligence: A Modern Approach" (3rd edition,
 * 2010), whose optimal path costs 26, with the goal of Korf (the blank in
 * the top-left corner); h1 is the number of the misplaced tiles, h2 the
 * Manhattan distance, 555 the additive tables of the partition 5-5-5. The
 * grid is a random map of side --size with a quarter of the cells blocked
 * and 8 moves, from the bottom-left to the bottom-right corner; the queens
 * are placed column by column; the cube with --heur korf takes the tables
 * of Korf (1997), 82 megabytes, built in minutes or read from --cache, and
 * an instance of korf10.txt asks for billions of expansions, which --limit
 * bounds; the Towers of Hanoi have four pegs, all the disks on the first
 * at the start (or --walk random moves from the goal) and on the last at
 * the goal, and --heur pdb takes the additive tables of the smaller and
 * the larger half of the disks; the knapsack is a random instance of the
 * weakly correlated class of Pisinger with weights up to 1000; the
 * pancakes are a random stack of --seed with the gap heuristic, and TopSpin
 * a ring of 12 tokens with a turnstile of 4, --walk random moves from the
 * identity, with the heuristic of its breakpoints. The ids of the trace
 * are the states themselves where they are a word (the packed boards of
 * the puzzles, the cells of the grid, two bits per disk of the pegs of
 * Hanoi, 4 bits per position of the pancakes and of TopSpin), so that a
 * reader decodes them, else (the cube) their hashes in the Domain, with
 * the states of all the hashes in --out.states (a line per state: the id
 * in hex and the cubies), and for the knapsack the number of the items fixed (in the top byte) and
 * those taken among them (in the bits); a last line, after the events,
 * gives the result: for a Domain its status, cost, path (by the ids) and
 * counters, and the instance (the start of a puzzle, the map of the grid,
 * the cubies of the cube, the stack of pancakes, the ring of TopSpin), and
 * for the cube, the pancakes and TopSpin also the states of the path (and
 * for the cube the moves between them); for the
 * knapsack the value found, the optimum, the counters and the instance
 * (profits, weights and capacity). The kinds of --events are those that
 * the trace names (expand, generate, duplicate, push, pop, message,
 * threshold, solution, evaluate, branch, prune). PBNF takes the
 * sliding-tile puzzles and the grid, PA*SE the sliding-tile puzzles.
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

#include "TraceSearch.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
// the start of a sliding-tile puzzle as the instance of the result

template< class B >
static void tiles_instance( const B & b )
{
 std::ostringstream os;
 os << "{\"board\":[";
 for( std::size_t i = 0 ; i < b.size() ; ++i )
  os << ( i ? "," : "" ) << int( b[ i ] );
 os << "]}";
 instance_json = os.str();
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the start of a sliding-tile puzzle: --board, or --walk random moves of
// the blank from the goal, or the board b

template< class P >
static typename P::board_type tiles_start( typename P::board_type b )
{
 if( ! opt[ "board" ].empty() ) {
  std::istringstream in( opt[ "board" ] );
  for( auto & t : b ) {
   int x;
   if( ! ( in >> x ) )
    throw( std::invalid_argument( "--board wants the tiles" ) );
   t = std::uint8_t( x );
   }
  }
 else
  if( ! opt[ "walk" ].empty() ) {
   const P g( P::korf_goal() );
   std::mt19937_64 gen( number( "seed" ) );
   auto s = g.initial_state();
   for( std::uint64_t i = number( "walk" ) ; i > 0 ; --i ) {
    std::vector< typename P::state_type > next;
    g.for_each_successor( s , 0 , [ & ]( const auto & t , int , int ) {
     next.push_back( t );
     } );
    s = next[ random_below( gen , next.size() ) ];
    }
   b = P::unpack( s );
   }
 return( b );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the line --instance (counted from 1) of a file of the data, without the
// comments

static std::string data_line( const std::string & file , std::size_t def )
{
 std::ifstream in( opt[ "data" ] + "/" + file );
 if( ! in )
  throw( std::runtime_error( "cannot read " + opt[ "data" ] + "/" + file ) );
 const std::size_t k = opt[ "instance" ].empty() ? def
                       : std::size_t( number( "instance" ) );
 std::size_t i = 0;
 for( std::string line ; std::getline( in , line ) ; )
  if( ! line.empty() && ( line[ 0 ] != '#' ) && ( ++i == k ) )
   return( line );
 throw( std::invalid_argument( "no instance " + std::to_string( k ) +
                               " in " + file ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the Towers of Hanoi of D disks with four pegs, from all the disks on peg
// 0 (or --walk random moves from the goal) to all of them on peg 3

template< int D >
static void run_hanoi( void )
{
 const std::uint64_t goal = TowersOfHanoi< D >::mask();
 std::uint64_t s = 0;
 if( ! opt[ "walk" ].empty() ) {
  const TowersOfHanoi< D > g( goal , goal );
  std::mt19937_64 gen( number( "seed" ) );
  s = goal;
  for( std::uint64_t i = number( "walk" ) ; i > 0 ; --i ) {
   std::vector< std::uint64_t > next;
   g.for_each_successor( s , 0 , [ & ]( std::uint64_t t , int , int ) {
    next.push_back( t );
    } );
   s = next[ random_below( gen , next.size() ) ];
   }
  }
 instance_json = "{\"disks\":" + std::to_string( D ) + ",\"start\":\"" +
                 TowersOfHanoi< D >::write( s ) + "\",\"goal\":\"" +
                 TowersOfHanoi< D >::write( goal ) + "\"}";
 const TowersOfHanoi< D > d( s , goal );
 const std::string & h = opt[ "heur" ];
 if( h.empty() || ( h == "none" ) )
  run( d );
 else
  if( h == "pdb" ) {
   const HanoiPDB pdb( { unsigned( D / 2 ) , unsigned( D - D / 2 ) } , goal ,
                       0 , opt[ "cache" ] );
   run( PDBDomain< TowersOfHanoi< D > , HanoiPDB >( d , pdb ) );
   }
  else
   throw( std::invalid_argument( "the towers of Hanoi take none and pdb" ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the pancakes: N of them in a uniformly random stack of --seed, with the
// gap heuristic of the Domain

template< int N >
static void run_pancake( void )
{
 const auto s = PancakePuzzle< N >::random( number( "seed" ) );
 std::ostringstream os;
 os << "{\"pancakes\":" << N << ",\"start\":[";
 for( int i = 0 ; i < N ; ++i )
  os << ( i ? "," : "" ) << int( s[ i ] );
 os << "]}";
 instance_json = os.str();
 run( PancakePuzzle< N >( s ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// TopSpin: N tokens and a turnstile of 4, --walk random moves from the
// identity (a uniform ring if none), with the heuristic of the Domain

template< int N >
static void run_topspin( void )
{
 const int walk = opt[ "walk" ].empty() ? 0 : int( number( "walk" ) );
 const auto s = TopSpin< N , 4 >::random( number( "seed" ) , walk );
 std::ostringstream os;
 os << "{\"tokens\":" << N << ",\"turnstile\":4,\"start\":[";
 for( int i = 0 ; i < N ; ++i )
  os << ( i ? "," : "" ) << int( s[ i ] );
 os << "]" << ( opt[ "walk" ].empty() ? "" : ",\"walk\":" + opt[ "walk" ] )
    << ",\"seed\":" << opt[ "seed" ] << "}";
 instance_json = os.str();
 run( TopSpin< N , 4 >( s ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the Domain of --domain and --heur, run

static void run_domain( void )
{
 const std::string & dom = opt[ "domain" ];
 const std::string & h = opt[ "heur" ];
 if( dom == "8puzzle" ) {
  const auto b = tiles_start< EightPuzzle >( { 7 , 2 , 4 , 5 , 0 , 6 , 8 ,
                                               3 , 1 } );
  tiles_instance( b );
  if( h == "h1" )
   run( MisplacedTiles( b ) );
  else
   if( h.empty() || ( h == "h2" ) )
    run( EightPuzzle( b ) );
   else
    throw( std::invalid_argument( "the 8-puzzle takes h1 and h2" ) );
  return;
  }
 if( dom == "15puzzle" ) {
  FifteenPuzzle::board_type b{};
  if( opt[ "board" ].empty() && opt[ "walk" ].empty() ) {
   std::istringstream in( data_line( "15-puzzle/korf100.txt" , 79 ) );
   for( auto & t : b ) {
    int x;
    in >> x;
    t = std::uint8_t( x );
    }
   }
  b = tiles_start< FifteenPuzzle >( b );
  tiles_instance( b );
  if( h.empty() || ( h == "h2" ) )
   run( FifteenPuzzle( b ) );
  else
   if( h == "555" ) {
    const AdditivePDB< 4 , 4 > pdb( partition_15_5_5_5() ,
                                    FifteenPuzzle::korf_goal() );
    run( SlidingTilePDB< 4 , 4 >( b , pdb ) );
    }
   else
    throw( std::invalid_argument( "the 15-puzzle takes h2 and 555" ) );
  return;
  }
 if( dom == "grid" ) {
  const int n = opt[ "size" ].empty() ? 64 : int( number( "size" ) );
  const auto m = GridMap::random( n , n , 0.25 , number( "seed" ) );
  std::ostringstream os;
  os << "{\"width\":" << n << ",\"height\":" << n << ",\"start\":"
     << n * ( n - 1 ) << ",\"goal\":" << n * n - 1 << ",\"rows\":[";
  for( int y = 0 ; y < n ; ++y ) {
   os << ( y ? ",\"" : "\"" );
   for( int x = 0 ; x < n ; ++x )
    os << ( m.cost( x , y ) ? '.' : '@' );
   os << "\"";
   }
  os << "]}";
  instance_json = os.str();
  run( Grid< 8 >( m , 0 , n - 1 , n - 1 , n - 1 ) );
  return;
  }
 if( dom == "queens" ) {
  run( NQueens( opt[ "size" ].empty() ? 8 : int( number( "size" ) ) ) );
  return;
  }
 if( dom == "rubik" ) {
  const RubiksCube::state_type s = opt[ "walk" ].empty()
   ? RubiksCube::scramble( data_line( "rubik/korf10.txt" , 1 ) )
   : RubiksCube::random_walk( int( number( "walk" ) ) , number( "seed" ) );
  const RubiksCube d( s );
  instance_json = "{\"cubies\":" + cube_json( s ) + ( opt[ "walk" ].empty()
   ? ",\"korf\":" + ( opt[ "instance" ].empty() ? "1" : opt[ "instance" ] )
   : ",\"walk\":" + opt[ "walk" ] + ",\"seed\":" + opt[ "seed" ] ) + "}";
  if( h.empty() || ( h == "none" ) )
   run( d );
  else
   if( h == "korf" ) {
    const RubikPDBHeuristic pdb( d , 0 , opt[ "cache" ] );
    run( PDBDomain< RubiksCube , RubikPDBHeuristic >( d , pdb ) );
    }
   else
    throw( std::invalid_argument( "the cube takes none and korf" ) );
  return;
  }
 if( dom == "pancake" ) {
  if( opt[ "size" ].empty() || ( opt[ "size" ] == "10" ) )
   run_pancake< 10 >();
  else
   if( opt[ "size" ] == "14" )
    run_pancake< 14 >();
   else
    throw( std::invalid_argument( "the pancakes take 10 or 14" ) );
  return;
  }
 if( dom == "topspin" ) {
  if( opt[ "size" ].empty() || ( opt[ "size" ] == "12" ) )
   run_topspin< 12 >();
  else
   throw( std::invalid_argument( "TopSpin takes 12 tokens" ) );
  return;
  }
 if( dom == "hanoi" ) {
  if( opt[ "size" ].empty() || ( opt[ "size" ] == "8" ) )
   run_hanoi< 8 >();
  else
   if( opt[ "size" ] == "10" )
    run_hanoi< 10 >();
   else
    throw( std::invalid_argument( "the towers of Hanoi take 8 or 10 "
                                  "disks" ) );
  return;
  }
 throw( std::invalid_argument( "unknown --domain " + dom ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --*/
// the knapsack, by --algo

static void run_knapsack( void )
{
 using R = TraceRecorder< KnapsackId >;
 const auto kp = Knapsack::random( 1 , opt[ "size" ].empty() ? 40
                                    : std::size_t( number( "size" ) ) ,
                                   1000 , number( "seed" ) );
 R rec = recorder( KnapsackId{} );
 const std::string & a = opt[ "algo" ].empty() ? "bb" : opt[ "algo" ];
 ParallelBBOptions o;
 o.threads = unsigned( number( "threads" ) );
 o.node_limit = std::size_t( number( "limit" ) );
 const auto solve = [ & ]( auto && s ) {
  if constexpr( requires { s.set_observer( rec ); } )
   s.set_observer( rec );
  return( s.solve() );
  };
 BBSolution< Knapsack::node_type , double > sol;
 // the schemes by name [see BranchAndBoundScheme.h], bb, bb-shared and
 // bb-dist the aliases of sequential, shared and distributed
 const ParamSource ps( ParamSource::pairs{
                        { "threads" , std::to_string( o.threads ) } ,
                        { "node_limit" , std::to_string( o.node_limit ) } } );
 sol = search_by_name< Knapsack , ADS::ThreadPool , R >( kp , a == "bb" ?
        "sequential" : a == "bb-shared" ? "shared" : a == "bb-dist" ?
        "distributed" : a , ps , solve );
 std::ostringstream os;
 os << a << ": value " << sol.value << " (optimum " << kp.optimum()
    << "), evaluated " << sol.stats.evaluated << ", branched "
    << sol.stats.branched;
 std::ostringstream res;
 res << "{\"result\":\"" << ( sol.value == double( kp.optimum() ) ? "optimal"
                                                                : "limit" )
     << "\",\"value\":" << sol.value << ",\"optimum\":" << kp.optimum()
     << ",\"stats\":{\"evaluated\":" << sol.stats.evaluated
     << ",\"branched\":" << sol.stats.branched << "},\"instance\":{\"p\":[";
 for( std::size_t i = 0 ; i < kp.p.size() ; ++i )
  res << ( i ? "," : "" ) << kp.p[ i ];
 res << "],\"w\":[";
 for( std::size_t i = 0 ; i < kp.w.size() ; ++i )
  res << ( i ? "," : "" ) << kp.w[ i ];
 res << "],\"cap\":" << kp.cap << ",\"seed\":" << opt[ "seed" ] << "}}";
 write( rec , os.str() , res.str() );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------------- MAIN ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( int argc , char * argv[] )
{
 try {
  for( int i = 1 ; i < argc ; ++i ) {
   const std::string a = argv[ i ];
   if( ( a.rfind( "--" , 0 ) != 0 ) || ! opt.count( a.substr( 2 ) ) ||
       ( i + 1 >= argc ) )
    throw( std::invalid_argument( "bad option " + a ) );
   opt[ a.substr( 2 ) ] = argv[ ++i ];
   }
  if( opt[ "domain" ] == "knapsack" )
   run_knapsack();
  else
   run_domain();
  }
 catch( const std::exception & e ) {
  std::cerr << "TraceSearch: " << e.what() << std::endl;
  return( 1 );
  }
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ End File TraceSearch.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
