/*--------------------------------------------------------------------------*/
/*-------------------------- File permutation.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the permutation
 * puzzles, the Rubik's cube, the tables modulo 3 and compressed, the Towers
 * of Hanoi and the parallel IDA*.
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
// the distance to a goal of every state reachable from the goals of d, by
// a breadth-first search (the moves of these domains are reversible)

template< class D >
static std::map< state_t< D > , int > distances_from(
 const D & d , const std::vector< state_t< D > > & goals )
{
 std::map< state_t< D > , int > dist;
 std::queue< state_t< D > > q;
 for( const auto & g : goals )
  if( dist.emplace( g , 0 ).second )
   q.push( g );
 while( ! q.empty() ) {
  const auto s = q.front();
  q.pop();
  const int ds = dist[ s ];
  d.for_each_successor( s , cost_t< D >( 0 ) ,
                        [ & ]( const state_t< D > & t , cost_t< D > ,
                               cost_t< D > ) {
   if( dist.emplace( t , ds + 1 ).second )
    q.push( t );
   } );
  }
 return( dist );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// true if h is admissible and consistent on every edge of the states of
// dist, and 0 at the goals

template< class D , class H >
static bool admissible_consistent(
 const D & d , const std::map< state_t< D > , int > & dist , H && h )
{
 for( const auto & [ s , ds ] : dist ) {
  const int hs = int( h( s ) );
  if( ( hs > ds ) || ( ( ds == 0 ) && ( hs != 0 ) ) )
   return( false );
  bool ok = true;
  d.for_each_successor( s , cost_t< D >( 0 ) ,
                        [ & ]( const state_t< D > & t , cost_t< D > c ,
                               cost_t< D > ) {
   ok = ok && ( hs <= int( c ) + int( h( t ) ) );
   } );
  if( ! ok )
   return( false );
  }
 return( true );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// true if the heuristic that for_each_successor() gives each successor is
// h of it, on the states of dist (the incremental heuristics)

template< class D >
static bool successor_h( const D & d ,
                         const std::map< state_t< D > , int > & dist )
{
 bool ok = true;
 for( const auto & [ s , ds ] : dist )
  d.for_each_successor( s , d.heuristic( s ) ,
                        [ & ]( const state_t< D > & t , cost_t< D > ,
                               cost_t< D > ht ) {
   ok = ok && ( ht == d.heuristic( t ) );
   } );
 return( ok );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the rankings: bijections onto [ 0 , N ), lexicographic for LexRanking
// and TreeRanking (the same ranks), and the factorials

template< Ranking R >
static bool ranking_ok( unsigned n , unsigned k , bool lex )
{
 const R r( n , k );
 std::vector< std::uint8_t > a( k ) , b( k ) , prev( k );
 for( std::uint64_t x = 0 ; x < r.size() ; ++x ) {
  r.unrank( x , a.data() );
  std::uint64_t seen = 0;
  for( std::uint8_t v : a ) {
   if( ( v >= n ) || ( ( seen >> v ) & 1u ) )
    return( false );
   seen |= std::uint64_t( 1 ) << v;
   }
  if( r.rank( a.data() ) != x )
   return( false );
  if( lex && ( x > 0 ) && ! std::lexicographical_compare(
                              prev.begin() , prev.end() , a.begin() ,
                              a.end() ) )
   return( false );
  prev = a;
  }
 return( true );
 }

void test_permutation( const std::string & )
{
 check( ( k_permutations( 16 , 6 ) == 5765760 ) &&
        ( k_permutations( 20 , 20 ) == 2432902008176640000ULL ) &&
        ( k_permutations( 21 , 21 ) == 0 ) && ( k_permutations( 3 , 4 ) == 0 ),
        "the numbers of k-permutations" );
 for( unsigned n : { 1u , 4u , 7u } )
  for( unsigned k = 1 ; k <= n ; ++k ) {
   const std::string t = " n " + std::to_string( n ) + " k " +
                         std::to_string( k );
   check( ranking_ok< LexRanking >( n , k , true ) , "lex ranking" + t );
   check( ranking_ok< TreeRanking >( n , k , true ) , "tree ranking" + t );
   check( ranking_ok< MyrvoldRuskeyRanking >( n , k , false ) ,
          "Myrvold-Ruskey ranking" + t );
   }
 // the same lexicographic ranks on 64 items, and the large n of the tree
 const LexRanking l( 64 , 5 );
 const TreeRanking t( 64 , 5 );
 const MyrvoldRuskeyRanking m( 200 , 4 );
 const TreeRanking t2( 200 , 4 );
 std::mt19937_64 gen( 7 );
 bool same = true , back = true;
 for( int i = 0 ; i < 1000 ; ++i ) {
  std::uint8_t a[ 5 ] , b[ 5 ];
  l.unrank( random_below( gen , l.size() ) , a );
  same = same && ( t.rank( a ) == l.rank( a ) );
  const std::uint64_t x = random_below( gen , m.size() );
  m.unrank( x , b );
  back = back && ( m.rank( b ) == x );
  const std::uint64_t y = random_below( gen , t2.size() );
  t2.unrank( y , b );
  back = back && ( t2.rank( b ) == y );
  }
 check( same , "lex and tree ranks agree on 64 items" );
 check( back , "Myrvold-Ruskey and tree on 200 items" );
 bool threw = false;
 try {
  LexRanking bad( 65 , 2 );
  }
 catch( std::invalid_argument & ) {
  threw = true;
  }
 check( threw , "lex ranking refuses 65 items" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the construction of the tables of abstract spaces: unit and integer
// costs against Dijkstra, the unreachable states, the files and the cache

// n states, the goal 0, the edges ( r , r + 1 ) of cost 1 + r % c and
// ( r , 2 r ) of cost c + 1, and the states from n on unreachable
struct ChordSpace {
 std::uint64_t n , extra;
 unsigned c;
 bool chords;
 std::uint64_t size( void ) const { return( n + extra ); }
 template< class F > void for_each_goal( F && f ) const { f( 0 ); }
 template< class F >
 void for_each_predecessor( std::uint64_t r , F && f ) const {
  if( r >= n )
   return;
  if( r + 1 < n )
   f( r + 1 , unsigned( 1 + r % c ) );
  if( r > 0 )
   f( r - 1 , unsigned( 1 + ( r - 1 ) % c ) );
  if( chords && ( 2 * r < n ) && ( r > 0 ) )
   f( 2 * r , c + 1 );
  if( chords && ( r % 2 == 0 ) && ( r > 0 ) )
   f( r / 2 , c + 1 );
  }
 };

void test_abstraction( const std::string & )
{
 for( unsigned c : { 1u , 3u } ) {
  const ChordSpace sp{ 100000 , 7 , c , true };    // 7 blocks
  const auto h = abstract_distances( sp , 3 );
  std::vector< long > ref( sp.n , -1 );        // Dijkstra
  std::priority_queue< std::pair< long , std::uint64_t > ,
                       std::vector< std::pair< long , std::uint64_t > > ,
                       std::greater<> > q;
  ref[ 0 ] = 0;
  q.emplace( 0 , 0 );
  while( ! q.empty() ) {
   const long dv = q.top().first;
   const std::uint64_t v = q.top().second;
   q.pop();
   if( dv != ref[ v ] )
    continue;
   sp.for_each_predecessor( v , [ & ]( std::uint64_t u , unsigned w ) {
    if( ( ref[ u ] < 0 ) || ( dv + long( w ) < ref[ u ] ) ) {
     ref[ u ] = dv + long( w );
     q.emplace( ref[ u ] , u );
     }
    } );
   }
  bool ok = true;
  for( std::uint64_t r = 0 ; r < sp.n ; ++r )
   ok = ok && ( long( h[ r ] ) == ref[ r ] );
  for( std::uint64_t r = sp.n ; r < sp.size() ; ++r )
   ok = ok && ( h[ r ] == 255 );
  check( ok , "abstract distances against Dijkstra, costs 1 to " +
         std::to_string( c + 1 ) );
  }
 bool threw = false;
 try {
  static_cast< void >( abstract_distances( ChordSpace{ 300 , 0 , 1 , false } ,
                                           2 ) );
  }
 catch( std::logic_error & ) {
  threw = true;
  }
 check( threw , "a distance beyond 254 is refused" );

 const ChordSpace small{ 200 , 5 , 1 , false };
 const auto h = abstract_distances< ADS::ThreadPool >( small , 2 );
 for( const bool in_run : { false , true } ) {
  FailingPool::reset( in_run ? 0 : 1 , in_run ? 1 : 0 );
  threw = false;
  try {
   static_cast< void >( abstract_distances< FailingPool >( small , 2 ) );
   }
  catch( const std::bad_alloc & ) {
   threw = true;
   }
  check( threw , std::string( "std::bad_alloc from the " ) +
         ( in_run ? "run" : "pool" ) + " of the abstract distances" );
  }
 FailingPool::reset();
 check( abstract_distances< FailingPool >( small , 2 ) == h ,
        "the abstract distances built again after the failures" );
 const AbstractionTable< 8 > t8( h );
 const AbstractionTable< 4 > t4( h );
 bool ok = true;
 for( std::uint64_t r = 0 ; r < small.size() ; ++r )
  ok = ok && ( t8[ r ] == h[ r ] ) &&
       ( t4[ r ] == std::min< unsigned >( h[ r ] , 15 ) );
 check( ok && ( 2 * t4.bytes() <= t8.bytes() + 8 ) ,
        "the tables of 8 and 4 bits" );
 const auto dir = std::filesystem::temp_directory_path() /
                  ( "pbefs-abs-" + std::to_string( std::random_device()() ) );
 std::filesystem::create_directories( dir );
 const std::string f = ( dir / "t.pdb" ).string();
 t4.save( f , 42 );
 const auto back = AbstractionTable< 4 >::load( f , 42 , small.size() );
 ok = true;
 for( std::uint64_t r = 0 ; r < small.size() ; ++r )
  ok = ok && ( back[ r ] == t4[ r ] );
 check( ok , "a table saved and loaded" );
 threw = false;
 try {
  static_cast< void >( AbstractionTable< 4 >::load( f , 43 , small.size() ) );
  }
 catch( std::runtime_error & ) {
  threw = true;
  }
 check( threw , "a table is not loaded with another key" );
 int built = 0;
 const auto make = [ & ] {
  ++built;
  return( abstract_distances( small , 1 ) );
  };
 static_cast< void >( AbstractionTable< 8 >::cached( dir.string() , "c.pdb" ,
                                                     7 , small.size() ,
                                                     make ) );
 const auto c2 = AbstractionTable< 8 >::cached( dir.string() , "c.pdb" , 7 ,
                                                small.size() , make );
 check( ( built == 1 ) && ( c2[ 150 ] == 150 ) ,
        "a table built once, then read from the cache" );
 std::filesystem::remove_all( dir );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the pancakes: the gap heuristics against the exact distances of every
// stack of 7, the searches against them, and the pattern databases

void test_pancake( const std::string & )
{
 using P7 = PancakePuzzle< 7 >;
 const P7 any( P7::random( 1 ) );
 P7::state_type id{};
 for( int i = 0 ; i < 7 ; ++i )
  id[ i ] = std::uint8_t( i );
 const auto dist = distances_from( any , { id } );
 check( dist.size() == 5040 , "the 7! stacks of 7 pancakes" );
 check( admissible_consistent( any , dist , [ & ]( const P7::state_type & s ) {
         return( any.heuristic( s ) ); } ) && successor_h( any , dist ) ,
        "the gap heuristic is consistent, and incremental" );
 const P7 gap2( P7::random( 1 ) , 2 );
 check( admissible_consistent( gap2 , dist , [ & ]( const P7::state_type & s )
         { return( gap2.heuristic( s ) ); } ) && successor_h( gap2 , dist ) ,
        "GAP-2 is consistent, and incremental" );
 int k = 0 , wrong = 0;
 for( const auto & [ s , ds ] : dist ) {
  if( ( k++ % 97 ) != 0 )
   continue;
  const P7 d( s );
  wrong += ( astar( d ).cost != ds ) || ( idastar( d ).cost != ds );
  }
 check( wrong == 0 , "A* and IDA* on 52 stacks of 7" );

 using B5 = BurnedPancakePuzzle< 5 >;
 const B5 bany( B5::random( 1 ) );
 B5::state_type bid{};
 for( int i = 0 ; i < 5 ; ++i )
  bid[ i ] = std::uint8_t( i );
 const auto bdist = distances_from( bany , { bid } );
 check( bdist.size() == 3840 , "the 5! 2^5 stacks of 5 burned pancakes" );
 check( admissible_consistent( bany , bdist , []( const B5::state_type & s ) {
         return( B5::heuristic( s ) ); } ) && successor_h( bany , bdist ) ,
        "the burned gap heuristic is consistent, and incremental" );
 check( B5::parse( "-3 1 -2 5 4" ) == B5::state_type{ 0x82 , 0 , 0x81 , 4 , 3 }
        , "a burned stack in text" );

 // the tables of 4 of 7 pancakes and of 3 of 5 burned ones, and their
 // maximum, within the exact distances; the files of the cache
 PermutationPDB< LexRanking , 8 > p( any , 0 , { 0 , 1 , 2 , 3 } , 2 );
 PermutationPDB< MyrvoldRuskeyRanking , 8 > q( any , 0 , { 3 , 4 , 5 , 6 } ,
                                              2 );
 check( p.table().size() == 840 , "the table of 4 of 7 pancakes" );
 bool ok = true;
 for( const auto & [ s , ds ] : dist )
  ok = ok && ( int( p.value( any , s ) ) <= ds ) &&
       ( int( q.value( any , s ) ) <= ds );
 check( ok , "the tables of 4 pancakes are admissible" );
 const PermutationHeuristic< P7 > ph( any , { p } );
 const PDBDomain< P7 , PermutationHeuristic< P7 > > pd( any , ph );
 check( admissible_consistent( any , dist , [ & ]( const P7::state_type & s ) {
         return( pd.heuristic( s ) ); } ) ,
        "the maximum of the gap and of a table is consistent" );
 // the sum refused for patterns that a flip moves together and for
 // patterns that are not disjoint, and accepted for one table
 PermutationPDB< LexRanking , 8 > p2( any , 0 , { 4 , 5 , 6 } , 2 );
 PermutationPDB< LexRanking , 8 > p3( any , 0 , { 3 , 4 } , 2 );
 const auto refused = [ & ]< class F >( F && f ) {
  try {
   f();
   }
  catch( std::invalid_argument & ) {
   return( true );
   }
  return( false );
  };
 check( refused( [ & ] {
         const PermutationHeuristic< P7 > x( any , { p , p2 } , true );
         } ) && refused( [ & ] {
         const PermutationHeuristic< P7 > x( any , { p , p3 } , true );
         } ) && ! refused( [ & ] {
         const PermutationHeuristic< P7 > x( any , { p , p2 } );
         } ) && ! refused( [ & ] {
         const PermutationHeuristic< P7 > x( any , { p } , true );
         } ) , "the sum of the tables of pancakes refused, a flip moving "
        "two patterns" );
 PermutationPDB< TreeRanking , 4 > b( bany , 0 , { 0 , 1 , 2 } , 1 );
 ok = b.table().size() == 60 * 8;
 for( const auto & [ s , ds ] : bdist )
  ok = ok && ( int( b.value( bany , s ) ) <= ds );
 check( ok , "the table of 3 burned pancakes is admissible" );

 const auto dir = std::filesystem::temp_directory_path() /
                  ( "pbefs-perm-" + std::to_string( std::random_device()() ) );
 PermutationPDB< LexRanking , 8 > c1( any , 0 , { 0 , 1 , 2 } , 1 ,
                                      dir.string() );
 PermutationPDB< LexRanking , 8 > c2( any , 0 , { 0 , 1 , 2 } , 1 ,
                                      dir.string() );
 ok = std::distance( std::filesystem::directory_iterator( dir ) ,
                     std::filesystem::directory_iterator() ) == 1;
 for( std::uint64_t r = 0 ; r < c1.table().size() ; ++r )
  ok = ok && ( c1.table()[ r ] == c2.table()[ r ] );
 check( ok , "a table of pancakes in the cache" );
 std::filesystem::remove_all( dir );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// TopSpin: the breakpoints and a table against the exact distances of
// TopSpin( 8 , 4 ), and the searches

void test_topspin( const std::string & )
{
 using T = TopSpin< 8 , 4 >;
 const T any( T::random( 1 , 10 ) );
 std::vector< T::state_type > goals;
 T::for_each_goal_permutation( 0 , [ & ]( const std::uint8_t * o ,
                                          const std::uint8_t * ) {
  T::state_type g;
  std::copy( o , o + 8 , g.begin() );
  goals.push_back( g );
  } );
 const auto dist = distances_from( any , goals );
 check( dist.size() == 40320 , "the 8! rings of TopSpin( 8 , 4 )" );
 check( admissible_consistent( any , dist , []( const T::state_type & s ) {
         return( T::heuristic( s ) ); } ) ,
        "the breakpoints of TopSpin are consistent" );
 PermutationPDB< LexRanking , 8 > p( any , 0 , { 0 , 1 , 2 , 3 , 4 } , 2 );
 const PermutationHeuristic< T > ph( any , { p } );
 const PDBDomain< T , PermutationHeuristic< T > > pd( any , ph );
 check( admissible_consistent( any , dist , [ & ]( const T::state_type & s ) {
         return( pd.heuristic( s ) ); } ) ,
        "a table of 5 tokens of TopSpin is consistent" );
 int k = 0 , wrong = 0;
 for( const auto & [ s , ds ] : dist ) {
  if( ( k++ % 2017 ) != 0 )
   continue;
  const T d( s );
  const PDBDomain< T , PermutationHeuristic< T > > e( d , ph );
  wrong += ( idastar( d ).cost != ds ) || ( idastar( e ).cost != ds ) ||
           ( astar( e ).cost != ds );
  }
 check( wrong == 0 , "IDA* and A* on 20 rings of TopSpin( 8 , 4 )" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// Rubik's cube: the size of the tree of table 1 of Korf (1997), the states
// at each depth, the instances of Korf, and small tables

void test_rubik( const std::string & data )
{
 const RubiksCube c;
 std::vector< std::uint64_t > tree( 6 , 0 );
 std::function< void( const RubiksCube::state_type & , std::uint8_t , int )
                > down = [ & ]( const RubiksCube::state_type & s ,
                                std::uint8_t op , int depth ) {
  if( depth == 5 )
   return;
  c.for_each_tree_successor( s , 0 , op , [ & ](
   const RubiksCube::state_type & t , int , int , std::uint8_t o ) {
   ++tree[ std::size_t( depth + 1 ) ];
   down( t , o , depth + 1 );
   } );
  };
 down( c.initial_state() , no_op , 0 );
 check( tree == std::vector< std::uint64_t >{ 0 , 18 , 243 , 3240 , 43254 ,
                                              577368 } ,
        "the tree of the cube, table 1 of Korf (1997), to depth 5" );
 {
  const auto [ a , b ] = RubiksCube::edge_sets( 6 );
  check( ( a == std::vector< std::uint8_t >{ 0 , 1 , 2 , 3 , 8 , 9 } ) &&
         ( b == std::vector< std::uint8_t >{ 4 , 7 , 6 , 5 , 11 , 10 } ) &&
         ( RubiksCube::edge_sets( 8 ).second.size() == 8 ) ,
         "the two sets of edges of the tables of the cube" );
  bool thrown = false;
  try {
   (void) RubiksCube::edge_sets( 9 );
   }
  catch( const std::invalid_argument & ) {
   thrown = true;
   }
  check( thrown , "edge_sets( 9 ) throws" );
  }
 std::set< RubiksCube::state_type > seen{ c.initial_state() } ,
                                    front{ c.initial_state() };
 std::vector< std::size_t > layer;
 for( int depth = 1 ; depth <= 4 ; ++depth ) {
  std::set< RubiksCube::state_type > next;
  for( const auto & s : front )
   c.for_each_successor( s , 0 , [ & ]( const RubiksCube::state_type & t ,
                                        int , int ) {
    if( seen.insert( t ).second )
     next.insert( t );
    } );
  layer.push_back( next.size() );
  front.swap( next );
  }
 check( layer == std::vector< std::size_t >{ 18 , 243 , 3240 , 43239 } ,
        "the states of the cube at the depths 1 to 4" );

 // every move has order 4 (a quarter turn) or 2, and its inverse
 bool ok = true;
 const auto s0 = RubiksCube::random_walk( 30 , 3 );
 for( int m = 0 ; m < 18 ; ++m ) {
  auto s = s0;
  for( int i = 0 ; i < 4 ; ++i )
   s = RubiksCube::apply( s , m );
  ok = ok && ( s == s0 ) &&
       ( RubiksCube::apply( RubiksCube::apply( s0 , m ) ,
                            3 * ( m / 3 ) + 2 - m % 3 ) == s0 );
  }
 check( ok , "the moves of the cube and their inverses" );

 std::ifstream in( data + "/rubik/korf10.txt" );
 int n = 0;
 for( std::string line ; std::getline( in , line ) ; )
  if( ! line.empty() ) {
   ++n;
   ok = ok && ( RubiksCube::parse_moves( line ).size() == 100 );
   }
 check( ok && ( n == 10 ) , "the 10 instances of Korf, of 100 moves" );

 // small tables: 4 corners and 4 + 4 edges, against IDA* without them
 std::vector< PermutationPDB< LexRanking , 4 > > v;
 v.emplace_back( c , 0 , std::vector< std::uint8_t >{ 0 , 1 , 2 , 3 } , 0 );
 v.emplace_back( c , 1 , std::vector< std::uint8_t >{ 0 , 1 , 2 , 3 } , 0 );
 v.emplace_back( c , 1 , std::vector< std::uint8_t >{ 4 , 5 , 6 , 7 } , 0 );
 check( ( v[ 0 ].table().size() == 1680 * 81 ) &&
        ( v[ 1 ].table().size() == 11880 * 16 ) ,
        "the sizes of the tables of 4 corners and of 4 edges" );
 const PermutationHeuristic< RubiksCube , LexRanking , 4 > h( c , v );
 for( std::uint64_t seed = 1 ; seed <= 4 ; ++seed ) {
  const RubiksCube d( RubiksCube::random_walk( 5 , seed ) );
  const PDBDomain< RubiksCube , decltype( h ) > e( d , h );
  const auto ref = idastar( d );
  check_solution( e , idastar( e ) , ref.cost , "IDA* with tables, walk " +
                  std::to_string( seed ) );
  PIDAOptions o;
  o.threads = 3;
  check_solution( e , ParallelIDAStar< decltype( e ) >( e , o ).solve() ,
                  ref.cost , "PIDA* with tables, walk " +
                  std::to_string( seed ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// true if the table m holds the residues of the distances of p, every
// distance follows from the residues alone (on every step-th rank), and
// every step to a neighbor from the residue of the neighbor

template< class P , class M >
static bool residues_ok( const P & p , const M & m , std::uint64_t step )
{
 const std::uint64_t n = p.table().size();
 if( m.table().size() != n )
  return( false );
 for( std::uint64_t r = 0 ; r < n ; ++r ) {
  const unsigned h = p.table()[ r ];
  if( h == 255 )
   continue;
  if( m.table().residue( r ) != h % 3 )
   return( false );
  if( r % step != 0 )
   continue;
  if( relative_value( m.space() , m.table() , r ) != h )
   return( false );
  bool ok = true;
  p.space().for_each_predecessor( r , [ & ]( std::uint64_t q , unsigned ) {
   ok = ok && ( relative_step( h , m.table().residue( q ) ) ==
                p.table()[ q ] );
   } );
  if( ! ok )
   return( false );
  }
 return( true );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// true if each entry of the compressed table c is the least distance of
// its group of C ranks of p, and at most the distance of each of them

template< unsigned C , class P , class Q >
static bool least_ok( const P & p , const Q & c )
{
 const std::uint64_t n = p.table().size();
 for( std::uint64_t g = 0 ; g * C < n ; ++g ) {
  unsigned m = 255;
  for( std::uint64_t r = g * C ; r < std::min( n , ( g + 1 ) * C ) ; ++r )
   m = std::min( m , p.table()[ r ] );
  for( std::uint64_t r = g * C ; r < std::min( n , ( g + 1 ) * C ) ; ++r )
   if( c.table()[ r ] != m )
    return( false );
  }
 return( c.table().size() == n );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the tables of Korf (1997) for Rubik's cube: their sizes, largest values
// and means, against those of his paper (88179840 entries of mean 8.764
// and largest value 11; 42577920 of mean 7.668 and largest 10), the table
// of the second set of edges equal to that of the first at the conjugate
// by the half turn, and the corners equal at the conjugates

void test_rubik_pdb( const std::string & data )
{
 #if ! defined( NDEBUG ) || ( defined( ADS_CONTRACTS ) && ADS_CONTRACTS )
  check( true , "the tables of Korf only in an optimized build without the "
         "checks of ADS" );
  return;
 #endif
 const RubiksCube c;
 const RubikPDBHeuristic h( c );
 const PermutationPDB< LexRanking , 4 > second( c , 1 , { 4 , 5 , 6 , 7 ,
                                                          10 , 11 } );
 check( ( h.pdbs().size() == 2 ) && ( h.lookups().size() == 3 ) ,
        "the tables of Korf: two tables, three lookups" );
 const std::uint64_t size[] = { 88179840 , 42577920 , 42577920 };
 const unsigned top[] = { 11 , 10 , 10 };
 const double mean[] = { 8.764 , 7.668 , 7.668 };
 for( std::size_t i = 0 ; i < 3 ; ++i ) {
  const auto & tab = i < 2 ? h.pdbs()[ i ].table() : second.table();
  const auto hist = tab.histogram();
  double sum = 0;
  unsigned largest = 0;
  for( std::size_t x = 0 ; x < hist.size() ; ++x )
   if( hist[ x ] ) {
    sum += double( x ) * double( hist[ x ] );
    largest = unsigned( x );
    }
  const double m = sum / double( size[ i ] );
  std::ostringstream os;
  os << "the table " << i << " of Korf: " << tab.size()
     << " entries, largest " << largest << ", mean " << m;
  check( ( tab.size() == size[ i ] ) &&
         ( largest == top[ i ] ) && ( std::abs( m - mean[ i ] ) < 5e-4 ) ,
         os.str() );
  }
 {
  const PermutationHeuristic< RubiksCube , LexRanking , 4 > three(
   c , { h.pdbs()[ 0 ] , h.pdbs()[ 1 ] , second } );
  std::vector< PermutationLookup > l;
  for( const auto & x : RubiksCube::symmetries() )
   l.push_back( PermutationLookup{ 0 , x } );
  const PermutationHeuristic< RubiksCube , LexRanking , 4 > corners(
   c , { h.pdbs()[ 0 ] } , l );
  bool same = true , fixed = true;
  for( std::uint64_t seed = 1 ; seed <= 100000 ; ++seed ) {
   const auto s = RubiksCube::random_walk( 30 , seed );
   std::uint8_t v[ 3 ] , w[ 3 ] , u[ 6 ];
   h.values( s , v );
   three.values( s , w );
   corners.values( s , u );
   same = same && std::equal( v , v + 3 , w );
   for( unsigned i = 1 ; i < 6 ; ++i )
    fixed = fixed && ( u[ i ] == u[ 0 ] );
   }
  check( same , "the table of the second set of edges is that of the first "
         "at the conjugate by the half turn, on 100000 random walks" );
  check( fixed , "the table of the corners is the same at the conjugates "
         "by the six rotations, on 100000 random walks" );
  }
 for( std::uint64_t seed = 1 ; seed <= 2 ; ++seed ) {
  const RubiksCube d( RubiksCube::random_walk( 10 , seed ) );
  const PDBDomain< RubiksCube , RubikPDBHeuristic > e( d , h );
  const auto r = idastar( e );
  PIDAOptions o;
  o.threads = 4;
  check_solution( e , ParallelIDAStar< decltype( e ) >( e , o ).solve() ,
                  r.cost , "PIDA* with the tables of Korf, walk of 10, seed "
                  + std::to_string( seed ) );
  }

 // the same tables modulo 3: every residue, the values from the residues
 // alone on 1 entry in 9973, the heuristic of the 10 instances of Korf, and
 // IDA* with the same counts
 using M = BasicRubikPDBHeuristic< Mod3Table >;
 const M m( h );
 bool ok = true;
 for( std::size_t i = 0 ; i < 2 ; ++i ) {
  const auto & p = h.pdbs()[ i ];
  const auto & q = m.pdbs()[ i ];
  for( std::uint64_t r = 0 ; r < p.table().size() ; ++r )
   ok = ok && ( q.table().residue( r ) == p.table()[ r ] % 3 );
  for( std::uint64_t r = 0 ; r < p.table().size() ; r += 9973 )
   ok = ok && ( relative_value( q.space() , q.table() , r ) ==
                p.table()[ r ] );
  }
 check( ok && ( h.bytes() == 65378880 ) && ( m.bytes() == 26151552 ) ,
        "the tables of Korf modulo 3, 26151552 bytes against 65378880: "
        "every residue, and the values from the residues alone" );
 std::ifstream in( data + "/rubik/korf10.txt" );
 int n = 0 , sum = 0;
 for( std::string line ; std::getline( in , line ) ; )
  if( ! line.empty() ) {
   const RubiksCube d( RubiksCube::scramble( line ) );
   const RelativePDBDomain< RubiksCube , M , 3 > e( d , m );
   ok = ok && ( e.heuristic( e.initial_state() ) ==
                int( h( d.initial_state() ) ) );
   sum += int( h( d.initial_state() ) );
   ++n;
   }
 check( ok && ( n == 10 ) , "the heuristic of the 10 instances of Korf from "
        "the residues, " + std::to_string( sum ) + " in all" );
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const RubiksCube d( RubiksCube::random_walk( 11 , seed ) );
  const PDBDomain< RubiksCube , RubikPDBHeuristic > e( d , h );
  const RelativePDBDomain< RubiksCube , M , 3 > f( d , m );
  const auto a = idastar( e );
  const auto b = idastar( f );
  check_solution( f , b , a.cost , "IDA* with the tables of Korf modulo 3, "
                  "walk of 11, seed " + std::to_string( seed ) );
  check( ( a.stats.expanded == b.stats.expanded ) &&
         ( a.stats.generated == b.stats.generated ) ,
         "IDA* with the tables of Korf modulo 3 expands and generates as "
         "many nodes, walk of 11, seed " + std::to_string( seed ) + " (" +
         std::to_string( b.stats.generated ) + " generated)" );
  }

 // the same tables compressed by 2, 4 and 8: the least value of each
 // group, the means, and IDA* optimal, its last complete iteration no
 // smaller
 const BasicRubikPDBHeuristic< AbstractionTable< 4 , 2 > > c2( h );
 const BasicRubikPDBHeuristic< AbstractionTable< 4 , 4 > > c4( h );
 const BasicRubikPDBHeuristic< AbstractionTable< 4 , 8 > > c8( h );
 const auto avg = [ & ]( const auto & t ) {
  const auto hist = t.histogram();
  double x = 0;
  for( std::size_t v = 0 ; v < hist.size() ; ++v )
   x += double( v ) * double( hist[ v ] );
  return( x / double( t.size() ) );
  };
 for( std::size_t i = 0 ; i < 2 ; ++i ) {
  std::ostringstream os;
  os << "the table " << i << " of Korf compressed by 2, 4 and 8: the least "
     << "value of each group, the means " << avg( c2.pdbs()[ i ].table() )
     << ", " << avg( c4.pdbs()[ i ].table() ) << " and "
     << avg( c8.pdbs()[ i ].table() );
  check( least_ok< 2 >( h.pdbs()[ i ] , c2.pdbs()[ i ] ) &&
         least_ok< 4 >( h.pdbs()[ i ] , c4.pdbs()[ i ] ) &&
         least_ok< 8 >( h.pdbs()[ i ] , c8.pdbs()[ i ] ) , os.str() );
  }
 check( ( c2.bytes() == 65378880 / 2 ) && ( c4.bytes() == 65378880 / 4 ) &&
        ( c8.bytes() == 65378880 / 8 ) ,
        "the tables of Korf compressed by 2, 4 and 8, in bytes" );
 for( std::uint64_t seed = 1 ; seed <= 2 ; ++seed ) {
  const RubiksCube d( RubiksCube::random_walk( 10 , seed ) );
  const PDBDomain< RubiksCube , RubikPDBHeuristic > e( d , h );
  const PDBDomain< RubiksCube , decltype( c8 ) > f( d , c8 );
  const auto a = idastar( e );
  check_solution( f , idastar( f ) , a.cost , "IDA* with the tables of Korf "
                  "compressed by 8, walk of 10, seed " +
                  std::to_string( seed ) );
  check( cost_bounded_dfs( f , a.cost - 1 ).stats.expanded >=
         cost_bounded_dfs( e , a.cost - 1 ).stats.expanded ,
         "the last complete iteration of IDA* expands no fewer nodes with "
         "the tables compressed by 8, walk of 10, seed " +
         std::to_string( seed ) );
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the tables of the permutation puzzles modulo 3 and compressed by
// division: the residues against the distances on every entry, the
// distances from the residues alone, the searches with RelativePDBDomain
// against those with the distances (the same counts), the least distance
// of each group, its searches and the files

// a puzzle of 4 positions whose only move is a rotation by one (and, if
// Back, its inverse), of cost Cost: a space that is not reversible unless
// Back and Cost is 1

template< bool Back , int Cost >
struct Rotor {
 using state_type = std::array< std::uint8_t , 4 >;
 using cost_type = int;
 state_type initial_state( void ) const {
  return( state_type{ 1 , 2 , 3 , 0 } );
  }
 bool is_goal( const state_type & s ) const {
  return( s == state_type{ 0 , 1 , 2 , 3 } );
  }
 std::uint64_t hash( const state_type & s ) const {
  return( bytes_hash( s.data() , s.size() ) );
  }
 int heuristic( const state_type & ) const { return( 0 ); }
 template< class F >
 void for_each_successor( const state_type & s , int , F && f ) const {
  f( state_type{ s[ 1 ] , s[ 2 ] , s[ 3 ] , s[ 0 ] } , Cost , 0 );
  if( Back )
   f( state_type{ s[ 3 ] , s[ 0 ] , s[ 1 ] , s[ 2 ] } , Cost , 0 );
  }
 std::vector< PermutationGroup > permutation_groups( void ) const {
  return( std::vector< PermutationGroup >{ PermutationGroup{ 4 , 1 ,
                                                             false } } );
  }
 std::vector< PermutationMove > permutation_moves( void ) const {
  std::vector< PermutationMove > v( 1 );
  v[ 0 ].from = { { 1 , 2 , 3 , 0 } };
  v[ 0 ].cost = Cost;
  if( Back ) {
   v.push_back( v[ 0 ] );
   v[ 1 ].from = { { 3 , 0 , 1 , 2 } };
   }
  return( v );
  }
 void permutation_of( const state_type & s , unsigned , std::uint8_t * o ,
                      std::uint8_t * r ) const {
  for( int i = 0 ; i < 4 ; ++i ) {
   o[ i ] = s[ i ];
   r[ i ] = 0;
   }
  }
 template< class F >
 void for_each_goal_permutation( unsigned , F && f ) const {
  const std::uint8_t o[ 4 ] = { 0 , 1 , 2 , 3 } , r[ 4 ] = {};
  f( o , r );
  }
 };

// IDA* and A* on the start s of d with the tables of distances h and with
// those of the residues m, of K tables at most: the same costs and counts

template< unsigned K , class D , class H , class M >
static void same_counts( const D & d , const H & h , const M & m ,
                         const std::string & what )
{
 const PDBDomain< D , H > e( d , h );
 const RelativePDBDomain< D , M , K > r( d , m );
 check( r.heuristic( r.initial_state() ) == e.heuristic( e.initial_state() ) ,
        what + ": the same heuristic of the start" );
 const auto ie = idastar( e );
 const auto ir = idastar( r );
 check_solution( r , ir , ie.cost , what + ": IDA* with the residues" );
 check( ( ir.stats.expanded == ie.stats.expanded ) &&
        ( ir.stats.generated == ie.stats.generated ) ,
        what + ": IDA* expands and generates as many nodes (" +
        std::to_string( ir.stats.expanded ) + " and " +
        std::to_string( ie.stats.expanded ) + ")" );
 const auto ae = astar( e );
 const auto ar = astar( r );
 check_solution( r , ar , ae.cost , what + ": A* with the residues" );
 check( ar.stats.expanded == ae.stats.expanded ,
        what + ": A* expands as many nodes (" +
        std::to_string( ar.stats.expanded ) + " and " +
        std::to_string( ae.stats.expanded ) + ")" );
 }

void test_compressed_pdb( const std::string & )
{
 // the pancakes: two tables of 4 of 7 pancakes, against the distances on
 // all their entries and on all the stacks
 using P7 = PancakePuzzle< 7 >;
 const P7 any( P7::random( 1 ) );
 P7::state_type id{};
 for( int i = 0 ; i < 7 ; ++i )
  id[ i ] = std::uint8_t( i );
 const auto dist = distances_from( any , { id } );
 using Byte = PermutationPDB< LexRanking , 8 >;
 using Mod3 = PermutationPDB< LexRanking , 8 , Mod3Table >;
 const Byte p( any , 0 , { 0 , 1 , 2 , 3 } , 2 ) ,
            q( any , 0 , { 3 , 4 , 5 , 6 } , 2 );
 const Mod3 mp( any , 0 , { 0 , 1 , 2 , 3 } , 2 ) , mq( q );
 check( residues_ok( p , mp , 1 ) && residues_ok( q , mq , 1 ) ,
        "pancakes: the residues of two tables, built and converted, on all "
        "their entries" );
 check( ( mp.table().bytes() == ( 840 + 4 ) / 5 ) &&
        ( p.table().bytes() == 840 ) , "pancakes: 168 bytes against 840" );
 const PermutationHeuristic< P7 > hb( any , { p , q } );
 using HM = PermutationHeuristic< P7 , LexRanking , 8 , Mod3Table >;
 using RD = RelativePDBDomain< P7 , HM >;
 const HM hm( any , { mp , mq } );
 const HM hc( hb );
 const RD rd( any , hm );
 bool ok = true , step = true;
 for( const auto & [ s , ds ] : dist ) {
  ok = ok && ( hm( s ) == hb( s ) ) && ( hc( s ) == hb( s ) ) &&
       ( rd.heuristic( rd.make( s ) ) == std::max< int >( any.heuristic( s ) ,
                                                         int( hb( s ) ) ) );
  rd.for_each_successor( rd.make( s ) , 0 , [ & ]( const auto & t , int ,
                                                    int ht ) {
   std::uint8_t v[ 2 ];
   hb.values( t.state , v );
   step = step && ( t.h[ 0 ] == v[ 0 ] ) && ( t.h[ 1 ] == v[ 1 ] ) &&
          ( ht == std::max< int >( any.heuristic( t.state ) ,
                                   int( hb( t.state ) ) ) );
   } );
  }
 check( ok , "pancakes: the maximum from the residues on the 5040 stacks" );
 check( step , "pancakes: the values of each successor from its parent" );
 int k = 0;
 for( const auto & [ s , ds ] : dist )
  if( ( k++ % 701 ) == 0 )
   same_counts< 4 >( P7( s ) , hb , hm , "pancakes, stack " +
                     std::to_string( k ) );

 // HDA* with the residues, optimal on the executors
 for( unsigned t : case_workers( { 1 , 3 , 8 } , { 1 , 3 } ) ) {
  ParallelOptions po;
  po.threads = t;
  const P7 d( P7::random( 5 ) );
  const RD r( d , hm );
  const int c = dist.at( d.initial_state() );
  const ZobristDistribution< RD > z( r );
  check_solution( r , HDAStar< RD , ZobristDistribution< RD > ,
                               ADS::ThreadPool >( r , z , po ).solve() , c ,
                  "pancakes: HDA* with the residues, threads, p " +
                  std::to_string( t ) );
  #ifdef PBEFS_HAS_OPENMP
   check_solution( r , HDAStar< RD , ZobristDistribution< RD > ,
                                ADS::OpenMPExecutor >( r , z , po ).solve() ,
                   c , "pancakes: HDA* with the residues, OpenMP, p " +
                   std::to_string( t ) );
  #endif
  #ifdef PBEFS_HAS_FASTFLOW
   check_solution( r , HDAStar< RD , ZobristDistribution< RD > ,
                                ADS::FastFlowExecutor >( r , z ,
                                                         po ).solve() ,
                   c , "pancakes: HDA* with the residues, FastFlow, p " +
                   std::to_string( t ) );
  #endif
  }

 // the burned pancakes (orientations modulo 2) and TopSpin (two goals)
 using B5 = BurnedPancakePuzzle< 5 >;
 const B5 bany( B5::random( 1 ) );
 const PermutationPDB< TreeRanking , 8 > bp( bany , 0 , { 0 , 1 , 2 } , 1 );
 const PermutationPDB< TreeRanking , 8 , Mod3Table > bm( bp );
 check( residues_ok( bp , bm , 1 ) , "burned pancakes: the residues of a "
        "table of 3 on all its entries" );
 const PermutationHeuristic< B5 , TreeRanking > bh( bany , { bp } );
 const PermutationHeuristic< B5 , TreeRanking , 8 , Mod3Table > bmh( bh );
 for( std::uint64_t seed = 2 ; seed <= 4 ; ++seed )
  same_counts< 1 >( B5( B5::random( seed ) ) , bh , bmh ,
                    "burned pancakes, seed " + std::to_string( seed ) );
 using T8 = TopSpin< 8 , 4 >;
 const T8 tany( T8::random( 1 , 10 ) );
 const PermutationPDB< LexRanking , 8 > tp( tany , 0 , { 0 , 1 , 2 , 3 , 4 } ,
                                            2 );
 const PermutationPDB< LexRanking , 8 , Mod3Table > tm( tp );
 check( residues_ok( tp , tm , 1 ) , "TopSpin: the residues of a table of 5 "
        "on all its entries, with two goals" );
 const PermutationHeuristic< T8 > th( tany , { tp } );
 const PermutationHeuristic< T8 , LexRanking , 8 , Mod3Table > tmh( th );
 for( std::uint64_t seed = 2 ; seed <= 4 ; ++seed )
  same_counts< 1 >( T8( T8::random( seed , 12 ) ) , th , tmh ,
                    "TopSpin, seed " + std::to_string( seed ) );

 // the corners and edges of the cube: 4 corners and two sets of 4 edges
 const RubiksCube c;
 std::vector< PermutationPDB< LexRanking , 4 > > v;
 v.emplace_back( c , 0 , std::vector< std::uint8_t >{ 0 , 1 , 2 , 3 } , 0 );
 v.emplace_back( c , 1 , std::vector< std::uint8_t >{ 0 , 1 , 2 , 3 } , 0 );
 v.emplace_back( c , 1 , std::vector< std::uint8_t >{ 4 , 5 , 6 , 7 } , 0 );
 const PermutationHeuristic< RubiksCube , LexRanking , 4 > ch( c , v );
 using CM = PermutationHeuristic< RubiksCube , LexRanking , 4 , Mod3Table >;
 const CM cm( ch );
 check( residues_ok( v[ 0 ] , cm.pdbs()[ 0 ] , 3 ) &&
        residues_ok( v[ 1 ] , cm.pdbs()[ 1 ] , 7 ) ,
        "the cube: the residues of 4 corners and of 4 edges" );
 check( ( cm.bytes() == ( 136080 + 4 ) / 5 + 2 * ( 190080 / 5 ) ) &&
        ( ch.bytes() == 136080 / 2 + 2 * ( 190080 / 2 ) ) ,
        "the cube: 1.6 bits against 4 bits per entry" );
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const RubiksCube d( RubiksCube::random_walk( 6 , seed ) );
  same_counts< 3 >( d , ch , cm , "the cube, walk " +
                    std::to_string( seed ) );
  using CD = RelativePDBDomain< RubiksCube , CM , 3 >;
  const CD r( d , cm );
  PIDAOptions o;
  o.threads = 3;
  check_solution( r , ParallelIDAStar< CD >( r , o ).solve() ,
                  idastar( r ).cost , "the cube: PIDA* with the residues, "
                  "walk " + std::to_string( seed ) );
  }

 // the refusals: a space that is not reversible, more tables than K, a
 // saturated entry
 const auto refused = [ & ]< class F >( F && f ) {
  try {
   f();
   }
  catch( std::invalid_argument & ) {
   return( true );
   }
  return( false );
  };
 check( refused( [] {
         const Rotor< false , 1 > d;
         const PermutationPDB< LexRanking , 8 , Mod3Table > x( d , 0 ,
                                                               { 0 , 1 } );
         } ) && refused( [] {
         const Rotor< true , 2 > d;
         const PermutationPDB< LexRanking , 8 , Mod3Table > x( d , 0 ,
                                                               { 0 , 1 } );
         } ) && ! refused( [] {
         const Rotor< true , 1 > d;
         const PermutationPDB< LexRanking , 8 , Mod3Table > x( d , 0 ,
                                                               { 0 , 1 } );
         } ) , "the residues refuse a space that is not reversible" );
 check( refused( [ & ] {
         const RelativePDBDomain< P7 , HM , 1 > x( any , hm );
         } ) , "RelativePDBDomain refuses more tables than K" );
 const Rotor< true , 1 > rot;
 const PermutationPDB< LexRanking , 8 > r8b( rot , 0 , { 0 , 1 , 2 , 3 } );
 const PermutationPDB< LexRanking , 8 , Mod3Table > r3( r8b );
 const std::uint8_t loc[ 4 ] = { 2 , 3 , 0 , 1 } , none[ 4 ] = {};
 check( ( relative_value( r3.space() , r3.table() ,
                          r3.space().rank_objects( loc , none ) ) == 2 ) &&
        ( r3.value( loc , none ) == 2 ) ,
        "the residues on the rotor, a cycle of 4 with 20 unreachable ranks" );

 // the compression by division: the least distance of each group, the
 // bytes, the searches (optimal with an inconsistent heuristic) and the
 // maximum of two tables compressed along different orders
 const PermutationPDB< LexRanking , 8 , AbstractionTable< 8 , 2 > > p2( p );
 const PermutationPDB< LexRanking , 8 , AbstractionTable< 8 , 4 > > p4( any ,
  0 , { 0 , 1 , 2 , 3 } , 1 );
 const PermutationPDB< LexRanking , 8 , AbstractionTable< 8 , 8 > > p8( p ) ,
  r8( PermutationPDB< LexRanking , 8 >( any , 0 , { 3 , 2 , 1 , 0 } , 1 ) );
 check( least_ok< 2 >( p , p2 ) && least_ok< 4 >( p , p4 ) &&
        least_ok< 8 >( p , p8 ) , "pancakes: the least distance of each "
        "group of 2, 4 and 8 ranks" );
 check( ( p2.table().bytes() == 424 ) && ( p4.table().bytes() == 216 ) &&
        ( p8.table().bytes() == 112 ) , "pancakes: the bytes of the "
        "compressed tables (by words of 8 bytes)" );
 using C8 = PermutationHeuristic< P7 , LexRanking , 8 ,
                                  AbstractionTable< 8 , 8 > >;
 const C8 one( any , { p8 } ) , two( any , { p8 , r8 } );
 bool admissible = true , dominates = true;
 std::uint64_t sum1 = 0 , sum2 = 0;
 for( const auto & [ s , ds ] : dist ) {
  admissible = admissible && ( int( two( s ) ) <= ds ) &&
               ( int( two( s ) ) <= int( p.value( any , s ) ) );
  dominates = dominates && ( two( s ) >= one( s ) );
  sum1 += one( s );
  sum2 += two( s );
  }
 check( admissible && dominates && ( sum2 > sum1 ) , "pancakes: the maximum "
        "of two tables compressed along two orders, admissible and larger "
        "on the whole (" + std::to_string( sum2 ) + " against " +
        std::to_string( sum1 ) + ")" );
 k = 0;
 int wrong = 0;
 for( const auto & [ s , ds ] : dist ) {
  if( ( k++ % 331 ) != 0 )
   continue;
  const P7 d( s );
  const PDBDomain< P7 , C8 > e( d , two );
  wrong += ( idastar( e ).cost != ds ) || ( astar( e ).cost != ds );
  }
 check( wrong == 0 , "pancakes: IDA* and A* optimal with the compressed "
        "tables on 16 stacks" );
 const PermutationHeuristic< RubiksCube , LexRanking , 4 ,
                             AbstractionTable< 4 , 4 > > c4( ch );
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const RubiksCube d( RubiksCube::random_walk( 6 , seed ) );
  const PDBDomain< RubiksCube , decltype( c4 ) > e( d , c4 );
  const PDBDomain< RubiksCube , decltype( ch ) > f( d , ch );
  const auto sc = idastar( e );
  const auto sf = idastar( f );
  check_solution( e , sc , sf.cost , "the cube: IDA* with the tables "
                  "compressed by 4, walk " + std::to_string( seed ) );
  check( cost_bounded_dfs( e , sf.cost - 1 ).stats.expanded >=
         cost_bounded_dfs( f , sf.cost - 1 ).stats.expanded ,
         "the cube: the last complete iteration expands no fewer nodes with "
         "the compressed tables, walk " + std::to_string( seed ) );
  }

 // the files: the residues and the compressed tables in the cache
 const auto dir = std::filesystem::temp_directory_path() /
                  ( "pbefs-cpdb-" + std::to_string( std::random_device()() ) );
 const Mod3 f1( any , 0 , { 0 , 1 , 2 , 3 } , 1 , dir.string() );
 const Mod3 f2( any , 0 , { 0 , 1 , 2 , 3 } , 1 , dir.string() );
 const PermutationPDB< LexRanking , 8 , AbstractionTable< 8 , 4 > > g1( any ,
  0 , { 0 , 1 , 2 , 3 } , 1 , dir.string() );
 const PermutationPDB< LexRanking , 8 , AbstractionTable< 8 , 4 > > g2( any ,
  0 , { 0 , 1 , 2 , 3 } , 1 , dir.string() );
 const std::string lex = "perm-" + std::string( LexRanking::name ) + "-";
 int mod3 = 0 , min4 = 0 , other = 0;
 for( const auto & e : std::filesystem::directory_iterator( dir ) ) {
  const std::string f = e.path().filename().string();
  if( f.rfind( lex + "mod3-" , 0 ) == 0 )
   ++mod3;
  else
   if( f.rfind( lex + "8c4-" , 0 ) == 0 )
    ++min4;
   else
    ++other;
  }
 ok = ( mod3 == 1 ) && ( min4 == 1 ) && ( other == 0 );
 for( std::uint64_t r = 0 ; r < 840 ; ++r )
  ok = ok && ( f2.table().residue( r ) == p.table()[ r ] % 3 ) &&
       ( g2.table()[ r ] == p4.table()[ r ] ) &&
       ( f1.table().residue( r ) == f2.table().residue( r ) ) &&
       ( g1.table()[ r ] == g2.table()[ r ] );
 check( ok , "the residues and a compressed table in the cache, read back" );
 std::filesystem::remove_all( dir );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the lookups of the tables of the cube at the conjugates by its rotations:
// the sets of edges that the rotations give, a table of 4 edges at each
// conjugate against the table of its image, the same counts with the
// residues, and the refusals of what is not a symmetry

void test_rubik_symmetry( const std::string & )
{
 const RubiksCube c;
 const auto & sym = RubiksCube::symmetries();
 using H4 = PermutationHeuristic< RubiksCube , LexRanking , 4 >;
 using P4 = H4::PDB;

 // the 8 edges off D go to the 8 edges off D, U, B, F, R and L, and the
 // half turn maps the first set of edge_sets( k ) onto the second
 const std::vector< std::uint8_t > off[ 6 ] = {
  { 0 , 1 , 2 , 3 , 8 , 9 , 10 , 11 } , { 4 , 5 , 6 , 7 , 8 , 9 , 10 , 11 } ,
  { 0 , 1 , 2 , 4 , 5 , 6 , 8 , 9 } , { 0 , 2 , 3 , 4 , 6 , 7 , 10 , 11 } ,
  { 1 , 2 , 3 , 5 , 6 , 7 , 9 , 10 } , { 0 , 1 , 3 , 4 , 5 , 7 , 8 , 11 } };
 bool ok = sym.size() == 6;
 for( std::size_t i = 0 ; ok && ( i < 6 ) ; ++i ) {
  std::vector< std::uint8_t > b;
  for( std::uint8_t x : RubiksCube::edge_sets( 8 ).first )
   b.push_back( sym[ i ].from[ 1 ][ x ] );
  std::sort( b.begin() , b.end() );
  ok = b == off[ i ];
  }
 for( unsigned k = 1 ; ok && ( k <= 8 ) ; ++k ) {
  const auto [ e , f ] = RubiksCube::edge_sets( k );
  for( std::size_t j = 0 ; j < k ; ++j )
   ok = ok && ( sym[ 1 ].from[ 1 ][ e[ j ] ] == f[ j ] );
  }
 check( ok , "the rotations of the cube map the edges off D onto those off "
        "each face, and the half turn the sets of edge_sets()" );

 // the table of UR, UF, UL, UB at the conjugate by each rotation, against
 // the table of the image of the set
 const std::vector< std::uint8_t > a{ 0 , 1 , 2 , 3 };
 std::vector< P4 > images;
 std::vector< PermutationLookup > l;
 for( std::size_t i = 0 ; i < 6 ; ++i ) {
  std::vector< std::uint8_t > b;
  for( std::uint8_t x : a )
   b.push_back( sym[ i ].from[ 1 ][ x ] );
  images.emplace_back( c , 1 , b , 0 );
  l.push_back( PermutationLookup{ 0 , sym[ i ] } );
  }
 const H4 sep( c , images );
 const H4 conj( c , { images[ 0 ] } , l );
 ok = conj.lookups().size() == 6;
 for( std::uint64_t seed = 1 ; seed <= 2000 ; ++seed ) {
  const auto s = RubiksCube::random_walk( 30 , seed );
  std::uint8_t v[ 6 ] , w[ 6 ];
  sep.values( s , v );
  conj.values( s , w );
  ok = ok && std::equal( v , v + 6 , w ) && ( sep( s ) == conj( s ) );
  }
 check( ok , "a table of 4 edges at the conjugate by each rotation is the "
        "table of the image of its set, on 2000 random walks" );

 // 4 corners and the 4 edges at the 6 conjugates: IDA* optimal, and the
 // same counts with the residues
 std::vector< PermutationLookup > l7{ PermutationLookup{ 0 , {} } };
 for( std::size_t i = 0 ; i < 6 ; ++i )
  l7.push_back( PermutationLookup{ 1 , sym[ i ] } );
 const H4 h7( c , { P4( c , 0 , std::vector< std::uint8_t >{ 0 , 1 , 2 ,
                                                             3 } , 0 ) ,
                    images[ 0 ] } , l7 );
 using M4 = PermutationHeuristic< RubiksCube , LexRanking , 4 , Mod3Table >;
 const M4 m7( h7 );
 for( std::uint64_t seed = 1 ; seed <= 3 ; ++seed ) {
  const RubiksCube d( RubiksCube::random_walk( 6 , seed ) );
  const PDBDomain< RubiksCube , H4 > e( d , h7 );
  check_solution( e , idastar( e ) , idastar( d ).cost , "the cube with 7 "
                  "lookups: IDA* optimal, walk " + std::to_string( seed ) );
  same_counts< 7 >( d , h7 , m7 , "the cube with 7 lookups, walk " +
                    std::to_string( seed ) );
  }

 // the refusals: a transposition of two edges, which maps no move to a
 // move, a symmetry of the wrong size, the sum of conjugates, and more
 // lookups than K
 const auto refused = [ & ]< class F >( F && f ) {
  try {
   f();
   }
  catch( std::invalid_argument & ) {
   return( true );
   }
  return( false );
  };
 PermutationMove swap = sym[ 0 ];
 std::swap( swap.from[ 1 ][ 0 ] , swap.from[ 1 ][ 1 ] );
 PermutationMove small = sym[ 0 ];
 small.from.pop_back();
 check( refused( [ & ] {
         const H4 x( c , { images[ 0 ] } , { PermutationLookup{ 0 , swap } } );
         } ) && refused( [ & ] {
         const H4 x( c , { images[ 0 ] } , { PermutationLookup{ 0 , small } }
                     );
         } ) && refused( [ & ] {
         const H4 x( c , { images[ 0 ] } , { PermutationLookup{ 0 , sym[ 1 ] }
                                           } , true );
         } ) && refused( [ & ] {
         const RelativePDBDomain< RubiksCube , M4 , 6 > x( c , m7 );
         } ) && ! refused( [ & ] {
         const H4 x( c , { images[ 0 ] } , { PermutationLookup{ 0 , sym[ 4 ] }
                                           } );
         } ) , "the lookups refuse what is not a symmetry of the cube, the "
        "sum of conjugates and more lookups than K" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the Towers of Hanoi with four pegs: the instances of Siag et al., the
// tables against the exact distances of 8 disks, and the searches

void test_hanoi( const std::string & data )
{
 std::ifstream in( data + "/hanoi/toh20.txt" );
 int n = 0;
 bool ok = true;
 for( std::string line ; std::getline( in , line ) ; ) {
  if( line.empty() || ( line[ 0 ] != '(' ) )
   continue;
  std::istringstream is( line );
  const auto s = TowersOfHanoi< 20 >::read( is );
  const auto g = TowersOfHanoi< 20 >::read( is );
  while( ! line.empty() &&
         std::isspace( static_cast< unsigned char >( line.back() ) ) )
   line.pop_back();
  ok = ok && ( TowersOfHanoi< 20 >::write( s ) + " " +
               TowersOfHanoi< 20 >::write( g ) == line );
  ++n;
  }
 check( ok && ( n == 20 ) , "the 20 instances of Siag et al., read and "
        "written back" );

 using H8 = TowersOfHanoi< 8 >;
 std::mt19937_64 gen( 5 );
 std::uint64_t goal = 0;
 for( int k = 0 ; k < 8 ; ++k )
  goal |= random_below( gen , 4 ) << ( 2 * k );
 const H8 any( 0 , goal );
 const auto dist = distances_from( any , { goal } );
 check( dist.size() == 65536 , "the 4^8 states of 8 disks" );
 const HanoiPDB p( { 3 , 5 } , goal , 2 );
 const HanoiPDB q( { 8 } , goal , 2 );
 ok = true;
 for( const auto & [ s , ds ] : dist )
  ok = ok && ( int( q( s ) ) == ds );
 check( ok , "the table of all the disks is the exact distance" );
 check( admissible_consistent( any , dist , [ & ]( std::uint64_t s ) {
         return( p( s ) ); } ) , "the tables of 3 + 5 disks are additive "
        "and consistent" );
 int k = 0 , wrong = 0;
 for( const auto & [ s , ds ] : dist ) {
  if( ( k++ % 4099 ) != 0 )
   continue;
  const H8 d( s , goal );
  const PDBDomain< H8 , HanoiPDB > e( d , p );
  PIDAOptions o;
  o.threads = 2;
  o.frontier = 256;
  o.table_depth = 8;
  wrong += ( astar( e ).cost != ds ) ||
           ( ParallelIDAStar< decltype( e ) >( e , o ).solve().cost != ds );
  }
 check( wrong == 0 , "A* and PIDA* on 16 instances of 8 disks" );

 // a move is undone by predecessor(), so that A* keeps compact nodes, and
 // the PDBDomain keeps it, the perfect hash and the unit edges, so that
 // the sorted DDD-A* searches it with the tables
 static_assert( ReversibleDomain< H8 > &&
                ReversibleDomain< PDBDomain< H8 , HanoiPDB > > &&
                SortedDDDDomain< PDBDomain< H8 , HanoiPDB > > );
 const H8 tower( 0 , H8::mask() );
 const HanoiPDB halves( { 4 , 4 } , H8::mask() , 2 );
 const PDBDomain< H8 , HanoiPDB > towers( tower , halves );
 const auto c = astar( towers , OpenKind::automatic , {} ,
                       NodeLayout::compact );
 const auto w = astar( towers , OpenKind::automatic , {} ,
                       NodeLayout::wide );
 const auto r = SortedDDDAStar< PDBDomain< H8 , HanoiPDB > >( towers )
                 .solve();
 check_solution( towers , c , 33 , "A* with compact nodes, 8 disks" );
 check_solution( towers , r , 33 , "sorted DDD-A* with the tables, 8 disks" );
 check( ( c.stats.expanded == w.stats.expanded ) &&
        ( c.stats.bytes < w.stats.bytes ) , "the compact nodes of 8 disks: "
        "the same expansions in fewer bytes" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the road graphs of DIMACS: a graph and its coordinates in the format of
// the challenge, the consistency of the heuristic, A* against Dijkstra

void test_dimacs( const std::string & data )
{
 std::ifstream gr( data + "/dimacs/sample.gr" ) ,
               co( data + "/dimacs/sample.co" );
 check( gr && co , "the sample graph is read" );
 auto g = read_dimacs_graph< std::int64_t >( gr , 1 , 2 );
 const auto c = read_dimacs_coordinates( co , g.size() );
 const double kappa = dimacs_scale( g , c );
 check( kappa > 0 , "the factor of the heuristic is positive" );
 std::mt19937_64 gen( 3 );
 for( int i = 0 ; i < 5 ; ++i ) {
  g.set_source( std::uint32_t( random_below( gen , g.size() ) ) );
  g.set_target( std::uint32_t( random_below( gen , g.size() ) ) );
  set_dimacs_heuristic( g , c , kappa );
  bool ok = g.heuristic( g.target() ) == 0;
  for( std::uint32_t u = 0 ; u < g.size() ; ++u )
   g.for_each_successor( u , 0 , [ & ]( std::uint32_t , std::int64_t w ,
                                        std::int64_t hv ) {
    ok = ok && ( g.heuristic( u ) <= w + hv );
    } );
  check( ok , "the heuristic of the coordinates is consistent, pair " +
         std::to_string( i ) );
  const auto ref = astar( Blind< ExplicitGraph< std::int64_t > >{ g } ,
                          OpenKind::heap );
  const auto a = astar( g , OpenKind::heap );
  if( ref.solved() )
   check_solution( g , a , ref.cost , "A* on the sample, pair " +
                   std::to_string( i ) );
  else
   check( ! a.solved() , "A* on the sample, pair " + std::to_string( i ) );
  }
 std::istringstream bad( "p sp 2 1\na 1 3 5\n" );
 bool threw = false;
 try {
  static_cast< void >( read_dimacs_graph( bad ) );
  }
 catch( std::invalid_argument & ) {
  threw = true;
  }
 check( threw , "an arc out of range is refused" );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// ParallelIDAStar with every frontier rule, schedule and scheme, on the
// given runtime: the 8-puzzle against its exact distances, the 15-puzzle,
// the pancakes, the map of Romania, the node limit, the unsolvable graphs,
// IDA* reproduced with one unit and one worker, the deterministic path

template< class Executor >
void test_pida( const std::string & data )
{
 const auto inst = korf( data );
 // the 15-puzzle of the cases [see fifteen_cases()], and in a light run 3
 // states of the 8-puzzle instead of 10
 const auto fifteen = fifteen_cases( inst , 2 );
 const std::size_t stride = light_run() ? 60482 : 18143;
 const auto dist = eight_distances( EightPuzzle( EightPuzzle::korf_goal() ) );
 // the variants: rule, schedule, unit bounds, scheme, split, table depth
 struct Variant {
  FrontierRule rule;
  UnitSchedule schedule;
  bool unit_bounds , asynchronous;
  double split;
  unsigned table;
  const char * name;
  };
 const Variant variants[] = {
  { FrontierRule::astar , UnitSchedule::steal , true , false , 0 , 0 ,
    "astar steal" } ,
  { FrontierRule::breadth , UnitSchedule::shared , true , false , 0 , 0 ,
    "breadth shared" } ,
  { FrontierRule::depth , UnitSchedule::shared , false , false , 0 , 0 ,
    "depth classical" } ,
  { FrontierRule::astar , UnitSchedule::steal , true , true , 0 , 0 ,
    "astar asynchronous" } ,
  { FrontierRule::depth , UnitSchedule::steal , true , false , 2 , 0 ,
    "depth split" } ,
  { FrontierRule::astar , UnitSchedule::shared , true , true , 2 , 3 ,
    "astar asynchronous split table" } ,
  { FrontierRule::breadth , UnitSchedule::steal , true , false , 0 , 4 ,
    "breadth table" } };
 const auto options = []( const Variant & v , unsigned p ) {
  PIDAOptions o;
  o.threads = p;
  o.rule = v.rule;
  o.schedule = v.schedule;
  o.unit_bounds = v.unit_bounds;
  o.asynchronous = v.asynchronous;
  o.split = v.split;
  o.table_depth = v.table;
  return( o );
  };
 for( const Variant & v : variants )
  for( unsigned p : case_workers( { 1 , 2 , 4 } , { 1 , 3 } ) ) {
   const PIDAOptions o = options( v , p );
   const std::string tag = std::string( " " ) + v.name + ", p " +
                           std::to_string( p );
   std::size_t k = 0;
   int wrong = 0;
   for( const auto & [ s , dst ] : dist ) {
    if( ( k++ % stride ) != 0 )
     continue;
    const EightPuzzle e( EightPuzzle::unpack( s ) );
    const auto r = ParallelIDAStar< EightPuzzle , Executor >( e , o )
                   .solve();
    if( ! r.solved() || ( r.cost != dst ) ) {
     ++wrong;
     check_solution( e , r , dst , "PIDA* 8-puzzle" + tag );
     }
    }
   check( wrong == 0 , "PIDA* on the states of the 8-puzzle" + tag );
   const FifteenPuzzle d( fifteen.front().board );
   check_solution( d , ParallelIDAStar< FifteenPuzzle , Executor >( d , o )
                        .solve() , fifteen.front().cost , "PIDA* " +
                   fifteen.front().name + tag );
   const PancakePuzzle< 12 > pc( PancakePuzzle< 12 >::random( p ) );
   check_solution( pc , ParallelIDAStar< PancakePuzzle< 12 > , Executor >(
                         pc , o ).solve() , astar( pc ).cost ,
                   "PIDA* pancakes of 12" + tag );
   if( v.table == 0 ) {
    auto g = romania( Arad );
    check_solution( g , ParallelIDAStar< ExplicitGraph< int > , Executor >(
                         g , o ).solve() , 418 , "PIDA* Romania" + tag );
    }
   }

 // one unit and one worker: the expansions of IDA*
 for( const auto & ki : fifteen ) {
  const FifteenPuzzle d( ki.board );
  PIDAOptions o;
  o.frontier = 1;
  const auto r = ParallelIDAStar< FifteenPuzzle , Executor >( d , o ).solve();
  const auto i = idastar( d );
  check( ( r.cost == i.cost ) && ( r.stats.expanded == i.stats.expanded ) &&
         ( r.stats.generated == i.stats.generated ) && ( r.path == i.path ) ,
         "PIDA* with one unit is IDA*, " + ki.name );
  }

 // the deterministic path, the same with 1 and 3 workers, on the instance
 // 42 of Korf or in a light run on the walk
 {
  const FifteenPuzzle d( light_run() ? fifteen.front().board
                                     : inst[ easy_korf[ 2 ] - 1 ].board );
  PIDAOptions o;
  o.deterministic = true;
  o.frontier = 64;
  const auto a = ParallelIDAStar< FifteenPuzzle , Executor >( d , o ).solve();
  o.threads = 3;
  const auto b = ParallelIDAStar< FifteenPuzzle , Executor >( d , o ).solve();
  check( a.solved() && ( a.path == b.path ) && ( a.cost == b.cost ) ,
         "PIDA* deterministic: the same path with 1 and 3 workers" );
  bool threw = false;
  o.asynchronous = true;
  try {
   ParallelIDAStar< FifteenPuzzle , Executor > x( d , o );
   }
  catch( std::invalid_argument & ) {
   threw = true;
   }
  check( threw , "PIDA* refuses deterministic and asynchronous" );
  }

 // the counts of each iteration [see SearchStats::by_bound]: with
 // exact_counts those of IDA* at every iteration, the path of IDA*, and
 // without it those of the iterations ended without a goal, for frontiers
 // of 1, 7 and 64 units; on the 15-puzzle (Manhattan), on the 8-puzzle
 // with the blank minimized (an inconsistent heuristic, which checks the
 // pathmax of the units) and on a cube with a table of 4 edges
 const auto same = []( const SearchStats & a , const SearchStats & b ,
                       bool last ) {
  if( a.by_bound.size() != b.by_bound.size() )
   return( false );
  for( std::size_t i = 0 ; i + ( last ? 0 : 1 ) < a.by_bound.size() ; ++i )
   if( ( a.by_bound[ i ].bound != b.by_bound[ i ].bound ) ||
       ( a.by_bound[ i ].expanded != b.by_bound[ i ].expanded ) ||
       ( a.by_bound[ i ].generated != b.by_bound[ i ].generated ) )
    return( false );
  return( true );
  };
 const auto counts = [ & ]( const auto & d , const std::string & name ) {
  using D = std::remove_cvref_t< decltype( d ) >;
  const auto i = idastar( d );
  std::uint64_t e = 0 , g = 0;
  for( const BoundStats & b : i.stats.by_bound ) {
   e += b.expanded;
   g += b.generated;
   }
  check( ( e == i.stats.expanded ) && ( g == i.stats.generated ) ,
         "IDA*: the iterations sum to the counters, " + name );
  bool exact = true , ended = true;
  for( unsigned p : case_workers( { 1 , 2 , 4 , 8 } , { 1 , 3 } ) )
   for( std::size_t n : { 1 , 7 , 64 } ) {
    PIDAOptions o;
    o.threads = p;
    o.frontier = n;
    o.rule = FrontierRule::depth;
    o.unit_bounds = false;
    o.deterministic = true;
    o.exact_counts = true;
    const auto r = ParallelIDAStar< D , Executor >( d , o ).solve();
    exact = exact && ( r.cost == i.cost ) && ( r.path == i.path ) &&
            same( r.stats , i.stats , true );
    o.exact_counts = false;
    o.deterministic = false;
    const auto q = ParallelIDAStar< D , Executor >( d , o ).solve();
    ended = ended && ( q.cost == i.cost ) && same( q.stats , i.stats ,
                                                   false );
    }
  check( exact , "PIDA* with exact_counts: the counts and the path of "
         "IDA* at every iteration, " + name );
  check( ended , "PIDA*: the counts of IDA* at the iterations ended "
         "without a goal, " + name );
  };
 for( const auto & ki : fifteen )
  counts( FifteenPuzzle( ki.board ) , ki.name );
 {
  PDBOptions po;
  po.blank = BlankRule::minimized;
  const AdditivePDB< 3 , 3 , ByteEntries > mb( Partition{ { 1 , 2 , 3 , 4 } ,
                                                          { 5 , 6 , 7 , 8 } } ,
                                               EightPuzzle::korf_goal() ,
                                               po );
  int far = 0;
  for( const auto & [ s , dst ] : dist )
   if( ( dst >= 24 ) && ( far++ < ( light_run() ? 2 : 6 ) ) ) {
    const SlidingTilePDB< 3 , 3 , ByteEntries > e( EightPuzzle::unpack( s ) ,
                                                    mb );
    counts( e , "8-puzzle at " + std::to_string( dst ) +
            " with the blank minimized" );
    // BPMX: the same cost, no more expansions
    IDAOptions io;
    io.bpmx = true;
    const auto plain = idastar( e );
    const auto lifted = idastar( e , io );
    PIDAOptions po2;
    po2.threads = 2;
    po2.bpmx = true;
    const auto par = ParallelIDAStar< SlidingTilePDB< 3 , 3 , ByteEntries > ,
                                      Executor >( e , po2 ).solve();
    check( lifted.solved() && ( lifted.cost == dst ) &&
           ( lifted.stats.expanded <= plain.stats.expanded ) &&
           par.solved() && ( par.cost == dst ) , "BPMX: IDA* and PIDA* "
           "optimal, IDA* with no more expansions, 8-puzzle at " +
           std::to_string( dst ) );
    }
 }
 {
  const RubiksCube c;
  using H = PermutationHeuristic< RubiksCube , LexRanking , 4 >;
  const H h( c , { PermutationPDB< LexRanking , 4 >( c , 1 , { 0 , 1 , 2 ,
                                                               3 } ) } );
  for( std::uint64_t seed = 1 ; seed <= ( light_run() ? 1u : 3u ) ; ++seed )
   counts( PDBDomain< RubiksCube , H >( RubiksCube( RubiksCube::random_walk(
            7 , seed ) ) , h ) , "cube walk " + std::to_string( seed ) );
  }

 // max_bound: the iterations up to it, those of IDA*, then node_limit
 {
  const FifteenPuzzle d( fifteen.front().board );
  const auto i = idastar( d );
  PIDAOptions o;
  o.threads = 3;
  o.rule = FrontierRule::depth;
  o.unit_bounds = false;
  o.max_bound = i.stats.by_bound[ 1 ].bound;
  const auto r = ParallelIDAStar< FifteenPuzzle , Executor >( d , o )
                 .solve();
  check( ( r.status == Status::node_limit ) &&
         ( r.stats.by_bound.size() == 2 ) &&
         ( r.stats.by_bound[ 1 ].expanded ==
           i.stats.by_bound[ 1 ].expanded ) ,
         "PIDA* stops after the iteration of max_bound" );
  bool threw = false;
  o.exact_counts = true;
  try {
   ParallelIDAStar< FifteenPuzzle , Executor > x( d , o );
   }
  catch( std::invalid_argument & ) {
   threw = true;
   }
  check( threw , "PIDA* refuses exact_counts without deterministic" );
  }

 // the node limit, a goal in the frontier, the unsolvable graphs
 {
  const FifteenPuzzle d( inst[ 0 ].board );
  PIDAOptions o;
  o.threads = 3;
  o.node_limit = 1000;
  const auto r = ParallelIDAStar< FifteenPuzzle , Executor >( d , o ).solve();
  check( ( r.status == Status::node_limit ) && r.path.empty() ,
         "PIDA* stops at the expansion limit" );
  const FifteenPuzzle e( random_walk< FifteenPuzzle >( 6 , 2 ) );
  PIDAOptions f;
  f.frontier = 100000;
  check_solution( e , ParallelIDAStar< FifteenPuzzle , Executor >( e , f )
                       .solve() , idastar( e ).cost ,
                  "PIDA* whose frontier reaches the goal" );
  ExplicitGraph< int > dag( 5 , 0 , 4 );
  dag.add_edge( 0 , 1 , 1 , true );
  dag.add_edge( 1 , 2 , 1 , true );
  dag.add_edge( 0 , 3 , 2 , true );
  for( FrontierRule rule : { FrontierRule::astar , FrontierRule::depth } )
   for( bool async : { false , true } ) {
    PIDAOptions u;
    u.threads = 2;
    u.frontier = 2;
    u.rule = rule;
    u.asynchronous = async;
    check( ParallelIDAStar< ExplicitGraph< int > , Executor >( dag , u )
           .solve().status == Status::unsolvable ,
           "PIDA* proves an acyclic graph unsolvable" );
    }
  }
 }

#ifdef PBEFS_HAS_MPI

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// ParallelIDAStarMPI on the 15-puzzle, the pancakes, the Towers of Hanoi
// and Romania, with every frontier rule

void test_pida_mpi( const std::string & data )
{
 const auto inst = korf( data );
 for( FrontierRule rule : { FrontierRule::astar , FrontierRule::breadth ,
                            FrontierRule::depth } ) {
  PIDAOptions o;
  o.rule = rule;
  const std::string tag = rule == FrontierRule::astar ? " astar"
                          : rule == FrontierRule::breadth ? " breadth"
                                                          : " depth";
  for( int id : { easy_korf[ 0 ] , easy_korf[ 2 ] } ) {
   const FifteenPuzzle d( inst[ id - 1 ].board );
   check_solution( d , ParallelIDAStarMPI< FifteenPuzzle >( d , o ).solve() ,
                   inst[ id - 1 ].cost , "MPI PIDA* Korf #" +
                   std::to_string( id ) + tag );
   }
  const PancakePuzzle< 14 > pc( PancakePuzzle< 14 >::random( 3 ) );
  check_solution( pc , ParallelIDAStarMPI< PancakePuzzle< 14 > >( pc , o )
                        .solve() , astar( pc ).cost , "MPI PIDA* pancakes"
                  + tag );
  auto g = romania( Arad );
  check_solution( g , ParallelIDAStarMPI< ExplicitGraph< int > >( g , o )
                       .solve() , 418 , "MPI PIDA* Romania" + tag );
  }
 PIDAOptions l;
 l.node_limit = 500;
 const FifteenPuzzle d( inst[ 0 ].board );
 check( ParallelIDAStarMPI< FifteenPuzzle >( d , l ).solve().status ==
        Status::node_limit , "MPI PIDA* stops at the expansion limit" );
 ExplicitGraph< int > dag( 4 , 0 , 3 );
 dag.add_edge( 0 , 1 , 1 , true );
 dag.add_edge( 1 , 2 , 1 , true );
 check( ParallelIDAStarMPI< ExplicitGraph< int > >( dag ).solve().status ==
        Status::unsolvable , "MPI PIDA* proves an acyclic graph unsolvable" );
 }

#endif

/*--------------------------------------------------------------------------*/
/*----------------------------- INSTANTIATIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

template void test_pida< ADS::ThreadPool >( const std::string & );
#ifdef PBEFS_HAS_OPENMP
 template void test_pida< ADS::OpenMPExecutor >( const std::string & );
#endif
#ifdef PBEFS_HAS_FASTFLOW
 template void test_pida< ADS::FastFlowExecutor >( const std::string & );
#endif

/*--------------------------------------------------------------------------*/
/*------------------------ End File permutation.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
