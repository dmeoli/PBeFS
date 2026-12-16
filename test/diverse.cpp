/*--------------------------------------------------------------------------*/
/*---------------------------- File diverse.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for the sample states of
 * the cost partitionings [see CostPartitioning.h]: random-walk, the random
 * walks of random_walk_state() on a chain, whose last state is the length,
 * and on the 8-puzzle; patterns, the interesting patterns of a
 * small factored task and, against a reference written here, of the SAS+
 * tasks of the data, read as factored domains.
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

#include "PBeFS/astar/SASTask.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

using Values = std::vector< std::uint32_t >;

// a factored task given by its lists: the ranges, the operators by their
// preconditions and effects, the goal
struct ListTask {
 using state_type = Values;
 using cost_type = int;
 struct Op {
  std::vector< FactoredFact > pre , eff;
  };
 std::vector< std::uint32_t > ranges;
 std::vector< Op > ops;
 std::vector< FactoredFact > goal;
 Values init;

 std::size_t num_variables( void ) const { return( ranges.size() ); }
 Values initial_state( void ) const { return( init ); }
 std::size_t range( std::uint32_t v ) const { return( ranges[ v ] ); }
 std::uint32_t value( const Values & s , std::uint32_t v ) const {
  return( s[ v ] );
  }
 std::size_t num_operators( void ) const { return( ops.size() ); }
 int operator_cost( std::uint32_t ) const { return( 1 ); }
 template< class F >
 void for_each_precondition( std::uint32_t o , F && f ) const {
  for( const auto & x : ops[ o ].pre )
   f( x.var , x.value );
  }
 template< class F >
 void for_each_effect( std::uint32_t o , F && f ) const {
  for( const auto & x : ops[ o ].eff )
   f( x.var , x.value );
  }
 template< class F >
 void for_each_goal_fact( F && f ) const {
  for( const auto & x : goal )
   f( x.var , x.value );
  }
 };

static_assert( FactoredDomain< ListTask > );

// a SAS+ task as a factored task: the preconditions of an operator are its
// prevail conditions and the values asked by its effects
ListTask list_task( const SASTask & t )
{
 ListTask d;
 for( int r : t.range )
  d.ranges.push_back( std::uint32_t( r ) );
 for( std::size_t o = 0 ; o < t.ops.size() ; ++o ) {
  ListTask::Op op;
  for( const auto & f : t.preconditions( o ) )
   op.pre.push_back( { std::uint32_t( f.var ) , std::uint32_t( f.val ) } );
  for( const auto & e : t.ops[ o ].effects )
   op.eff.push_back( { std::uint32_t( e.var ) , std::uint32_t( e.post ) } );
  d.ops.push_back( std::move( op ) );
  }
 for( const auto & f : t.goal )
  d.goal.push_back( { std::uint32_t( f.var ) , std::uint32_t( f.val ) } );
 for( int x : t.init )
  d.init.push_back( std::uint32_t( x ) );
 return( d );
 }

// the interesting patterns of at most k variables of d, written apart from
// the library as a reference: the causal graph from the operators, the
// goal variables, and each pattern extended by a linked variable, kept if
// within the caps, new, weakly connected and reaching a goal variable by
// the precondition arcs
std::vector< Values > reference_patterns( const ListTask & d , int k ,
                                          std::uint64_t cap ,
                                          std::uint64_t cap_total )
{
 const std::size_t nv = d.num_variables();
 std::vector< Values > pred( nv ) , adj( nv );
 for( const auto & op : d.ops )
  for( const auto & e : op.eff ) {
   for( const auto & p : op.pre )
    if( p.var != e.var ) {
     pred[ e.var ].push_back( p.var );
     adj[ e.var ].push_back( p.var );
     adj[ p.var ].push_back( e.var );
     }
   for( const auto & w : op.eff )
    if( w.var != e.var )
     adj[ e.var ].push_back( w.var );
   }
 for( auto * g : { &pred , &adj } )
  for( auto & l : *g ) {
   std::sort( l.begin() , l.end() );
   l.erase( std::unique( l.begin() , l.end() ) , l.end() );
   }
 std::vector< char > goal( nv , 0 );
 for( const auto & g : d.goal )
  goal[ g.var ] = 1;
 const auto in = []( const Values & p , std::uint32_t v ) {
  return( std::find( p.begin() , p.end() , v ) != p.end() );
  };
 const auto closure = [ & ]( const Values & p , Values seen ,
                             const std::vector< Values > & arcs ) {
  for( std::size_t i = 0 ; i < seen.size() ; ++i )
   for( auto u : arcs[ seen[ i ] ] )
    if( in( p , u ) && ! in( seen , u ) )
     seen.push_back( u );
  return( seen.size() );
  };
 std::vector< Values > all , level;
 std::set< Values > known;
 std::uint64_t total = 0;
 const auto add = [ & ]( Values p , std::vector< Values > & to ) {
  std::uint64_t n = 1;
  for( auto v : p )
   if( n <= cap )
    n *= d.range( v );
  Values g;
  for( auto v : p )
   if( goal[ v ] )
    g.push_back( v );
  if( ( n > cap ) || ( total + n > cap_total ) || ! known.insert( p ).second ||
      ( closure( p , { p[ 0 ] } , adj ) < p.size() ) ||
      ( closure( p , g , pred ) < p.size() ) )
   return;
  total += n;
  to.push_back( p );
  };
 for( std::uint32_t v = 0 ; v < nv ; ++v )
  if( goal[ v ] )
   add( { v } , level );
 for( int size = 1 ; ( size <= k ) && ! level.empty() ; ++size ) {
  all.insert( all.end() , level.begin() , level.end() );
  if( size == k )
   break;
  std::vector< Values > next;
  for( const auto & p : level )
   for( auto u : p )
    for( auto v : adj[ u ] )
     if( ! in( p , v ) ) {
      Values q = p;
      q.insert( std::upper_bound( q.begin() , q.end() , v ) , v );
      add( q , next );
      }
  level = std::move( next );
  }
 return( all );
 }

 }  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/
// the random walks: walk_length(); on the chain 0 -> 1 -> 2 -> ..., whose
// last state is the length of the walk, the lengths within 2 d and their
// mean near d over 1000 walks, the same walks for a seed; the return to the
// start at a state with no successor and at a dead end; on the 8-puzzle,
// the overload on a Domain against the successors given by a callable,
// and the distance of the last state at most the length

void test_random_walk( const std::string & )
{
 check( ( walk_length( 12 , 1 ) == 12 ) && ( walk_length( 12 , 2.5 ) == 5 ) &&
        ( walk_length( 12 , 0 ) == 12 ) && ( walk_length( 0 , 1 ) == 0 ) &&
        ( walk_length( std::numeric_limits< double >::infinity() , 1 ) ==
          0 ) , "walk_length: ceil( h0 / mean cost ), 0 if h0 is not > 0" );

 // the chain, without an end or ending at 5
 const auto chain = []( const std::uint64_t & s , auto && f ) {
  f( s + 1 , 1 );
  };
 const auto chain5 = []( const std::uint64_t & s , auto && f ) {
  if( s < 5 )
   f( s + 1 , 1 );
  };
 {
  constexpr std::size_t d = 20 , n = 1000;
  std::mt19937_64 g1( 7 ) , g2( 7 ) , g3( 8 );
  std::uint64_t sum = 0 , top = 0;
  bool same = true , other = false;
  for( std::size_t i = 0 ; i < n ; ++i ) {
   const std::uint64_t a = random_walk_state( std::uint64_t( 0 ) , chain ,
                                              d , g1 );
   const std::uint64_t b = random_walk_state( std::uint64_t( 0 ) , chain ,
                                              d , g2 );
   const std::uint64_t c = random_walk_state( std::uint64_t( 0 ) , chain ,
                                              d , g3 );
   same = same && ( a == b );
   other = other || ( a != c );
   sum += a;
   top = std::max( top , a );
   }
  const double mean = double( sum ) / double( n );
  check( top <= 2 * d , "random walks: the lengths at most 2 d" );
  check( std::abs( mean - double( d ) ) < 1 ,
         "random walks: the mean length within 1 of d over 1000 walks" );
  check( same && other , "random walks: the same walks for a seed, others "
                         "for another" );
  std::cout << "  random walks on the chain, d = " << d << ": mean length "
            << mean << ", longest " << top << std::endl;
  check( random_walk_state( std::uint64_t( 0 ) , chain , 0 , g1 ) == 0 ,
         "random walks: d = 0 stays at the start" );
  }
 {
  const auto at3 = []( const std::uint64_t & t ) { return( t == 3 ); };
  std::mt19937_64 gen( 3 );
  bool below = true , dead = true;
  std::size_t back = 0;
  for( int i = 0 ; i < 1000 ; ++i ) {
   const std::uint64_t a = random_walk_state( std::uint64_t( 0 ) , chain5 ,
                                              8 , gen );
   below = below && ( a <= 5 );
   const std::uint64_t b = random_walk_state( std::uint64_t( 0 ) , chain ,
                                              8 , gen , at3 );
   dead = dead && ( b < 3 );
   back += ( b == 0 ) ? 1 : 0;
   }
  check( below , "random walks: back to the start at a state with no "
                 "successor" );
  check( dead && ( back > 0 ) , "random walks: back to the start at a dead "
                                "end, never past it" );
  }

 // the 8-puzzle
 {
  const EightPuzzle p( EightPuzzle::korf_goal() );
  const auto dist = eight_distances( p );
  const auto succ = [ & ]( const std::uint64_t & s , auto && f ) {
   p.for_each_successor( s , 0 , [ & ]( std::uint64_t t , int c , int ) {
    f( t , c );
    } );
   };
  std::mt19937_64 g1( 11 ) , g2( 11 );
  constexpr std::size_t d = 15;
  bool same = true , within = true;
  std::set< std::uint64_t > ends;
  for( int i = 0 ; i < 1000 ; ++i ) {
   const std::uint64_t a = random_walk_state( p , d , g1 );
   const std::uint64_t b = random_walk_state( p.initial_state() , succ , d ,
                                              g2 );
   same = same && ( a == b );
   within = within && ( std::size_t( dist.at( a ) ) <= 2 * d );
   ends.insert( a );
   }
  check( same , "random walks on a Domain: those of its successors" );
  check( within && ( ends.size() > 100 ) ,
         "random walks on the 8-puzzle: within 2 d of the goal, spread" );
  std::cout << "  random walks on the 8-puzzle, d = " << d << ": "
            << ends.size() << " distinct states of 1000" << std::endl;
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the interesting patterns: on a task of a truck (0, 3 places), two
// packages (1 and 2, 3 places or in the truck, goal variables), a switch
// (3) linked to nothing, and a stamp (4) set when the package 1 is at its
// goal, linked to it but reaching no goal variable; their caps; the causal
// graph; the patterns of the SAS+ tasks of the data against the reference

void test_interesting_patterns( const std::string & data )
{
 ListTask d;
 d.ranges = { 3 , 4 , 4 , 2 , 2 };
 d.init = { 0 , 0 , 1 , 0 , 0 };
 d.goal = { { 1 , 2 } , { 2 , 0 } };
 for( std::uint32_t a = 0 ; a < 3 ; ++a )
  for( std::uint32_t b = 0 ; b < 3 ; ++b )
   if( a != b )
    d.ops.push_back( { { { 0 , a } } , { { 0 , b } } } );   // drive
 for( std::uint32_t p : { 1u , 2u } )
  for( std::uint32_t l = 0 ; l < 3 ; ++l ) {
   d.ops.push_back( { { { 0 , l } , { p , l } } , { { p , 3 } } } );
   d.ops.push_back( { { { 0 , l } , { p , 3 } } , { { p , l } } } );
   }
 d.ops.push_back( { {} , { { 3 , 1 } } } );                // the switch
 d.ops.push_back( { { { 1 , 2 } } , { { 4 , 1 } } } );    // the stamp
 const CausalGraph cg = causal_graph( d );
 check( ( cg.pre[ 1 ] == Values{ 0 } ) && ( cg.pre[ 4 ] == Values{ 1 } ) &&
        cg.pre[ 0 ].empty() && cg.eff[ 1 ].empty() ,
        "causal_graph: the precondition arcs, no effect arcs" );
 const std::vector< Values > two{ { 1 } , { 2 } , { 0 , 1 } , { 0 , 2 } };
 check( interesting_patterns( d ) == two ,
        "interesting patterns of 2 variables: the packages, each with the "
        "truck" );
 PatternOptions o;
 o.max_size = 3;
 auto three = two;
 three.push_back( { 0 , 1 , 2 } );
 check( interesting_patterns( d , o ) == three ,
        "interesting patterns of 3 variables: the truck with both" );
 o.max_size = 2;
 o.max_states = 11;
 check( interesting_patterns( d , o ) ==
        std::vector< Values >{ { 1 } , { 2 } } ,
        "interesting patterns: the cap on the states of a pattern" );
 o.max_states = std::uint64_t( 1 ) << 20;
 o.max_total = 20;
 check( interesting_patterns( d , o ) ==
        std::vector< Values >{ { 1 } , { 2 } , { 0 , 1 } } ,
        "interesting patterns: the cap on the states of all" );
 // the goal variables as an argument: the stamp alone, then with its
 // precondition
 const Values stamp{ 4 };
 o.max_total = std::uint64_t( 1 ) << 24;
 check( interesting_patterns( d , cg , std::span< const std::uint32_t >(
                                         stamp ) , o ) ==
        std::vector< Values >{ { 4 } , { 1 , 4 } } ,
        "interesting patterns: the goal variables given" );
 o.max_size = 0;
 check( interesting_patterns( d , o ).empty() ,
        "interesting patterns: none of 0 variables" );
 bool thrown = false;
 try {
  static_cast< void >( interesting_patterns( d , CausalGraph{} ,
                                             std::span< const std::uint32_t >(
                                              stamp ) ) );
  }
 catch( std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown , "interesting patterns: a causal graph of other variables "
                 "is refused" );

 // the SAS+ tasks of the data
 std::size_t tasks = 0 , patterns = 0;
 bool same = true;
 for( const auto & e : std::filesystem::directory_iterator(
                        data + "/planning" ) ) {
  if( e.path().extension() != ".sas" )
   continue;
  const ListTask t = list_task( SASTask::read_file( e.path().string() ) );
  ++tasks;
  for( int k = 1 ; k <= 3 ; ++k )
   for( const auto & [ cap , all ] : std::vector< std::pair< std::uint64_t ,
                                      std::uint64_t > >{
                                        { 1u << 20 , 1u << 24 } ,
                                        { 64 , 1000 } } ) {
    PatternOptions po;
    po.max_size = std::size_t( k );
    po.max_states = cap;
    po.max_total = all;
    const auto p = interesting_patterns( t , po );
    const bool eq = p == reference_patterns( t , k , cap , all );
    if( ! eq )
     std::cout << "  " << e.path().filename().string() << ", k = " << k
               << ", caps " << cap << " and " << all << ": differ"
               << std::endl;
    same = same && eq;
    patterns += p.size();
    }
  }
 check( ( tasks == 28 ) && same ,
        "interesting patterns of the 28 SAS+ tasks: those of the reference, "
        "of 1 to 3 variables, with and without small caps" );
 std::cout << "  interesting patterns: " << patterns << " in all on "
           << tasks << " tasks" << std::endl;
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File diverse.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
